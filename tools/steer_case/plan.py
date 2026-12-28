"""From a validated case description to the numbers the decks need.

:func:`resolve` applies the rules that relate several keys (extent given one
way only, a moving lid needs the log law, ...) and works out the mesh, the
sounding and the patch boxes. Like the reader, it refuses instead of guessing,
names the keys, and reports every problem it finds together.
"""
import math
import os
import re

from . import atmosphere, displacement, fetch, geo, grid, gryning, jet, landscape, presets, slope_wind, stability, wind, wind_grid
from .errors import CaseError
from .terrain import Frame

MARGIN_CELLS = 4          # terrain points kept outside the domain, in cells
NEST_KEEP_CELLS = 2       # parent cells between a patch and the parent's faces (bc.nest_parent)
NEST_BLEND_CELLS = 4      # default terrain.nest_blend_width, in parent cells
DAMPING_START_FRACTION = 0.7
OBUKHOV_PROFILES = ("gryning", "low_level_jet")     # the values of wind.profile that take wind.obukhov_length
DEFAULT_LENGTH_SCALE_CAP = 100.0
COUETTE_LENGTH_SCALE_CAP = 1.0e6
UNIFORM_TOLERANCE = 1.0e-6  # a stretch ratio this close to 1 is written as uniform layers
TOP_TOLERANCE = 0.01      # allowed relative difference between domain.top and where the layers end


class Patch:
    """A nested patch: its box in the case frame and its cell counts."""

    def __init__(self, name, x_lo, x_hi, y_lo, y_hi, nx, ny, blend_width, max_iterations):
        self.name = name
        self.x_lo, self.x_hi, self.y_lo, self.y_hi = x_lo, x_hi, y_lo, y_hi
        self.nx, self.ny = nx, ny
        self.blend_width = blend_width
        self.max_iterations = max_iterations

    def frame(self):
        f = Frame((0.0, 0.0), 1.0, 1.0, 1.0, 1.0)
        f.x_lo, f.x_hi, f.y_lo, f.y_hi = self.x_lo, self.x_hi, self.y_lo, self.y_hi
        return f


class Plan:
    """Everything resolved from the case description (plain attributes)."""


def _path(base_dir, value):
    return value if os.path.isabs(value) else os.path.normpath(os.path.join(base_dir, value))


def _resolve_domain(case, given, problems):
    d = case["domain"]
    sides = ("west", "east", "south", "north")
    have_sides = [s for s in sides if d[s] is not None]
    if d["half_width"] is not None and have_sides:
        problems.append("domain.half_width and domain.%s are both given: use one way to give the extent" % have_sides[0])
    extent = None
    if d["half_width"] is not None:
        hw = d["half_width"]
        if len(hw) > 2:
            problems.append("domain.half_width = %s: must be one number, or two (east–west, north–south)" % hw)
        else:
            hx, hy = (hw[0], hw[0]) if len(hw) == 1 else hw
            extent = (hx, hx, hy, hy)
    elif len(have_sides) == 4:
        extent = tuple(d[s] for s in sides)
    else:
        missing = [s for s in sides if d[s] is None]
        problems.append("domain: the extent is required: give domain.half_width, or all of domain.west, east, south "
                        "and north (missing: %s)" % ", ".join(missing))
    if d["center"] is not None and d["center_lat_lon"] is not None:
        problems.append("domain.center and domain.center_lat_lon are both given: use one")
    if d["utm_zone"] is not None and d["center_lat_lon"] is None:
        problems.append("domain.utm_zone has no effect without domain.center_lat_lon")
    lat_lon = zone = south = None
    center = (0.0, 0.0)
    if d["center_lat_lon"] is not None:
        lat, lon = d["center_lat_lon"]
        if not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0):
            problems.append("domain.center_lat_lon = %g %g: latitude must be in [-90, 90] and longitude in [-180, 180] "
                            "(the order is latitude, longitude)" % (lat, lon))
        else:
            east, north, zone, south = geo.latlon_to_utm(lat, lon, zone=d["utm_zone"])
            center, lat_lon = (float(east), float(north)), (lat, lon)
    elif d["center"] is not None:
        center = tuple(d["center"])
    if extent is None:
        return None
    return Frame(center, *extent, origin_at=d["origin"], lat_lon=lat_lon, zone=zone, south_hemisphere=south)


def _resolve_mesh(case, frame, problems, plan):
    m = presets.mesh_keys(case, frame, problems)
    plan.mesh_preset = m["preset"]
    top = case["domain"]["top"]
    plan.nx = grid.horizontal_cells(frame.x_hi - frame.x_lo, m["cell_size"])
    plan.ny = grid.horizontal_cells(frame.y_hi - frame.y_lo, m["cell_size"])
    plan.dx = (frame.x_hi - frame.x_lo) / plan.nx
    plan.dy = (frame.y_hi - frame.y_lo) / plan.ny
    plan.max_grid_size = m["max_grid_size"]
    dz0, ratio, layers = m["first_layer"], m["stretch_ratio"], m["layers"]
    plan.write_stretch_ratio = False
    plan.top = top
    if dz0 is None:
        if ratio is not None:
            problems.append("mesh.stretch_ratio has no effect without mesh.first_layer")
        if layers is None:
            problems.append("mesh.layers: required (uniform layers); or give mesh.first_layer and mesh.stretch_ratio")
            layers = 1
        plan.layers, plan.dz0, plan.stretch_ratio = layers, None, 1.0
    elif layers is None:
        if ratio is None:
            problems.append("mesh.first_layer = %g: give mesh.layers (STEER finds the ratio that reaches domain.top) or "
                            "mesh.stretch_ratio (the layer count follows)" % dz0)
            ratio = 1.0
        if dz0 >= top:
            problems.append("mesh.first_layer = %g: must be below domain.top = %g" % (dz0, top))
            dz0 = top
        plan.layers = grid.layers_for_ratio(dz0, ratio, top)
        if dz0 * plan.layers > top * (1.0 + 1.0e-12):
            problems.append("mesh.first_layer = %g with mesh.stretch_ratio = %g: %d layers are needed to reach "
                            "domain.top = %g, and they pass it even without stretching (%g m); give mesh.layers, "
                            "a larger mesh.stretch_ratio or a mesh.first_layer that divides domain.top"
                            % (dz0, ratio, plan.layers, top, dz0 * plan.layers))
            plan.dz0, plan.stretch_ratio = dz0, 1.0
        else:
            _stretch_to_top(plan, dz0, top)
    else:
        if dz0 * layers > top * (1.0 + 1.0e-12):
            problems.append("mesh.first_layer = %g with mesh.layers = %d: the layers pass domain.top = %g even without "
                            "stretching (%g m); use fewer or thinner layers" % (dz0, layers, top, dz0 * layers))
            plan.layers, plan.dz0, plan.stretch_ratio = layers, dz0, 1.0
        elif ratio is None:
            plan.layers = layers
            _stretch_to_top(plan, dz0, top)
        else:
            plan.layers, plan.dz0, plan.stretch_ratio = layers, dz0, ratio
            plan.write_stretch_ratio = True
            plan.top = grid.stretched_top(dz0, ratio, layers)
            if abs(plan.top - top) > TOP_TOLERANCE * top:
                problems.append("mesh.first_layer = %g, mesh.stretch_ratio = %g and mesh.layers = %d end at %.6g m, not "
                                "at domain.top = %g m; give two of the three, or domain.top = %.6g"
                                % (dz0, ratio, layers, plan.top, top, plan.top))
    if case["solver"]["mode"] == "mass_consistent":     # the coarse levels only start a solve
        plan.hierarchy_levels, plan.grid_sequencing = 1, False
        return
    levels = m["hierarchy_levels"]
    if levels == "auto":
        plan.hierarchy_levels = grid.hierarchy_levels(plan.nx, plan.ny, plan.max_grid_size)
    else:
        f = 2 ** (levels - 1)
        if plan.nx % f or plan.ny % f or plan.max_grid_size % f or plan.nx // f < 2 or plan.ny // f < 2:
            problems.append("mesh.hierarchy_levels = %d: needs %d x %d cells and mesh.max_grid_size = %d divisible by "
                            "%d, with more than one coarse cell; use fewer levels or auto"
                            % (levels, plan.nx, plan.ny, plan.max_grid_size, f))
        plan.hierarchy_levels = levels
    seq = case["solver"]["grid_sequencing"]
    if seq is None:
        seq = plan.hierarchy_levels >= 2
    elif seq and plan.hierarchy_levels < 2:
        problems.append("solver.grid_sequencing = true needs mesh.hierarchy_levels of 2 or more (it is %d)"
                        % plan.hierarchy_levels)
    plan.grid_sequencing = seq


def _resolve_wind(case, given, problems, plan, base_dir):
    w = case["wind"]
    a = case["atmosphere"]
    s = case["surface"]
    drive = w["drive"]
    geostrophic = drive in ("geostrophic_column", "geostrophic_inflow")
    if w["direction"] is not None and w["directions"] is not None:
        problems.append("wind.direction and wind.directions are both given: use one")
    plan.sweep = w["directions"] is not None
    wind_grid.check(case, given, problems, plan, base_dir)
    directions = []
    if w["directions"] is not None:
        spec = w["directions"]
        try:
            if isinstance(spec, dict):
                unknown = set(spec) - {"start", "stop", "step"}
                if unknown or set(spec) != {"start", "stop", "step"}:
                    raise ValueError("a sweep needs start, stop and step")
                if not float(spec["step"]) > 0.0 or float(spec["stop"]) < float(spec["start"]):
                    raise ValueError("step must be > 0 and stop not below start")
            elif not isinstance(spec, list) or not spec:
                raise ValueError("give a list, or start, stop and step")
            directions = wind.sweep_directions(spec)
            if any(not (math.isfinite(v) and 0.0 <= v <= 360.0) for v in directions):
                raise ValueError("every direction must be in [0, 360]")
            labels = [wind.direction_label(v) for v in directions]
            if len(set(labels)) != len(labels):
                raise ValueError("two directions have the same folder label dir_<deg> (labels are to 0.001 degree; "
                                 "0 and 360 are the same)")
        except (TypeError, ValueError, KeyError) as err:
            problems.append("wind.directions = %s: %s" % (spec, err))
            directions = []
    elif w["direction"] is not None:
        directions = [w["direction"]]
    elif not plan.wind_grid:
        problems.append("wind.direction: required (or wind.directions for a sweep)")
    plan.given_directions = directions                   # as the case gives them; plan.directions are from grid north
    plan.folders = ["dir_" + wind.direction_label(v) if plan.sweep else "." for v in directions]
    plan.north_turn = 0.0
    if w["direction_north"] == "true" and case["domain"]["center_lat_lon"] is None:
        problems.append("wind.direction_north = true: needs domain.center_lat_lon (the angle between true north and the "
                        "projection's)")
    elif not plan.wind_grid:
        plan.north_turn = wind.north_turn(case)
        directions = [wind.from_grid_north(v, plan.north_turn) for v in directions]
    if plan.wind_grid and "wind.direction_north" in given:
        problems.append("wind.direction_north has no effect with wind.direction_grid (use wind.grid_north)")
    elif w["direction_north"] == "true":                 # winds given by components along the case's axes do not turn
        if case["atmosphere"]["geostrophic_wind"] is not None:
            problems.append("wind.direction_north = true: not with atmosphere.geostrophic_wind (its components are along "
                            "the case's axes and give the wind)")
        if w["profile"] == "table":
            problems.append("wind.direction_north = true: not with wind.profile = table (its components are along the "
                            "case's axes; only the faces would turn)")
    plan.directions = directions

    # roughness: uniform, or a map with the inflow's own value
    rmap = s["roughness_map"]
    plan.roughness_map = rmap["file"] is not None
    if plan.roughness_map and s["roughness"] is not None:
        problems.append("surface.roughness and surface.roughness_map.file are both given: use one")
    for name in ("format", "classes", "default", "coordinates"):
        if "surface.roughness_map." + name in given and not plan.roughness_map:
            problems.append("surface.roughness_map.%s has no effect without surface.roughness_map.file" % name)
    plan.landscape = s["landscape"]["file"] is not None
    if plan.landscape:
        for name, both in (("roughness", s["roughness"] is not None), ("roughness_map.file", plan.roughness_map)):
            if both:
                problems.append("surface.%s and surface.landscape.file are both given: use one" % name)
    elif not plan.roughness_map and s["roughness"] is None:
        problems.append("surface.roughness: required (or surface.roughness_map.file, or surface.landscape.file)")
    plan.surface_roughness = s["roughness"]
    plan.upstream_auto = w["upstream_roughness"] == "auto"
    regional = s["regional_roughness_map"]
    plan.regional_map = regional["file"] is not None
    plan.fetch_length = None
    if plan.upstream_auto:
        z0_up = None              # per direction, from the regional map (fetch.py, Builder.prepare_data)
        if not plan.regional_map:
            problems.append("wind.upstream_roughness = auto needs surface.regional_roughness_map.file (the map "
                            "upwind of the domain)")
        if w["fetch_length"] is not None:
            plan.fetch_length = w["fetch_length"]
        elif w["height"] is not None:
            plan.fetch_length = fetch.FETCH_PER_HEIGHT * w["height"]
        else:
            problems.append("wind.fetch_length: required with wind.upstream_roughness = auto when wind.height is not "
                            "given (its default is %g times wind.height)" % fetch.FETCH_PER_HEIGHT)
    else:
        z0_up = w["upstream_roughness"] if w["upstream_roughness"] is not None else s["roughness"]
        if z0_up is None and (plan.roughness_map or plan.landscape):
            problems.append("wind.upstream_roughness: required with surface.%s (the inflow profile's roughness), or "
                            "auto with surface.regional_roughness_map" % ("roughness_map" if plan.roughness_map
                                                                          else "landscape"))
        for name in ("file", "format", "classes", "default", "coordinates"):
            if "surface.regional_roughness_map." + name in given:
                problems.append("surface.regional_roughness_map.%s has no effect without wind.upstream_roughness = auto"
                                % name)
        if "wind.fetch_length" in given:
            problems.append("wind.fetch_length has no effect without wind.upstream_roughness = auto")
    plan.upstream_roughness = z0_up

    # the profile
    profile = w["profile"]
    plan.profile = profile
    plan.table = None
    if profile == "table":
        if w["table"] is None:
            problems.append("wind.table: required with wind.profile = table")
        else:
            plan.table = _path(base_dir, w["table"])
            if not os.path.isfile(plan.table):
                problems.append("wind.table = %s: no such file" % plan.table)
        for name in ("speed", "height"):
            if w[name] is not None:
                problems.append("wind.%s has no effect with wind.profile = table (the table gives the wind)" % name)
        if geostrophic:
            problems.append("wind.profile = table: not with wind.drive = %s (the column run makes the table)" % drive)
    elif w["table"] is not None:
        problems.append("wind.table has no effect without wind.profile = table")
    if w["power_law_exponent"] is not None and profile != "power_law":
        problems.append("wind.power_law_exponent has no effect without wind.profile = power_law")

    plan.obukhov = None
    plan.profile_latitude = False
    _resolve_gryning(case, given, problems, plan, geostrophic, drive)
    _resolve_jet(case, given, problems, plan, geostrophic, drive)
    if w["obukhov_length"] is not None and profile not in OBUKHOV_PROFILES:
        problems.append("wind.obukhov_length has no effect without wind.profile = gryning or low_level_jet")

    plan.geostrophic_wind = a["geostrophic_wind"]
    plan.latitude = None
    if geostrophic:
        lat = a["latitude"]
        if lat is None and case["domain"]["center_lat_lon"] is not None:
            lat = case["domain"]["center_lat_lon"][0]
        if lat is None or lat == 0.0:
            problems.append("atmosphere.latitude: required and not 0 with wind.drive = %s (or give "
                            "domain.center_lat_lon)" % drive)
        plan.latitude = lat
        if profile == "power_law":
            problems.append("wind.profile = power_law: not with wind.drive = %s (the column run gives the profile)" % drive)
        if plan.geostrophic_wind is not None:
            for name in ("speed", "height"):
                if w[name] is not None:
                    problems.append("wind.%s and atmosphere.geostrophic_wind are both given: the column run takes the "
                                    "geostrophic wind, or finds it from wind.speed at wind.height" % name)
            if plan.sweep:
                problems.append("wind.directions: not with atmosphere.geostrophic_wind (one geostrophic wind has one "
                                "direction); give wind.speed and wind.height for a sweep")
        else:
            for name in ("speed", "height"):
                if w[name] is None:
                    problems.append("wind.%s: required with wind.drive = %s (the wind the column run is to reach), "
                                    "unless atmosphere.geostrophic_wind is given" % (name, drive))
        if "wind.side_faces" in given:
            problems.append("wind.side_faces has no effect with wind.drive = %s: the wind turns with height, so every "
                            "lateral face is an inflow or an outflow face" % drive)
    else:
        if a["latitude"] is not None and not plan.profile_latitude:
            problems.append("atmosphere.latitude has no effect without a geostrophic wind.drive, or wind.profile = gryning "
                            "with wind.boundary_layer_height or wind.middle_length = auto, or a number for wind.jet_hours")
        if a["geostrophic_wind"] is not None:
            problems.append("atmosphere.geostrophic_wind has no effect without a geostrophic wind.drive")
        if profile != "table":
            for name in ("height",) if plan.wind_grid else ("speed", "height"):
                if w[name] is None:
                    problems.append("wind.%s: required with wind.profile = %s" % (name, profile))
    plan.drive = drive
    plan.geostrophic = geostrophic
    plan.speed, plan.height = w["speed"], w["height"]
    plan.side_faces = w["side_faces"]
    if "wind.side_faces" in given and directions and not geostrophic and not any(
            0.0 in wind.unit_vector(wind.towards_from_meteorological(d)) for d in directions):
        problems.append("wind.side_faces has no effect: no wind.direction is along x or y, so every lateral face is "
                        "an inflow or an outflow face")
    plan.power_law_exponent = w["power_law_exponent"]

    if drive == "couette":
        if profile != "log_law":
            problems.append("wind.drive = couette needs wind.profile = log_law (the lid moves at the log law's speed)")
        if plan.roughness_map or plan.landscape:
            problems.append("wind.drive = couette needs a uniform surface.roughness, not surface.%s"
                            % ("roughness_map" if plan.roughness_map else "landscape"))
        elif plan.upstream_auto:
            problems.append("wind.upstream_roughness = auto: not with wind.drive = couette (the lid's log law takes "
                            "surface.roughness)")
        elif z0_up is not None and s["roughness"] is not None and z0_up != s["roughness"]:
            problems.append("wind.drive = couette needs wind.upstream_roughness = surface.roughness (%g and %g)"
                            % (z0_up, s["roughness"]))
        if a["theta"] != "neutral":
            problems.append("wind.drive = couette needs atmosphere.theta = neutral (it is %s)" % a["theta"])
    if plan.upstream_auto and profile not in ("log_law", "gryning"):
        problems.append("wind.upstream_roughness = auto: not with wind.profile = %s (%s)" % (
            profile, "give it a number"
            if profile == "low_level_jet" else
            "the profile's wind is the same for every direction; bc.inflow_z0 would set only its k"))
    plan.ustar = None
    if profile == "log_law" and not geostrophic and plan.speed and plan.height and z0_up:
        plan.ustar = wind.friction_velocity(plan.speed, plan.height, z0_up)


def _resolve_gryning(case, given, problems, plan, geostrophic, drive):
    """The keys of wind.profile = gryning (gryning.py)."""
    w, a = case["wind"], case["atmosphere"]
    if w["profile"] != "gryning":
        for name in ("boundary_layer_height", "middle_length"):
            if "wind." + name in given:
                problems.append("wind.%s has no effect without wind.profile = gryning" % name)
        return
    if geostrophic:
        problems.append("wind.profile = gryning: not with wind.drive = %s (the column run gives the profile)" % drive)
        return
    zi, middle = w["boundary_layer_height"], w["middle_length"]
    autos = [name for name in ("boundary_layer_height", "middle_length") if w[name] == "auto"]
    plan.profile_latitude = bool(autos)
    plan.gryning_f = None
    if autos:
        lat = _latitude(case)
        if lat is None or abs(lat) < gryning.LATITUDE_MIN:
            problems.append("wind.%s = auto: needs atmosphere.latitude or domain.center_lat_lon, at least %g degrees from "
                            "the equator (or give a number)" % (" and wind.".join(autos), gryning.LATITUDE_MIN))
        else:
            plan.gryning_f = wind.coriolis_parameter(lat)
    if zi != "auto" and w["height"] is not None and zi <= w["height"]:
        problems.append("wind.boundary_layer_height = %g: must be above wind.height (%g m)" % (zi, w["height"]))
    _check_obukhov(case, problems, plan, "surface_flux")
    fixed = ["turb.Cmu0", "turb.kappa"]
    if a["theta"] == "surface_flux":
        fixed += ["bc.surface_heat_flux", "forcing.gravity", "forcing.theta0"]
    _check_fixed(case, problems, "gryning", fixed)
    plan.gryning_zi = None if zi == "auto" else zi
    plan.gryning_middle = middle


def _resolve_jet(case, given, problems, plan, geostrophic, drive):
    """The keys of wind.profile = low_level_jet (jet.py)."""
    w = case["wind"]
    if w["profile"] != "low_level_jet":
        for name in ("jet_mixing_ratio", "jet_hours"):
            if "wind." + name in given:
                problems.append("wind.%s has no effect without wind.profile = low_level_jet" % name)
        return
    if geostrophic:
        problems.append("wind.profile = low_level_jet: not with wind.drive = %s (the column run gives the profile)" % drive)
        return
    plan.jet_mixing_ratio = w["jet_mixing_ratio"]
    plan.jet_phase = jet.PHASE
    if w["jet_hours"] != "auto":
        plan.profile_latitude = True
        lat = _latitude(case)
        if lat is None or lat == 0.0:
            problems.append("wind.jet_hours = %g: needs atmosphere.latitude or domain.center_lat_lon, not 0 (or give auto)"
                            % w["jet_hours"])
        else:
            f = abs(wind.coriolis_parameter(lat))
            plan.jet_phase = f * 3600.0 * w["jet_hours"]
            lo, hi = jet.PHASE_RANGE
            if not lo * (1.0 - 1.0e-3) <= plan.jet_phase <= hi * (1.0 + 1.0e-3):       # the limits printed pass
                problems.append("wind.jet_hours = %g: must be %.4g to %.4g h at latitude %g (0.5 to pi over the "
                                "Coriolis parameter)" % (w["jet_hours"], lo / f / 3600.0, hi / f / 3600.0, lat))
    if w["height"] is not None:
        top = case["domain"]["top"]
        if top is not None and w["height"] >= top:
            problems.append("wind.height = %g: the jet's height must be below domain.top (%g m)" % (w["height"], top))
        z0 = plan.upstream_roughness
        if z0 is not None and jet.SURFACE_LAYER * w["height"] < jet.ROUGHNESS_HEIGHTS * z0 * (1.0 - 1.0e-9):
            problems.append("wind.height = %g: with wind.profile = low_level_jet it must be at least %g times the inflow's "
                            "roughness length (%g m)" % (w["height"], jet.ROUGHNESS_HEIGHTS / jet.SURFACE_LAYER, z0))
        length = w["obukhov_length"]
        if length is not None and gryning.STABLE_L_MIN <= length < jet.SURFACE_LAYER / jet.ZETA_MAX * w["height"] * (1.0 - 1.0e-9):
            problems.append("wind.obukhov_length = %g: with wind.profile = low_level_jet it must be at least %g times "
                            "wind.height (%g m)" % (length, jet.SURFACE_LAYER / jet.ZETA_MAX, w["height"]))
    if case["atmosphere"]["theta"] == "surface_flux":
        problems.append("wind.profile = low_level_jet: not with atmosphere.theta = surface_flux (use frozen, with "
                        "wind.obukhov_length)")
    else:
        _check_obukhov(case, problems, plan, None)
    _check_fixed(case, problems, "low_level_jet", ["turb.Cmu0", "turb.kappa"])


def _latitude(case):
    """atmosphere.latitude, or that of domain.center_lat_lon, or None."""
    lat = case["atmosphere"]["latitude"]
    if lat is None and case["domain"]["center_lat_lon"] is not None:
        lat = case["domain"]["center_lat_lon"][0]
    return lat


def _check_fixed(case, problems, profile, keys):
    """The steer_inputs that would change a value the inflow table is written with."""
    for key in keys:
        if key in (case["steer_inputs"] or {}):
            problems.append("steer_inputs.%s: not with wind.profile = %s (the inflow table is written with %s)"
                            % (key, profile, "atmosphere.surface_heat_flux" if key == "bc.surface_heat_flux" else "the tool's value"))


def _check_obukhov(case, problems, plan, flux):
    """wind.obukhov_length of a profile that takes it; ``flux``: atmosphere.theta = surface_flux sets it there."""
    a, obukhov = case["atmosphere"], case["wind"]["obukhov_length"]
    plan.obukhov = obukhov
    if obukhov is not None:
        if obukhov < gryning.STABLE_L_MIN:
            problems.append("wind.obukhov_length = %g: must be >= %g m (stable, the range of the profile's data); leave it "
                            "out for neutral air%s"
                            % (obukhov, gryning.STABLE_L_MIN,
                               ", and use atmosphere.theta = surface_flux for unstable air" if flux else ""))
        if a["theta"] == "surface_flux":
            problems.append("wind.obukhov_length: not with atmosphere.theta = surface_flux (atmosphere.surface_heat_flux "
                            "sets the Obukhov length)")
        elif a["theta"] != "frozen":
            problems.append("wind.obukhov_length needs atmosphere.theta = frozen (a sounding)%s: with %s the surface is neutral"
                            % (", or surface_flux with atmosphere.surface_heat_flux in its place" if flux else "", a["theta"]))


def _resolve_atmosphere(case, given, problems, plan):
    a = case["atmosphere"]
    theta = a["theta"]
    top = plan.top
    inv = a["inversion"]
    snd = a["sounding"]
    inv_given = [k for k in ("base", "thickness", "strength") if inv[k] is not None]
    snd_given = [k for k in ("heights", "theta") if snd[k] is not None]
    plan.theta = theta
    heights, values = [0.0], [a["reference_temperature"]]
    try:
        if snd_given:
            if len(snd_given) != 2:
                raise CaseError("atmosphere.sounding: give both heights and theta")
            if inv_given or a["lapse_rate"] is not None:
                raise CaseError("atmosphere.sounding: not with atmosphere.inversion or atmosphere.lapse_rate (the "
                                "sounding gives the whole profile)")
            if "atmosphere.reference_temperature" in given:
                raise CaseError("atmosphere.reference_temperature has no effect with atmosphere.sounding")
            atmosphere.check_sounding(snd["heights"], snd["theta"], top)
            heights, values = list(snd["heights"]), list(snd["theta"])
        elif inv_given or a["lapse_rate"] is not None:
            if inv_given and len(inv_given) != 3:
                raise CaseError("atmosphere.inversion: give base, thickness and strength (missing: %s)"
                                % ", ".join(k for k in ("base", "thickness", "strength") if inv[k] is None))
            shape = atmosphere.smooth_sounding if inv_given and inv["shape"] == "smooth" else atmosphere.inversion_sounding
            heights, values = shape(a["reference_temperature"], top, inv["base"], inv["thickness"], inv["strength"],
                                    a["lapse_rate"])
        if "atmosphere.inversion.shape" in given and not inv_given:
            problems.append("atmosphere.inversion.shape has no effect without atmosphere.inversion.base, thickness and "
                            "strength")
    except CaseError as err:
        problems.extend(err.problems)
    plan.theta_heights, plan.theta_values = heights, values
    uniform = atmosphere.is_uniform(values)
    if plan.profile in OBUKHOV_PROFILES and plan.obukhov is not None and theta == "frozen" and not uniform \
            and values[1] <= values[0]:
        problems.append("wind.obukhov_length = %g (stable): atmosphere.theta must rise from the ground (its lowest segment "
                        "goes from %g to %g K)" % (plan.obukhov, values[0], values[1]))
    plan.top_theta_gradient = atmosphere.gradient_at_top(heights, values)
    if theta == "neutral" and not uniform:
        problems.append("atmosphere.theta = neutral: not with an inversion, a lapse rate or a sounding that varies; "
                        "use atmosphere.theta = capped or frozen")
    if theta in ("capped", "frozen") and uniform:
        problems.append("atmosphere.theta = %s needs a stratified profile: give atmosphere.inversion, "
                        "atmosphere.lapse_rate or atmosphere.sounding" % theta)
    if theta == "capped":
        if not atmosphere.never_falls(values):
            problems.append("atmosphere.theta = capped needs a sounding that never falls with height")
        if not plan.top_theta_gradient > 0.0:
            problems.append("atmosphere.theta = capped needs theta rising at the top of the domain (a lapse rate > 0, "
                            "or a sounding whose last segment rises)")
    if theta == "surface_flux":
        if a["surface_heat_flux"] is None or a["surface_heat_flux"] == 0.0:
            problems.append("atmosphere.surface_heat_flux: required and not 0 with atmosphere.theta = surface_flux")
    elif a["surface_heat_flux"] is not None:
        problems.append("atmosphere.surface_heat_flux has no effect without atmosphere.theta = surface_flux")
    plan.surface_heat_flux = a["surface_heat_flux"]

    damping = a["damping"]
    start = damping["start"]
    plan.damping_start = None
    if start == "none":
        for name in ("coefficient", "fields"):
            if "atmosphere.damping." + name in given:
                problems.append("atmosphere.damping.%s has no effect with atmosphere.damping.start = none" % name)
        if theta == "capped":
            problems.append("atmosphere.theta = capped needs the Rayleigh layer (the heat through the top needs a "
                            "sink): atmosphere.damping.start must not be none")
    else:
        plan.damping_start = DAMPING_START_FRACTION * top if start == "auto" else start
        if plan.damping_start >= top:
            problems.append("atmosphere.damping.start = %g: must be below the top of the domain (%g m)" % (start, top))
    fields = damping["fields"]
    if fields is None:
        fields = ["w", "theta"] if theta == "capped" else ["w"]
    elif theta == "capped" and not {"w", "theta"} <= set(fields):
        problems.append("atmosphere.theta = capped needs w and theta in atmosphere.damping.fields")
    if plan.geostrophic and plan.geostrophic_wind is None and {"u", "v"} & set(fields) and plan.damping_start is not None:
        problems.append("atmosphere.damping.fields: u and v are refused when the column run finds the geostrophic "
                        "wind from wind.speed (the layer would hold the wind to another profile)")
    plan.damping_fields = fields
    plan.damping_coefficient = damping["coefficient"]


def _canopy_cd(c, problems, files):
    """The drag coefficient of a canopy map: one number or one map."""
    if (c["cd"] is None) == (c["cd_file"] is None):
        problems.append("surface.canopy: give surface.canopy.cd or surface.canopy.cd_file, one of the two")
    elif c["cd_file"] is not None:
        files["canopy_cd.xyz"] = ("surface.canopy.cd_file", c["cd_file"])


def _resolve_landscape(s, given, problems, plan):
    """The rules of surface.landscape's own keys; True when its trees are a canopy."""
    land = s["landscape"]
    if not plan.landscape:
        for name in ("trees", "canopy_lai", "fuel_heights", "default_height"):
            if "surface.landscape." + name in given:
                problems.append("surface.landscape.%s has no effect without surface.landscape.file" % name)
        return False
    as_canopy = land["trees"] == "canopy"
    if as_canopy and land["canopy_lai"] is None:
        problems.append("surface.landscape.canopy_lai: required with surface.landscape.trees = canopy (the leaf area "
                        "index of a closed canopy; a landscape file has none)")
    if not as_canopy and land["canopy_lai"] is not None:
        problems.append("surface.landscape.canopy_lai has no effect without surface.landscape.trees = canopy")
    if land["fuel_heights"] is not None:
        try:
            landscape.height_table(land["fuel_heights"])
        except CaseError as err:
            problems.append(str(err))
    return as_canopy


def _resolve_surface(case, given, problems, plan, base_dir):
    s = case["surface"]
    c = s["canopy"]
    plan.canopy = None
    files = {}
    as_canopy = _resolve_landscape(s, given, problems, plan)
    second = [name for name in ("patches_file", "height_file", "lai_file") if c[name] is not None]
    if plan.landscape and second:
        for name in second:
            problems.append("surface.canopy.%s: not with surface.landscape.file (its trees would act twice; "
                            "surface.landscape.trees = canopy makes the canopy from the file)" % name)
    elif as_canopy:
        plan.canopy = "map"            # the builder writes the height and the leaf area index (landscape.py)
        _canopy_cd(c, problems, files)
    elif c["patches_file"] is not None:
        if c["height_file"] is not None:
            problems.append("surface.canopy.patches_file and surface.canopy.height_file are both given: use one")
        for name in ("lai_file", "cd", "cd_file"):
            if c[name] is not None:
                problems.append("surface.canopy.%s has no effect with surface.canopy.patches_file (each patch line "
                                "holds its own)" % name)
        plan.canopy = "patches"
        files["canopy_patches.txt"] = ("surface.canopy.patches_file", c["patches_file"])
    elif c["height_file"] is not None:
        plan.canopy = "map"
        files["canopy_height.xyz"] = ("surface.canopy.height_file", c["height_file"])
        if c["lai_file"] is None:
            problems.append("surface.canopy.lai_file: required with surface.canopy.height_file")
        else:
            files["canopy_lai.xyz"] = ("surface.canopy.lai_file", c["lai_file"])
        _canopy_cd(c, problems, files)
    else:
        for name in ("lai_file", "cd", "cd_file"):
            if c[name] is not None:
                problems.append("surface.canopy.%s has no effect without surface.canopy.height_file%s"
                                % (name, "" if name == "lai_file" else " or surface.landscape.trees = canopy"))
        if "surface.canopy.profile" in given:
            problems.append("surface.canopy.profile has no effect without surface.canopy.height_file or "
                            "surface.landscape.trees = canopy")
    plan.canopy_cd, plan.canopy_profile = c["cd"], c["profile"]
    b = s["buildings"]
    plan.buildings = b["file"] is not None
    plan.buildings_format = b["format"]
    if plan.buildings:
        files["buildings." + ("xyz" if b["format"] == "xyz" else "txt")] = ("surface.buildings.file", b["file"])
    elif "surface.buildings.format" in given:
        problems.append("surface.buildings.format has no effect without surface.buildings.file")
    if plan.table is not None:
        files["inflow_table.dat"] = ("wind.table", plan.table)
    plan.copied_files = {}
    for target, (key, source) in files.items():
        source = _path(base_dir, source)
        if not os.path.isfile(source):
            problems.append("%s = %s: no such file" % (key, source))
        plan.copied_files[target] = source


def _resolve_nests(case, problems, plan, frame):
    plan.patches = []
    names = set()
    for i, n in enumerate(case["nests"]):
        tag = "nests[%d]" % i
        name = n["name"] or "patch%d" % i
        if not name.replace("_", "").isalnum():
            problems.append("%s.name = '%s': letters, digits and _ only (it names a folder)" % (tag, name))
        if name in names:
            problems.append("%s.name = '%s': given twice" % (tag, name))
        names.add(name)
        if (n["center"] is None) == (n["center_lat_lon"] is None):
            problems.append("%s: give %s.center or %s.center_lat_lon, one of the two" % (tag, tag, tag))
            continue
        if n["center_lat_lon"] is not None:
            if frame.lat_lon is None:
                problems.append("%s.center_lat_lon needs domain.center_lat_lon (the projection's zone)" % tag)
                continue
            cx, cy = frame.from_lat_lon(n["center_lat_lon"][0], n["center_lat_lon"][1])
            cx, cy = float(cx), float(cy)
        else:
            cx, cy = (float(v) for v in frame.to_case(n["center"][0], n["center"][1]))
        hw = n["half_width"] or [0.0]
        if len(hw) > 2:
            problems.append("%s.half_width = %s: must be one number, or two" % (tag, hw))
            continue
        hx, hy = (hw[0], hw[0]) if len(hw) == 1 else hw
        i_lo = int(round((cx - hx - frame.x_lo) / plan.dx))
        i_hi = int(round((cx + hx - frame.x_lo) / plan.dx))
        j_lo = int(round((cy - hy - frame.y_lo) / plan.dy))
        j_hi = int(round((cy + hy - frame.y_lo) / plan.dy))
        if (i_lo < NEST_KEEP_CELLS or j_lo < NEST_KEEP_CELLS or i_hi > plan.nx - NEST_KEEP_CELLS
                or j_hi > plan.ny - NEST_KEEP_CELLS):
            problems.append("%s ('%s'): the patch spans the parent's cells %d..%d in x and %d..%d in y; it must keep %d "
                            "cells from the parent's faces (%d x %d cells of %.6g x %.6g m)"
                            % (tag, name, i_lo, i_hi, j_lo, j_hi, NEST_KEEP_CELLS, plan.nx, plan.ny, plan.dx, plan.dy))
            continue
        if i_hi - i_lo < 4 or j_hi - j_lo < 4:
            problems.append("%s ('%s'): the patch covers %d x %d parent cells; it needs at least 4 x 4 (%s.half_width "
                            "against cells of %.6g x %.6g m)" % (tag, name, i_hi - i_lo, j_hi - j_lo, tag, plan.dx, plan.dy))
            continue
        x_lo, x_hi = frame.x_lo + i_lo * plan.dx, frame.x_lo + i_hi * plan.dx
        y_lo, y_hi = frame.y_lo + j_lo * plan.dy, frame.y_lo + j_hi * plan.dy
        blend = NEST_BLEND_CELLS * max(plan.dx, plan.dy) if n["blend_width"] == "auto" else n["blend_width"]
        if blend >= 0.5 * min(x_hi - x_lo, y_hi - y_lo):
            if n["blend_width"] == "auto":
                blend = 0.25 * min(x_hi - x_lo, y_hi - y_lo)
            else:
                problems.append("%s.blend_width = %g: must be below half the patch's width (%g m)"
                                % (tag, blend, min(x_hi - x_lo, y_hi - y_lo)))
        plan.patches.append(Patch(name, x_lo, x_hi, y_lo, y_hi, 2 * (i_hi - i_lo), 2 * (j_hi - j_lo), blend,
                                  n["max_iterations"] or case["solver"]["max_iterations"]))
    if plan.patches:
        if plan.buildings:
            problems.append("nests: not with surface.buildings (STEER refuses buildings with a nest face)")
        bad = sorted({"u", "v", "tke"} & set(plan.damping_fields))
        if bad and plan.damping_start is not None:
            problems.append("nests: atmosphere.damping.fields may hold only w and theta (a patch has no inflow profile "
                            "to damp %s towards)" % ", ".join(bad))
        if plan.side_faces == "periodic":
            problems.append("nests: not with wind.side_faces = periodic")


def _stretch_to_top(plan, dz0, top):
    """plan.layers layers from dz0 that end at top.

    The deck gets mesh.stretch_ratio (bisection, top met to about 1e-14), not
    mesh.dz0 alone: STEER's own Newton iteration for the ratio (ERF's
    geometric_stretch, from 1.03 with 50 steps) fails for steep stretches,
    e.g. 80 layers at a ratio of 1.1. A ratio within 1e-6 of 1 is written as
    uniform layers (no mesh.dz0): STEER refuses mesh.dz0 above top / n_cell z
    by any rounding, and its Newton stalls just below it.
    """
    r = grid.stretch_ratio_for_top(dz0, plan.layers, top)
    if r - 1.0 < UNIFORM_TOLERANCE:
        plan.dz0, plan.stretch_ratio = None, 1.0
    else:
        plan.dz0, plan.stretch_ratio = dz0, r
        plan.write_stretch_ratio = True
        plan.top = grid.stretched_top(dz0, r, plan.layers)


def resolve(case, given, base_dir):
    """The Plan of a validated case; raises CaseError listing every problem."""
    problems = []
    plan = Plan()
    plan.case, plan.given, plan.base_dir = case, given, base_dir
    name = case["case"]["name"]
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name):
        problems.append("case.name = '%s': letters, digits, _, - and . only, not starting with a dot (it names a folder under "
                        "case.output_dir; give the parent folder as case.output_dir)" % name)
    frame = _resolve_domain(case, given, problems)
    if frame is None:
        raise CaseError(problems)
    plan.frame = frame
    _resolve_mesh(case, frame, problems, plan)
    case, given = displacement.apply(case, given, problems, plan)      # before anything reads wind.height
    case, given = stability.apply(case, given, problems, plan)
    plan.case = case                                     # with the height above STEER's ground and the keys that stability.time sets
    _resolve_wind(case, given, problems, plan, base_dir)
    _resolve_atmosphere(case, given, problems, plan)
    _resolve_surface(case, given, problems, plan, base_dir)
    _resolve_nests(case, problems, plan, frame)
    presets.check(case, given, problems, plan)

    t = case["terrain"]
    plan.terrain_file = _path(base_dir, t["file"]) if t["file"] is not None else None
    if plan.terrain_file is None:
        for name in schema_terrain_keys():
            if "terrain." + name in given:
                problems.append("terrain.%s has no effect without terrain.file" % name)
        if not plan.roughness_map and not plan.landscape and plan.canopy != "map":
            for name in ("idw_neighbors", "idw_power"):
                if "terrain." + name in given:
                    problems.append("terrain.%s has no effect without terrain.file, surface.roughness_map, "
                                    "surface.landscape or a canopy map" % name)
        if "solver.initial_blend" in given:
            problems.append("solver.initial_blend has no effect without terrain.file (the mass-consistent first "
                            "guess adjusts the wind to the terrain)")
        for i, n in enumerate(case["nests"] or []):
            if n["blend_width"] != "auto":
                problems.append("nests[%d].blend_width has no effect without terrain.file (it blends the patch's "
                                "terrain into the parent's)" % i)
    cell = min(plan.dx, plan.dy)
    plan.margin = MARGIN_CELLS * max(plan.dx, plan.dy) if t["margin"] == "auto" else t["margin"]
    plan.point_spacing = 0.5 * cell if t["point_spacing"] == "auto" else t["point_spacing"]
    b = t["border"]
    plan.border_flat, plan.border_slope, plan.border_level = b["flat_width"], b["slope_width"], b["level"]
    if "terrain.border.level" in given and b["flat_width"] == 0.0 and b["slope_width"] == 0.0:
        problems.append("terrain.border.level has no effect without terrain.border.flat_width or slope_width")
    plan.smooth_retries = t["smooth_retries"]
    if plan.smooth_retries and plan.terrain_file is not None:
        for given_too, why in ((len(plan.directions) > 1, "a sweep of directions (each would stand on its own ground)"),
                               (bool(plan.patches), "nests (the patches stand on the parent's ground)"),
                               (plan.wind_grid, "wind.speed_grid (its wind is fitted to the first ground)")):
            if given_too:
                problems.append("terrain.smooth_retries: not with %s" % why)
    slope_wind.check(case, given, problems, plan)
    widest = b["flat_width"] + b["slope_width"]
    if widest >= 0.5 * min(frame.x_hi - frame.x_lo, frame.y_hi - frame.y_lo) and widest > 0.0:
        problems.append("terrain.border: flat_width + slope_width = %g m reaches the middle of the domain" % widest)
    plan.rmap_file = _path(base_dir, case["surface"]["roughness_map"]["file"]) if plan.roughness_map else None
    plan.landscape_file = _path(base_dir, case["surface"]["landscape"]["file"]) if plan.landscape else None
    regional = case["surface"]["regional_roughness_map"]["file"]
    plan.regional_file = _path(base_dir, regional) if regional is not None and plan.upstream_auto else None

    m = case["model"]
    plan.lee = m["lee_setting"] == "recommended"
    if not plan.lee and "model.blend_height" in given:
        problems.append("model.blend_height has no effect with model.lee_setting = none")
    cap = m["length_scale_cap"]
    if cap == "auto":
        cap = COUETTE_LENGTH_SCALE_CAP if plan.drive == "couette" else DEFAULT_LENGTH_SCALE_CAP
    plan.length_scale_cap = cap
    gi = case["steer_inputs"]
    if gi is not None:
        if not isinstance(gi, dict):
            problems.append("steer_inputs: must be a mapping of STEER keys to values (namespace.key: value)")
        else:
            for key in gi:
                if not isinstance(key, str) or key.count(".") != 1 or not all(key.split(".")):
                    problems.append("steer_inputs: '%s' is not a STEER key (namespace.key)" % key)
    if problems:
        raise CaseError(problems + plan.height_notes)      # a message may quote the converted height
    return plan


def schema_terrain_keys():
    """The terrain keys that need a terrain file (idw_neighbors and idw_power also serve the maps)."""
    from .schema import SPEC
    names = [name for name, entry in SPEC["terrain"].items()
             if not isinstance(entry, dict) and name not in ("file", "idw_neighbors", "idw_power")]
    return names + ["border." + name for name in SPEC["terrain"]["border"]]
