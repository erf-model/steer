"""The case description: its keys, their defaults and ranges, and the reader.

A case is a YAML file of sections (``domain``, ``mesh``, ``wind``, ...). Every
key is declared once in :data:`SPEC` with its kind, default, unit and range;
the reader, ``make_steer_case.py --list-keys`` and docs/case_setup_keys.inc all
come from that table.

The reader follows STEER's rules for its own inputs:

* an unknown section or key is refused, with the nearest known name;
* a key given twice in the YAML file is refused;
* a value outside its range is refused, never clamped;
* every message names the key as ``section.key``.

All problems of a file are collected and reported together.
"""
import copy
import difflib
import math

import textwrap

import yaml

from . import quantity
from .errors import CaseError

AUTO = "auto"
NONE = "none"


class Key:
    """One key of the case description.

    kind: number, integer, flag, string, path, choice, numbers, strings or
    any (checked by the builder). ``words`` are the words a number or integer
    key also takes (``auto``, ``none``). ``lo``/``hi`` bound a number, an
    integer or every entry of a list; ``lo_open``/``hi_open`` exclude the
    bound. ``length`` fixes a list's length.
    """

    def __init__(self, kind, default=None, doc="", unit="", lo=None, hi=None, lo_open=False, hi_open=False,
                 choices=None, words=(), length=None, required=False, zero_ok=False):
        self.kind = kind
        self.zero_ok = zero_ok      # 0 is accepted besides the range (STEER's "0 (off), or >= lo")
        self.default = default
        self.doc = doc
        self.unit = unit
        self.lo = lo
        self.hi = hi
        self.lo_open = lo_open
        self.hi_open = hi_open
        self.choices = tuple(choices) if choices else ()
        self.words = tuple(words)
        self.length = length
        self.required = required

    def range_text(self):
        """The accepted values, in words (for messages and the key table)."""
        if self.kind == "choice":
            return ", ".join(self.choices)
        if self.kind == "flag":
            return "true or false"
        parts = []
        if self.kind in ("number", "integer", "numbers"):
            if self.lo is not None:
                parts.append(("> " if self.lo_open else "≥ ") + _fmt(self.lo))
            if self.hi is not None:
                parts.append(("< " if self.hi_open else "≤ ") + _fmt(self.hi))
        text = {"number": "a number", "integer": "an integer", "numbers": "a list of numbers",
                "strings": "a list of words", "string": "text", "path": "a file path", "any": "see the text"}[self.kind]
        if self.kind == "numbers" and self.length:
            text = "%d numbers" % self.length
        if parts:
            text += " " + " and ".join(parts)
        if self.zero_ok:
            text = "0, or " + text
        if self.words:
            text += ", or " + " or ".join(self.words)
        return text


def _fmt(value):
    return "%g" % value


class NestList:
    """A list of sections (``nests``): each entry is validated against ``spec``."""

    def __init__(self, spec, doc=""):
        self.spec = spec
        self.doc = doc


_EXTENT = dict(unit="m", lo=0.0, lo_open=True)

SPEC = {
    "case": {
        "name": Key("string", "steer_case", "Name of the case folder, written under output_dir: letters, digits, _, - "
                    "and ., not starting with a dot."),
        "output_dir": Key("path", ".", "Folder the case folder is made in; relative to the YAML file."),
        "description": Key("string", "", "One line copied to the top of every deck."),
    },
    "domain": {
        "center": Key("numbers", None, "Centre of the domain in the terrain file's projected frame (easting, "
                      "northing). Not with center_lat_lon. Absent (and no center_lat_lon): 0 0.", unit="m", length=2),
        "center_lat_lon": Key("numbers", None, "Centre of the domain as latitude, longitude (WGS 84); converted to "
                              "UTM. Required with a terrain file in latitude and longitude.", unit="degrees", length=2),
        "utm_zone": Key("integer", None, "UTM zone of the projection. Default: the zone of center_lat_lon.", lo=1, hi=60),
        "half_width": Key("numbers", None, "Distance from the centre to the domain's faces: one number, or two "
                          "(east–west, north–south). Not with west, east, south, north.", unit="m", lo=0.0, lo_open=True),
        "west": Key("number", None, "Distance from the centre to the west face.", **_EXTENT),
        "east": Key("number", None, "Distance from the centre to the east face.", **_EXTENT),
        "south": Key("number", None, "Distance from the centre to the south face.", **_EXTENT),
        "north": Key("number", None, "Distance from the centre to the north face.", **_EXTENT),
        "top": Key("number", None, "Height of the domain above the zero level of the terrain.", required=True, **_EXTENT),
        "origin": Key("choice", "center", "Where x = y = 0 of the case is: the domain centre or its south-west corner.",
                      choices=("center", "southwest")),
    },
    "terrain": {
        "file": Key("path", None, "Elevation data. Absent: flat ground."),
        "format": Key("choice", AUTO, "geotiff (band 1), esri_ascii (.asc grid), lcp (the elevation of a FARSITE "
                      "landscape file) or xyz (x y z points); auto goes by the file's extension.",
                      choices=(AUTO, "geotiff", "esri_ascii", "lcp", "xyz")),
        "coordinates": Key("choice", AUTO, "projected (metres) or geographic (longitude, latitude); auto: "
                           "geographic when the file's extent fits in ±180, ±90.",
                           choices=(AUTO, "projected", "geographic")),
        "zero_level": Key("number", "lowest", "Elevation that becomes z = 0: the lowest point kept, none (the "
                          "file's own datum) or a number.", unit="m", words=("lowest", NONE)),
        "smoothing": Key("choice", "btf", "The terrain-following coordinate: btf, stf or sullivan "
                         "(terrain.smoothing 0, 1, 2).", choices=("btf", "stf", "sullivan")),
        "point_spacing": Key("number", AUTO, "Spacing of the points written to terrain.xyz. auto: the data's own, "
                             "thinned to no finer than half a cell. The roughness and landscape points take it too.",
                             unit="m", lo=0.0, lo_open=True, words=(AUTO,)),
        "margin": Key("number", AUTO, "Width of the band of points kept outside the domain. auto: 4 cells.",
                      unit="m", lo=0.0, words=(AUTO,)),
        "fill_voids": Key("number", 0.0, "Fill the raster's points without data that are at most this far from a point with "
                          "data, from the ground around them (Laplace's equation). 0: a domain that holds such a point is "
                          "refused.", unit="m", lo=0.0),
        "smooth_retries": Key("integer", 0, "Runs again, on smoother ground each time, when a run fails: the mean over 3, 3 "
                              "and 5 mesh cells, one after the other. 0: no retry. For a raster, one direction and no "
                              "nests.", lo=0, hi=3),
        "idw_neighbors": Key("integer", None, "terrain.idw_neighbors (STEER's default 6).", lo=1),
        "idw_power": Key("number", None, "terrain.idw_power (STEER's default 2).", lo=0.0, lo_open=True),
        "border": {
            "flat_width": Key("number", 0.0, "Width of the flat band inside each lateral face.", unit="m", lo=0.0),
            "slope_width": Key("number", 0.0, "Width over which the ground goes from the flat band to the data. "
                               "0 with flat_width 0: the border is left as the data give it.", unit="m", lo=0.0),
            "level": Key("number", "lowest", "Elevation of the flat band: the lowest point kept, mean (the mean "
                         "elevation) or a number in the file's datum.", unit="m", words=("lowest", "mean")),
        },
    },
    "mesh": {
        "preset": Key("choice", None, "In place of cell_size: about 4000 (coarse), 10000 (medium) or 20000 (fine) "
                      "horizontal cells for a square domain, fewer for a long one. When layers, first_layer and stretch_ratio are all "
                      "absent it also gives a first layer of 4 m and a growth ratio of at most 1.2, 1.15 or 1.1 "
                      "(domain.top at least 40 m).",
                      choices=("coarse", "medium", "fine")),
        "cell_size": Key("number", None, "Target horizontal cell size. The cell counts are the nearest multiples "
                         "of 8, so the actual size differs slightly. Required unless preset is given.", **_EXTENT),
        "layers": Key("integer", None, "Number of layers. Required unless first_layer and stretch_ratio, or preset, "
                      "are given.", lo=1),
        "first_layer": Key("number", None, "Thickness of the first layer. Absent: uniform layers.", **_EXTENT),
        "stretch_ratio": Key("number", None, "Ratio between successive layers. With first_layer and no layers: the "
                             "largest ratio allowed, and the layer count follows. With both: the ratio written to "
                             "the deck (the top is then where the layers end).", lo=1.0),
        "hierarchy_levels": Key("integer", AUTO, "Levels of the grid hierarchy. auto: up to 3, as the cell counts "
                                "allow.", lo=1, hi=10, words=(AUTO,)),
        "max_grid_size": Key("integer", 64, "Largest box size in x and y.", lo=1),
    },
    "wind": {
        "speed": Key("number", None, "Wind speed at the reference height (the jet's maximum with profile: low_level_jet).", unit="m/s", lo=0.0, lo_open=True),
        "height": Key("number", None, "Reference height above the ground, or as height_above says (the jet's height with profile: low_level_jet).", unit="m", lo=0.0, lo_open=True),
        "height_above": Key("choice", "ground", "What wind.height is measured from: ground, or vegetation (the top of the "
                            "vegetation upwind, WindNinja's convention). vegetation adds 1.5 times wind.upstream_roughness to "
                            "wind.height, for vegetation 10 roughness lengths high with a displacement height of 0.75 of its "
                            "height. Not with upstream_roughness: auto, speed_grid or profile: low_level_jet.",
                            choices=("ground", "vegetation")),
        "direction": Key("number", None, "Direction the wind comes from, clockwise from north (270: from the west).",
                         unit="degrees", lo=0.0, hi=360.0),
        "directions": Key("any", None, "A sweep: a list of directions, or start, stop and step. One run folder per "
                          "direction. Not with direction."),
        "direction_north": Key("choice", "grid", "The north direction and directions are measured from: grid (the "
                               "projection's, the case's y axis) or true (needs domain.center_lat_lon; turned by the angle "
                               "between the two there; not with geostrophic_wind or a profile table, whose components "
                               "are along the case's axes).", choices=("grid", "true")),
        "speed_grid": Key("path", None, "Wind speed at wind.height over the domain: a GeoTIFF or an ESRI ASCII grid, as "
                          "WindNinja and make_steer_library.py write them. With direction_grid; not with speed, direction "
                          "or directions."),
        "direction_grid": Key("path", None, "Direction the wind comes from (degrees clockwise from north, 0 to 360), on "
                              "the cells of speed_grid."),
        "grid_units": Key("choice", "mps", "Units of speed_grid: m/s, miles per hour, km/h or knots.",
                          choices=("mps", "mph", "kph", "kts")),
        "grid_coordinates": Key("choice", AUTO, "As terrain.coordinates, for the two wind grids.",
                                choices=(AUTO, "projected", "geographic")),
        "grid_north": Key("choice", AUTO, "The north direction_grid is measured from: grid (the projection's) or true. "
                          "auto: true for a grid in latitude and longitude, else grid.", choices=(AUTO, "grid", "true")),
        "drive": Key("choice", "inflow_only", "What drives the flow (abl.drive): inflow_only, couette (a moving lid "
                     "at the log law's speed), geostrophic_column or geostrophic_inflow (Coriolis and a geostrophic "
                     "wind; the inflow profile comes from a column run made first).",
                     choices=("inflow_only", "couette", "geostrophic_column", "geostrophic_inflow")),
        "profile": Key("choice", "log_law", "The inflow profile: log_law, power_law, gryning (the log law "
                       "extended through the boundary layer, Gryning et al. 2007), low_level_jet (a nocturnal jet, "
                       "Shapiro and Fedorovich 2010, whose maximum is wind.speed at wind.height) or table (a file of "
                       "z u v theta [k] rows).", choices=("log_law", "power_law", "gryning", "low_level_jet", "table")),
        "boundary_layer_height": Key("number", AUTO, "Height of the boundary layer, above wind.height. auto: a "
                                     "tenth of the friction velocity over the Coriolis parameter (needs a latitude, "
                                     "at least 5 degrees). With profile: gryning.", unit="m", lo=0.0, lo_open=True,
                                     words=(AUTO,)),
        "obukhov_length": Key("number", None, "Obukhov length of a stable profile, at least 10. Default: neutral. With "
                              "profile: gryning, or low_level_jet (at least a tenth of the jet's height), and atmosphere.theta: frozen (with gryning, surface_flux "
                              "sets it from the flux, stable or unstable).", unit="m"),
        "jet_mixing_ratio": Key("number", 0.1, "Eddy viscosity of the night over that of the day before; a smaller one "
                                "gives a fuller profile, and may have none for few hours. With profile: low_level_jet.", lo=1.0e-4, hi=0.1),
        "jet_hours": Key("number", AUTO, "Hours since the mixing dropped at sunset. auto: 2.5 over the Coriolis "
                         "parameter, near the strongest jet (needs no latitude). A number needs a latitude, and must be "
                         "0.5 to pi over the Coriolis parameter. With profile: low_level_jet.", unit="h", lo=0.0,
                         lo_open=True, words=(AUTO,)),
        "middle_length": Key("number", AUTO, "Length scale of the middle of the boundary layer. auto: the paper's fit "
                             "(needs a latitude, at least 5 degrees). none: infinite. With profile: gryning.", unit="m", lo=0.0, lo_open=True,
                             words=(AUTO, NONE)),
        "power_law_exponent": Key("number", None, "Exponent of the power law (STEER's default 0.14).", lo=0.0, lo_open=True),
        "table": Key("path", None, "The profile table; copied into the case folder. With profile: table."),
        "upstream_roughness": Key("number", None, "Roughness length of the inflow profile. Default: surface.roughness. "
                                  "auto: for each direction, the fetch-weighted mean of ln z0 of "
                                  "surface.regional_roughness_map upwind of the inflow faces (log-law profile or a geostrophic drive).",
                                  unit="m", lo=0.0, lo_open=True, words=(AUTO,)),
        "fetch_length": Key("number", None, "Fetch length L of wind.upstream_roughness = auto: the map's ln z0 is "
                            "weighted by exp(-x/L) at x upwind of a face (an empirical method). Default: 100 times wind.height.",
                            unit="m", lo=0.0, lo_open=True),
        "side_faces": Key("choice", "slip_wall", "The two faces parallel to a wind along x or y; not with a geostrophic drive.",
                          choices=("slip_wall", "periodic")),
    },
    "atmosphere": {
        "theta": Key("choice", "neutral", "How potential temperature is treated (abl.theta): neutral (buoyancy off), "
                     "capped (an inversion or lapse rate aloft, solved), frozen (the sounding held) or surface_flux.",
                     choices=("neutral", "capped", "frozen", "surface_flux")),
        "reference_temperature": Key("number", 300.0, "Potential temperature below the inversion.", unit="K",
                                     lo=0.0, lo_open=True),
        "inversion": {
            "base": Key("number", None, "Height of the inversion's base.", unit="m", lo=0.0, lo_open=True),
            "thickness": Key("number", None, "Thickness of the inversion.", unit="m", lo=0.0, lo_open=True),
            "strength": Key("number", None, "Rise of potential temperature across the inversion.", unit="K", lo=0.0),
            "shape": Key("choice", "linear", "linear (straight lines between the base and the top of the inversion) or smooth "
                         "(the curve of Rampanelli and Zardi 2004 between the same lines).", choices=("linear", "smooth")),
        },
        "lapse_rate": Key("number", None, "Gradient of potential temperature above the inversion (or above the "
                          "ground without one); also the gradient held at the top.", unit="K/m", lo=0.0),
        "sounding": {
            "heights": Key("numbers", None, "Heights of a sounding, increasing from 0. Not with inversion.", unit="m", lo=0.0),
            "theta": Key("numbers", None, "Potential temperature at those heights.", unit="K", lo=0.0, lo_open=True),
        },
        "damping": {
            "start": Key("number", AUTO, "Height where the Rayleigh layer starts. auto: 0.7 of the top. none: no layer.",
                         unit="m", lo=0.0, lo_open=True, words=(AUTO, NONE)),
            "coefficient": Key("number", 0.2, "Rayleigh coefficient.", unit="1/s", lo=0.0, lo_open=True),
            "fields": Key("strings", None, "Fields damped. Default: w (w and theta with theta: capped).",
                          choices=("u", "v", "w", "theta", "tke")),
        },
        "latitude": Key("number", None, "Latitude of the Coriolis force, of the auto values of wind.profile: gryning, and of wind.jet_hours. "
                        "Default: that of domain.center_lat_lon.",
                        unit="degrees", lo=-90.0, hi=90.0),
        "geostrophic_wind": Key("numbers", None, "Geostrophic wind (east, north components). With a geostrophic "
                                "drive: given here, or found by the column run from wind.speed at wind.height.",
                                unit="m/s", length=2),
        "surface_heat_flux": Key("number", None, "Kinematic surface heat flux; with theta: surface_flux.", unit="K m/s"),
    },
    "surface": {
        "roughness": Key("number", None, "Uniform roughness length. Required unless roughness_map or landscape is given.",
                         unit="m", lo=0.0, lo_open=True),
        "roughness_map": {
            "file": Key("path", None, "A roughness map: x y z0 points, or a land-cover raster."),
            "format": Key("choice", AUTO, "xyz (x y z0 points, in the terrain file's frame) or land_cover (a "
                          "GeoTIFF or ESRI ASCII raster of class codes). auto goes by the extension.",
                          choices=(AUTO, "xyz", "land_cover")),
            "classes": Key("any", "esa_cci", "The class table of a land-cover raster: esa_cci, or a mapping of "
                           "class code to roughness length (m)."),
            "default": Key("number", None, "Roughness length of a class the table does not hold. Absent: such a "
                           "class is refused.", unit="m", lo=0.0, lo_open=True),
            "coordinates": Key("choice", AUTO, "As terrain.coordinates.", choices=(AUTO, "projected", "geographic")),
        },
        "landscape": {
            "file": Key("path", None, "Fuels and canopy as the ground's roughness and forest: a FARSITE landscape file (.lcp), "
                        "or a GeoTIFF with LANDFIRE's bands in the same order (elevation, slope, aspect, fuel model, canopy "
                        "cover in %, canopy height in m x 10). In the case's projected frame, or a GeoTIFF in longitude "
                        "and latitude. Not with roughness or roughness_map."),
            "trees": Key("choice", "roughness", "Points with a canopy cover of at least 5 %. roughness: z0 is 0.1 of the "
                         "canopy height. canopy: canopy drag (canopy.type = map) over the roughness of the fuel under "
                         "the trees.", choices=("roughness", "canopy")),
            "canopy_lai": Key("number", None, "Leaf area index of a closed canopy; each point has this times its canopy "
                              "cover. Required with, and only with, trees: canopy.", lo=0.0, lo_open=True),
            "fuel_heights": Key("any", None, "A mapping of fuel model number to vegetation height (m), > 0 and ≤ 120, in "
                                "place of the built-in table's or added to it."),
            "default_height": Key("number", None, "Vegetation height of points with no data or with a fuel model that is "
                                  "in no table. Absent: such points are refused. WindNinja's is 0.384615.", unit="m",
                                  lo=0.0, lo_open=True, hi=120.0),
        },
        "regional_roughness_map": {
            "file": Key("path", None, "A roughness map larger than the domain, for wind.upstream_roughness = auto: "
                        "x y z0 points, or a land-cover raster (nodata points are left out). It should reach 5 "
                        "wind.fetch_length upwind of the inflow faces: under 95 % of the fetch weight covered is noted, "
                        "under 63 % refused."),
            "format": Key("choice", AUTO, "As roughness_map.format.", choices=(AUTO, "xyz", "land_cover")),
            "classes": Key("any", "esa_cci", "As roughness_map.classes."),
            "default": Key("number", None, "As roughness_map.default.", unit="m", lo=0.0, lo_open=True),
            "coordinates": Key("choice", AUTO, "As terrain.coordinates.", choices=(AUTO, "projected", "geographic")),
        },
        "canopy": {
            "patches_file": Key("path", None, "Round forest patches (ERF's forest file; canopy.type = patches). "
                                "Coordinates in the case frame."),
            "height_file": Key("path", None, "x y h points of canopy height (canopy.type = map), case frame."),
            "lai_file": Key("path", None, "x y LAI points; with height_file."),
            "cd": Key("number", None, "Drag coefficient of every column; with height_file or landscape.trees: canopy.", lo=0.0, lo_open=True),
            "cd_file": Key("path", None, "x y cd points; as cd, one of the two."),
            "profile": Key("choice", "uniform", "Shape of the leaf area density.", choices=("uniform", "lalic_mihailovic")),
        },
        "buildings": {
            "file": Key("path", None, "Building height map (buildings.type = immersed_forcing), case frame."),
            "format": Key("choice", "erf", "erf or xyz (buildings.format).", choices=("erf", "xyz")),
        },
    },
    "stability": {
        "time": Key("any", None, "Local date and time, YYYY-MM-DD HH:MM: the arriving air is made stable, neutral or unstable as "
                    "the sun, the clouds and the wind at that time make it. The tool sets atmosphere.theta with the heat flux or the "
                    "sounding and, in stable air, wind.profile and wind.obukhov_length. Not with atmosphere.theta, "
                    "surface_heat_flux, lapse_rate, inversion, sounding or latitude, wind.obukhov_length, a wind.profile other than "
                    "gryning, a geostrophic or couette drive, wind.speed_grid, wind.upstream_roughness: auto, slope_wind.time or "
                    "solver.mode: mass_consistent. Needs domain.center_lat_lon (for stable air 5 degrees or more from the equator), "
                    "wind.speed and wind.height. Absent: the air is what atmosphere says."),
        "utc_offset": Key("number", None, "Local time less UTC (-7 for MST, -6 for MDT). Required with time.", unit="h",
                          lo=-12.0, hi=14.0),
        "air_temperature": Key("number", None, "Air temperature near the ground, for its radiation. Required with time.",
                               unit="degrees C", lo=-60.0, hi=60.0),
        "cloud_cover": Key("number", 0.0, "Share of the sky covered by cloud.", lo=0.0, hi=1.0),
        "albedo": Key("number", 0.25, "Share of the sunlight the ground reflects (WindNinja: grass and brush 0.25, trees "
                      "0.1).", lo=0.0, hi=1.0),
        "bowen_ratio": Key("number", 1.0, "Sensible over latent heat flux of the ground by day (WindNinja: 1).", lo=0.0,
                           lo_open=True),
        "ground_heat_fraction": Key("number", 0.15, "Share of the net radiation that goes into the soil by day (WindNinja: "
                                    "0.15).", lo=0.0, hi=1.0, hi_open=True),
        "very_stable": Key("choice", "refuse", "A calm night whose Obukhov length is below 10 m, where the data of the wind "
                           "profile end. refuse: the case is not written. limit: 10 m is taken, and a note says so.",
                           choices=("refuse", "limit")),
    },
    "slope_wind": {
        "time": Key("any", None, "Local date and time, YYYY-MM-DD HH:MM: adds the wind the sun and the cooling ground drive up "
                    "and down the slopes at that time, a layer on the finished wind (init.slope_wind_file): on the fast wind "
                    "before its adjustment, or on a solved run's checkpoint in a second short run. Needs terrain.file, "
                    "domain.center_lat_lon, wind.speed, wind.height and atmosphere.theta: neutral; not with nests, "
                    "terrain.smooth_retries, a canopy or buildings. Absent: no slope wind."),
        "utc_offset": Key("number", None, "Local time less UTC (-7 for MST, -6 for MDT). Required with time.", unit="h",
                          lo=-12.0, hi=14.0),
        "air_temperature": Key("number", None, "Air temperature near the ground. Required with time.", unit="degrees C",
                               lo=-60.0, hi=60.0),
        "cloud_cover": Key("number", 0.0, "Share of the sky covered by cloud.", lo=0.0, hi=1.0),
        "albedo": Key("number", 0.25, "Share of the sunlight the ground reflects (WindNinja: grass and brush 0.25, trees "
                      "0.1).", lo=0.0, hi=1.0),
        "bowen_ratio": Key("number", 1.0, "Sensible over latent heat flux of the ground by day (WindNinja: 1).", lo=0.0,
                           lo_open=True),
        "ground_heat_fraction": Key("number", 0.15, "Share of the net radiation that goes into the soil by day (WindNinja: "
                                    "0.15).", lo=0.0, hi=1.0, hi_open=True),
    },
    "model": {
        "lee_setting": Key("choice", "recommended", "recommended: turb.realizability = 0.309, turb.nut_relax = 0.5 "
                           "and the convection blend (0.1 below blend_height). none: STEER's defaults.",
                           choices=("recommended", NONE)),
        "blend_height": Key("number", AUTO, "convection.hybrid_height. auto: 2.5 times the terrain's relief, "
                            "highest less lowest point in the domain, a regional slope included (no blend over flat "
                            "ground).", unit="m", lo=0.0, lo_open=True, words=(AUTO,)),
        "length_scale_cap": Key("number", AUTO, "turb.max_geom_lscale. auto: 100 m, STEER's default (1e6 with drive: couette): "
                                "over a 40 H fetch a 30 m cap lets the near-ground wind fall "
                                "12 %, 100 m holds it within 4 % (Tests/Real_Terrain/RUSHIL/README.md).",
                                unit="m", lo=0.0, lo_open=True, words=(AUTO,)),
        "tke_floor": Key("number", 1.0e-6, "turb.tke_floor; 0 is machine epsilon.", unit="m2/s2",
                         lo=2.220446049250313e-16, zero_ok=True),
    },
    "solver": {
        "mode": Key("choice", "steady", "steady: the steady RANS solve. mass_consistent: no solve, a fast wind "
                    "(steady.stage = none): the profile adjusted to the terrain so that it conserves mass, like WindNinja's "
                    "mass-conserving solver. Neutral air with wind.drive: inflow_only; not with a canopy, buildings or "
                    "nests. The keys of model, atmosphere.damping and solver (but initial_blend) are then not used; "
                    "model.tke_floor only in the table of wind.profile: gryning or low_level_jet.",
                    choices=("steady", "mass_consistent")),
        "max_iterations": Key("integer", 20000, "steady.max_iterations.", lo=1),
        "residual_tolerance": Key("number", None, "steady.residual_tol (STEER's default 5e-5).", lo=0.0, lo_open=True),
        "residual_drop_orders": Key("number", None, "steady.residual_drop_orders (STEER's default 4).", lo=0.0, hi=308.0),
        "cfl_max": Key("number", 16.0, "steady.cfl_max; at least steady.cfl0 (STEER's default 1, not written).", lo=1.0),
        "sweep": Key("choice", "lusgs", "steady.sweep: lusgs (CPU), zjacobi (also GPU) or auto (STEER chooses by "
                     "its build).", choices=("lusgs", "zjacobi", AUTO)),
        "grid_sequencing": Key("flag", None, "Start on the coarse levels (steady.sequencing). Default: on with "
                               "two or more hierarchy levels."),
        "w_vnn_cap": Key("number", 16.0, "simplec.w_vnn_cap; 0 switches the cap off.", lo=16.0, zero_ok=True),
        "initial_blend": Key("numbers", (1.0, 0.5), "init.alpha_h and init.alpha_v of the mass-consistent first "
                             "guess.", length=2, lo=0.0, lo_open=True),
    },
    "output": {
        "prefix": Key("string", "", "Prefix of the plotfile and checkpoint names (prefix_plt, ...)."),
        "turbulence_plotfile": Key("flag", True, "Write the turbulence plotfile (io.turb_plot_file)."),
        "checkpoint": Key("flag", False, "Write checkpoints. Always on with nests: a patch reads its parent's."),
    },
    "run": {
        "ranks": Key("integer", 1, "MPI ranks of the run script (run.sh uses run.mpi_launcher even for 1; the "
                     "window runs steer alone).", lo=1),
        "executable": Key("string", "steer", "The STEER executable: a name on PATH or a path. run.sh runs it from "
                          "each step's folder (column/, nest_*/ are one deeper), so give an absolute path there; "
                          "make_steer_case.py --run takes a relative path from the case folder."),
        "mpi_launcher": Key("string", "mpiexec -n {ranks}", "The MPI command; {ranks} is replaced."),
        "resume": Key("flag", True, "Skip a wind direction whose runs reached STEER's steady verdict with the "
                      "current decks, data files and run.sh arguments and wrote a plotfile after it, so a stopped sweep "
                      "goes on where it stopped. false runs every direction (RESUME=0 ./run.sh does the same once)."),
    },
    "nests": NestList({
        "name": Key("string", None, "Name of the patch; its folder is nest_<name>.", required=True),
        "center": Key("numbers", None, "Centre of the patch, as domain.center.", unit="m", length=2),
        "center_lat_lon": Key("numbers", None, "Centre of the patch as latitude, longitude.", unit="degrees", length=2),
        "half_width": Key("numbers", None, "Distance from the centre to the patch's faces (one or two numbers). The "
                          "faces are moved to the parent's nearest cell faces.", unit="m", lo=0.0, lo_open=True,
                          required=True),
        "blend_width": Key("number", AUTO, "terrain.nest_blend_width. auto: 4 parent cells.", unit="m", lo=0.0,
                           words=(AUTO,)),
        "max_iterations": Key("integer", None, "steady.max_iterations of the patch. Default: solver.max_iterations.", lo=1),
    }, "One-way nested patches at twice the horizontal resolution, each run after its parent."),
    "steer_inputs": Key("any", None, "STEER inputs written as they are (namespace.key: value) after everything else: "
                       "a key the builder also writes is replaced, and null removes one. They go to the 3-D decks "
                       "(the run folder's and each patch's), not to column/inputs, the 1-D column run with its own "
                       "mesh and keys."),
}

SECTION_DOC = {
    "case": "Name and place of the case folder.",
    "domain": "The box: centre, extent and top.",
    "terrain": "Elevation data and how it becomes STEER's terrain.xyz.",
    "mesh": "Cell size, layers and grid hierarchy.",
    "wind": "Speed, direction and what drives the flow.",
    "atmosphere": "Potential temperature, the Rayleigh layer and rotation.",
    "surface": "Roughness, canopy and buildings.",
    "stability": "Stable, neutral or unstable air from the date, the time, the clouds and the wind.",
    "slope_wind": "Winds up and down the slopes, driven by the sun.",
    "model": "Closure settings.",
    "solver": "The steady iteration.",
    "output": "Plotfiles and checkpoints.",
    "run": "The run script.",
    "nests": "Nested patches.",
    "steer_inputs": "Any other STEER input.",
}


# ---------------------------------------------------------------------------------------------------------------
# Reading the YAML file
# ---------------------------------------------------------------------------------------------------------------
class _UniqueKeyLoader(yaml.SafeLoader):
    """SafeLoader that refuses a mapping key given twice (YAML keeps the last silently)."""

    def construct_mapping(self, node, deep=False):
        seen = {}
        for key_node, _ in node.value:
            key = self.construct_object(key_node, deep=deep)
            if key in seen:
                raise CaseError("%s: line %d: the key '%s' is given twice (first on line %d)"
                                % (getattr(self, "name", "case file"), key_node.start_mark.line + 1, key, seen[key]))
            seen[key] = key_node.start_mark.line + 1
        return super().construct_mapping(node, deep=deep)


def load_yaml(path):
    """The YAML file as nested dicts; a syntax error or a repeated key is a CaseError."""
    try:
        with open(path, "r", encoding="utf-8") as handle:
            loader = _UniqueKeyLoader(handle)
            try:
                data = loader.get_single_data()
            finally:
                loader.dispose()
    except OSError as err:
        raise CaseError("%s: cannot read the case file (%s)" % (path, err.strerror or err)) from None
    except yaml.YAMLError as err:
        raise CaseError("%s: not valid YAML: %s" % (path, " ".join(str(err).split()))) from None
    if data is None:
        data = {}
    if not isinstance(data, dict):
        raise CaseError("%s: the case file must hold sections (case:, domain:, mesh:, ...)" % path)
    return data


def apply_override(raw, assignment):
    """Apply one ``section.key=value`` override to the raw case description.

    The value is read as YAML, so ``wind.directions=[0, 90]`` and
    ``atmosphere.damping.start=none`` work. ``steer_inputs.<namespace.key>=value``
    sets one STEER input.
    """
    if "=" not in assignment:
        raise CaseError("--set %s: expected section.key=value" % assignment)
    path, text = assignment.split("=", 1)
    path = path.strip()
    try:
        value = yaml.safe_load(text)
    except yaml.YAMLError as err:
        raise CaseError("--set %s: the value is not valid YAML (%s)" % (assignment, " ".join(str(err).split()))) from None
    if path.startswith("gust_inputs."):                 # the old name (GUST, October to December 2026)
        path = "steer_inputs." + path[len("gust_inputs."):]
    if path.startswith("steer_inputs."):
        parts = ["steer_inputs", path[len("steer_inputs."):]]
    else:
        parts = path.split(".")
    if not all(parts):
        raise CaseError("--set %s: expected section.key=value" % assignment)
    node = raw
    for part in parts[:-1]:
        if node.get(part) is None:
            node[part] = {}
        node = node[part]
        if not isinstance(node, dict):
            raise CaseError("--set %s: %s is not a section" % (assignment, part))
    node[parts[-1]] = value


# ---------------------------------------------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------------------------------------------
def _number(value, unit=""):
    """A float from a YAML scalar, or None. Accepts the text PyYAML leaves for 1e-6 and, for a key in m or m/s, a
    number with a unit ('20 ft'; quantity.py)."""
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return quantity.value(value, unit) if unit in quantity.UNITS else None
    return None


def _in_range(key, x):
    if not math.isfinite(x):
        return False
    if key.zero_ok and x == 0.0:
        return True
    if key.lo is not None and (x < key.lo or (key.lo_open and x == key.lo)):
        return False
    if key.hi is not None and (x > key.hi or (key.hi_open and x == key.hi)):
        return False
    return True


def _check_value(name, key, value, problems):
    """The normalized value of one key; appends to ``problems`` when refused."""
    def refuse():
        text = any(isinstance(v, str) for v in (value if isinstance(value, (list, tuple)) else [value]))
        units = " (in %s; a unit may follow: %s)" % (key.unit, quantity.choices(key.unit)) \
            if text and key.kind in ("number", "numbers") and key.unit in quantity.UNITS else ""
        problems.append("%s = %s: must be %s%s" % (name, _show(value), key.range_text(), units))
        return None

    kind = key.kind
    if kind == "any":
        return value
    if kind in ("number", "integer"):
        if isinstance(value, str) and value in key.words:
            return value
        x = _number(value, key.unit)
        if x is None or not _in_range(key, x):
            return refuse()
        if kind == "integer":
            if x != int(x):
                return refuse()
            return int(x)
        return x
    if kind == "flag":
        if not isinstance(value, bool):
            return refuse()
        return value
    if kind in ("string", "path"):
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            value = str(value)
        if not isinstance(value, str) or (kind == "path" and not value.strip()):
            return refuse()
        return value
    if kind == "choice":
        if value is True and "true" in key.choices:          # YAML reads an unquoted true as a flag
            return "true"
        if value not in key.choices:
            near = difflib.get_close_matches(str(value), key.choices, n=1)
            problems.append("%s = %s: must be %s%s" % (name, _show(value), key.range_text(),
                                                         " (did you mean %s?)" % near[0] if near else ""))
            return None
        return value
    if kind == "numbers":
        items = value if isinstance(value, (list, tuple)) else [value]
        out = [_number(v, key.unit) for v in items]
        if not out or any(x is None or not _in_range(key, x) for x in out):
            return refuse()
        if key.length and len(out) != key.length:
            return refuse()
        return out
    if kind == "strings":
        items = value if isinstance(value, (list, tuple)) else str(value).split()
        if not items or any(not isinstance(v, str) for v in items):
            return refuse()
        if key.choices and any(v not in key.choices for v in items):
            problems.append("%s = %s: each must be one of %s" % (name, _show(value), ", ".join(key.choices)))
            return None
        return list(items)
    raise AssertionError("unknown kind " + kind)


def _show(value):
    if isinstance(value, str):
        return "'%s'" % value
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _validate_section(prefix, spec, raw, problems, given):
    out = {}
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        problems.append("%s: must be a section of keys, not %s" % (prefix.rstrip("."), _show(raw)))
        raw = {}
    for name in raw:
        if name not in spec:
            near = difflib.get_close_matches(str(name), list(spec), n=1)
            problems.append("%s%s: unknown key%s" % (prefix, name, " (did you mean %s%s?)" % (prefix, near[0]) if near else ""))
    for name, entry in spec.items():
        full = prefix + name
        if isinstance(entry, dict):
            out[name] = _validate_section(full + ".", entry, raw.get(name), problems, given)
        elif isinstance(entry, NestList):
            items = raw.get(name)
            out[name] = []
            if items is None:
                continue
            given.add(full)
            if not isinstance(items, list):
                problems.append("%s: must be a list of patches (- name: ...)" % full)
                continue
            for i, item in enumerate(items):
                out[name].append(_validate_section("%s[%d]." % (full, i), entry.spec, item, problems, given))
        elif name in raw and raw[name] is not None:
            given.add(full)
            out[name] = _check_value(full, entry, raw[name], problems)
        else:
            if entry.required:
                problems.append("%s: required (%s)" % (full, entry.range_text()))
            out[name] = copy.deepcopy(entry.default)
            if isinstance(out[name], tuple):
                out[name] = list(out[name])
    return out


def validate(raw):
    """The normalized case description (defaults filled in) and the set of keys the user gave.

    Raises CaseError listing every unknown key and every value out of range.
    Rules that relate several keys are the builder's.
    """
    problems = []
    given = set()
    if "gust_inputs" in raw:          # the section's name while the solver was called GUST (October to December 2026)
        if "steer_inputs" in raw:
            raise CaseError(["gust_inputs and steer_inputs: give one (gust_inputs is the old name of steer_inputs)"])
        raw = {("steer_inputs" if k == "gust_inputs" else k): v for k, v in raw.items()}
    case = _validate_section("", SPEC, raw, problems, given)
    if problems:
        raise CaseError(problems)
    return case, given


# ---------------------------------------------------------------------------------------------------------------
# The key table
# ---------------------------------------------------------------------------------------------------------------
def iter_keys(spec=None, prefix=""):
    """(full name, Key) of every key, in the table's order."""
    for name, entry in (SPEC if spec is None else spec).items():
        full = prefix + name
        if isinstance(entry, dict):
            yield from iter_keys(entry, full + ".")
        elif isinstance(entry, NestList):
            yield from iter_keys(entry.spec, full + "[].")
        else:
            yield full, entry


def _default_text(key):
    if key.required:
        return "required"
    if key.default is None:
        return "none"
    if isinstance(key.default, bool):
        return "true" if key.default else "false"
    if isinstance(key.default, (list, tuple)):
        return " ".join("%g" % v for v in key.default)
    if isinstance(key.default, float):
        return "%g" % key.default
    return str(key.default) if key.default != "" else "empty"


def key_table_text():
    """The keys as plain text (``make_steer_case.py --list-keys``)."""
    lines = []
    section = None
    for name, key in iter_keys():
        top = name.split(".")[0].replace("[]", "")
        if top != section:
            section = top
            lines += ["", "%s: %s" % (section, SECTION_DOC[section])]
        unit = " [%s]" % key.unit if key.unit else ""
        lines.append("  %s%s = %s" % (name, unit, _default_text(key)))
        lines.append("      %s Accepts %s." % (key.doc, key.range_text()))
    return "\n".join(lines[1:]) + "\n"


def key_table_rst():
    """The keys as reStructuredText list-tables, one per section (docs/case_setup_keys.inc)."""
    out = [".. Generated by tools/make_steer_case.py --write-key-table; do not edit.", ""]
    section = None
    for name, key in iter_keys():
        top = name.split(".")[0].replace("[]", "")
        if top != section:
            section = top
            out += ["``%s``: %s" % (section, SECTION_DOC[section]), "",
                    ".. list-table::", "   :header-rows: 1", "   :widths: 26 12 14 48", "",
                    "   * - Key", "     - Unit", "     - Default", "     - Meaning and accepted values"]
        out += ["   * - ``%s``" % name, "     - %s" % (key.unit or "–"), "     - %s" % _default_text(key),
                "     - %s Accepts %s." % (key.doc, key.range_text())]
        nxt = None
        # a blank line closes each table: detect the last key of the section
        names = [n for n, _ in iter_keys()]
        i = names.index(name)
        if i + 1 < len(names):
            nxt = names[i + 1].split(".")[0].replace("[]", "")
        if nxt != section:
            out.append("")
    return "\n".join(out)


def _yaml_default(key):
    """(value text, note) of a key line of the YAML reference: the default as YAML, or empty with a note."""
    if key.required:
        return "", "required"
    if key.default is None:
        return "", "none"
    if isinstance(key.default, bool):
        return ("true" if key.default else "false"), ""
    if isinstance(key.default, (list, tuple)):
        return "[%s]" % ", ".join("%g" % v for v in key.default), ""
    if isinstance(key.default, float):
        text = "%g" % key.default
        if "e" in text and "." not in text:      # YAML reads 1e-06 as text; 1.0e-06 is a number
            text = text.replace("e", ".0e")
        return text, ""
    return (str(key.default) if key.default != "" else '""'), ""


YAML_REFERENCE_HEADER = """\
## STEER master YAML input reference (every key of the case description read by
## tools/make_steer_case.py, with defaults, units, ranges and meaning).
##
## Generated by tools/make_steer_case.py --write-yaml-reference; do not edit by
## hand. The CTest steer_case_selftest checks that this file is current and
## holds every key.
##
## Every line is a comment. Copy the lines you need into a case file and remove
## the leading "# " (lines that start with "##" stay comments); what is left is
## YAML, with the text below each key still a comment. A key line reads
## "key: default". An empty value with "# required" means the key has no
## default; with "# none", that the key is absent unless given. A unit follows
## in brackets. Not every key can be given with every other: the text says
## which exclude each other, and the tool refuses a case that mixes them. docs/case_setup.rst describes the sections;
## Tests/inputs_reference lists STEER's own deck inputs, which the steer_inputs
## section passes through.
"""


def key_reference_yaml(width=116):
    """Every key as a commented YAML file (Tests/inputs_yaml_reference)."""
    out = [YAML_REFERENCE_HEADER.rstrip("\n")]
    bar = "##" + "=" * (width - 2)
    open_path = []
    for name, key in iter_keys():
        parts = name.split(".")
        top = parts[0].replace("[]", "")
        in_list = parts[0].endswith("[]")
        parents = [top] + parts[1:-1]
        if not open_path or open_path[0] != top:
            out += ["", "", bar, "## %s: %s" % (top, SECTION_DOC[top]), bar, "#"]
            open_path = []
            first_in_list = in_list
            if len(parts) > 1:
                out.append("# %s:" % top)
                open_path = [top]
        else:
            first_in_list = False
            out.append("#")
        depth0 = 2 if in_list else 0          # list entries sit under "- "
        for level in range(1, len(parents)):
            if open_path[:level + 1] != parents[:level + 1]:
                out.append("# %s%s:" % (" " * (depth0 + 2 * level), parents[level]))
        open_path = parents
        indent = " " * (depth0 + 2 * (len(parts) - 1))
        if first_in_list:
            indent = indent[:-2] + "- "
        value, note = _yaml_default(key)
        notes = [n for n in (note, "[%s]" % key.unit if key.unit else "") if n]
        line = "# %s%s:%s" % (indent, parts[-1], " " + value if value else "")
        if notes:
            line += "    # " + " ".join(notes)
        out.append(line)
        pad = " " * (len(indent) + 4)
        text = "%s Accepts %s." % (key.doc, key.range_text())
        for piece in textwrap.wrap(text, width - len(pad) - 4):
            out.append("# %s# %s" % (pad, piece))
    return "\n".join(out) + "\n"
