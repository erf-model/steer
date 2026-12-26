"""Wind helpers: directions, the faces the wind enters and leaves through, and
the inflow profile's parameters.

Two direction conventions meet here.

* The case description uses the meteorological one: the direction the wind
  comes FROM, in degrees clockwise from north (270 = from the west).
* STEER's ``bc.inflow_direction`` is the direction the wind blows TOWARDS, in
  degrees counter-clockwise from the x axis (docs/howto.rst).

With x east and y north, towards = 270 - from (mod 360).

North is the y axis of the case, the projection's (grid north), unless
``wind.direction_north = true``: the directions of the case description are then
turned to grid north by the meridian convergence at ``domain.center_lat_lon``
(:func:`run_directions`).

The log law is STEER's inflow profile (docs/boundary_conditions.rst),

    U(z) = u* / kappa  ln((z + z0) / z0),

z the height above the ground, so u* = kappa U_ref / ln((z_ref + z0) / z0).
"""
import math

from . import geo

KAPPA = 0.41          # turb.kappa's default
EARTH_ROTATION = 2.0 * math.pi / 86400.0   # rad/s: STEER's f uses forcing.rotation_period (default 86400 s)
DRAG_LAW_A = 1.8      # the neutral geostrophic drag law's constants (Troen and Petersen, 1989,
DRAG_LAW_B = 4.5      # European Wind Atlas, section 8.1)
ALIGNED_TOL = 1.0e-9  # |cos| or |sin| below this: the wind is along an axis


def towards_from_meteorological(direction_from):
    """``bc.inflow_direction`` (degrees, in [0, 360)) of a meteorological direction."""
    return (270.0 - float(direction_from)) % 360.0


def meteorological_from_towards(towards):
    """The inverse of :func:`towards_from_meteorological`."""
    return (270.0 - float(towards)) % 360.0


def unit_vector(towards):
    """(cos, sin) of the flow direction, exactly 0 or +-1 along an axis."""
    c = math.cos(math.radians(towards))
    s = math.sin(math.radians(towards))
    if abs(c) < ALIGNED_TOL:
        c, s = 0.0, math.copysign(1.0, s)
    if abs(s) < ALIGNED_TOL:
        s, c = 0.0, math.copysign(1.0, c)
    return c, s


def lateral_faces(towards, side_faces="slip_wall", turning=0.0):
    """The four lateral boundary types for a flow direction.

    A face the wind enters through is ``inflow`` and one it leaves through is
    ``outflow``. When the wind is along an axis, the two faces parallel to it
    take ``side_faces`` (``slip_wall`` or ``periodic``).

    ``turning`` (degrees, counter-clockwise positive) turns the direction the
    faces are chosen from. A geostrophic drive passes half the drag law's
    turning angle (:func:`face_turning`): its wind turns with height, so a face
    parallel to the wind near the ground has flow through it aloft.
    Returns a dict with the keys xlo, xhi, ylo, yhi.
    """
    if side_faces not in ("slip_wall", "periodic"):
        raise ValueError("side_faces must be slip_wall or periodic")
    c, s = unit_vector(towards + turning)
    faces = {}
    for lo, hi, comp in (("xlo", "xhi", c), ("ylo", "yhi", s)):
        if comp > 0.0:
            faces[lo], faces[hi] = "inflow", "outflow"
        elif comp < 0.0:
            faces[lo], faces[hi] = "outflow", "inflow"
        else:
            faces[lo] = faces[hi] = side_faces
    return faces


def friction_velocity(speed, height, z0, kappa=KAPPA):
    """u* of the log law that gives ``speed`` at ``height`` above the ground."""
    return kappa * speed / math.log((height + z0) / z0)


def log_law_speed(ustar, height, z0, kappa=KAPPA):
    """The log law's speed at a height above the ground."""
    return ustar / kappa * math.log((height + z0) / z0)


def coriolis_parameter(latitude, rotation_rate=EARTH_ROTATION):
    """f = 2 Omega sin(latitude), 1/s (negative in the southern hemisphere)."""
    return 2.0 * rotation_rate * math.sin(math.radians(latitude))


def geostrophic_speed(ustar, z0, latitude, kappa=KAPPA):
    """The neutral geostrophic drag law's wind speed above a surface of roughness z0,

        G = u* / kappa  sqrt((ln(u* / (|f| z0)) - A)^2 + B^2),   A = 1.8, B = 4.5.

    It is the first value the column run starts from when the case gives a wind at
    a height: STEER's column then turns and scales it until that wind is met.
    """
    f = abs(coriolis_parameter(latitude))
    if not f > 0.0:
        raise ValueError("the drag law needs a latitude away from the equator")
    return ustar / kappa * math.hypot(math.log(ustar / (f * z0)) - DRAG_LAW_A, DRAG_LAW_B)


def drag_law_turning(ustar, z0, latitude):
    """The neutral drag law's angle (degrees, > 0) between the geostrophic wind and
    the surface stress,

        alpha = atan2(B, ln(u* / (|f| z0)) - A).

    The geostrophic wind is turned clockwise from the surface wind in the northern
    hemisphere (f > 0) and counter-clockwise in the southern.
    """
    f = abs(coriolis_parameter(latitude))
    if not f > 0.0:
        raise ValueError("the drag law needs a latitude away from the equator")
    return math.degrees(math.atan2(DRAG_LAW_B, math.log(ustar / (f * z0)) - DRAG_LAW_A))


def drag_law_ustar(speed, z0, latitude, kappa=KAPPA):
    """u* of the neutral drag law for a geostrophic wind speed: the inverse of
    :func:`geostrophic_speed`, by the fixed-point iteration u* = kappa G / sqrt((ln(u* / (|f| z0)) - A)^2 + B^2),
    which contracts: its slope in ln u* is below 1 / (ln(u* / (|f| z0)) - A) in magnitude."""
    if not speed > 0.0:
        raise ValueError("the geostrophic wind speed must be > 0")
    ustar = 0.03 * speed
    for _ in range(200):
        new = speed * ustar / geostrophic_speed(ustar, z0, latitude, kappa)
        if abs(new - ustar) <= 1.0e-14 * ustar:
            return new
        ustar = new
    raise ValueError("the drag law's u* did not converge for G = %g m/s, z0 = %g m" % (speed, z0))


def face_turning(ustar, z0, latitude):
    """How far (degrees, counter-clockwise positive) to turn the direction the faces of a
    geostrophic drive are chosen from: half the drag law's turning angle, towards the
    geostrophic wind (clockwise in the northern hemisphere). The column's wind turns from
    the direction asked for near the ground to the geostrophic wind aloft; the faces take
    the middle of that turn. It is a rule of thumb: the height-integrated flux turns more
    (0.8 to 0.9 alpha at mid latitudes) and, in a domain shallower than the boundary layer
    (low latitudes), less. Along an axis, the faces parallel to the wind near the ground
    become inflow and outflow faces on the side the wind aloft crosses."""
    return -math.copysign(0.5 * drag_law_turning(ustar, z0, latitude), latitude)


def sweep_directions(spec):
    """The directions of a sweep: a list, or start/stop/step (stop included)."""
    if isinstance(spec, dict):
        start, stop, step = float(spec["start"]), float(spec["stop"]), float(spec["step"])
        count = int(math.floor((stop - start) / step + 1.0e-9)) + 1
        return [start + i * step for i in range(count)]
    return [float(d) for d in spec]


def north_turn(case):
    """The angle (degrees) taken off the case's directions to have them from grid north: the bearing of grid north
    from true north at domain.center_lat_lon with wind.direction_north = true, else 0. ``case`` is a validated case
    description or a case_resolved.yaml (one written before the key existed has directions from grid north)."""
    if case["wind"].get("direction_north", "grid") not in ("true", True):     # True: quotes lost in a hand edit
        return 0.0
    d = case["domain"]
    lat, lon = d["center_lat_lon"]
    return float(geo.grid_convergence(lat, lon, d.get("utm_zone") or geo.utm_zone(lon)))


def from_grid_north(direction, turn):
    """A direction less ``turn`` in [0, 360); as it is when turn is 0."""
    if turn == 0.0:
        return float(direction)
    out = (float(direction) - turn) % 360.0
    return 0.0 if out >= 360.0 else out                     # -1e-20 % 360 is 360.0


def run_directions(case):
    """[(direction from grid north, run folder, direction as given)] of a case with wind.direction or
    wind.directions. The folder of a sweep's run is named after the direction as given."""
    w, turn = case["wind"], north_turn(case)
    if w.get("directions") is not None:
        return [(from_grid_north(d, turn), "dir_" + direction_label(d), d) for d in sweep_directions(w["directions"])]
    return [(from_grid_north(w["direction"], turn), ".", float(w["direction"]))]


def direction_label(direction_from):
    """A folder-name label to 0.001 degree: 222 -> '222', 22.5 -> '022p5', 359.9999 -> '000'."""
    thousandths = int(round(float(direction_from) * 1000.0)) % 360000
    whole, frac = divmod(thousandths, 1000)
    if frac == 0:
        return "%03d" % whole
    return "%03dp%s" % (whole, ("%03d" % frac).rstrip("0"))
