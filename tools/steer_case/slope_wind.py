"""Slope winds driven by the sun (``slope_wind`` in the case description): the wind that blows up a sunlit slope by
day and down a cooling one by night, as a layer STEER adds to its wind (init.slope_wind_file, Source/SlopeWind.H).

The method and its constants are those of WindNinja's diurnal model (src/ninja/cellDiurnal.cpp, solar.cpp, Shade.cpp,
firelab/windninja commit ac9b6e22; a work of the US government, in the public domain), written again here:

1. sun: the azimuth, elevation and distance of the sun (the formulas of the Astronomical Almanac that NREL's SOLPOS, which
   WindNinja calls, also uses) and, for every column, whether the terrain
   stands between it and the sun;
2. heating: the sensible heat flux Qh of the ground from the sunlight on its slope, the air's temperature, the cloud
   cover, the albedo, the Bowen ratio and the share that goes into the soil; where the
   ground loses heat, Qh from the wind, the roughness and the clouds (both as cellDiurnal.cpp has them, which names
   Holtslag and van Ulden, 1983, and van Ulden and Holtslag, 1985);
3. slope: the height D of the slope below a warm point (above a cool one) and its length X, followed along the fall
   line until the terrain turns, the light changes or the domain ends;
4. speed: up the slope    S = [Qh g D / (rho cp T (Cd + E))]^(1/3),                          Cd = E = 0.2,
          down the slope  S = [-Qh g X sin(a) / (rho cp T (Cd + E))]^(1/3) (1 - exp(-X / Le))^(1/3),
          Cd = 1e-4, E = 0.01, Le = 0.05 D / (Cd + E), a the smaller of the slope's mean and local angles,
   in a layer 0.05 D deep, along the slope.

What differs from WindNinja:

- the elevation is the mean of the terrain points in each cell of STEER's mesh, and at the domain's edge the slope goes on
  (WindNinja repeats the outer cell, which halves it);
- the log law is STEER's, ln((z + z0) / z0), with no displacement height;
- the friction velocity is converged to 1e-8 (WindNinja 1e-2). Over very rough ground (z0 near 1 m and more) under a wind
  given high up, two solutions meet and the converged flux jumps between neighbouring values of z0; WindNinja stops on the
  way, with up to about twice the flux;
- the air's density is the ideal gas's at 101325 Pa;
- STEER adds the layer's share of each cell, so its volume flux is kept; WindNinja gives the full speed to the nodes inside
  the layer, and nothing to a layer below its first node;
- the wind the layer joins stays neutral, where WindNinja also gives its profile the stability of the surface.
"""
import datetime
import math

import numpy as np

from . import geo
from .deck import Deck
from .errors import CaseError

KEY = "slope_wind"
DECK = "inputs_slope_wind"          # beside a solved run's inputs: the layer on its checkpoint
LOG = "log_slope_wind.txt"
DATA = "slope_wind.bin"             # in the case folder
TAG = "slope_wind_"                 # output names: slope_wind_plt00120
G = 9.81
KAPPA = 0.4                         # the heating model's, not turb.kappa
SOLAR_CONSTANT = 1367.0             # W/m2, on the ground's slope; the light's fraction is of 1353 W/m2
LEAST_WIND = 1.788                  # m/s (4 mph): the night's heat flux takes no weaker wind
DEPTH = 0.05                        # layer depth over the slope's height
UP_DRAG = 0.2 + 0.2                 # drag plus entrainment, up the slope
DOWN_DRAG = 1.0e-4 + 0.01           # and down
STRIDE = 1.5                        # cells per step along the fall line
FLAT = 1.0e-6                       # a slope below this is flat (round-off of the cell means)
NEEDS = ("utc_offset", "air_temperature")
FIXED = ("steady.stage", "init.slope_wind_file", "init.first_guess", "init.projection", "io.restart", "io.plot_file", "io.chk_file",
         "io.write_checkpoint")
SOLVE_KEYS = ("steady.", "simplec.", "turb.", "convection.", "abl.", "forcing.", "bc.rayleigh_", "bc.surface_heat_flux",
              "unsteady.", "init.", "vapour.", "io.turb_plot_file")


# ---------------------------------------------------------------------------------------------------------------
# The keys
# ---------------------------------------------------------------------------------------------------------------
def local_time(value):
    """The date and time of ``slope_wind.time`` (text, or what YAML makes of it), or None."""
    if isinstance(value, datetime.datetime):
        return None if value.tzinfo is not None else value
    if not isinstance(value, str):
        return None
    for form in ("%Y-%m-%d %H:%M", "%Y-%m-%dT%H:%M", "%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S"):
        try:
            return datetime.datetime.strptime(value.strip(), form)
        except ValueError:
            pass
    return None


def check(case, given, problems, plan):
    """The rules between the keys; sets plan.slope_wind and plan.slope_wind_time (local, naive)."""
    s = case[KEY]
    plan.slope_wind = s["time"] is not None
    plan.slope_wind_run = plan.slope_wind and not plan.mass_consistent     # a run of its own after the solve
    if not plan.slope_wind:
        for name in s:
            if "%s.%s" % (KEY, name) in given:
                problems.append("%s.%s has no effect without %s.time" % (KEY, name, KEY))
        return
    plan.slope_wind_time = local_time(s["time"])
    if plan.slope_wind_time is None:
        problems.append("%s.time = '%s': must be a local date and time, YYYY-MM-DD HH:MM" % (KEY, s["time"]))
    elif not 1950 <= plan.slope_wind_time.year <= 2050:
        problems.append("%s.time = %s: the year must be 1950 to 2050 (the formulas for the sun)" % (KEY, s["time"]))
    else:
        s["time"] = plan.slope_wind_time.strftime("%Y-%m-%d %H:%M:%S")        # as text in case_resolved.yaml
    for name in NEEDS:
        if s[name] is None:
            problems.append("%s.%s: required with %s.time" % (KEY, name, KEY))
    tag = "%s.time: " % KEY
    if case["terrain"]["file"] is None:
        problems.append(tag + "needs terrain.file (flat ground has no slope wind)")
    if case["domain"]["center_lat_lon"] is None:
        problems.append(tag + "needs domain.center_lat_lon (the sun's position)")
    other = [name for name, there in (("wind.speed_grid", plan.wind_grid), ("wind.profile = table", plan.table is not None),
                                      ("atmosphere.geostrophic_wind", plan.geostrophic_wind is not None)) if there]
    if other:
        problems.append(tag + "not with %s (it needs one wind.speed at wind.height, for the cooling of the ground)" % other[0])
    elif case["wind"]["speed"] is None or case["wind"]["height"] is None:
        problems.append(tag + "needs wind.speed and wind.height (the cooling of the ground at night depends on the wind)")
    if plan.theta != "neutral":
        problems.append(tag + "not with atmosphere.theta = %s (the layer is added to a neutral wind)" % plan.theta)
    if case["nests"]:
        problems.append(tag + "not with nests")
    if plan.smooth_retries:
        problems.append(tag + "not with terrain.smooth_retries (the layer belongs to one ground)")
    if plan.canopy is not None:
        problems.append(tag + "not with surface.canopy or surface.landscape.trees = canopy")
    if plan.buildings:
        problems.append(tag + "not with surface.buildings")
    for name in FIXED:
        if name in (case["steer_inputs"] or {}):
            problems.append("steer_inputs.%s: not with %s.time (the tool sets it)" % (name, KEY))


# ---------------------------------------------------------------------------------------------------------------
# The sun
# ---------------------------------------------------------------------------------------------------------------
def sun_position(utc, lat, lon):
    """(azimuth, elevation, intensity factor) of the sun at a UTC date and time: degrees clockwise from true north,
    degrees above the horizon with the air's refraction, and (mean distance / distance)^2. The Astronomical
    Almanac's low-precision formulas: within 0.01 degree from 1950 to 2050."""
    days = (utc - datetime.datetime(2000, 1, 1, 12)).total_seconds() / 86400.0
    hour = utc.hour + utc.minute / 60.0 + (utc.second + 1.0e-6 * utc.microsecond) / 3600.0
    mean_longitude = 280.460 + 0.9856474 * days
    anomaly = math.radians(357.528 + 0.9856003 * days)
    longitude = math.radians(mean_longitude + 1.915 * math.sin(anomaly) + 0.020 * math.sin(2.0 * anomaly))
    obliquity = math.radians(23.439 - 4.0e-7 * days)
    ascension = math.atan2(math.cos(obliquity) * math.sin(longitude), math.cos(longitude))
    declination = math.asin(math.sin(obliquity) * math.sin(longitude))
    sidereal = 6.697375 + 0.0657098242 * days + hour                            # at Greenwich, hours
    angle = math.radians(15.0 * sidereal + lon) - ascension                     # the hour angle
    phi = math.radians(lat)
    up = math.sin(declination) * math.sin(phi) + math.cos(declination) * math.cos(phi) * math.cos(angle)
    east = -math.cos(declination) * math.sin(angle)
    north = math.sin(declination) * math.cos(phi) - math.cos(declination) * math.sin(phi) * math.cos(angle)
    azimuth = math.degrees(math.atan2(east, north)) % 360.0
    elevation = math.degrees(math.asin(max(-1.0, min(1.0, up))))
    if elevation > -0.56:
        elevation += (3.51561 * (0.1594 + 0.0196 * elevation + 0.00002 * elevation ** 2)
                      / (1.0 + 0.505 * elevation + 0.0845 * elevation ** 2))
    distance = 1.00014 - 0.01671 * math.cos(anomaly) - 0.00014 * math.cos(2.0 * anomaly)
    return azimuth, elevation, 1.0 / distance ** 2


# ---------------------------------------------------------------------------------------------------------------
# The ground: z [y, x] at the centres of the mesh's columns
# ---------------------------------------------------------------------------------------------------------------
def column_heights(x, y, z, frame, nx, ny):
    """The ground's elevation at the columns [y, x]: the mean of the points in each cell; a cell without a point takes
    the four nearest points, weighted by the inverse square of their distance."""
    dx, dy = (frame.x_hi - frame.x_lo) / nx, (frame.y_hi - frame.y_lo) / ny
    i = np.floor((x - frame.x_lo) / dx).astype(int)
    j = np.floor((y - frame.y_lo) / dy).astype(int)
    inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    cell = j[inside] * nx + i[inside]
    count = np.bincount(cell, minlength=nx * ny)
    total = np.bincount(cell, weights=z[inside], minlength=nx * ny)
    out = np.where(count > 0, total / np.maximum(count, 1), np.nan)
    empty = np.flatnonzero(count == 0)
    if empty.size:
        k, d2 = nearest(x, y, frame.x_lo + (empty % nx + 0.5) * dx, frame.y_lo + (empty // nx + 0.5) * dy)
        weight = 1.0 / np.maximum(d2, 1.0e-12 * dx * dy)
        out[empty] = (weight * z[k]).sum(axis=1) / weight.sum(axis=1)
    return out.reshape(ny, nx)


def nearest(x, y, cx, cy, count=4):
    """(indices, squared distances) of the ``count`` points nearest to each (cx, cy). The points are sorted into square
    bins of about nine; the 3 x 3 bins around a centre hold its nearest points when they lie closer than the block's
    edge, and the bins are doubled for the centres left."""
    count = min(count, x.size)
    index, best = np.zeros((cx.size, count), dtype=int), np.zeros((cx.size, count))
    x0, y0 = min(x.min(), cx.min()), min(y.min(), cy.min())
    wide, high = max(x.max(), cx.max()) - x0, max(y.max(), cy.max()) - y0
    size = max(3.0 * math.sqrt(max(wide * high, 1.0e-12) / x.size), max(wide, high) / 4096.0)
    left = np.arange(cx.size)
    while left.size:
        nx, ny = int(wide / size) + 1, int(high / size) + 1
        bins = ((y - y0) / size).astype(int) * nx + ((x - x0) / size).astype(int)
        order = np.argsort(bins, kind="stable")
        first = np.searchsorted(bins[order], np.arange(nx * ny + 1))
        most = int(np.diff(first).max())
        everything, again = nx <= 2 and ny <= 2, []
        for part in np.array_split(left, left.size * 9 * most // 4000000 + 1):
            ic, jc = ((cx[part] - x0) / size).astype(int), ((cy[part] - y0) / size).astype(int)
            found, dist = [], []
            for dj in (-1, 0, 1):
                for di in (-1, 0, 1):
                    there = (ic + di >= 0) & (ic + di < nx) & (jc + dj >= 0) & (jc + dj < ny)
                    b = np.where(there, (jc + dj) * nx + ic + di, 0)
                    start, stop = first[b], np.where(there, first[b + 1], first[b])
                    k = start[:, None] + np.arange(int((stop - start).max()) if part.size else 0)[None, :]
                    has = k < stop[:, None]
                    k = order[np.where(has, k, 0)]
                    found.append(k)
                    dist.append(np.where(has, (cx[part, None] - x[k]) ** 2 + (cy[part, None] - y[k]) ** 2, np.inf))
            found, dist = np.concatenate(found, axis=1), np.concatenate(dist, axis=1)
            if found.shape[1] < count:
                again.append(part)
                continue
            pick = np.argpartition(dist, count - 1, axis=1)[:, :count]
            index[part], best[part] = np.take_along_axis(found, pick, axis=1), np.take_along_axis(dist, pick, axis=1)
            # The distance from the centre to the block's nearest edge is at least one bin.
            if not everything:
                again.append(part[~(best[part].max(axis=1) <= size * size)])
        left = np.concatenate(again) if again else left[:0]
        size *= 2.0
    return index, best


def gradient(z, dx, dy):
    """(dz/dx, dz/dy) [y, x] by Horn's 3 x 3 stencil; beyond the domain the ground goes on with its slope."""
    p = np.pad(z, 1, mode="reflect", reflect_type="odd")
    zx = ((p[2:, 2:] + 2.0 * p[1:-1, 2:] + p[:-2, 2:]) - (p[2:, :-2] + 2.0 * p[1:-1, :-2] + p[:-2, :-2])) / (8.0 * dx)
    zy = ((p[2:, 2:] + 2.0 * p[2:, 1:-1] + p[2:, :-2]) - (p[:-2, 2:] + 2.0 * p[:-2, 1:-1] + p[:-2, :-2])) / (8.0 * dy)
    return zx, zy


def _sample(z, a, b):
    """z [y, x] at fractional columns a and rows b (0: the first centre), bilinear, clamped at the outer centres."""
    ny, nx = z.shape
    a, b = np.clip(a, 0.0, nx - 1.0), np.clip(b, 0.0, ny - 1.0)
    i, j = np.minimum(a.astype(int), nx - 2), np.minimum(b.astype(int), ny - 2)
    s, t = a - i, b - j
    return ((1.0 - t) * ((1.0 - s) * z[j, i] + s * z[j, i + 1]) + t * ((1.0 - s) * z[j + 1, i] + s * z[j + 1, i + 1]))


def _inside(a, b, shape):
    """Fractional columns and rows inside the domain's faces."""
    ny, nx = shape
    return (a >= -0.5) & (a <= nx - 0.5) & (b >= -0.5) & (b <= ny - 0.5)


def shaded(z, dx, dy, azimuth, elevation):
    """True [y, x] where the terrain hides the sun: ``azimuth`` clockwise from the y axis. All True with the sun at or
    below the horizon. Only terrain inside the domain casts a shadow."""
    if elevation <= 0.0:
        return np.ones(z.shape, dtype=bool)
    ny, nx = z.shape
    out = np.zeros(z.shape, dtype=bool)
    step = min(dx, dy)
    sx, sy = math.sin(math.radians(azimuth)) * step, math.cos(math.radians(azimuth)) * step
    rise = math.tan(math.radians(elevation)) * step
    jj, ii = np.mgrid[0:ny, 0:nx]
    ii, jj, z0 = ii.ravel(), jj.ravel(), z.ravel()
    highest, n = float(z.max()), 0
    while ii.size:
        n += 1
        a, b = ii + n * sx / dx, jj + n * sy / dy
        ray = z0 + n * rise
        on = _inside(a, b, z.shape) & (ray <= highest)
        ii, jj, z0, a, b, ray = (q[on] for q in (ii, jj, z0, a, b, ray))
        hidden = _sample(z, a, b) > ray
        out[jj[hidden], ii[hidden]] = True
        ii, jj, z0 = ii[~hidden], jj[~hidden], z0[~hidden]
    return out


def light(zx, zy, azimuth, elevation, intensity, shade):
    """The sunlight on the slope as a fraction of 1353 W/m2 (0 in the shade and on a slope facing away)."""
    a, h = math.radians(azimuth), math.radians(elevation)
    facing = (-zx * math.sin(a) * math.cos(h) - zy * math.cos(a) * math.cos(h) + math.sin(h)) / np.sqrt(1.0 + zx ** 2 + zy ** 2)
    return np.where(shade, 0.0, np.maximum(facing, 0.0) * SOLAR_CONSTANT * intensity / 1353.0)


def slope_run(z, dx, dy, zx, zy, shade, up):
    """(D, X, sin of the local angle) [y, x] of the slope a point's air comes from: below the point where ``up`` (the
    wind blows up the slope), above it elsewhere. Steps of 1.5 cells along the straight fall line of the point, as long
    as the ground keeps falling (rising) and the light is the point's kind: sunlit below a point of upslope wind,
    shaded above one of downslope wind."""
    steep = np.hypot(zx, zy)
    moving = steep > FLAT
    down = np.where(up, 1.0, -1.0) / np.where(moving, steep, 1.0)
    ex, ey = -zx * down, -zy * down                     # the way the search goes, unit length
    step = STRIDE * np.minimum(dx, dy)
    ny, nx = z.shape
    jj, ii = np.mgrid[0:ny, 0:nx]
    ii, jj = ii[moving], jj[moving]
    ax, by, sign, want = (ex[moving] * step / dx, ey[moving] * step / dy, np.where(up, -1.0, 1.0)[moving], ~up[moving])
    start = z[moving]
    last, steps, local = start.copy(), np.zeros(start.size), np.zeros(start.size)
    active, n = np.arange(start.size), 0
    while active.size:
        n += 1
        a, b = ii[active] + n * ax[active], jj[active] + n * by[active]
        on = _inside(a, b, z.shape)
        active, a, b = active[on], a[on], b[on]
        new = _sample(z, a, b)
        if n == 1:                                      # the local angle, whatever stops the search
            local[active] = np.sin(np.arctan(np.abs(new - start[active]) / step))
        near = shade[np.clip(np.rint(b).astype(int), 0, ny - 1), np.clip(np.rint(a).astype(int), 0, nx - 1)]
        go = (sign[active] * (new - last[active]) > 0.0) & (near == want[active])
        active, new = active[go], new[go]
        last[active], steps[active] = new, n
    height, length, angle = np.zeros(z.shape), np.zeros(z.shape), np.zeros(z.shape)
    height[moving] = np.abs(last - start)
    length[moving] = np.hypot(steps * step, last - start)
    angle[moving] = local
    return height, length, angle


# ---------------------------------------------------------------------------------------------------------------
# The heating and the wind
# ---------------------------------------------------------------------------------------------------------------
def heat_capacity(temperature):
    """rho cp (J/m3/K) of air at 101325 Pa."""
    return 101325.0 / (287.05 * temperature) * 1006.0


def shortwave(sunlight, cloud):
    """The sun's radiation on the ground (W/m2)."""
    return np.maximum((990.0 * np.asarray(sunlight) - 30.0) * (1.0 - 0.75 * cloud ** 3.4), 0.0)


def heat_flux(sunlight, temperature, cloud, albedo, bowen, ground, speed, height, z0):
    """The sensible heat flux Qh (W/m2, positive up) of the ground: sunlight (fraction of 1353 W/m2), the air's
    temperature (K), cloud cover (0 to 1), albedo, Bowen ratio, the soil's share of the net radiation, and the wind
    (m/s at ``height`` m) over z0 (m), which only the cooling ground's flux depends on."""
    absorbed = (1.0 - albedo) * shortwave(sunlight, cloud)
    net = (absorbed + 5.31e-13 * temperature ** 6 - 5.67e-8 * temperature ** 4 + 60.0 * cloud) / 1.12
    flux = bowen / (1.0 + bowen) * net * (1.0 - ground)
    cool = flux < 0.0
    if not np.any(cool):
        return flux
    return np.where(cool, night_flux(absorbed, temperature, cloud, speed, height, z0), flux)


def night_flux(absorbed, temperature, cloud, speed, height, z0):
    """Qh (W/m2, negative) over ground that loses heat, for a wind of at least LEAST_WIND."""
    try:
        return night_state(absorbed, temperature, cloud, max(speed, LEAST_WIND), height, z0)[0]
    except CaseError as err:
        raise CaseError("%s: %s" % (KEY, "; ".join(err.problems)))


def night_state(absorbed, temperature, cloud, speed, height, z0):
    """(Qh, 1/L) over ground that loses heat (cellDiurnal.cpp, after van Ulden and Holtslag, 1985): the heat flux (W/m2,
    negative) and the inverse of the Obukhov length (1/m, positive)."""
    log = np.log((height + z0) / z0)
    d3 = np.maximum(-absorbed + 96.0 - 60.0 * cloud, 0.0) / 2870.0
    shape = np.broadcast(absorbed, z0).shape
    z0, log, d3 = (np.broadcast_to(q, shape).ravel() for q in (z0, log, d3))
    flux, inverse_length = np.zeros(z0.size), np.zeros(z0.size)
    left, ustar = np.arange(z0.size), KAPPA * speed / log
    # From the neutral value down to the largest solution. Over very rough ground two solutions may be about to meet: the
    # steps are then small, and there are thousands. The columns that are done leave.
    for _ in range(200000):
        v = ustar / 50.0
        a = 15.0 * v ** 2 + 6600.0 * v ** 3
        theta = temperature * (np.sqrt(a ** 2 + d3 * v ** 2 + 1.55 * v ** 3) - a)
        inv_l = KAPPA * G * theta / (temperature * ustar ** 2)
        psi = -17.0 * (np.exp(-0.29 * z0 * inv_l) - np.exp(-0.29 * (height + z0) * inv_l))
        new = KAPPA * speed / (log - psi)
        done = np.abs(new - ustar) <= 1.0e-8 * ustar
        if done.any():
            flux[left[done]] = -heat_capacity(temperature) * new[done] * theta[done]
            inverse_length[left[done]] = KAPPA * G * theta[done] / (temperature * new[done] ** 2)
            left, new, z0, log, d3 = (q[~done] for q in (left, new, z0, log, d3))
        ustar = new
        if left.size == 0:
            return flux.reshape(shape), inverse_length.reshape(shape)
    raise CaseError("the friction velocity over the cooling ground did not converge (wind %g m/s at %g m)" % (speed, height))


def slope_speed(flux, height, length, angle, temperature):
    """The speed S (m/s) along the slope: up it where flux > 0, down it where flux < 0."""
    k = G / (heat_capacity(temperature) * temperature)
    up = np.cbrt(np.maximum(flux, 0.0) * k * height / UP_DRAG)
    there = length > 0.0
    x, d = np.where(there, length, 1.0), np.where(there, height, 1.0)
    sine = np.minimum(d / x, angle)
    grown = -np.expm1(-x * DOWN_DRAG / (DEPTH * d))
    down = np.where(there, np.cbrt(np.maximum(-flux, 0.0) * k * x * sine / DOWN_DRAG * grown), 0.0)
    return np.where(flux > 0.0, up, down)


# ---------------------------------------------------------------------------------------------------------------
# The case
# ---------------------------------------------------------------------------------------------------------------
class SlopeWind:
    """The layer: depth (m) and horizontal velocity (m/s) of every column [y, x], and what made it."""

    def __init__(self, depth, u, v, flux, shade, notes):
        self.depth, self.u, self.v, self.flux, self.shade, self.notes = depth, u, v, flux, shade, notes

    def write(self, path):
        """STEER's init.slope_wind_file: int32 nx ny, then float64 depth, u and v, x fastest, little-endian."""
        ny, nx = self.depth.shape
        with open(path, "wb") as out:
            out.write(np.array([nx, ny], dtype="<i4").tobytes())
            for field in (self.depth, self.u, self.v):
                out.write(np.ascontiguousarray(field, dtype="<f8").tobytes())


def compute(z, dx, dy, azimuth, elevation, intensity, temperature, cloud, albedo, bowen, ground, speed, height, z0):
    """The SlopeWind over the ground z [y, x]; ``azimuth`` clockwise from the y axis."""
    zx, zy = gradient(z, dx, dy)
    shade = shaded(z, dx, dy, azimuth, elevation)
    flux = heat_flux(light(zx, zy, azimuth, elevation, intensity, shade), temperature, cloud, albedo, bowen, ground, speed,
                     height, z0)
    drop, length, angle = slope_run(z, dx, dy, zx, zy, shade, flux > 0.0)
    s = slope_speed(flux, drop, length, angle, temperature)
    steep = np.hypot(zx, zy)
    along = np.where(flux > 0.0, s, -s) / np.sqrt(1.0 + steep ** 2) / np.where(steep > FLAT, steep, 1.0)
    depth = np.where(s > 0.0, DEPTH * drop, 0.0)
    return SlopeWind(depth, along * zx, along * zy, flux, shade, [])


def prepare(plan, case, terrain, ground_z0):
    """The SlopeWind of a case; ``ground_z0``: the roughness map (x, y, z0) or None for surface.roughness."""
    s, f = case[KEY], plan.frame
    z = column_heights(terrain.x, terrain.y, terrain.z, f, plan.nx, plan.ny)
    if ground_z0 is None:
        z0 = np.full(z.shape, float(plan.surface_roughness))
    else:
        z0 = np.exp(column_heights(ground_z0.x, ground_z0.y, np.log(ground_z0.z0), f, plan.nx, plan.ny))
    lat, lon = f.lat_lon
    utc = plan.slope_wind_time - datetime.timedelta(hours=s["utc_offset"])
    azimuth, elevation, intensity = sun_position(utc, lat, lon)
    grid_azimuth = azimuth - float(geo.grid_convergence(lat, lon, f.zone))
    out = compute(z, plan.dx, plan.dy, grid_azimuth, elevation, intensity, s["air_temperature"] + 273.15, s["cloud_cover"],
                  s["albedo"], s["bowen_ratio"], s["ground_heat_fraction"], plan.speed, plan.height, z0)
    bank = plan.border_flat + plan.border_slope
    if bank > 0.0:                                      # the tool's own banks along the faces (terrain.border)
        x, y = (np.arange(plan.nx) + 0.5) * plan.dx, (np.arange(plan.ny) + 0.5) * plan.dy
        inner = ((np.minimum(y, y[::-1]) > bank)[:, None] & (np.minimum(x, x[::-1]) > bank)[None, :])
        for field in (out.depth, out.u, out.v):
            field[~inner] = 0.0
        out.notes.append("slope wind: none within %g m of the faces (terrain.border shapes the ground there)" % bank)
    size = np.hypot(out.u, out.v)
    first = plan.dz0 or plan.top / plan.layers
    blowing = size > 0.0
    up = blowing & (out.flux > 0.0)
    out.notes.append("slope wind: %s UTC, the sun %.2f degrees above the horizon at %.2f degrees from true north; %.0f %% of "
                     "the ground shaded; heat flux %.4g to %.4g W/m2"
                     % (utc.strftime("%Y-%m-%d %H:%M"), elevation, azimuth, 100.0 * out.shade.mean(), out.flux.min(),
                        out.flux.max()))
    for name, there in (("up", up), ("down", blowing & ~up)):
        if there.any():
            out.notes.append("slope wind: %s the slope in %.0f %% of the columns, up to %.3g m/s; layer up to %.3g m deep, "
                             "median %.2g m" % (name, 100.0 * there.mean(), size[there].max(), out.depth[there].max(),
                                                float(np.median(out.depth[there]))))
    if not blowing.any():
        out.notes.append("slope wind: none in this terrain at this time")
    else:
        thin = float((out.depth[blowing] < first).mean())
        if thin > 0.5:
            out.notes.append("slope wind: in %.0f %% of its columns the layer is thinner than the first layer of cells "
                             "(%.3g m), which then holds the same flow at a lower speed; a thinner mesh.first_layer shows it "
                             "better" % (100.0 * thin, first))
    out.notes.append("slope wind: a layer added to the finished wind. It has no wind along valleys, no cold air pools and "
                     "no effect on the wind it joins")
    return out


def shell_function():
    """slope_plotfile for run.sh: the test of resume.slope_plotfile."""
    return ["slope_plotfile() {      # the slope wind's run wrote a plotfile (tools/steer_case/resume.py)",
            "  local p f",
            '  [ -f %s ] && [ -f %s ] || return 1' % (LOG, DECK),
            "  p=$(awk '$1 == \"io.plot_file\" && $2 == \"=\" {print $3}' %s)" % DECK,
            "  f=$(P=$p awk '$1 == \"steer:\" && $2 == \"wrote\" && index($3, ENVIRON[\"P\"]) == 1 && substr($3, length(ENVIRON[\"P\"]) + 1) ~ /^[0-9]+$/ {f = $3} END {print f}' %s)" % LOG,
            '  [ -n "$f" ] && [ -f "$f/Header" ]',
            "}",
            ""]


def shell_run():
    """The lines of run.sh that run DECK on the checkpoint $parent. Of run.sh's arguments it takes AMReX's own
    and those of the mesh, the ground, the faces and the pressure solver; STEER refuses the solve's own without one."""
    return ["  own=(); for a in \"$@\"; do case $a in bc.rayleigh_*|bc.surface_heat_flux*) ;;",
            "    amrex.*|fabarray.*|mesh.*|terrain.*|bc.*|solver.*|init.alpha_*) own+=(\"$a\");; esac; done",
            '  $MPI "$STEER" %s io.restart="$parent" ${own[@]+"${own[@]}"} > %s' % (DECK, LOG)]


def slope_deck(deck, chk, case):
    """The run that adds the layer to a solved run's checkpoint: that run's mesh, ground and faces, no stage."""
    out = Deck(["STEER deck written by tools/make_steer_case.py: the slope wind on the solved wind of inputs",
                "Change the YAML file and write the case again, rather than this file."])
    out.section("The mesh, the ground and the faces of inputs")
    for key in deck.keys():
        if not key.startswith(SOLVE_KEYS) and key not in ("io.plot_file", "io.chk_file", "io.write_checkpoint"):
            out.set(key, deck.get(key))
    out.section("The slope wind, added to the checkpoint run.sh names (io.restart), then one mass-consistent adjustment")
    for key, value in zip(("init.alpha_h", "init.alpha_v"), case["solver"]["initial_blend"]):
        out.set(key, deck.get(key, float(value)))
    out.set("steady.stage", "none")
    out.section("Output")
    base = chk[:-len("chk")]
    out.set("io.plot_file", base + TAG + "plt")
    out.set("io.chk_file", base + TAG + "chk")
    if not case["output"]["checkpoint"]:
        out.set("io.write_checkpoint", 0)
    return out
