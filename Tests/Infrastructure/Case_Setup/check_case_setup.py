#!/usr/bin/env python3
"""Writes a case with tools/make_steer_case.py, runs its run.sh and checks the result.

    check_case_setup.py CASE --steer EXE [--mpi "mpiexec -n 2"] [-- key=value ...]

CASE is flat_sweep, flat_nest, column_target, column_axis, hill, upstream, gryning, jet, wind_grid,
wind_grid_uniform, wind_grid_adjust, fast or landscape (the YAML file of that name beside this script). The run
happens in the current directory: the YAML
file is copied there (hill.asc, regional.xyz or land.lcp is written there), the case folder
is written with --overwrite, and run.sh runs with STEER=EXE and MPI=<--mpi>
(empty: no launcher). The arguments after -- go to run.sh, which passes them
to the 3-D runs.

The checks pin closed forms, not the code's own output:
- flat_sweep, flat_nest: the planar-mean wind at wind.height is the log law's
  wind.speed (3e-4) along the asked direction (0.05 degrees), STEER reached
  its steady verdict, and the nested patch has half the parent's cell size;
- column_target: the column's table holds wind.speed at wind.height (2e-4,
  the column's stopping rule |R - 1| < 1e-4) along the asked direction, and
  the 3-D run that took the column's geostrophic wind meets it to 1 % and
  0.3 degrees, and its own column first guess, solved from the forcing
  run.sh passed, has the table's wind at the top; library.json (run.sh's
  --collect) holds wind.speed at wind.height (2e-4) along the asked direction
  (0.01 degrees: the stopping rule allows 0.0057), G equal to the column log's
  last forcing.ug and forcing.vg (the values run.sh passes on), and G turned
  clockwise of the 10 m wind by 10 to 25 degrees (between half the neutral
  drag law's angle and all of it, 23.5 degrees);
- column_axis: with the 10 m wind along y and along x, every cell's wind of the
  3-D run is the column table's at its height to 4 % of the top wind (a face
  parallel to the 10 m wind made a slip wall gives 73 % from 0, 72 % from 270), and no lateral face
  of the decks is a slip wall; library.json holds wind.speed at wind.height along the asked
  direction from 0, 270 and 240 (a direction off the axes: a quarter turn is exact in floating
  point), and the same |G| and turning angle for the three (the neutral column is
  rotation-invariant: 1e-6 relative and 1e-4 degrees in double precision; 2e-4 and 0.0115
  degrees, the bound of the stopping rule, with --precision SINGLE);
- hill: STEER's ground follows the hill's formula (crest in the right cell,
  relief to 2 %, RMS difference below 0.3 % of the relief);
- upstream: wind.upstream_roughness = auto over a half-plane regional map that
  also sets the ground: the wind from 270 degrees takes the map's 0.03 m west of
  the domain (the decks' bc.inflow_z0 and the column's bc.surface_z0), and the
  10 m wind more than 4 cells from the x faces varies by less than 1 % along x;
- gryning: the neutral profile of Gryning et al. (2007, Eq. 8, with z + z0 in the log) at the first
  column (1 %) and 9 km from the inflow face (3 %), at 10, 50, 100, 200, 300 and 600 m;
- jet: at the first column the wind's maximum is the YAML file's (1 %, at the cell nearest its height) and the wind
  below 20 m has the shape of the stable log law (2 %); 9 km from the inflow face the maximum is within 2 % and 25 m,
  and the 10 m wind within 15 % of the first column's;
- wind_grid: u on the west face and v on the south face of the solved run's checkpoint are the log law of the two
  grids' linear wind at each point (1e-5), the east face is open, and STEER reached its steady verdict;
- wind_grid_uniform: the steady wind of every cell is that of a second case with wind.speed and wind.direction
  (1e-3 m/s), whose faces are the same;
- wind_grid_adjust: without a solve, the wind of every cell after the mass-consistent adjustment is the linear
  wind's log law (1e-5 of the speed), and k its square times the closure's (3e-4);
- fast: solver.mode = mass_consistent on the coarse mesh preset writes the same plotfile, byte for byte, as the
  hand-written deck fast_by_hand.inputs; the hill turns the wind (so the two are not the bare profile), and the
  adjustment printed in log.txt lowers the divergence by 1e6 or more (1e3 in single precision);
- landscape: over a 25 m landscape file of grass and of forest with clearings, on a plane, STEER's z0 (the mean of
  its logarithm), its canopy drag summed over each column (cd times the mean leaf area index), the height it reaches
  (the trees') and the plane's slope are the values by hand (1e-5; the ground 1e-3 m);
- stability: on a sunny afternoon the heat that the air gains between 1 and 8 km from the inflow face is the heat flux of
  the energy balance, 0.188 K m/s (5 %);
- stability_night: on a clear night the first column's wind has the shape of the stable log law with the Obukhov length of
  the energy balance, 63 m (2 %), its temperature is Dyer's for that length, held to the outflow (0.01 K), and 9 km from the
  inflow face the wind at 50 and 100 m is within 10 % of the first column's.
"""
import argparse
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "extern_erf"))
sys.path.insert(1, os.path.join(ROOT, "tools"))
import erf_plotfile  # noqa: E402

SPEED, HEIGHT, Z0 = 8.0, 10.0, 0.03          # wind.speed, wind.height, surface.roughness of every YAML here
FAILED = []

# The hill of hill.yaml, in the grid's projected frame (m).
HILL_X, HILL_Y = 601700.0, 4101500.0         # 100 m east and 100 m south of the domain centre
HILL_H, HILL_SIGMA, HILL_SLOPE = 120.0, 300.0, 0.01
GRID_X0, GRID_Y0, GRID_CELL, GRID_N = 600000.0, 4100000.0, 20.0, 161
CENTER_X, CENTER_Y, HALF_WIDTH = 601600.0, 4101600.0, 1200.0   # domain.center, domain.half_width


def hill_height(x, y):
    """The hill's elevation (m): a Gaussian on a plane rising to the east."""
    r2 = (x - HILL_X) ** 2 + (y - HILL_Y) ** 2
    return 1000.0 + HILL_H * math.exp(-r2 / (2.0 * HILL_SIGMA ** 2)) + HILL_SLOPE * (x - GRID_X0)


def write_hill(path):
    """hill.asc: an ESRI ASCII grid of the hill, cell corners from (GRID_X0, GRID_Y0), north row first."""
    with open(path, "w") as fh:
        fh.write("ncols %d\nnrows %d\nxllcorner %.1f\nyllcorner %.1f\ncellsize %.1f\nNODATA_value -9999\n"
                 % (GRID_N, GRID_N, GRID_X0, GRID_Y0, GRID_CELL))
        for j in reversed(range(GRID_N)):
            y = GRID_Y0 + (j + 0.5) * GRID_CELL
            fh.write(" ".join("%.4f" % hill_height(GRID_X0 + (i + 0.5) * GRID_CELL, y) for i in range(GRID_N)))
            fh.write("\n")


# The regional map of upstream.yaml: z0 = Z0 west of x = UPSTREAM_STEP, UPSTREAM_EAST east (m).
UPSTREAM_STEP, UPSTREAM_EAST, UPSTREAM_REACH, UPSTREAM_SPACING = 1200.0, 1.0, 8000.0, 200.0


def write_regional(path):
    """regional.xyz: x y z0 points every UPSTREAM_SPACING out to UPSTREAM_REACH from the domain centre."""
    n = int(round(UPSTREAM_REACH / UPSTREAM_SPACING))
    with open(path, "w") as fh:
        for j in range(-n, n + 1):
            for i in range(-n, n + 1):
                x = i * UPSTREAM_SPACING
                fh.write("%.1f %.1f %g\n" % (x, j * UPSTREAM_SPACING, Z0 if x < UPSTREAM_STEP else UPSTREAM_EAST))


def deck_value(path, key):
    with open(path) as fh:
        for ln in fh:
            parts = ln.split()
            if len(parts) >= 3 and parts[0] == key and parts[1] == "=":
                return float(parts[2])
    return float("nan")


def check_upstream(folder):
    """The decks take the map's z0 upwind of the inflow face; the 10 m wind (linear in ln(z + z0) between the cell
    centres around it, mean over y) away from the inflow and outflow faces holds along x."""
    check("bc.inflow_z0 of the 3-D deck (m)", deck_value(os.path.join(folder, "inputs"), "bc.inflow_z0"), Z0,
          1e-9, "rel")
    check("bc.surface_z0 of the column deck (m)",
          deck_value(os.path.join(folder, "column", "inputs"), "bc.surface_z0"), Z0, 1e-9, "rel")
    check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "v", "z"])
    along_x = []
    for i, plane in enumerate(data["z"]):
        winds = [log_interp(column, [math.hypot(a, b) for a, b in zip(data["u"][i][j], data["v"][i][j])], HEIGHT)
                 for j, column in enumerate(plane)]
        along_x.append(sum(winds) / len(winds))
    inner = along_x[4:-4]
    check("(max - min) / max of the 10 m wind along x, 4 cells from the x faces", (max(inner) - min(inner)) / max(inner),
          0.0, 1e-2, "abs")


def check_gryning(folder):
    """The wind of gryning.yaml against Eq. 8 near the inflow face and 9 km from it, at six heights."""
    check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    zi, middle = 600.0, 150.0

    def shape(z):
        return math.log((z + Z0) / Z0) + z / middle - z * z / (2.0 * zi * middle)
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "z"])
    nx = len(data["z"])
    for i, tol in ((0, 1e-2), (int(0.9 * nx), 3e-2)):
        for z in (10.0, 50.0, 100.0, 200.0, 300.0, 600.0):
            check("column %d: speed at %g m (m/s)" % (i, z), log_interp(data["z"][i][0], data["u"][i][0], z),
                  SPEED * shape(z) / shape(HEIGHT), tol, "rel")


def check_jet(folder):
    """The jet of jet.yaml at the inflow face and 9 km from it."""
    check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    speed, height, obukhov = 18.0, 200.0, 50.0

    def shape(z):
        return math.log((z + Z0) / Z0) + 5.0 * z / obukhov
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "z"])
    nx = len(data["z"])
    z, u = data["z"][0][0], data["u"][0][0]
    top = max(range(len(z)), key=lambda k: u[k])
    check("first column: the largest speed (m/s)", u[top], speed, 1e-2, "rel")
    nearest = min(range(len(z)), key=lambda k: abs(z[k] - height))
    check("first column: cells from the jet's height to the largest speed", float(abs(top - nearest)), 0.0, 1.0, "abs")
    low = [k for k in range(len(z)) if z[k] < 0.1 * height]
    check("first column: speed in the lowest cell over that in the last below 20 m", u[low[0]] / u[low[-1]],
          shape(z[low[0]]) / shape(z[low[-1]]), 2e-2, "rel")
    ten = log_interp(z, u, HEIGHT)
    z, u = data["z"][int(0.9 * nx)][0], data["u"][int(0.9 * nx)][0]
    top = max(range(len(z)), key=lambda k: u[k])
    check("9 km: the largest speed (m/s)", u[top], speed, 2e-2, "rel")
    check("9 km: its height (m)", z[top], height, 25.0, "abs")
    check("9 km: speed at 10 m (m/s)", log_interp(z, u, HEIGHT), ten, 0.15, "rel")


def check_stability(folder, single):
    """The heat that the air of stability.yaml has gained between 1 km and 8 km from the inflow face: the sum over a column
    of u (theta - 300 K) dz grows by the kinematic heat flux (K m/s) per metre."""
    if not single:                                   # the verdict needs double precision (docs/limitations.rst)
        check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    flux = 0.188                             # the summary's 223 W/m2 over rho cp at 26 degrees C, 1187 J/m3/K
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "theta", "z"])
    dx, carried = hdr["dx"][0], []
    for i in (int(1000.0 / dx), int(8000.0 / dx)):
        z, below, total = data["z"][i][0], 0.0, 0.0
        for k in range(len(z)):
            depth = 2.0 * (z[k] - below)     # flat ground: the cells' centres give the layers
            below += depth
            total += data["u"][i][0][k] * (data["theta"][i][0][k] - 300.0) * depth
        carried.append((i, total))
    (a, first), (b, last) = carried
    check("heat gained per metre of ground (K m/s)", (last - first) / ((b - a) * dx), flux, 5e-2, "rel")


def check_stability_night(folder, single):
    """The stable air of stability_night.yaml at the inflow face and 9 km from it."""
    if not single:                                   # the verdict needs double precision (docs/limitations.rst)
        check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    speed, obukhov = 4.9, 63.0                       # the length the summary gives
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "theta", "z"])
    far = int(9000.0 / hdr["dx"][0])
    z, u = data["z"][0][0], data["u"][0][0]
    ustar = 0.41 * speed / (math.log((HEIGHT + Z0) / Z0) + 5.0 * HEIGHT / obukhov)
    low = [k for k in range(len(z)) if z[k] < 20.0]
    for k in low:
        check("first column: speed at %.3g m (m/s)" % z[k], u[k],
              ustar / 0.41 * (math.log((z[k] + Z0) / Z0) + 5.0 * z[k] / obukhov), 2e-2, "rel")
    slope = 5.0 * ustar ** 2 * 300.0 / (0.41 ** 2 * 9.81 * obukhov ** 2)          # theta* = u*^2 theta0/(kappa g L)
    for i in (0, far):
        check("column %d: warmer than the ground at %.3g m (K)" % (i, z[low[-1]]), data["theta"][i][0][low[-1]] - 300.0,
              slope * z[low[-1]], 1e-2, "abs")
    for height in (50.0, 100.0):
        check("9 km: speed at %g m over the first column's" % height,
              log_interp(z, data["u"][far][0], height) / log_interp(z, u, height), 1.0, 0.1, "abs")


def grid_wind(x, y):
    """The wind at 10 m of wind_grid.yaml (m/s): linear in x and in y, without divergence."""
    return 8.0 + 1.0e-3 * x, 2.0 - 1.0e-3 * y


def write_wind_grids(uniform):
    """speed.asc and direction.asc: 20 x 20 cells of 100 m around the domain's centre."""
    n, cell, lo = 20, 100.0, -1000.0
    with open("speed.asc", "w") as s, open("direction.asc", "w") as d:
        for fh in (s, d):
            fh.write("ncols %d\nnrows %d\nxllcorner %.1f\nyllcorner %.1f\ncellsize %.1f\nNODATA_value -9999\n"
                     % (n, n, lo, lo, cell))
        for j in reversed(range(n)):                                     # the first row is the northern one
            winds = [grid_wind(lo + (i + 0.5) * cell, lo + (j + 0.5) * cell) for i in range(n)]
            rows = [(SPEED, 240.0) if uniform else (math.hypot(u, v), math.degrees(math.atan2(-u, -v)) % 360.0)
                    for u, v in winds]
            s.write(" ".join("%.10f" % r[0] for r in rows) + "\n")
            d.write(" ".join("%.10f" % r[1] for r in rows) + "\n")


def check_wind_grid_faces(folder, single):
    """The nest faces of the solved run: u on x = -800 m and v on y = -800 m, 50 m cells."""
    from steer_case.hrrr import fabs
    if not single:                                   # the verdict needs double precision (docs/limitations.rst)
        check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    with open(os.path.join(folder, "inputs")) as fh:
        faces = {ln.split()[0]: ln.split()[2] for ln in fh if re.match(r"bc\.[xy](lo|hi) ", ln)}
    want = {"bc.xlo": "nest", "bc.xhi": "outflow", "bc.ylo": "nest", "bc.yhi": "outflow"}
    check("lateral faces: the wind leaves through xhi and yhi", float(faces == want), 1.0, 0.0, "abs")
    z = erf_plotfile.read_fields(last_plotfile(folder), ["z"])[1]["z"][0][0]
    chk = sorted(d for d in os.listdir(folder) if re.match(r"chk\d+$", d))[-1]
    worst, points = 0.0, 0
    for name, normal in (("u", 0), ("v", 1)):
        for lo, hi, a in fabs(os.path.join(folder, chk), name):
            if not lo[normal] <= 0 <= hi[normal]:
                continue
            for t in range(max(lo[1 - normal], 0), min(hi[1 - normal], 31) + 1):
                at = -800.0 + 50.0 * (t + 0.5)
                ten = grid_wind(-800.0, at)[0] if normal == 0 else grid_wind(at, -800.0)[1]
                for k in range(max(lo[2], 0), min(hi[2], len(z) - 1) + 1):
                    got = a[0, k - lo[2], t - lo[1], -lo[0]] if normal == 0 else a[0, k - lo[2], -lo[1], t - lo[0]]
                    law = ten * math.log((z[k] + Z0) / Z0) / math.log((HEIGHT + Z0) / Z0)
                    worst = max(worst, abs(float(got) / law - 1.0))
                    points += 1
    check("inflow faces: points compared", float(points >= 2 * 32 * len(z)), 1.0, 0.0, "abs")
    check("inflow faces: max |wind / closed form - 1|", worst, 0.0, 1e-5, "abs")


def check_wind_grid_uniform(folder, tool, env, extra, single):
    """The case again with wind.speed and wind.direction in place of the grids: the same steady wind."""
    with open(folder + ".yaml") as fh:
        text = fh.read()
    for old, new in (("name: wind_grid_uniform", "name: single_wind"), ("speed_grid: speed.asc", "speed: 8."),
                     ("direction_grid: direction.asc", "direction: 240.")):
        check("single wind: '%s' in the YAML file" % old, float(text.count(old)), 1.0, 0.0, "abs")
        text = text.replace(old, new)
    with open("single_wind.yaml", "w") as fh:
        fh.write(text)
    if os.path.isdir("single_wind"):
        shutil.rmtree("single_wind")
    status = subprocess.run([sys.executable, tool, "single_wind.yaml", "--quiet", "--strict"]).returncode
    status = status or subprocess.run(["bash", os.path.join("single_wind", "run.sh")] + extra, env=env).returncode
    check("single wind: written and run", float(status), 0.0, 0.0, "abs")
    if status:
        return
    fields = ["u", "v", "w"]
    grids, single = (erf_plotfile.read_fields(last_plotfile(f), fields)[1] for f in (folder, "single_wind"))
    for f in () if single else (folder, "single_wind"):
        check("%s: STEER's steady verdict" % f, steady(f), 1.0, 0.0, "abs")
    worst = max(abs(a - b) for n in fields for p, q in zip(grids[n], single[n]) for c, d in zip(p, q)
                for a, b in zip(c, d))
    check("uniform grids: max |wind - single wind| (m/s)", worst, 0.0, 1e-3, "abs")
    u, v = grids["u"][0][0], grids["v"][0][0]
    check("uniform grids: direction of the first column's top cell (degrees)",
          angle_error(math.degrees(math.atan2(v[-1], u[-1])), towards(240.0)), 0.0, 0.05, "abs")


def check_wind_grid_guess(folder):
    """Every cell of the first guess after the mass-consistent adjustment."""
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "v", "z", "tke"])
    kappa, cmu0, cap = 0.41, 0.5562, 100.0                               # STEER's turb.* defaults
    wind_error = tke_error = 0.0
    for i, plane in enumerate(data["z"]):
        for j, column in enumerate(plane):
            u10, v10 = grid_wind(-800.0 + 50.0 * (i + 0.5), -800.0 + 50.0 * (j + 0.5))
            for k, z in enumerate(column):
                law = math.log((z + Z0) / Z0) / math.log((HEIGHT + Z0) / Z0)
                wind_error = max(wind_error, math.hypot(data["u"][i][j][k] - u10 * law, data["v"][i][j][k] - v10 * law)
                                 / (law * math.hypot(u10, v10)))
                ustar = kappa * math.hypot(u10, v10) / math.log((HEIGHT + Z0) / Z0) / (1.0 + kappa * (z + Z0) / cap)
                tke_error = max(tke_error, abs(data["tke"][i][j][k] / (ustar / cmu0) ** 2 - 1.0))
    check("first guess: cells along x", float(len(data["z"])), 32.0, 0.0, "abs")
    check("first guess: max |wind - closed form| / speed", wind_error, 0.0, 1e-5, "abs")
    check("first guess: max |k / closed form - 1|", tke_error, 0.0, 3e-4, "abs")


# The landscape of landscape.yaml: 96 x 96 cells of 25 m about the domain centre, grass west of it, forest east with
# grass in one cell of every 2 x 2.
LAND_N, LAND_CELL = 96, 25.0
LAND_LAI, LAND_CD = 4.0, 0.2                                    # surface.landscape.canopy_lai, surface.canopy.cd
GRASS = (104, 0, 0)                                             # fuel model GR4 (2 ft deep), cover (%), height (m x 10)
FOREST = (188, 60, 200)                                         # TL8 (0.3 ft) under trees of 20 m, 60 % cover


def write_landscape(path):
    """land.lcp: a FARSITE landscape file with crown fuels, elevation 1000 m + 1 m per cell to the east."""
    half = 0.5 * LAND_N * LAND_CELL
    west, north = CENTER_X - half, CENTER_Y + half
    header = bytearray(7316)
    struct.pack_into("<3i", header, 0, 21, 20, 37)              # crown fuels, no ground fuels, latitude
    struct.pack_into("<2i", header, 4164, LAND_N, LAND_N)
    struct.pack_into("<4d", header, 4172, west + 2.0 * half, west, north, north - 2.0 * half)
    struct.pack_into("<i2d", header, 4204, 0, LAND_CELL, LAND_CELL)
    struct.pack_into("<10h", header, 4224, 0, 0, 2, 0, 1, 3, 3, 3, 0, 0)       # m, degrees, percent, m x 10
    with open(path, "wb") as fh:
        fh.write(bytes(header))
        for j in range(LAND_N):
            for i in range(LAND_N):
                fuel, cover, height = GRASS if i < LAND_N // 2 or (i % 2 == 1 and j % 2 == 1) else FOREST
                fh.write(struct.pack("<8h", 1000 + i, 0, 0, fuel, cover, height, 0, 0))


def check_landscape(folder, top, first_layer, single):
    """z0 = 0.1 of the fuels' depth (geometric mean); the canopy's drag over the column = cd LAI cover, times the 3/4 of
    the points with trees; its top = the trees'; the ground = the plane, less a constant (the terrain's points, every
    other one of the file, are not centred on the mesh)."""
    if not single:                                   # the verdict needs double precision (docs/limitations.rst)
        check("STEER's steady verdict", steady(folder), 1.0, 0.0, "abs")
    turb = sorted(d for d in os.listdir(folder) if re.match(r"turb\d+$", d))
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["z", "canopy_drag"])
    z0 = erf_plotfile.read_fields(os.path.join(folder, turb[-1]), ["z0"])[1]["z0"]
    nx, ny = len(data["z"]), len(data["z"][0])
    check("columns", float(nx * ny), 256.0, 0.0, "abs")
    zeta = 0.5 * first_layer
    z0_error = drag_error = 0.0
    off, top_cells = [], []
    for i in range(nx):
        forest = i >= nx // 2
        want_z0 = 0.1 * (0.3 ** 0.75 * 2.0 ** 0.25 if forest else 2.0) * 0.3048
        want_drag = LAND_CD * LAND_LAI * 0.6 * 0.75 if forest else 0.0
        for j in range(ny):
            z = data["z"][i][j]
            ground = (z[0] - zeta) / (1.0 - zeta / top)
            faces = [ground]                                    # each cell centre is midway between its faces
            for centre in z:
                faces.append(2.0 * centre - faces[-1])
            drag = sum(d * (b - a) for d, a, b in zip(data["canopy_drag"][i][j], faces, faces[1:]))
            z0_error = max(z0_error, abs(z0[i][j][0] / want_z0 - 1.0))
            drag_error = max(drag_error, abs(drag - want_drag))
            off.append(ground - 4.0 * i)
            if forest:                      # the last cell with drag holds the trees' top, 20 m above the ground
                last = max(k for k, d in enumerate(data["canopy_drag"][i][j]) if d > 0.0)
                top_cells.append(faces[last] < ground + 20.0 - 1e-6 and faces[last + 1] >= ground + 20.0 - 1e-6)
    mean = sum(off) / len(off)
    ground_error = max(abs(d - mean) for d in off)
    check("max |z0 / 0.1 of the fuel's depth - 1|", z0_error, 0.0, 1e-5, "abs")
    check("forest columns whose drag ends at 20 m", float(sum(top_cells)), 128.0, 0.0, "abs")
    check("max |canopy drag over the column - cd LAI|", drag_error, 0.0, 1e-5 if not single else 1e-4, "abs")
    check("max |ground - plane| (m)", ground_error, 0.0, 1e-3, "abs")


DIVERGENCE = r"divergence ([-+.e\d]+) before, ([-+.e\d]+) after"


def tree(folder):
    """{relative path: bytes} of a plotfile."""
    out = {}
    for base, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(base, name)
            with open(path, "rb") as handle:
                out[os.path.relpath(path, folder)] = handle.read()
    return out


def check_fast(folder, env, extra, single):
    """The tool's run and the hand-written deck's: the same files with the same bytes."""
    deck = "fast_by_hand.inputs"
    shutil.copyfile(os.path.join(HERE, deck), deck)
    shutil.rmtree("by_hand_plt00000", ignore_errors=True)
    ran = subprocess.run(env["MPI"].split() + [env["STEER"], deck] + extra, env=env)
    check("the hand-written deck's exit status", float(ran.returncode), 0.0, 0.0, "abs")
    if ran.returncode != 0:
        return
    tool, hand = tree(os.path.join(folder, "fast_plt00000")), tree("by_hand_plt00000")
    data = [name for name in tool if "_D_" in name]
    check("plotfile of the tool's run: files of cell data (1: some)", float(len(data) > 0), 1.0, 0.0, "abs")
    differ = sorted(name for name in set(tool) | set(hand) if tool.get(name) != hand.get(name))
    check("files that differ from the hand-written deck's plotfile (%d files)%s"
          % (len(hand), ": " + " ".join(differ) if differ else ""), float(len(differ)), 0.0, 0.0, "abs")
    _, wind = erf_plotfile.read_fields(os.path.join(folder, "fast_plt00000"), ["u", "v"])
    turn = max(abs(angle_error(math.degrees(math.atan2(v, u)), towards(240.0)))
               for us, vs in zip(wind["u"], wind["v"]) for uc, vc in zip(us, vs) for u, v in zip(uc, vc))
    check("largest turn of the wind over the hill (5 to 90 degrees)", turn, 47.5, 42.5, "abs")
    with open(os.path.join(folder, "log.txt"), encoding="utf-8") as handle:
        found = re.search(DIVERGENCE, handle.read())
    check("log.txt has the adjustment's divergence", float(found is not None), 1.0, 0.0, "abs")
    if found:
        check("divergence after / before the adjustment", float(found.group(2)) / float(found.group(1)), 0.0,
              1e-3 if single else 1e-6, "abs")


def check(name, value, target, tol, kind):
    err = abs(value - target) / abs(target) if kind == "rel" else abs(value - target)
    ok = math.isfinite(value) and err <= tol
    print("%s %-62s %.6g (target %.6g, %s error %.3g, tolerance %.3g)"
          % ("PASS" if ok else "FAIL", name, value, target, kind, err, tol))
    if not ok:
        FAILED.append(name)


def towards(direction_from):
    """STEER's flow direction (degrees counter-clockwise from x) of a meteorological direction."""
    return (270.0 - direction_from) % 360.0


def angle_error(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


def log_interp(z, f, zt):
    """f at height zt, linear in ln(z + z0) between the two levels around it."""
    k = max(j for j in range(len(z) - 1) if z[j] <= zt)
    t = (math.log(zt + Z0) - math.log(z[k] + Z0)) / (math.log(z[k + 1] + Z0) - math.log(z[k] + Z0))
    return (1.0 - t) * f[k] + t * f[k + 1]


def last_plotfile(folder):
    plts = sorted(d for d in os.listdir(folder) if d.startswith("plt") and d[3:].isdigit())
    if not plts:
        raise SystemExit("check_case_setup: no plotfile in %s" % folder)
    return os.path.join(folder, plts[-1])


def wind_at_height(folder):
    """(speed, direction) of the planar-mean wind at HEIGHT on flat ground; the dx of the plotfile."""
    z, avg, hdr = erf_plotfile.planar_averages(last_plotfile(folder), ["u", "v", "z"])
    u = log_interp(avg["z"], avg["u"], HEIGHT)
    v = log_interp(avg["z"], avg["v"], HEIGHT)
    return math.hypot(u, v), math.degrees(math.atan2(v, u)) % 360.0, hdr["dx"]


def steady(folder):
    with open(os.path.join(folder, "log.txt")) as fh:
        return 1.0 if any(ln.startswith("steer: steady after") for ln in fh) else 0.0


def check_flat(folder, direction_from, label):
    speed, direction, dx = wind_at_height(folder)
    check("%s: speed at %g m (m/s)" % (label, HEIGHT), speed, SPEED, 3e-4, "rel")
    check("%s: direction error (degrees)" % label, angle_error(direction, towards(direction_from)), 0.0, 0.05, "abs")
    check("%s: STEER's steady verdict" % label, steady(folder), 1.0, 0.0, "abs")
    return dx


def column_table(path):
    rows = []
    with open(path) as fh:
        for ln in fh:
            ln = ln.split("#")[0].split()
            if ln:
                rows.append([float(x) for x in ln])
    return rows


def check_column_table(path, direction_from):
    rows = column_table(path)
    z = [r[0] for r in rows]
    u = log_interp(z[1:], [r[1] for r in rows[1:]], HEIGHT)
    v = log_interp(z[1:], [r[2] for r in rows[1:]], HEIGHT)
    check("column table: speed at %g m (m/s)" % HEIGHT, math.hypot(u, v), SPEED, 2e-4, "rel")
    check("column table: direction error (degrees)",
          angle_error(math.degrees(math.atan2(v, u)), towards(direction_from)), 0.0, 0.05, "abs")
    return rows[-1][1], rows[-1][2]


def check_column_handover(log, top_wind):
    """The 3-D run solves its own column first guess from the forcing.ug/vg run.sh passed it. The same
    1-D problem with the same geostrophic wind gives the column table's wind at the top (the log prints
    4 decimals). The 10 m wind of a small 3-D run is set by the inflow table, so only this check sees
    what run.sh passed."""
    pattern = re.compile(r"column guess: converged .* u (\S+) v (\S+) m/s at the top")
    with open(log) as fh:
        found = [pattern.search(ln) for ln in fh]
    found = [m for m in found if m]
    u, v = (float(found[-1].group(1)), float(found[-1].group(2))) if found else (float("nan"),) * 2
    error = math.hypot(u - top_wind[0], v - top_wind[1]) / math.hypot(*top_wind)
    check("3-D column guess: top wind against the column table (relative)", error, 0.0, 1e-4, "abs")


def check_column_axis(folder, label):
    """Flat ground: every cell's (u, v) against the column table at the cell's height, relative to the table's
    top wind. A face that blocks the flow aloft (a slip wall) distorts the whole field."""
    with open(os.path.join(folder, "inputs")) as fh:
        faces = {ln.split()[0]: ln.split()[2] for ln in fh if re.match(r"bc\.[xy](lo|hi) ", ln)}
    check("%s: lateral faces that are slip walls" % label, float(sum(v == "slip_wall" for v in faces.values())),
          0.0, 0.0, "abs")
    rows = column_table(os.path.join(folder, "column", "column_guess.dat"))[1:]
    zc = [r[0] for r in rows]
    top = math.hypot(rows[-1][1], rows[-1][2])
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["u", "v", "z"])
    worst = 0.0
    for i, plane in enumerate(data["z"]):
        for j, column in enumerate(plane):
            for k, z in enumerate(column):
                n = max([0] + [m for m in range(len(zc) - 1) if zc[m] <= z])
                n = min(n, len(zc) - 2)
                t = min(max((z - zc[n]) / (zc[n + 1] - zc[n]), 0.0), 1.0)
                uc = (1.0 - t) * rows[n][1] + t * rows[n + 1][1]
                vc = (1.0 - t) * rows[n][2] + t * rows[n + 1][2]
                worst = max(worst, math.hypot(data["u"][i][j][k] - uc, data["v"][i][j][k] - vc) / top)
    check("%s: max |wind - column table| / top wind" % label, worst, 0.0, 4e-2, "abs")


def log_forcing(log):
    """The last forcing.ug and forcing.vg lines of a column log, as run.sh's awk reads them."""
    found = {}
    with open(log) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 3 and parts[0] in ("forcing.ug", "forcing.vg") and parts[1] == "=":
                found[parts[0]] = float(parts[2])
    return found["forcing.ug"], found["forcing.vg"]


def check_library(case_dir, directions, single=False):
    """library.json: the reference wind is wind.speed from each asked direction, G is turned clockwise of it, and
    |G| and the turning angle do not depend on the direction. STEER stops adjusting each column at |R - 1| < 1e-4
    (R: the target over the column's wind), so each G is within 1e-4 (relative) and 1e-4 rad of the exact one:
    two directions differ by at most 2e-4 and 0.0115 degrees. In double precision the columns agree far closer
    (1e-9 measured), so the checks there are 1e-6 and 1e-4 degrees; in single precision the bound."""
    path = os.path.join(case_dir, "library.json")
    if not os.path.isfile(path):
        check("library.json written by run.sh", 1.0, 0.0, 0.0, "abs")
        return
    g_tol, turn_tol = (2e-4, 0.0115) if single else (1e-6, 1e-4)
    with open(path) as fh:
        entries = json.load(fh)["directions"]
    check("library.json: directions", float(len(entries)), float(len(directions)), 0.0, "abs")
    for e, d in zip(entries, directions):
        try:
            check("library from %g: run folder" % d, float(e["folder"] in ("dir_%03d" % d, ".")), 1.0, 0.0, "abs")
            check("library from %g: speed at %g m (m/s)" % (d, HEIGHT), e["wind_at_height"]["speed"], SPEED, 2e-4,
                  "rel")
            check("library from %g: direction error at %g m (degrees)" % (d, HEIGHT),
                  angle_error(e["wind_at_height"]["direction"], d), 0.0, 0.01, "abs")
            # G turned clockwise by between half the neutral drag law's angle and all of it (alpha = 23.5 degrees
            # for this u* at 45 N; the faces of the decks are chosen from alpha / 2): a first guess along the
            # asked wind, never adjusted, turns 0
            check("library from %g: G turned clockwise of the reference wind by 10 to 25 degrees" % d,
                  float(-25.0 < e["turning_deg"] < -10.0), 1.0, 0.0, "abs")
            ug, vg = log_forcing(os.path.join(case_dir, e["folder"], "column", "log.txt"))
            check("library from %g: G = the column log's last forcing.ug, forcing.vg (run.sh's)" % d,
                  math.hypot(e["geostrophic_wind"]["ug"] - ug, e["geostrophic_wind"]["vg"] - vg), 0.0, 0.0, "abs")
            check("library from %g: |G| against the first direction's" % d, e["geostrophic_wind"]["speed"],
                  entries[0]["geostrophic_wind"]["speed"], g_tol, "rel")
            check("library from %g: turning against the first direction's (degrees)" % d,
                  abs(e["turning_deg"] - entries[0]["turning_deg"]), 0.0, turn_tol, "abs")
        except (KeyError, TypeError) as err:
            check("library from %g: entry complete (%s: %s)" % (d, type(err).__name__, err), 1.0, 0.0, 0.0, "abs")


def check_hill(folder, top, first_layer):
    """The ground from the first cell centre: z = zeta + h (1 - zeta / top) (terrain.smoothing = 0)."""
    hdr, data = erf_plotfile.read_fields(last_plotfile(folder), ["z"])
    zeta0 = 0.5 * first_layer
    x0, y0 = CENTER_X - HALF_WIDTH, CENTER_Y - HALF_WIDTH          # the domain's south-west corner
    dx, dy = hdr["dx"][0], hdr["dx"][1]
    nx, ny = len(data["z"]), len(data["z"][0])
    ground, exact = [], []
    for i in range(nx):
        for j in range(ny):
            ground.append((data["z"][i][j][0] - zeta0) / (1.0 - zeta0 / top))
            exact.append(hill_height(x0 + (i + 0.5) * dx, y0 + (j + 0.5) * dy))
    gmean, emean = sum(ground) / len(ground), sum(exact) / len(exact)
    diff = [(g - gmean) - (e - emean) for g, e in zip(ground, exact)]
    relief = max(exact) - min(exact)
    top_g = max(range(len(ground)), key=lambda n: ground[n] - HILL_SLOPE * (x0 + (n // ny + 0.5) * dx))
    top_e = max(range(len(exact)), key=lambda n: exact[n] - HILL_SLOPE * (x0 + (n // ny + 0.5) * dx))
    shift = math.hypot((top_g // ny - top_e // ny) * dx, (top_g % ny - top_e % ny) * dy)
    check("hill: crest position error (m)", shift, 0.0, 0.0, "abs")
    check("hill: relief (m)", max(ground) - min(ground), relief, 2e-2, "rel")
    check("hill: RMS of ground - formula / relief",
          math.sqrt(sum(d * d for d in diff) / len(diff)) / relief, 0.0, 3e-3, "abs")


def main():
    argv = sys.argv[1:]
    extra = []
    if "--" in argv:
        n = argv.index("--")
        argv, extra = argv[:n], argv[n + 1:]
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("case", choices=("flat_sweep", "flat_nest", "column_target", "column_axis", "hill", "upstream", "gryning", "jet",
                                     "wind_grid", "wind_grid_uniform", "wind_grid_adjust", "fast", "landscape",
                                     "stability", "stability_night"))
    ap.add_argument("--steer", required=True, help="the STEER executable")
    ap.add_argument("--mpi", default="", help="the launcher run.sh puts before STEER (empty: none)")
    ap.add_argument("--precision", choices=("DOUBLE", "SINGLE"), default="DOUBLE", help="STEER's precision "
                    "(STEER_PRECISION): the library's direction-invariance tolerances")
    opts = ap.parse_args(argv)

    yaml_file = opts.case + ".yaml"
    shutil.copyfile(os.path.join(HERE, yaml_file), yaml_file)
    if opts.case in ("hill", "fast"):
        write_hill("hill.asc")
    if opts.case == "upstream":
        write_regional("regional.xyz")
    if opts.case == "landscape":
        write_landscape("land.lcp")
    if opts.case.startswith("wind_grid"):
        write_wind_grids(opts.case == "wind_grid_uniform")
    if os.path.isdir(opts.case):
        shutil.rmtree(opts.case)
    tool = os.path.join(ROOT, "tools", "make_steer_case.py")
    made = subprocess.run([sys.executable, tool, yaml_file, "--quiet", "--strict"])   # exit 1 on a warning too
    check("make_steer_case.py --strict exit status (0: written, no error or warning)", float(made.returncode), 0.0, 0.0, "abs")
    if made.returncode not in (0, 1):
        return 1
    env = dict(os.environ, STEER=os.path.abspath(opts.steer), MPI=opts.mpi)
    ran = subprocess.run(["bash", os.path.join(opts.case, "run.sh")] + extra, env=env)
    check("run.sh exit status", float(ran.returncode), 0.0, 0.0, "abs")
    if ran.returncode != 0:
        return 1

    if opts.case == "flat_sweep":
        for d in (240.0, 0.0):
            check_flat(os.path.join(opts.case, "dir_%03d" % d), d, "from %g" % d)
    elif opts.case == "flat_nest":
        dx_parent = check_flat(opts.case, 240.0, "parent")
        dx_patch = check_flat(os.path.join(opts.case, "nest_centre"), 240.0, "patch")
        check("patch cell size / parent cell size (x)", dx_patch[0] / dx_parent[0], 0.5, 1e-12, "abs")
        check("patch cell size / parent cell size (y)", dx_patch[1] / dx_parent[1], 0.5, 1e-12, "abs")
    elif opts.case == "column_target":
        top = check_column_table(os.path.join(opts.case, "column", "column_guess.dat"), 240.0)
        check_column_handover(os.path.join(opts.case, "log.txt"), top)
        speed, direction, _ = wind_at_height(opts.case)
        check("3-D run: speed at %g m (m/s)" % HEIGHT, speed, SPEED, 1e-2, "rel")
        check("3-D run: direction error (degrees)", angle_error(direction, towards(240.0)), 0.0, 0.3, "abs")
        check_library(opts.case, (240.0,), opts.precision == "SINGLE")
    elif opts.case == "column_axis":
        for d in (0.0, 270.0):
            check_column_axis(os.path.join(opts.case, "dir_%03d" % d), "from %g" % d)
        check_library(opts.case, (0.0, 270.0, 240.0), opts.precision == "SINGLE")
    elif opts.case == "upstream":
        check_upstream(opts.case)
    elif opts.case == "gryning":
        check_gryning(opts.case)
    elif opts.case == "jet":
        check_jet(opts.case)
    elif opts.case == "stability":
        check_stability(opts.case, opts.precision == "SINGLE")
    elif opts.case == "stability_night":
        check_stability_night(opts.case, opts.precision == "SINGLE")
    elif opts.case == "wind_grid":
        check_wind_grid_faces(opts.case, opts.precision == "SINGLE")
    elif opts.case == "wind_grid_uniform":
        check_wind_grid_uniform(opts.case, tool, env, extra, opts.precision == "SINGLE")
    elif opts.case == "wind_grid_adjust":
        check_wind_grid_guess(opts.case)
    elif opts.case == "fast":
        check_fast(opts.case, env, extra, opts.precision == "SINGLE")
    elif opts.case == "landscape":
        check_landscape(opts.case, 400.0, 4.0, opts.precision == "SINGLE")
    else:
        check_hill(opts.case, 1500.0, 4.0)

    if FAILED:
        print("check_case_setup: %d check(s) failed: %s" % (len(FAILED), "; ".join(FAILED)))
        return 1
    print("check_case_setup: all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
