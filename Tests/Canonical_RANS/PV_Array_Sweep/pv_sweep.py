#!/usr/bin/env python3
"""The small-domain PV array sweep: cases, runs and the table of transport coefficients.

    pv_sweep.py list                           the cases and what each changes
    pv_sweep.py args CASE                      the command-line keys of a case (after inputs_base)
    pv_sweep.py run  --steer EXE [--np N] [--dir D] [--mpiexec M] [CASE ...]
                                               run the cases (all without names) in D/CASE; a case whose run
                                               finished is skipped unless --force
    pv_sweep.py collect [--dir D] [--out CSV] [CASE ...]
                                               read each case's output and write sweep_results.csv
    pv_sweep.py row DIR CASE                   one case's row, printed (the CTests use it)
    pv_sweep.py compare CSV CASE KEY=VALUE ... [--rtol R]
                                               a row of a results file against pinned values
    pv_sweep.py same CSV CSV ... [--case C] [--rtol R]
                                               the files hold the same coefficients as the first
    pv_sweep.py selftest                       the table's arithmetic on made-up fields with closed-form means
    pv_sweep.py exec -- COMMAND ...            run a command in this directory with its output kept in ./log
                                               (the CTests: collect and row read the run's log)

One parameter changes at a time about the base case (CASES below). README.md defines every column of the table;
pv_fit.py fits the relationships. Standard library only.
"""
import argparse
import csv
import math
import os
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True      # no __pycache__ in the source tree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402

RHO = 1.225        # pv.air_density's default (kg/m3)
CP = 1004.5        # J/(kg K), as the solver's panel heat
CHORD = 2.0        # pv.chord of inputs_base (m)
TABLE_LENGTH = 7.8  # pv.table_length of inputs_base (m)
ROWS = 8
FIRST_ROW_X = 30.0  # the first row's centre (m): 30 m of open ground upstream
Z_REF = 10.0        # the reference height of U_ref, theta_ref (m)
INTERIOR = (5, 6, 7)  # the rows the coefficients are taken from (1-based)
EDGE = 1            # the row reported as the array's edge
SHADE_RATIO = 0.2   # shaded ground flux / sunlit ground flux, heat and vapour alike
VAPOUR_FLUX = 1.0e-4  # the sunlit ground's vapour flux of inputs_base (kg/kg m/s)
QV_IN = 0.008        # vapour.inflow_qv of inputs_base (kg/kg)

BASE = dict(tilt=25.0, pitch=6.0, clearance=0.8, ustar=0.3, z0=0.03, irradiance=800.0, direction=0.0, reverse=0,
            heat_flux=0.1, canopy_height=0.0, dx=1.0)

# case -> (the parameter it belongs to, what it changes)
CASES = {
    "base": ("base", {}),
    "tilt10": ("tilt", dict(tilt=10.0)),
    "tilt35": ("tilt", dict(tilt=35.0)),
    "pitch4": ("pitch", dict(pitch=4.0)),
    "pitch9": ("pitch", dict(pitch=9.0)),
    "clear05": ("clearance", dict(clearance=0.5)),
    "clear15": ("clearance", dict(clearance=1.5)),
    "ustar015": ("speed", dict(ustar=0.15)),
    "ustar040": ("speed", dict(ustar=0.4)),
    "ustar045": ("speed", dict(ustar=0.45)),
    # the roughness cases keep the base case's wind at 10 m: u* follows the inflow's log law
    "z001": ("roughness", dict(z0=0.01, ustar=0.2524)),
    "z010": ("roughness", dict(z0=0.1, ustar=0.3778)),
    "sun400": ("irradiance", dict(irradiance=400.0)),
    "sun1000": ("irradiance", dict(irradiance=1000.0)),
    "dir30": ("direction", dict(direction=30.0)),
    "dir60": ("direction", dict(direction=60.0)),
    "reverse": ("reverse", dict(reverse=1)),
    "q000": ("heat_flux", dict(heat_flux=0.0)),
    "q005": ("heat_flux", dict(heat_flux=0.05)),
    "q020": ("heat_flux", dict(heat_flux=0.2)),
    "veg03": ("canopy", dict(canopy_height=0.3)),
    "veg06": ("canopy", dict(canopy_height=0.6)),
    # not fitted: the base case on 0.5 m and 0.25 m cells
    "fine": ("grid", dict(dx=0.5)),
    "finer": ("grid", dict(dx=0.25)),
}


def params(case):
    if case not in CASES:
        sys.exit(f"no case {case}; pv_sweep.py list names them")
    p = dict(BASE)
    p.update(CASES[case][1])
    return p


def levels():
    """The node heights: 0.1 m layers to 3 m, then each layer 1.1 times the last, to above 60 m (zlevels.txt)."""
    z = [round(0.1 * i, 10) for i in range(31)]
    dz = 0.1
    while z[-1] < 60.0:
        dz *= 1.1
        z.append(z[-1] + dz)
    return z


def geometry(p):
    """Row centres, the half width of a panel's footprint and the height of its top edge."""
    beta = math.radians(p["tilt"])
    xs = [FIRST_ROW_X + r * p["pitch"] for r in range(ROWS)]
    half = 0.5 * CHORD * math.cos(beta)
    top = p["clearance"] + CHORD * math.sin(beta)
    return xs, half, top


def panel_height(p, x, xc):
    """Height of the panel above the ground at x, for the row centred at xc; None outside its footprint."""
    beta = math.radians(p["tilt"])
    half = 0.5 * CHORD * math.cos(beta)
    s = x - xc
    if abs(s) > half:
        return None
    # the low edge faces the wind (low x) unless the case is reversed
    from_low = (half - s) if p["reverse"] else (s + half)
    return p["clearance"] + from_low * math.tan(beta)


def args(case, case_dir=None, cfl_max=8.0, max_iterations=6000):
    """The keys a case adds to inputs_base."""
    p = params(case)
    xs, _, top = geometry(p)
    azimuth = 90 if p["reverse"] else 270
    a = [
        f"mesh.zlevels_file={os.path.join(HERE, 'zlevels.txt')}",
        f"pv.tilt={p['tilt']:g}", f"pv.pitch={p['pitch']:g}", f"pv.clearance={p['clearance']:g}",
        f"pv.azimuth={azimuth}", f"pv.center={0.5 * (xs[0] + xs[-1]):.10g} 4", f"pv.sun_azimuth={azimuth}",
        "pv.theta_mode=energy_balance", f"pv.poa_irradiance={p['irradiance']:g}",
        f"bc.inflow_ustar={p['ustar']:g}", f"bc.inflow_z0={p['z0']:g}", f"bc.surface_z0={p['z0']:g}",
        f"bc.inflow_direction={p['direction']:g}",
        f"bc.surface_heat_flux={p['heat_flux']:g}", f"pv.shaded_heat_flux={SHADE_RATIO * p['heat_flux']:g}",
        "forcing.gravity=9.81",
        "io.plot_file=plt", "io.chk_file=chk", "io.turb_plot_file=turb",
    ]
    n = round(1.0 / p["dx"])
    a += [f"mesh.n_cell={160 * n} {8 * n} 72", f"mesh.max_grid_size={40 * n}",
          f"steady.cfl_max={cfl_max:g}", f"steady.max_iterations={max_iterations}"]
    if p["canopy_height"] > 0:
        d = case_dir or "."
        a += ["canopy.type=map", f"canopy.height_file={os.path.join(d, 'canopy_height.txt')}",
              f"canopy.lai_file={os.path.join(d, 'canopy_lai.txt')}", "canopy.cd=0.2"]
    return a


def write_canopy(p, case_dir):
    """Vegetation of one height and leaf area index 2 from the first row's unit cell to the last row's."""
    xs, _, _ = geometry(p)
    lo, hi = xs[0] - 0.5 * p["pitch"], xs[-1] + 0.5 * p["pitch"]
    for name, value in (("canopy_height.txt", p["canopy_height"]), ("canopy_lai.txt", 2.0)):
        with open(os.path.join(case_dir, name), "w") as f:
            f.write(f"# {name}: x y value, written by pv_sweep.py\n")
            for i in range(161):
                for j in range(9):
                    f.write(f"{i} {j} {value if lo <= i <= hi else 0.0:g}\n")


def run(a):
    names = a.cases or list(CASES)
    failed = []
    for case in names:
        p = params(case)
        d = os.path.join(a.dir, case)
        os.makedirs(d, exist_ok=True)
        done = os.path.join(d, "done")
        if os.path.exists(done) and not a.force:
            print(f"{case}: finished before, skipped")
            continue
        # nothing of an earlier run may be read as this one's
        for n in os.listdir(d):
            if n == "done" or n in ("loads.csv", "vapour.csv", "log"):
                os.remove(os.path.join(d, n))
            elif n.startswith(("plt", "turb", "chk")) and os.path.isdir(os.path.join(d, n)):
                shutil.rmtree(os.path.join(d, n))
        if p["canopy_height"] > 0:
            write_canopy(p, d)
        cmd = a.mpiexec.split() + ["-n", str(a.np), os.path.abspath(a.steer), os.path.join(HERE, "inputs_base")]
        cmd += args(case, os.path.abspath(d), a.cfl_max, a.max_iterations) + a.extra
        with open(os.path.join(d, "log"), "w") as log:
            rc = subprocess.call(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT)
        print(f"{case}: exit code {rc}", flush=True)
        if rc == 0:
            open(done, "w").close()
        else:
            failed.append(case)
    return 1 if failed else 0


def latest(prefix):
    d = os.path.dirname(prefix) or "."
    b = os.path.basename(prefix)
    found = sorted(n for n in os.listdir(d) if n.startswith(b) and n[len(b):].isdigit())
    if not found:
        sys.exit(f"no plotfile {prefix}NNNNN")
    return os.path.join(d, found[-1])


def read_log(d):
    """Iterations, the last residual norm r, and whether the flow and the vapour solve converged."""
    its, r, conv = 0, float("nan"), 0
    with open(os.path.join(d, "log")) as f:
        for line in f:
            t = line.split()
            if len(t) == 10 and t[0].isdigit() and t[2] in ("zjacobi", "lusgs"):
                its, r = int(t[0]), float(t[-1])
            if line.startswith("steer: steady after "):
                conv = 1
    if its == 0:
        sys.exit(f"{d}/log: no iteration line")
    with open(os.path.join(d, "vapour.csv"), newline="") as f:
        vconv = int(float(list(csv.DictReader(f))[0]["converged"]))
    return its, r, conv, vconv


def interp(zc, f, z):
    """f at height z, linear between cell centres."""
    for k in range(len(zc) - 1):
        if zc[k] <= z <= zc[k + 1]:
            t = (z - zc[k]) / (zc[k + 1] - zc[k])
            return f[k] + t * (f[k + 1] - f[k])
    sys.exit(f"height {z} outside the cell centres")


def unit_cell(p, row, xc, zn, f, ustar, u_ref, th_ref, qv_in):
    """Means over the unit cell of a row (1-based): the regions under, between and above, the ground and the layer.

    f[name][i][j][k] are the cell fields (u, v, w, theta, tke, qv), ustar[i][j] the ground's friction velocity.
    """
    xs, _, top = geometry(p)
    xr, pitch = xs[row - 1], p["pitch"]
    nx, ny, nz = len(xc), len(ustar[0]), len(zn) - 1
    acc = {n: [0.0, 0.0, 0.0] for n in ("under", "between", "above")}   # volume, speed, k
    layer_v = layer_th = layer_q = 0.0
    slab = [0.0, 0.0, 0.0, 0.0, 0.0]        # the panels' slab: volume, |U|, |U| u, |U| v, theta
    ust = {"under": [0.0, 0.0], "open": [0.0, 0.0]}
    vent = area = 0.0
    dx = xc[1] - xc[0]
    ktop = max(k for k in range(nz) if 0.5 * (zn[k] + zn[k + 1]) < top)   # the last layer of the air below the top edge
    for i in range(nx):
        # the share of this column inside the unit cell (a half where the cell's edge is a cell centre)
        wx = (min(xc[i] + 0.5 * dx, xr + 0.5 * pitch) - max(xc[i] - 0.5 * dx, xr - 0.5 * pitch)) / dx
        if wx <= 1e-9:
            continue
        hp = panel_height(p, xc[i], xr)
        where = "under" if hp is not None else "open"
        for j in range(ny):
            ust[where][0] += wx
            ust[where][1] += wx * ustar[i][j] ** 2
            area += wx
            # w at the top face of the last layer below the top edge: the mean of the two cells around it
            vent += wx * max(0.5 * (f["w"][i][j][ktop] + f["w"][i][j][min(ktop + 1, nz - 1)]), 0.0)
            for k in range(nz):
                z = 0.5 * (zn[k] + zn[k + 1])
                dz = wx * (zn[k + 1] - zn[k])
                if z >= 2 * top:
                    break
                s = math.hypot(f["u"][i][j][k], f["v"][i][j][k])
                if z >= top:
                    name = "above"
                elif hp is not None and z < hp:
                    name = "under"
                elif hp is None:
                    name = "between"
                else:
                    name = None                    # above a panel, below the top edge: in the layer only
                if name:
                    acc[name][0] += dz
                    acc[name][1] += dz * s
                    acc[name][2] += dz * f["tke"][i][j][k]
                if p["clearance"] <= z < top:
                    # the slab the panels stand in, from the low edge to the top edge over the whole pitch
                    s3 = math.sqrt(f["u"][i][j][k] ** 2 + f["v"][i][j][k] ** 2 + f["w"][i][j][k] ** 2)
                    slab[0] += dz
                    slab[1] += dz * s3
                    slab[2] += dz * s3 * f["u"][i][j][k]
                    slab[3] += dz * s3 * f["v"][i][j][k]
                    slab[4] += dz * f["theta"][i][j][k]
                if z < top:
                    layer_v += dz
                    layer_th += dz * f["theta"][i][j][k]
                    layer_q += dz * f["qv"][i][j][k]
    out = {}
    for n, (v, s, k) in acc.items():
        out["speed_" + n] = s / v / u_ref if v else float("nan")
        out["tke_" + n] = k / v / u_ref ** 2 if v else float("nan")
    for n, (c, s) in ust.items():
        out["ustar2_" + n] = s / c / u_ref ** 2 if c else float("nan")     # the mean of u*^2
    out["dtheta_layer"] = layer_th / layer_v - th_ref
    out["dqv_layer"] = layer_q / layer_v - qv_in
    out["vent"] = (vent / area) / u_ref          # mean upward speed through the layer's top / U_ref
    nan = float("nan")
    out["slab_speed"] = slab[1] / slab[0] / u_ref if slab[0] else nan
    out["slab_speed_un"] = slab[2] / slab[0] / u_ref ** 2 if slab[0] else nan     # the mean of |U| u
    out["slab_speed_ut"] = slab[3] / slab[0] / u_ref ** 2 if slab[0] else nan     # the mean of |U| v
    out["slab_dtheta"] = slab[4] / slab[0] - th_ref if slab[0] else nan
    return out


def coefficients(p, cells, edge, tables, u_ref, th_ref, ly, edge_table=None):
    """The table's coefficient columns from the interior unit cells, the edge cell and the interior tables' loads.

    tables: one dict per interior table with Fx, Fy, drag, lift (per unit density), theta_panel (K) and heat (W);
    edge_table: the first row's table (the *_edge load columns are NaN without it).
    """
    row = {k: sum(c[k] for c in cells) / len(cells) for k in cells[0]}
    area_t = CHORD * TABLE_LENGTH
    n = len(tables)
    drag = sum(t["drag"] for t in tables) / n / (0.5 * u_ref ** 2 * area_t)
    lift = sum(t["lift"] for t in tables) / n / (0.5 * u_ref ** 2 * area_t)
    d_t = sum(t["theta_panel"] for t in tables) / n - th_ref
    heat = sum(t["heat"] for t in tables) / n
    # fluxes per unit plan area of a unit cell
    f_shade = shaded_fraction(p)
    q_ground = p["heat_flux"] * (1 - f_shade + SHADE_RATIO * f_shade)
    e_ground = VAPOUR_FLUX * (1 - f_shade + SHADE_RATIO * f_shade)
    q_panel = heat / (RHO * CP) / (p["pitch"] * ly)
    out = {}
    for k in ("speed_under", "speed_between", "speed_above", "tke_under", "tke_between", "tke_above"):
        out[k] = row[k]
    out["cd_ground_under"] = row["ustar2_under"]
    out["cd_ground_open"] = row["ustar2_open"]
    out["cf_panel_drag"] = drag
    out["cf_panel_lift"] = lift
    out["dtheta_panel"] = d_t
    out["ch_panel"] = heat / (RHO * CP * 2 * area_t * u_ref * d_t) if d_t != 0 else float("nan")
    out["ce_layer"] = e_ground / row["dqv_layer"] / u_ref if row["dqv_layer"] != 0 else float("nan")
    out["ch_layer"] = (q_ground + q_panel) / row["dtheta_layer"] / u_ref if row["dtheta_layer"] != 0 else float("nan")
    out["ventilation"] = row["vent"]
    out["speed_under_edge"] = edge["speed_under"]
    out["cd_ground_open_edge"] = edge["ustar2_open"]
    # how far the interior rows are from a state that repeats from row to row
    out["row_change_speed_under"] = cells[-1]["speed_under"] / cells[0]["speed_under"] - 1
    out["row_change_dqv_layer"] = cells[-1]["dqv_layer"] / cells[0]["dqv_layer"] - 1
    # the panels' slab (low edge to top edge, the whole pitch) and the loads along x and y: what the porous
    # array model is made from (pv_porous_table.py)
    q_dyn = 0.5 * u_ref ** 2 * area_t
    for k in ("slab_speed", "slab_speed_un", "slab_speed_ut", "slab_dtheta"):
        out[k] = row[k]
    out["cf_panel_x"] = sum(t["Fx"] for t in tables) / n / q_dyn
    out["cf_panel_y"] = sum(t["Fy"] for t in tables) / n / q_dyn
    nan = float("nan")
    out["cf_panel_x_edge"] = edge_table["Fx"] / q_dyn if edge_table else nan
    out["cf_panel_lift_edge"] = edge_table["lift"] / q_dyn if edge_table else nan
    out["slab_speed_un_edge"] = edge["slab_speed_un"]
    return out


def logged_shade(d):
    """The shaded ground area the run's log reports (m2)."""
    with open(os.path.join(d, "log")) as fh:
        for line in fh:
            if line.startswith("steer: pv: the tables shade "):
                return float(line.split()[5])
    sys.exit(f"{d}/log: no line with the tables' shaded area")


def collect_case(case, d):
    """One row of the table: README.md defines the columns."""
    p = params(case)
    zn = levels()
    nz = len(zn) - 1
    zc = [0.5 * (zn[k + 1] + zn[k]) for k in range(nz)]
    hdr, f = erf_plotfile.read_fields(latest(os.path.join(d, "plt")), ["u", "v", "w", "theta", "tke", "qv"])
    _, g = erf_plotfile.read_fields(latest(os.path.join(d, "turb")), ["ustar"])
    nx, ny = hdr["hi"][0] - hdr["lo"][0] + 1, hdr["hi"][1] - hdr["lo"][1] + 1
    if hdr["hi"][2] - hdr["lo"][2] + 1 != nz:
        sys.exit(f"{d}: {hdr['hi'][2] + 1} layers, zlevels has {nz}")
    dx = (hdr["prob_hi"][0] - hdr["prob_lo"][0]) / nx
    ly = hdr["prob_hi"][1] - hdr["prob_lo"][1]
    xc = [hdr["prob_lo"][0] + (i + 0.5) * dx for i in range(nx)]
    ustar = [[g["ustar"][i][j][0] for j in range(ny)] for i in range(nx)]

    # the shadow this script assumes against the one the run cast
    mine, logged = ROWS * shaded_fraction(p) * p["pitch"] * ly, logged_shade(d)
    if abs(mine - logged) > 1e-4 * logged:      # the log has 9 digits; a single-precision sum has fewer
        sys.exit(f"{d}: the run shades {logged} m2 of ground, this script expects {mine}")

    def ymean(field, i, k):
        return sum(field[i][j][k] for j in range(ny)) / ny

    # the reference state: the first column of cells, at Z_REF
    u_ref = interp(zc, [math.hypot(ymean(f["u"], 0, k), ymean(f["v"], 0, k)) for k in range(nz)], Z_REF)
    th_ref = interp(zc, [ymean(f["theta"], 0, k) for k in range(nz)], Z_REF)
    cells = [unit_cell(p, r, xc, zn, f, ustar, u_ref, th_ref, QV_IN) for r in INTERIOR]
    edge = unit_cell(p, EDGE, xc, zn, f, ustar, u_ref, th_ref, QV_IN)

    with open(os.path.join(d, "loads.csv"), newline="") as fh:
        loads = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    if len(loads) != ROWS:
        sys.exit(f"{d}/loads.csv: {len(loads)} tables, expected {ROWS}")
    loads.sort(key=lambda r: r["x"])               # row 1 is the first the wind meets (the lowest x)
    tables = [loads[r - 1] for r in INTERIOR]

    its, r, conv, vconv = read_log(d)
    out = dict(case=case, parameter=CASES[case][0], tilt=p["tilt"], pitch=p["pitch"], clearance=p["clearance"],
               ustar=p["ustar"], u_ref=u_ref, z0=p["z0"], irradiance=p["irradiance"], direction=p["direction"],
               reverse=p["reverse"], heat_flux=p["heat_flux"], canopy_height=p["canopy_height"], dx=p["dx"],
               iterations=its, converged=conv, residual=r, vapour_converged=vconv)
    out.update(coefficients(p, cells, edge, tables, u_ref, th_ref, ly, loads[EDGE - 1]))
    return out


def shaded_fraction(p):
    """The shaded share of a unit cell's ground: the sun 30 degrees from the zenith, in front of the panels."""
    beta = math.radians(p["tilt"])
    tan_z = math.tan(math.radians(30.0))
    # the shadow of a point at height h lands h tan(Z) behind it, away from the sun
    low = -0.5 * CHORD * math.cos(beta) + p["clearance"] * tan_z
    high = 0.5 * CHORD * math.cos(beta) + (p["clearance"] + CHORD * math.sin(beta)) * tan_z
    return min((high - low) * TABLE_LENGTH / 8.0 / p["pitch"], 1.0)


def fmt(v):
    if isinstance(v, str):
        return v
    if isinstance(v, int):
        return str(v)
    return f"{v:.9e}"


def write_rows(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(list(rows[0].keys()))
        for r in rows:
            w.writerow([fmt(v) for v in r.values()])


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def compare(a):
    rows = [r for r in read_rows(a.csv) if r["case"] == a.case]
    if len(rows) != 1:
        sys.exit(f"{a.csv}: {len(rows)} rows for case {a.case}")
    ok = True
    for kv in a.pins:
        key, _, value = kv.partition("=")
        if key not in rows[0]:
            sys.exit(f"{a.csv}: no column {key}")
        got, want = float(rows[0][key]), float(value)
        err = abs(got - want) / max(abs(want), 1e-300)
        print(f"{a.case} {key} = {got:.9e}, expected {want:.9e}: relative error {err:.3e} (rtol {a.rtol:g})")
        ok = ok and err <= a.rtol
    return 0 if ok else 1


def same(a):
    """Every file holds the same coefficients as the first, case by case (one case with --case)."""
    files = [[r for r in read_rows(path) if not a.case or r["case"] == a.case] for path in [a.csv] + a.others]
    skip = {"case", "parameter", "iterations", "residual"}
    worst, where = -1.0, ""
    for rows, path in zip(files[1:], a.others):
        if not rows or [r["case"] for r in files[0]] != [r["case"] for r in rows]:
            sys.exit(f"{path}: not the cases of {a.csv}")
        for x, y in zip(files[0], rows):
            for k in x:
                if k in skip:
                    continue
                u, v = float(x[k]), float(y[k])
                if math.isnan(u) and math.isnan(v):
                    continue
                # a change from row to row is a difference of two near-equal means: compared as it is
                e = abs(u - v) / (1.0 if k.startswith("row_change_") else max(abs(u), abs(v), 1e-300))
                # a NaN replaces the largest so far, and nothing replaces a NaN
                if not math.isnan(worst) and (math.isnan(e) or e > worst):
                    worst, where = e, f"{x['case']} {k} ({path})"
    print(f"largest relative difference {worst:.3e} at {where or 'no column'} (rtol {a.rtol:g})")
    return 0 if worst <= a.rtol else 1


def selftest():
    """The table's arithmetic on made-up fields with closed-form means (no run needed)."""
    ok = True

    def expect(name, got, want, tol=1e-12):
        nonlocal ok
        good = abs(got - want) <= tol * max(abs(want), 1.0)
        print(f"{'ok  ' if good else 'FAIL'} {name}: {got:.12e}, exact {want:.12e}")
        ok = ok and good

    # the air's rho c_p of the panels' heat: pv.air_density's default (Source/PvArray.H) times ERF's Cp_d
    expect("rho c_p of the panels' heat", RHO * CP, 1230.5125)
    # geometry: the base case's panel, and the reversed one
    p = dict(BASE)
    beta = math.radians(25.0)
    _, half, top = geometry(p)
    expect("footprint half width", half, math.cos(beta))
    expect("top edge height", top, 0.8 + 2 * math.sin(beta))
    expect("panel height at the low edge", panel_height(p, 30 - half, 30.0), 0.8)
    expect("panel height at the centre", panel_height(p, 30.0, 30.0), 0.8 + math.sin(beta))
    expect("panel height at the high edge", panel_height(p, 30 + half, 30.0), top)
    expect("reversed: the high edge faces the wind", panel_height(dict(p, reverse=1), 30 - half, 30.0), top)
    ok = ok and panel_height(p, 30 + half + 1e-9, 30.0) is None
    # the shadow of the base case's eight tables, as the solver logs it (m2)
    expect("shaded ground of the base case", ROWS * shaded_fraction(p) * p["pitch"] * 8.0, 143.558258, 1e-8)
    expect("shaded share, flat panels", shaded_fraction(dict(p, tilt=0.0)), 2.0 * TABLE_LENGTH / 8.0 / 6.0)
    expect("shaded share is at most 1", shaded_fraction(dict(p, pitch=1.0)), 1.0)

    # flat panels 0.8 m above the ground: every region is whole cells, the means are closed forms
    p = dict(BASE, tilt=0.0)
    zn = levels()
    nx, ny, nz = 160, 2, len(zn) - 1
    xc = [i + 0.5 for i in range(nx)]
    zc = [0.5 * (zn[k] + zn[k + 1]) for k in range(nz)]
    a, b, c, d, w0, u_ref, th_ref = 0.7, 0.3, 0.05, 2.0e-4, 0.02, 4.0, 300.5
    f = {
        "u": [[[0.6 * a * z for z in zc] for _ in range(ny)] for _ in range(nx)],
        "v": [[[0.8 * a * z for z in zc] for _ in range(ny)] for _ in range(nx)],
        "w": [[[w0 if j == 0 else -w0 for _ in zc] for j in range(ny)] for _ in range(nx)],
        "theta": [[[300.0 + b * z for z in zc] for _ in range(ny)] for _ in range(nx)],
        "tke": [[[c for _ in zc] for _ in range(ny)] for _ in range(nx)],
        "qv": [[[QV_IN + d * z for z in zc] for _ in range(ny)] for _ in range(nx)],
    }
    xs, _, _ = geometry(p)
    # the ground: 0.2 under row 6's panel, 0.1 on the open ground of its unit cell, 0.3 everywhere else
    ustar = [[0.2 if abs(xc[i] - xs[5]) <= 1.0 else (0.1 if abs(xc[i] - xs[5]) < 3.0 else 0.3) for _ in range(ny)]
             for i in range(nx)]
    cell = unit_cell(p, 6, xc, zn, f, ustar, u_ref, th_ref, QV_IN)
    expect("speed under", cell["speed_under"], a * 0.4 / u_ref)
    expect("speed between", cell["speed_between"], a * 0.4 / u_ref)
    expect("speed above", cell["speed_above"], a * 1.2 / u_ref)
    expect("k under", cell["tke_under"], c / u_ref ** 2)
    expect("u*^2 under the panel", cell["ustar2_under"], (0.2 / u_ref) ** 2)
    expect("u*^2 on open ground", cell["ustar2_open"], (0.1 / u_ref) ** 2)
    expect("layer theta excess", cell["dtheta_layer"], 300.0 + 0.4 * b - th_ref)
    expect("layer vapour excess", cell["dqv_layer"], 0.4 * d)
    expect("upward flow through the layer's top (half the columns rise)", cell["vent"], 0.5 * w0 / u_ref)
    other = unit_cell(p, 1, xc, zn, f, ustar, u_ref, th_ref, QV_IN)
    expect("another row's ground (its own unit cell)", other["ustar2_under"], (0.3 / u_ref) ** 2)
    # tilted panels: the cells above a panel and below its top edge belong to no region, only to the layer
    tilted = dict(BASE)
    f["tke"] = [[[z for z in zc] for _ in range(ny)] for _ in range(nx)]
    cell_t = unit_cell(tilted, 6, xc, zn, f, ustar, u_ref, th_ref, QV_IN)
    expect("k between tilted rows (k = z: the mean height of the open columns below 1.6 m)",
           cell_t["tke_between"] * u_ref ** 2, 0.8)
    expect("layer vapour excess, tilted (every column below 1.6 m)", cell_t["dqv_layer"], 0.8 * d)
    f["tke"] = [[[c for _ in zc] for _ in range(ny)] for _ in range(nx)]
    # the slab of the tilted panels: the cells from 0.8 m to 1.6 m (centres 0.85 to 1.55), u = 0.6 a z, v = 0.8 a z,
    # w = +-w0: |U| = sqrt(a^2 z^2 + w0^2)
    zs = [0.85 + 0.1 * m for m in range(8)]
    sp = [math.sqrt((a * z) ** 2 + w0 ** 2) for z in zs]
    expect("slab speed", cell_t["slab_speed"], sum(sp) / 8 / u_ref)
    expect("slab |U| u", cell_t["slab_speed_un"], sum(s * 0.6 * a * z for s, z in zip(sp, zs)) / 8 / u_ref ** 2)
    expect("slab |U| v", cell_t["slab_speed_ut"], sum(s * 0.8 * a * z for s, z in zip(sp, zs)) / 8 / u_ref ** 2)
    expect("slab theta excess", cell_t["slab_dtheta"], 300.0 + b * 1.2 - th_ref)
    # the top edge at 1.645 m: the air below it ends at the face at 1.6 m, where w = z is 1.6
    w_keep, f["w"] = f["w"], [[[z for z in zc] for _ in range(ny)] for _ in range(nx)]
    expect("upward flow at the face that ends the layer (tilted)",
           unit_cell(tilted, 6, xc, zn, f, ustar, u_ref, th_ref, QV_IN)["vent"], 1.6 / u_ref)
    f["w"] = w_keep
    # a 9 m pitch on 1 m cells: the unit cell of row 6 is 70.5 m to 79.5 m, half a cell at each end
    wide = dict(BASE, tilt=0.0, pitch=9.0)
    sq = [[xc[i] for _ in range(ny)] for i in range(nx)]      # u* = x: the mean of u*^2 is the mean of x^2
    want = (0.5 * 70.5 ** 2 + 71.5 ** 2 + 72.5 ** 2 + 73.5 ** 2 + 76.5 ** 2 + 77.5 ** 2 + 78.5 ** 2 + 0.5 * 79.5 ** 2) / 7.0
    expect("open ground of a unit cell that ends at cell centres",
           unit_cell(wide, 6, xc, zn, f, sq, u_ref, th_ref, QV_IN)["ustar2_open"], want / u_ref ** 2)

    area = CHORD * TABLE_LENGTH
    tables = [dict(Fx=2.5, Fy=0.5, drag=3.0, lift=-1.0, theta_panel=330.5, heat=1500.0),
              dict(Fx=4.5, Fy=1.5, drag=5.0, lift=-3.0, theta_panel=340.5, heat=2500.0)]
    later = dict(cell, speed_under=1.1 * cell["speed_under"], dqv_layer=0.9 * cell["dqv_layer"])
    other = dict(other, slab_speed_un=0.25)
    co = coefficients(p, [cell, later], other, tables, u_ref, th_ref, 8.0, dict(Fx=7.0, lift=-5.0))
    fs = 2.0 * TABLE_LENGTH / 8.0 / 6.0
    expect("panel drag coefficient", co["cf_panel_drag"], 4.0 / (0.5 * u_ref ** 2 * area))
    expect("panel lift coefficient", co["cf_panel_lift"], -2.0 / (0.5 * u_ref ** 2 * area))
    expect("panel temperature excess", co["dtheta_panel"], 35.0)
    expect("panel heat coefficient", co["ch_panel"], 2000.0 / (RHO * CP * 2 * area * u_ref * 35.0))
    expect("ground drag coefficient under", co["cd_ground_under"], (0.2 / u_ref) ** 2)
    expect("layer vapour coefficient", co["ce_layer"], VAPOUR_FLUX * (1 - 0.8 * fs) / (0.95 * 0.4 * d) / u_ref)
    q = 0.1 * (1 - 0.8 * fs) + 2000.0 / (RHO * CP) / 48.0
    expect("layer heat coefficient", co["ch_layer"], q / (300.0 + 0.4 * b - th_ref) / u_ref)
    expect("panel load along x", co["cf_panel_x"], 3.5 / (0.5 * u_ref ** 2 * area))
    expect("first row's slab", co["slab_speed_un_edge"], 0.25)
    expect("panel load along y", co["cf_panel_y"], 1.0 / (0.5 * u_ref ** 2 * area))
    expect("first row's load along x", co["cf_panel_x_edge"], 7.0 / (0.5 * u_ref ** 2 * area))
    expect("first row's lift", co["cf_panel_lift_edge"], -5.0 / (0.5 * u_ref ** 2 * area))
    expect("row change of the speed under", co["row_change_speed_under"], 0.1)
    expect("row change of the vapour excess", co["row_change_dqv_layer"], -0.1)
    expect("interpolation at the reference height", interp(zc, [2 * z for z in zc], Z_REF), 2 * Z_REF)
    print("selftest", "passed" if ok else "FAILED")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    sub.add_parser("list")
    sub.add_parser("selftest")
    s = sub.add_parser("exec")
    s.add_argument("command", nargs=argparse.REMAINDER)
    s = sub.add_parser("args")
    s.add_argument("case")
    s.add_argument("--max-iterations", type=int, default=6000)
    s.add_argument("--lines", action="store_true", help="one key per line (for CMake)")
    s = sub.add_parser("run")
    s.add_argument("--steer", required=True)
    s.add_argument("--np", type=int, default=4)
    s.add_argument("--dir", default="pv_sweep_runs")
    s.add_argument("--mpiexec", default="mpiexec")
    s.add_argument("--force", action="store_true")
    s.add_argument("--cfl-max", type=float, default=8.0, help="steady.cfl_max")
    s.add_argument("--max-iterations", type=int, default=6000, help="steady.max_iterations")
    s.add_argument("--extra", action="append", default=[], help="one more key for every case (KEY=VALUE); repeatable")
    s.add_argument("cases", nargs="*")
    s = sub.add_parser("collect")
    s.add_argument("--dir", default="pv_sweep_runs")
    s.add_argument("--out", default="sweep_results.csv")
    s.add_argument("cases", nargs="*")
    s = sub.add_parser("row")
    s.add_argument("dir")
    s.add_argument("case")
    s.add_argument("--out")
    s = sub.add_parser("compare")
    s.add_argument("csv")
    s.add_argument("case")
    s.add_argument("pins", nargs="+")
    s.add_argument("--rtol", type=float, default=1e-3)
    s = sub.add_parser("same")
    s.add_argument("csv")
    s.add_argument("others", nargs="+")
    s.add_argument("--case", help="compare this case's row only")
    s.add_argument("--rtol", type=float, default=1e-6)
    a = ap.parse_args()
    if a.mode == "list":
        for case, (parameter, change) in CASES.items():
            print(f"{case:10s} {parameter:10s} {', '.join(f'{k} = {v:g}' for k, v in change.items()) or '(the base case)'}")
        return 0
    if a.mode == "selftest":
        return selftest()
    if a.mode == "exec":
        cmd = a.command[1:] if a.command[:1] == ["--"] else a.command
        with open("log", "w") as log:
            rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
        with open("log") as log:
            sys.stdout.write(log.read())
        return rc
    if a.mode == "args":
        keys = args(a.case, max_iterations=a.max_iterations)
        print("\n".join(keys) if a.lines else " ".join(f'"{x}"' if " " in x else x for x in keys))
        return 0
    if a.mode == "run":
        return run(a)
    if a.mode == "collect":
        names = a.cases or [c for c in CASES if os.path.exists(os.path.join(a.dir, c, "done"))]
        rows = [collect_case(c, os.path.join(a.dir, c)) for c in names]
        write_rows(rows, a.out)
        print(f"{a.out}: {len(rows)} cases")
        return 0
    if a.mode == "row":
        r = collect_case(a.case, a.dir)
        for k, v in r.items():
            print(f"{k:24s} {fmt(v)}")
        if a.out:
            write_rows([r], a.out)
        return 0
    if a.mode == "compare":
        return compare(a)
    return same(a)


if __name__ == "__main__":
    sys.exit(main())
