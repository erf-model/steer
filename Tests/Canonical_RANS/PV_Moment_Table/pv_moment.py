#!/usr/bin/env python3
"""The moment of a tracker table about its axis over its angle: cases, runs, results and the moment table.

    pv_moment.py list                          the cases and what each changes
    pv_moment.py args CASE [--lines]           the command-line keys of a case (after inputs_base)
    pv_moment.py run --steer EXE [--np N] [--dir D] [--mpiexec M] [--jobs J] [--force] [--max-iterations I]
                     [--extra KEY=VALUE] [CASE ...]
                                               run the cases (all without names) in D/CASE, J at a time; a case
                                               whose run finished is skipped unless --force
    pv_moment.py collect [--dir D] [--out CSV] [CASE ...]
                                               read each case's output and write moment_results.csv
    pv_moment.py rows DIR CASE [--out CSV]     one case's rows, printed (the CTests use it)
    pv_moment.py table CSV --out FILE          the moment table from the results (tools/pv_moment_table.py reads it)
    pv_moment.py check CSV FILE                exit 1 unless FILE is the one table would write
    pv_moment.py reproduce CSV FILE [--rtol R] the table read back gives every run's moment and force
    pv_moment.py checks CSV                    the speed, wind-direction and mesh cases against the 25 (or -25) degree
                                               case
    pv_moment.py same CSV CSV ... [--case C] [--skip COLUMN] [--rtol R]
                                               the files hold the same numbers as the first (the iterations and
                                               the residuals are not compared)
    pv_moment.py selftest                      the arithmetic on made-up fields with closed-form answers
    pv_moment.py exec -- COMMAND ...           run a command in this directory with its output kept in ./log

README.md defines every column. Standard library only.
"""
import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True      # no __pycache__ in the source tree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import erf_plotfile  # noqa: E402
import pv_moment_table  # noqa: E402

CHORD = 2.0          # pv.chord of inputs_base (m)
PITCH = 6.0          # pv.pitch
AXIS = 1.5           # pv.axis_height
TABLE_LENGTH = 7.8   # pv.table_length
ROWS = 8
CELLS_Y = 2          # nothing varies along the rows in the array or the inflow: two cells there
FIRST_ROW_X = 30.0   # the first row's axis (m): 30 m of open ground upstream
Z_REF = 10.0         # the reference height of U_ref (m)
INTERIOR = (5, 6, 7)  # the rows of the "interior" row class (1-based from the inflow)
FIRST = 1            # the row of the "first" row class
USTAR = 0.3
# At 45 degrees the table passes through the centres of the cells, and round-off decides which faces it closes, not the
# same ones in the two cells along the rows: 45.01 is off that tie.
ANGLES = (5, 10, 15, 20, 25, 30, 35, 45.01, 55)
# mesh -> cells per metre in x, the layer thickness to 3 m (m), the file of its node heights: the table's, one
# with thicker layers, one with both coarser, and one with finer cells
MESHES = {"table": (4, 0.05, "zlevels.txt"), "layers": (4, 0.1, "zlevels_coarse.txt"),
          "coarse": (2, 0.1, "zlevels_coarse.txt"), "fine": (8, 0.05, "zlevels.txt")}
# a run whose steady verdict is missed only by a scaled residual that stopped falling is taken as steady when its
# residual norm r stayed below R_STEADY over its last HOLD iterations
R_STEADY, HOLD = 1e-4, 1000
MAX_ITERATIONS = {"table": 6000, "layers": 6000, "coarse": 6000, "fine": 12000}

# case -> what it sets: angle (degrees, positive when the low edge meets the wind), ustar (m/s), direction (degrees)
CASES = {"p00": dict(angle=0.0)}
for _a in ANGLES:
    CASES[f"p{int(_a):02d}"] = dict(angle=float(_a))
for _a in ANGLES:
    CASES[f"m{int(_a):02d}"] = dict(angle=-float(_a))
# not in the table: the 25 degree case at two other wind speeds and two wind directions
CASES["p25_u015"] = dict(angle=25.0, ustar=0.15)
CASES["p25_u040"] = dict(angle=25.0, ustar=0.4)
CASES["p25_d30"] = dict(angle=25.0, direction=30.0)
CASES["p25_d60"] = dict(angle=25.0, direction=60.0)
# not in the table: 25 degrees, front and back, on the other meshes
for _m in ("coarse", "layers", "fine"):
    CASES[f"p25_{_m}"] = dict(angle=25.0, mesh=_m)
    CASES[f"m25_{_m}"] = dict(angle=-25.0, mesh=_m)

FIELDS = ["case", "angle", "ustar", "direction", "row", "iterations", "converged", "residual", "residual_max",
          "width", "u_ref", "un2", "fx", "fy", "fz", "moment", "cm", "cx", "cz", "cm_ref", "xcp"]


def params(case):
    if case not in CASES:
        sys.exit(f"no case {case}; pv_moment.py list names them")
    p = dict(angle=0.0, ustar=USTAR, direction=0.0, mesh="table")
    p.update(CASES[case])
    return p


def in_table(case):
    p = params(case)
    return p["ustar"] == USTAR and p["direction"] == 0.0 and p["mesh"] == "table"


def levels(mesh="table"):
    """The node heights of a mesh: even layers to 3 m, then each layer 1.1 times the last, to above 60 m."""
    dz = MESHES[mesh][1]
    z = [round(dz * i, 10) for i in range(round(3.0 / dz) + 1)]
    while z[-1] < 60.0:
        dz *= 1.1
        z.append(z[-1] + dz)
    return z


def args(case, max_iterations=None):
    """The keys a case adds to inputs_base."""
    p = params(case)
    n, _, zfile = MESHES[p["mesh"]]
    keys = [f"mesh.n_cell={160 * n} {CELLS_Y} {len(levels(p['mesh'])) - 1}", f"mesh.max_grid_size={40 * n}",
            f"mesh.zlevels_file={os.path.join(HERE, zfile)}", f"pv.tracker_angle={p['angle']:g}",
            f"bc.inflow_ustar={p['ustar']:g}", f"bc.inflow_direction={p['direction']:g}",
            f"steady.max_iterations={max_iterations or MAX_ITERATIONS[p['mesh']]}", "io.plot_file=plt", "io.chk_file=chk"]
    if p["mesh"] == "fine":
        keys.append("solver.poisson_max_iter=2000")     # the first iterations' pressure solve needs over 200
    return keys


def run_one(a, case):
    d = os.path.join(a.dir, case)
    os.makedirs(d, exist_ok=True)
    # nothing of an earlier run may be read as this one's
    for n in os.listdir(d):
        if n in ("done", "loads.csv", "wind.csv", "log"):
            os.remove(os.path.join(d, n))
        elif n.startswith(("plt", "chk")) and os.path.isdir(os.path.join(d, n)):
            shutil.rmtree(os.path.join(d, n))
    cmd = a.mpiexec.split() + ["-n", str(a.np), os.path.abspath(a.steer), os.path.join(HERE, "inputs_base")]
    cmd += args(case, a.max_iterations) + a.extra
    log = open(os.path.join(d, "log"), "w")
    try:
        return subprocess.Popen(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT), log
    except OSError as e:
        log.close()
        sys.exit(f"{case}: cannot start {cmd[0]} ({e.strerror})")


def run(a):
    names = list(dict.fromkeys(a.cases or list(CASES)))      # a case named twice runs once
    todo = []
    for case in names:
        params(case)
        if os.path.exists(os.path.join(a.dir, case, "done")) and not a.force:
            print(f"{case}: finished before, skipped")
        else:
            todo.append(case)
    failed, active = [], {}
    try:
        while todo or active:
            while todo and len(active) < a.jobs:
                case = todo.pop(0)
                active[case] = run_one(a, case)
            for case, (proc, log) in list(active.items()):
                try:
                    rc = proc.wait(timeout=1.0)
                except subprocess.TimeoutExpired:
                    continue
                log.close()
                del active[case]
                print(f"{case}: exit code {rc}", flush=True)
                if rc == 0:
                    open(os.path.join(a.dir, case, "done"), "w").close()
                else:
                    failed.append(case)
    finally:
        # stopped part-way (an interrupt, a launcher that is not found): no run is left behind
        for proc, log in active.values():
            proc.terminate()
            proc.wait()
            log.close()
    return 1 if failed else 0


def latest(prefix):
    d = os.path.dirname(prefix) or "."
    b = os.path.basename(prefix)
    found = sorted(n for n in os.listdir(d) if n.startswith(b) and n[len(b):].isdigit())
    if not found:
        sys.exit(f"no plotfile {prefix}NNNNN")
    return os.path.join(d, found[-1])


def read_log(d):
    """Iterations, the last residual norm r, its largest printed value over the last HOLD iterations (infinite when the
    log is shorter or holds a NaN there), and whether the solver called the run steady."""
    its, r, conv, history = 0, float("nan"), 0, []
    with open(os.path.join(d, "log")) as f:
        for line in f:
            t = line.split()
            if len(t) == 10 and t[0].isdigit() and t[2] in ("zjacobi", "lusgs"):
                its, r = int(t[0]), float(t[-1])
                history.append((its, r))
            if line.startswith("steer: steady after "):
                conv = 1
    if its == 0:
        sys.exit(f"{d}/log: no iteration line")
    last = [x for i, x in history if i > its - HOLD]
    # a log that does not reach back HOLD iterations (a short or a restarted run) shows nothing held
    whole = any(i <= its - HOLD for i, _ in history) and not any(math.isnan(x) for x in last)
    return its, r, max(last) if whole else float("inf"), conv


def steady(row):
    """Whether a case's run stands in the table: the solver's verdict, or r below R_STEADY over the last HOLD
    iterations."""
    return bool(row["converged"]) or row["residual_max"] < R_STEADY


def blocked_width(angle, mesh="table"):
    """The width along x (m) of the horizontal faces a table closes: a face is closed when the table cuts the line
    between the centres of the cells above and below it, so the width is a whole number of cells. Every row's axis is on a
    cell face. The table's own width is CHORD cos(angle)."""
    dx = 1.0 / MESHES[mesh][0]
    half = 0.5 * CHORD * math.cos(math.radians(angle))
    return 2 * dx * sum(1 for i in range(round(CHORD / dx)) if (i + 0.5) * dx <= half)


def interp(zc, f, z):
    """f at height z, linear between cell centres."""
    for k in range(len(zc) - 1):
        if zc[k] <= z <= zc[k + 1]:
            t = (z - zc[k]) / (zc[k + 1] - zc[k])
            return f[k] + t * (f[k + 1] - f[k])
    sys.exit(f"height {z} outside the cell centres")


def check_width(d, case):
    """Exit unless the solver's count of closed horizontal faces is blocked_width's, with no closed face along the
    rows (one is a tie of the table's plane with the cells' centres, decided by round-off)."""
    p = params(case)
    with open(os.path.join(d, "log")) as fh:
        counts = [line.split("blocked faces x, y, z:")[1].split() for line in fh if "blocked faces x, y, z:" in line]
    want = round(ROWS * CELLS_Y * blocked_width(p["angle"], p["mesh"]) * MESHES[p["mesh"]][0])
    if not counts or [int(n) for n in counts[0][1:]] != [0, want]:
        sys.exit(f"{d}/log: closed faces along y and z {counts[0][1:] if counts else 'not given'}, expected 0 {want}")


def read_tables(path, column):
    """A per-table CSV of the solver (pv.force_file, pv.table_wind_file), the first row of tables first."""
    with open(path, newline="") as fh:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    if len(rows) != ROWS or column not in rows[0]:
        sys.exit(f"{path}: not {ROWS} tables with a column {column}")
    rows.sort(key=lambda r: r["x"])               # row 1 is the first the wind meets (the lowest x)
    for row in range(1, ROWS + 1):
        if abs(rows[row - 1]["x"] - (FIRST_ROW_X + (row - 1) * PITCH)) > 1e-6:
            sys.exit(f"{path}: row {row} is at x = {rows[row - 1]['x']}")
    return rows


def coefficients(angle, load, un2, u_ref):
    """One row's columns from its table's load (per unit density, as pv.force_file writes it)."""
    # pv.force_file's moment is positive by the right hand along the row axis a; a larger angle turns the table
    # about -a (the panel's normal moves from the vertical towards its facing direction f, and z x f = -a)
    moment = -load["moment"]
    q = 0.5 * un2 * CHORD * TABLE_LENGTH
    beta = math.radians(angle)
    normal = load["Fx"] * math.sin(beta) - load["Fz"] * math.cos(beta)   # the force along -n, onto the upper face
    return dict(fx=load["Fx"], fy=load["Fy"], fz=load["Fz"], moment=moment,
                cm=moment / (q * CHORD), cx=load["Fx"] / q, cz=load["Fz"] / q,
                cm_ref=moment / (0.5 * u_ref ** 2 * CHORD ** 2 * TABLE_LENGTH),
                xcp=moment / (normal * CHORD) if normal != 0 else float("nan"))


def collect_case(case, d):
    """A case's rows of the results: one per row of tables, the first the wind meets first."""
    p = params(case)
    zn = levels(p["mesh"])
    nz = len(zn) - 1
    zc = [0.5 * (zn[k + 1] + zn[k]) for k in range(nz)]
    hdr, f = erf_plotfile.read_fields(latest(os.path.join(d, "plt")), ["u", "v", "w"])
    nx, ny = hdr["hi"][0] - hdr["lo"][0] + 1, hdr["hi"][1] - hdr["lo"][1] + 1
    if hdr["hi"][2] - hdr["lo"][2] + 1 != nz:
        sys.exit(f"{d}: {hdr['hi'][2] + 1} layers, zlevels has {nz}")
    dx = (hdr["prob_hi"][0] - hdr["prob_lo"][0]) / nx
    xc = [hdr["prob_lo"][0] + (i + 0.5) * dx for i in range(nx)]

    def ymean(field, k):
        return sum(field[0][j][k] for j in range(ny)) / ny

    # the reference speed: the first column of cells, at Z_REF
    u_ref = interp(zc, [math.hypot(ymean(f["u"], k), ymean(f["v"], k)) for k in range(nz)], Z_REF)
    loads = read_tables(os.path.join(d, "loads.csv"), "moment")
    # the slab's wind as the solver writes it, so that a farm run's file goes with this table unchanged
    wind = read_tables(os.path.join(d, "wind.csv"), "un2")
    its, r, held, conv = read_log(d)
    check_width(d, case)
    out = []
    for row in range(1, ROWS + 1):
        un2 = wind[row - 1]["un2"]
        o = dict(case=case, angle=p["angle"], ustar=p["ustar"], direction=p["direction"], row=row, iterations=its,
                 converged=conv, residual=r, residual_max=held, width=blocked_width(p["angle"], p["mesh"]),
                 u_ref=u_ref, un2=un2)
        o.update(coefficients(p["angle"], loads[row - 1], un2, u_ref))
        out.append(o)
    return out


def fmt(v):
    if isinstance(v, str):
        return v
    if isinstance(v, int):
        return str(v)
    return f"{v:.9e}"


def write_rows(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(FIELDS)
        for r in rows:
            w.writerow([fmt(r[k]) for k in FIELDS])


def read_rows(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or list(rows[0].keys()) != FIELDS:
        sys.exit(f"{path}: not a results file of pv_moment.py")
    out = []
    for r in rows:
        o = {k: (r[k] if k == "case" else float(r[k])) for k in FIELDS}
        for k in ("row", "iterations", "converged"):
            o[k] = int(o[k])
        out.append(o)
    return out


def table_points(rows):
    """Row class -> [(angle, cm, cx, cz, width, un2 / u_ref^2)] from the steady cases (steady()) of the table, ascending in angle, and the excluded
    ranges [(lo, hi, why)].

    A range is excluded where no steady run stands behind a line between two angles: between the neighbours of a
    case that did not reach one. Ranges that meet are one range, and the angles inside it are left out. A case of the
    table that is not in the results at all is refused before (complete()).
    """
    out = {"first": [], "interior": []}
    unsteady = []
    cases = []
    for r in rows:
        if r["case"] not in cases:
            cases.append(r["case"])
    for case in cases:
        mine = {r["row"]: r for r in rows if r["case"] == case}
        if case not in CASES or not in_table(case):
            continue
        if sorted(mine) != list(range(1, ROWS + 1)):
            sys.exit(f"case {case}: rows {sorted(mine)}, expected 1 to {ROWS}")
        angle = mine[FIRST]["angle"]
        if not all(steady(r) for r in mine.values()):
            unsteady.append(angle)
            continue

        def run(rows):          # the closed width, the same at every row, and the slab wind on the inflow's
            return mine[rows[0]]["width"], sum(mine[r]["un2"] / mine[r]["u_ref"] ** 2 for r in rows) / len(rows)

        out["first"].append((angle,) + tuple(mine[FIRST][k] for k in ("cm", "cx", "cz")) + run((FIRST,)))
        out["interior"].append((angle,) + tuple(sum(mine[r][k] for r in INTERIOR) / len(INTERIOR)
                                                for k in ("cm", "cx", "cz")) + run(INTERIOR))
    for pts in out.values():
        pts.sort()
    angles = [p[0] for p in out["first"]]
    gaps = []
    for u in unsteady:
        below, above = [a for a in angles if a < u], [a for a in angles if a > u]
        if below and above:
            gaps.append((max(below), min(above), f"the run at {u:g} degrees did not reach a steady state"))
    gaps.sort()
    merged = []
    for lo, hi, why in gaps:
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]), merged[-1][2] + "; " + why)
        else:
            merged.append((lo, hi, why))
    keep = [a for a in angles if not any(lo < a < hi for lo, hi, _ in merged)]
    # an excluded range at an end of the table leaves that end no line: the angle and the range are left out
    while merged and len(keep) > 1 and (merged[0][0] == keep[0] or merged[-1][1] == keep[-1]):
        if merged[0][0] == keep[0]:
            keep, merged = keep[1:], merged[1:]
        else:
            keep, merged = keep[:-1], merged[:-1]
    for name in out:
        out[name] = [p for p in out[name] if p[0] in keep]
    if len(out["first"]) < 2:
        sys.exit("fewer than two steady cases for the table")
    return out, merged


def complete(rows):
    """The rows, or exit when a case of the table has none: the reader would interpolate across its angle."""
    missing = [c for c in CASES if in_table(c) and c not in {r["case"] for r in rows}]
    if missing:
        sys.exit(f"no results of the table's {', '.join(missing)}")
    return rows


def table_text(rows):
    pts, gaps = table_points(rows)
    t = ["# The moment table of a tracker table (Tests/Canonical_RANS/PV_Moment_Table/README.md), written by",
         "# pv_moment.py table from moment_results.csv; tools/pv_moment_table.py reads it.",
         "#   M   = 1/2 rho UN2 CHORD^2 TABLE_LENGTH C_M   (N m, positive towards a larger angle)",
         "#   F_x = 1/2 rho UN2 CHORD   TABLE_LENGTH C_X   (N, along the rows' horizontal normal)",
         "#   F_z = 1/2 rho UN2 CHORD   TABLE_LENGTH C_Z   (N, upwards)",
         "# UN2: the mean of |U| u_n over the slab the table stands in (low edge to top edge, at least 0.1 chords up",
         "# from the low edge; its own pitch), as un2 of pv.table_wind_file.",
         "# ANGLE (degrees) is positive when the low edge meets the wind.",
         "# WIDTH: the strip of cells the table closed in the run (m). UN2_RATIO: the run's UN2 over the square of its",
         "# inflow's speed at 10 m (the interior rows: the mean). The loads do not use them; tools/pv_torsion.py does.",
         "# geometry CHORD PITCH AXIS_HEIGHT TABLE_LENGTH (m)",
         f"geometry {CHORD:g} {PITCH:g} {AXIS:g} {TABLE_LENGTH:g}"]
    for lo, hi, why in gaps:
        t += [f"# no steady run stands between these two angles: {why}", f"excluded {lo:.10g} {hi:.10g}"]
    for name in ("first", "interior"):
        what = f"row {FIRST}" if name == "first" else f"the mean of rows {', '.join(str(r) for r in INTERIOR)}"
        t += [f"# {what} of {ROWS}", f"row {name}", "# ANGLE C_M C_X C_Z WIDTH UN2_RATIO"]
        t += [f"{p[0]:.10g} {p[1]:.9e} {p[2]:.9e} {p[3]:.9e} {p[4]:g} {p[5]:.9e}" for p in pts[name]]
    return "\n".join(t) + "\n"


def worse(e, worst):
    """Whether a difference replaces the largest so far: a NaN does, and nothing replaces a NaN."""
    return not math.isnan(worst) and (math.isnan(e) or e > worst)


def reproduce(a):
    """Every steady case of the table: its moment and force from the table read back against the run's."""
    rows = read_rows(a.csv)
    try:
        table = pv_moment_table.load(a.file)
        kept = [p[0] for p in table_points(rows)[0]["first"]]
        worst, where, count = -1.0, "", 0
        for case in dict.fromkeys(r["case"] for r in rows):
            mine = {r["row"]: r for r in rows if r["case"] == case}
            angle = mine[FIRST]["angle"]
            if case not in CASES or not in_table(case) or angle not in kept:
                continue
            # the first row: the run's own moment and force (per unit density) from its own UN2
            got = table.loads("first", angle, mine[FIRST]["un2"], rho=1.0)
            pairs = [("first moment", got["moment"], mine[FIRST]["moment"]), ("first F_x", got["fx"], mine[FIRST]["fx"]),
                     ("first F_z", got["fz"], mine[FIRST]["fz"])]
            # the interior rows: the mean of their coefficients
            cm, cx, cz, _ = table.coefficients("interior", angle)
            for k, v in (("cm", cm), ("cx", cx), ("cz", cz)):
                pairs.append((f"interior {k}", v, sum(mine[r][k] for r in INTERIOR) / len(INTERIOR)))
            for name, g, w in pairs:
                e = abs(g - w) / max(abs(w), 1e-300)
                count += 1
                if worse(e, worst):
                    worst, where = e, f"{case} {name}"
    except pv_moment_table.TableError as e:
        sys.exit(str(e))
    if count == 0:
        sys.exit(f"{a.csv}: no steady case of the table")
    print(f"{count} numbers; largest relative difference {worst:.3e} at {where or 'no number'} (rtol {a.rtol:g})")
    return 0 if worst <= a.rtol else 1


def checks(a):
    """The cases outside the table against the 25 (or -25) degree case: do the coefficients hold at another speed,
    for an oblique wind and on other cells?"""
    rows = read_rows(a.csv)

    def klass(case):
        mine = {r["row"]: r for r in rows if r["case"] == case}
        if not mine:
            return None
        first = {k: mine[FIRST][k] for k in ("cm", "cx", "cz")}
        inner = {k: sum(mine[r][k] for r in INTERIOR) / len(INTERIOR) for k in ("cm", "cx", "cz")}
        return first, inner, all(steady(r) for r in mine.values())

    base = klass("p25")
    if base is None:
        sys.exit(f"{a.csv}: no case p25")
    print("case       steady  row class   C_M        C_X        C_Z       C_M/base  C_X/base  C_Z/base")
    back = klass("m25")
    for case in ("p25", "p25_u015", "p25_u040", "p25_d30", "p25_d60", "p25_coarse", "p25_layers", "p25_fine",
                 "m25", "m25_coarse", "m25_layers", "m25_fine"):
        got = klass(case)
        if got is None:
            continue
        ref = back if case.startswith("m") else base
        for name, v, b in (("first", got[0], ref[0]), ("interior", got[1], ref[1])):
            print(f"{case:10s} {got[2]:6d}  {name:9s} {v['cm']:10.4f} {v['cx']:10.4f} {v['cz']:10.4f} "
                  f"{v['cm'] / b['cm']:9.3f} {v['cx'] / b['cx']:9.3f} {v['cz'] / b['cz']:9.3f}")
    return 0


def same(a):
    files = [read_rows(path) for path in [a.csv] + a.others]
    if a.case:
        files = [[r for r in rows if r["case"] == a.case] for rows in files]
    skip = {"case", "iterations", "residual", "residual_max"} | set(a.skip)
    worst, where = -1.0, ""
    for rows, path in zip(files[1:], a.others):
        if not rows or [(r["case"], r["row"]) for r in files[0]] != [(r["case"], r["row"]) for r in rows]:
            sys.exit(f"{path}: not the cases and rows of {a.csv}")
        for x, y in zip(files[0], rows):
            for k in FIELDS:
                if k in skip:
                    continue
                u, v = x[k], y[k]
                if math.isnan(u) and math.isnan(v):
                    continue
                # fy is zero but for round-off when the wind is along x: compared against the force along x
                scale = max(abs(x["fx"]), abs(y["fx"]), 1e-300) if k == "fy" else max(abs(u), abs(v), 1e-300)
                e = abs(u - v) / scale
                if worse(e, worst):
                    worst, where = e, f"{x['case']} row {x['row']} {k} ({path})"
    print(f"largest relative difference {worst:.3e} at {where or 'no column'} (rtol {a.rtol:g})")
    return 0 if worst <= a.rtol else 1


def selftest_collect(expect):
    """A made-up run folder: every row's columns come from its own table, the wind from the solver's file, the
    reference speed from the first column of cells at Z_REF, and a count of closed faces that is not the case's is
    refused."""
    zn = levels()
    nz, nx = len(zn) - 1, 4
    zc = [0.5 * (zn[k + 1] + zn[k]) for k in range(nz)]
    # u = 3 z / 5 and v = 4 z / 5 in the first column of cells, zero elsewhere: the speed at Z_REF is Z_REF
    fields = {n: [[[f * z if i == 0 else 0.0 for z in zc] for _ in range(CELLS_Y)] for i in range(nx)]
              for n, f in (("u", 0.6), ("v", 0.8), ("w", 0.0))}
    hdr = dict(lo=[0, 0, 0], hi=[nx - 1, CELLS_Y - 1, nz - 1], prob_lo=[0.0, 0.0, 0.0], prob_hi=[160.0, 8.0, float(nz)])
    keep = erf_plotfile.read_fields
    try:
        erf_plotfile.read_fields = lambda path, names: (hdr, fields)
        with tempfile.TemporaryDirectory() as d:
            os.mkdir(os.path.join(d, "plt00010"))
            for name, head, value in (("loads.csv", "x,Fx,Fy,Fz,moment", "{r},0,-{r},-{r}.5"),
                                      ("wind.csv", "x,speed,un2", "9,{r}.25")):
                with open(os.path.join(d, name), "w") as fh:
                    fh.write(head + "\n" + "".join(f"{FIRST_ROW_X + (r - 1) * PITCH}," + value.format(r=r) + "\n"
                                                   for r in range(1, ROWS + 1)))

            def log(faces):
                with open(os.path.join(d, "log"), "w") as fh:
                    fh.write(f"steer: pv panels: 8 tables; blocked faces x, y, z: 1 {faces}\n"
                             "  10  8.0  zjacobi  1e-4  1e-4  1e-4  1e-4  1e-4  1e-4  1e-3\n")

            log("0 96")                # 8 rows of 2 x 6 faces: 1.5 m of 0.25 m cells
            got = collect_case("p30", d)
            for r in (1, 6):
                expect(f"made-up run, row {r}: un2", got[r - 1]["un2"], r + 0.25)
                expect(f"made-up run, row {r}: F_x", got[r - 1]["fx"], r)
                expect(f"made-up run, row {r}: moment", got[r - 1]["moment"], r + 0.5)
                expect(f"made-up run, row {r}: closed width", got[r - 1]["width"], 1.5)
                expect(f"made-up run, row {r}: the reference speed", got[r - 1]["u_ref"], 10.0)
            good = True
            for faces in ("0 128", "48 96"):
                log(faces)
                try:
                    collect_case("p30", d)
                    good = False
                except SystemExit:
                    pass
    finally:
        erf_plotfile.read_fields = keep
    print(f"{'ok  ' if good else 'FAIL'} a run whose closed faces are not the case's is refused")
    return good


def selftest():
    """The arithmetic on made-up fields with closed-form answers (no run needed)."""
    ok = True

    def expect(name, got, want, tol=1e-12):
        nonlocal ok
        good = abs(got - want) <= tol * max(abs(want), 1.0)
        print(f"{'ok  ' if good else 'FAIL'} {name}: {got:.12e}, exact {want:.12e}")
        ok = ok and good

    zn = levels()
    zc = [0.5 * (zn[k] + zn[k + 1]) for k in range(len(zn) - 1)]
    # the files of node heights are the levels of their meshes
    for mesh, (_, _, zfile) in MESHES.items():
        with open(os.path.join(HERE, zfile)) as fh:
            z = [float(line) for line in fh if not line.startswith("#")]
        want = levels(mesh)
        expect(f"{zfile}: the number of heights", len(z), len(want))
        expect(f"{zfile}: the largest difference in height", max(abs(x - y) for x, y in zip(z, want)), 0.0, 1e-7)
    # the solver's per-table files: the tables in any order, row 1 the one the wind meets first
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "wind.csv")
        with open(path, "w") as fh:
            fh.write("table,x,y,un2\n")
            for row in (3, 1, 2, 8, 7, 6, 5, 4):
                fh.write(f"{9 - row},{FIRST_ROW_X + (row - 1) * PITCH},4,{row}.5\n")
        got = read_tables(path, "un2")
        for row in (1, 8):
            expect(f"the slab wind of row {row}", got[row - 1]["un2"], row + 0.5)

        def refused(text, column):
            with open(path, "w") as fh:
                fh.write(text)
            try:
                read_tables(path, column)
            except SystemExit:
                return True
            return False

        lines = [f"{r},{FIRST_ROW_X + r * PITCH},4,1\n" for r in range(ROWS)]
        good = (refused("table,x,y,un2\n" + "".join(lines[1:]), "un2")
                and refused("table,x,y,un2\n" + "".join(lines) + "8,78,4,1\n", "un2")
                and refused("table,x,y,un2\n" + "".join(lines), "moment")
                and refused("table,x,y,un2\n" + "".join(lines).replace("30.0,", "30.01,"), "un2"))
        print(f"{'ok  ' if good else 'FAIL'} a missing table, one too many, a missing column and a table elsewhere are refused")
        ok = ok and good

    # a force P along -n on the upper face, a distance d from the axis towards the edge at low x (the low edge of
    # a positive angle, the high edge of a negative one), table at angle b
    for b in (25.0, -25.0):
        beta = math.radians(b)
        P, d = 3.0, 0.2
        Fx, Fz = P * math.sin(beta), -P * math.cos(beta)
        # the point is (-d cos b, -d sin b) from the axis;
        # the moment about +y (the row axis a at azimuth 270) is r_z F_x - r_x F_z
        rx, rz = -d * math.cos(beta), -d * math.sin(beta)
        load = dict(Fx=Fx, Fy=0.0, Fz=Fz, moment=rz * Fx - rx * Fz)
        c = coefficients(b, load, 4.0, 5.0)
        expect(f"moment towards a larger angle, {b:g} degrees", c["moment"], P * d)
        expect(f"centre of pressure, {b:g} degrees", c["xcp"], d / CHORD)
        expect(f"C_M, {b:g} degrees", c["cm"], P * d / (0.5 * 4.0 * CHORD ** 2 * TABLE_LENGTH))
        expect(f"C_X, {b:g} degrees", c["cx"], Fx / (0.5 * 4.0 * CHORD * TABLE_LENGTH))
        expect(f"C_Z, {b:g} degrees", c["cz"], Fz / (0.5 * 4.0 * CHORD * TABLE_LENGTH))
        expect(f"C_M by the reference speed, {b:g} degrees", c["cm_ref"], P * d / (0.5 * 25.0 * CHORD ** 2 * TABLE_LENGTH))
    expect("interpolation at the reference height", interp(zc, [2 * z for z in zc], Z_REF), 2 * Z_REF)

    # the table from made-up results: the first row's own numbers, the mean of the interior rows, the excluded gap,
    # and a case that is not steady or not of the table left out
    rows = []
    for case, conv in (("p00", 0), ("p05", 1), ("p10", 1), ("m05", 1), ("m15", 1), ("p15", 0), ("p25_u015", 1), ("p25_fine", 1),
                       ("p25_d30", 1)):
        ang = params(case)["angle"]
        for row in range(1, ROWS + 1):
            r = dict.fromkeys(FIELDS, 0.0)
            r.update(case=case, angle=ang, ustar=params(case)["ustar"], direction=0.0, row=row, iterations=10,
                     converged=conv, residual_max=1.0, un2=2.0 + row, u_ref=4.0,
                     width=blocked_width(ang), cm=0.01 * ang + row + 1 / 3, cx=0.1 * row, cz=-0.2 * row)
            r["moment"] = 0.5 * r["un2"] * CHORD ** 2 * TABLE_LENGTH * r["cm"]
            r["fx"] = 0.5 * r["un2"] * CHORD * TABLE_LENGTH * r["cx"]
            r["fz"] = 0.5 * r["un2"] * CHORD * TABLE_LENGTH * r["cz"]
            rows.append(r)
    pts, gaps = table_points(rows)
    ok = ok and [p[0] for p in pts["first"]] == [-15.0, -5.0, 5.0, 10.0]
    print(f"{'ok  ' if [p[0] for p in pts['first']] == [-15.0, -5.0, 5.0, 10.0] else 'FAIL'} the table's angles: "
          f"{[p[0] for p in pts['first']]}")
    expect("first row's C_M at 10 degrees", pts["first"][3][1], 0.1 + 1 + 1 / 3)
    expect("interior C_M at 10 degrees (rows 5 to 7)", pts["interior"][3][1], 0.1 + 6 + 1 / 3)
    expect("interior C_X", pts["interior"][0][2], 0.6)
    expect("interior C_Z", pts["interior"][0][3], -1.2)
    table = pv_moment_table.parse(table_text(rows), "selftest")
    ok = ok and table.excluded == [(-5.0, 5.0)]
    print(f"{'ok  ' if table.excluded == [(-5.0, 5.0)] else 'FAIL'} the excluded range: {table.excluded}")
    with open(os.path.join(HERE, "inputs_base")) as fh:
        deck = dict(line.split("=", 1) for line in (x.split("#")[0].strip().replace(" ", "") for x in fh) if "=" in line)
    for name, got in (("chord", table.chord), ("pitch", table.pitch), ("axis_height", table.axis_height),
                      ("table_length", table.length)):
        expect(f"the table's {name}, as the deck's", got, float(deck[f"pv.{name}"]))
    got = table.loads("first", 10.0, 3.0, rho=1.0)
    expect("the table read back: the first row's moment", got["moment"], rows[16]["moment"], 1e-9)
    expect("the table read back: the first row's F_x", got["fx"], rows[16]["fx"], 1e-9)
    expect("the table read back: interior C_M between 5 and 10 degrees", table.coefficients("interior", 7.5)[0],
           0.075 + 6 + 1 / 3, 1e-9)
    expect("the table read back: the closed width at 10 degrees", table.runs["first"][3][0], 2.0)
    expect("the table read back: the first row's slab wind on the inflow's speed", table.runs["first"][3][1], 3.0 / 16)
    expect("the table read back: the interior rows' slab wind on the inflow's speed", table.runs["interior"][3][1], 8.0 / 16)
    # a case that is not steady between two steady ones: its neighbours' gap is excluded; where that gap meets the
    # flat table's, the two are one range and the angle between them is left out
    more = [dict(r) for r in rows]
    for case, conv in (("p20", 1), ("p25", 1), ("m10", 0), ("m20", 1)):
        for row in range(1, ROWS + 1):
            r = dict.fromkeys(FIELDS, 0.0)
            r.update(case=case, angle=params(case)["angle"], ustar=USTAR, row=row, converged=conv, residual_max=1.0, un2=1.0,
                     u_ref=1.0, width=1.0, cm=1.0)
            more.append(r)
    pts, gaps = table_points(more)
    want = [-20.0, -15.0, 5.0, 10.0, 20.0, 25.0]
    good = [p[0] for p in pts["interior"]] == want and [g[:2] for g in gaps] == [(-15.0, 5.0), (10.0, 20.0)]
    print(f"{'ok  ' if good else 'FAIL'} angles {[p[0] for p in pts['interior']]} and excluded ranges "
          f"{[g[:2] for g in gaps]} with unsteady cases at -10 and 15 degrees")
    ok = ok and good
    table = pv_moment_table.parse(table_text(more), "selftest")
    good = table.excluded == [(-15.0, 5.0), (10.0, 20.0)]
    print(f"{'ok  ' if good else 'FAIL'} the excluded ranges read back: {table.excluded}")
    ok = ok and good
    # the flat table's run steady: a point of the table, and nothing is excluded about it
    pts, gaps = table_points([dict(r, converged=1) if r["case"] == "p00" else r for r in rows])
    good = [p[0] for p in pts["first"]] == [-15.0, -5.0, 0.0, 5.0, 10.0] and gaps == []
    print(f"{'ok  ' if good else 'FAIL'} a flat table's steady run: {[p[0] for p in pts['first']]}, excluded {gaps}")
    ok = ok and good
    # results without a case of the table are refused, and with all of them (whatever else is missing) are not
    full = [dict(case=c) for c in CASES if in_table(c)]
    good = complete(full) == full
    try:
        complete(full[:-1])
        good = False
    except SystemExit as e:
        good = good and full[-1]["case"] in str(e)
    print(f"{'ok  ' if good else 'FAIL'} results without a case of the table are refused")
    ok = ok and good
    # an excluded range at an end of the table: the lone angle beyond it and the range are left out
    lone = [r for r in more if r["case"] not in ("m15", "m20")]            # negative side: m05 steady, m10 not
    pts, gaps = table_points(lone)
    good = [p[0] for p in pts["first"]] == [5.0, 10.0, 20.0, 25.0] and [g[:2] for g in gaps] == [(10.0, 20.0)]
    print(f"{'ok  ' if good else 'FAIL'} a lone angle at the table's end left out: {[p[0] for p in pts['first']]}, "
          f"{[g[:2] for g in gaps]}")
    ok = ok and good
    pv_moment_table.parse(table_text(lone), "selftest")
    # and at the other end: steady to 10 and at 25 degrees, 15 and 20 not
    high = [dict(r, converged=0) if r["case"] == "p20" else r for r in more]
    pts, gaps = table_points(high)
    good = [p[0] for p in pts["first"]] == [-20.0, -15.0, 5.0, 10.0] and [g[:2] for g in gaps] == [(-15.0, 5.0)]
    print(f"{'ok  ' if good else 'FAIL'} a lone angle at the high end left out: {[p[0] for p in pts['first']]}")
    ok = ok and good
    # the run's log: the last iteration line's count and residual norm (its last column), and the steady verdict
    with tempfile.TemporaryDirectory() as d:
        line = "  {:5d}  8.000e+00  zjacobi      1.0e-04  2.0e-07  3.0e-03  4.0e-04  5.0e-05  6.0e-06  {:.3e}\n"
        with open(os.path.join(d, "log"), "w") as fh:
            fh.write("steer: start\n" + line.format(10, 0.5) + line.format(20, 0.25))
        good = read_log(d) == (20, 0.25, float("inf"), 0)
        with open(os.path.join(d, "log"), "a") as fh:
            fh.write(line.format(30, 9.5e-5) + "steer: steady after 30 iterations (30 over the run)\n")
        good = good and read_log(d) == (30, 9.5e-5, float("inf"), 1)
        with open(os.path.join(d, "log"), "w") as fh:
            fh.write(line.format(40, 0.5) + "steer: not steady after 40 iterations\n")
        good = good and read_log(d) == (40, 0.5, float("inf"), 0)
        # the largest residual norm of the last HOLD iterations, the one before them not counted
        with open(os.path.join(d, "log"), "w") as fh:
            fh.write(line.format(500, 0.5) + line.format(510, 7e-5) + line.format(1000, 3e-5) + line.format(1500, 2e-5))
        good = good and read_log(d) == (1500, 2e-5, 7e-5, 0)
        # nothing is held in a log that starts less than HOLD iterations before its end, or with a NaN in them
        for its in ((5991, 6000), (100, 1500, 1510)):
            with open(os.path.join(d, "log"), "w") as fh:
                fh.write("".join(line.format(i, float("nan") if i == 1500 else 2e-5) for i in its))
            good = good and read_log(d)[2] == float("inf")
    print(f"{'ok  ' if good else 'FAIL'} the log's iterations, residuals and steady verdict")
    ok = ok and good
    # a run is steady by the solver's verdict or by its held residual norm
    good = [steady(dict(converged=c, residual_max=x)) for c, x in ((1, float("inf")), (0, 9e-5), (0, 1.1e-4))] == [
        True, True, False]
    print(f"{'ok  ' if good else 'FAIL'} steady by the verdict or by the residual norm held below {R_STEADY:g}")
    ok = ok and good
    # the keys that depend on the mesh and the sign of the angle
    want = {"p25": ("640 2 109", "160", "zlevels.txt", "25", "6000"),
            "m25_layers": ("640 2 72", "160", "zlevels_coarse.txt", "-25", "6000"),
            "m25_coarse": ("320 2 72", "80", "zlevels_coarse.txt", "-25", "6000"),
            "p25_fine": ("1280 2 109", "320", "zlevels.txt", "25", "12000")}
    good = True
    for case, (cells, box, zfile, angle, most) in want.items():
        keys = dict(k.split("=", 1) for k in args(case))
        got = (keys["mesh.n_cell"], keys["mesh.max_grid_size"], os.path.basename(keys["mesh.zlevels_file"]),
               keys["pv.tracker_angle"], keys["steady.max_iterations"])
        good = good and got == (cells, box, zfile, angle, most) and (
            keys.get("solver.poisson_max_iter") == ("2000" if case == "p25_fine" else None))
    print(f"{'ok  ' if good else 'FAIL'} the keys of a case on each mesh")
    ok = ok and good
    ok = selftest_collect(expect) and ok
    # the closed width: the cell centres within half of 2 cos(angle) of the axis
    for mesh, angle, want in (("table", 0, 2.0), ("table", 25, 2.0), ("table", -30, 1.5), ("table", 45, 1.5),
                              ("table", 55, 1.0), ("coarse", 45, 1.0), ("fine", 25, 1.75)):
        expect(f"closed width at {angle:g} degrees, mesh {mesh}", blocked_width(angle, mesh), want)
    # the largest difference: a NaN replaces any number and is not replaced
    nan = float("nan")
    good = (worse(0.5, 0.1) and not worse(0.1, 0.5) and worse(nan, 0.5) and not worse(0.7, nan)
            and not worse(nan, nan) and worse(0.0, -1.0))
    print(f"{'ok  ' if good else 'FAIL'} a NaN difference is kept as the largest")
    ok = ok and good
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
    s.add_argument("--max-iterations", type=int)
    s.add_argument("--lines", action="store_true", help="one key per line (for CMake)")
    s = sub.add_parser("run")
    s.add_argument("--steer", required=True)
    s.add_argument("--np", type=int, default=4)
    s.add_argument("--jobs", type=int, default=1, help="runs at the same time")
    s.add_argument("--dir", default="pv_moment_runs")
    s.add_argument("--mpiexec", default="mpiexec")
    s.add_argument("--force", action="store_true")
    s.add_argument("--max-iterations", type=int, help="steady.max_iterations")
    s.add_argument("--extra", action="append", default=[], help="one more key for every case (KEY=VALUE); repeatable")
    s.add_argument("cases", nargs="*")
    s = sub.add_parser("collect")
    s.add_argument("--dir", default="pv_moment_runs")
    s.add_argument("--out", default="moment_results.csv")
    s.add_argument("cases", nargs="*")
    s = sub.add_parser("rows")
    s.add_argument("dir")
    s.add_argument("case")
    s.add_argument("--out")
    s = sub.add_parser("table")
    s.add_argument("csv")
    s.add_argument("--out", required=True)
    s = sub.add_parser("check")
    s.add_argument("csv")
    s.add_argument("file")
    s = sub.add_parser("reproduce")
    s.add_argument("csv")
    s.add_argument("file")
    s.add_argument("--rtol", type=float, default=1e-8)
    s = sub.add_parser("checks")
    s.add_argument("csv")
    s = sub.add_parser("same")
    s.add_argument("csv")
    s.add_argument("others", nargs="+")
    s.add_argument("--case", help="compare this case's rows only")
    s.add_argument("--skip", action="append", default=[], choices=FIELDS, help="a column left out; repeatable")
    s.add_argument("--rtol", type=float, default=1e-6)
    a = ap.parse_args()
    if a.mode == "list":
        for case in CASES:
            p = params(case)
            print(f"{case:10s} angle {p['angle']:5g}  u* {p['ustar']:5g}  direction {p['direction']:3g}  mesh {p['mesh']:6s}  "
                  f"{'in the table' if in_table(case) else 'a check, not in the table'}")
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
        keys = args(a.case, a.max_iterations)
        print("\n".join(keys) if a.lines else " ".join(keys))
        return 0
    if a.mode == "run":
        return run(a)
    if a.mode == "collect":
        names = a.cases or [c for c in CASES if os.path.exists(os.path.join(a.dir, c, "done"))]
        rows = [r for c in names for r in collect_case(c, os.path.join(a.dir, c))]
        write_rows(rows, a.out)
        print(f"{a.out}: {len(names)} cases")
        left = [c for c in CASES if c not in names]
        if left:
            print(f"not collected: {', '.join(left)}")
        return 0
    if a.mode == "rows":
        rows = collect_case(a.case, a.dir)
        for r in rows:
            print(" ".join(f"{k}={fmt(r[k])}" for k in FIELDS))
        if a.out:
            write_rows(rows, a.out)
        return 0
    if a.mode == "table":
        with open(a.out, "w", newline="\n") as fh:
            fh.write(table_text(complete(read_rows(a.csv))))
        print(f"{a.out}: written")
        return 0
    if a.mode == "check":
        want = table_text(complete(read_rows(a.csv)))
        with open(a.file) as fh:
            got = fh.read()
        if got != want:
            print(f"{a.file} is not the table of {a.csv}: run pv_moment.py table {a.csv} --out {a.file}")
            return 1
        print(f"{a.file} is the table of {a.csv}")
        return 0
    if a.mode == "reproduce":
        return reproduce(a)
    if a.mode == "checks":
        return checks(a)
    return same(a)


if __name__ == "__main__":
    sys.exit(main())
