#!/usr/bin/env python3
"""Three rows of resolved PV tables that turn under their own wind load, against the torsion tool.

    pv_patch.py list                           the cases
    pv_patch.py args CASE --layout file|rows [--max-iterations I]
                                               the keys added to inputs_patch, one a line (the CTests use it)
    pv_patch.py tables CASE --out FILE         the pv.file of a case's first run
    pv_patch.py run --steer EXE [--np N] [--jobs J] [--dir D] [--mpiexec M] [--mpiexec-flag=F] [--max-iterations I] [--max-steps S]
                    [--force] [--extra KEY=VALUE] [CASE ...]
                                               the loop of each case (all without names) in D/CASE, J at a time; a run
                                               that finished before is not repeated unless --force
    pv_patch.py at CASE A1 A2 A3 --steer EXE [the options of run but --jobs, --max-steps]
                                               one run of a case with the rows at the angles A1 A2 A3 (degrees), in
                                               D/CASE_at_A1_A2_A3: the loads and the angles they give
    pv_patch.py turned DIR DIR                 exit 1 unless the first folder's tables close other faces than the second's,
                                               each at its own angle's, and every row's moment differs by 5 %
    pv_patch.py collect [--dir D] --out CSV [CASE ...]
                                               every step of every loop as patch_results.csv
    pv_patch.py compare CSV                    the loops against tools/pv_torsion.py (needs numpy); exit 1 unless every
                                               loop ends as known (converged; u040 in a cycle, which gets no verdict)
                                               and the first row of the others but stiff is within the tolerances;
                                               u030_from20 against the tool's answer for u030
    pv_patch.py stiff CSV [--rtol R]           exit 1 unless the last run of the case stiff has the first one's loads
    pv_patch.py layouts DIR DIR [--rtol R]     exit 1 unless a run with the args of --layout rows (the first folder) has
                                               the loads and winds of one with pv.file
    pv_patch.py same CSV CSV [--rtol R]        exit 1 unless the last steps of the second file's cases have the first's numbers
    pv_patch.py selftest                       the loop on made-up moments with closed-form answers

One step: run the solver with every table at its angle, then theta = theta_0 + rho M / K with the load M the solver
gives each table. The loop ends after at least two runs, when no table's angle would change by more than ANGLE_TOL and
the next angles close the same faces. README.md defines the columns. Standard library only, but for compare.
"""
import argparse
import concurrent.futures
import csv
import hashlib
import math
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import threading

sys.dont_write_bytecode = True      # no __pycache__ in the source tree

HERE = os.path.dirname(os.path.abspath(__file__))
MOMENT = os.path.join(HERE, "..", "PV_Moment_Table")
sys.path.insert(0, MOMENT)
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import pv_moment as pm  # noqa: E402  (the table's geometry, the solver's log, the steady rule)

ROWS = 3
AZIMUTH = 270.0
Y = 4.0
RHO = 1.225             # kg/m3
COMMANDED = 10.0        # degrees
ANGLE_TOL = 0.05        # degrees
LARGEST = 55.0          # degrees: the ends of the moment table
MAX_STEPS = 10
MAX_ITERATIONS = 6000
# case -> the inflow's friction velocity (m/s) and the stiffness of a table (N m/rad), made up
CASES = {"u030": (0.3, 350.0), "u035": (0.35, 350.0), "u040": (0.4, 350.0),
         "stiff": (0.3, 1.0e9), "u030_from20": (0.3, 350.0)}
# the angle of the first run (degrees), COMMANDED for the others: does the loop end at the same angles from above?
START = {"u030_from20": 20.0}
# How a loop is known to end, "converged" for the others. Found by the run, not foreseen: the first row's load falls where
# the closed faces change at 18.97 degrees, and the loop goes round (README.md). u035 was added after that.
ENDS = {"u040": "cycle"}
# Set before the first run of the loop: the largest relative difference of the first row's twist from the torsion
# tool's, by moment curve. turning holds the moments of runs on these cells; the default curve is scaled to the panel's
# own width, which takes 6 to 10 % off the moment between 14 and 19 degrees.
TOLERANCE = {"turning": 0.15, "own_width_turning": 0.25}

WIND = ("speed", "direction", "k", "un2", "k_slab")
FIELDS = ["case", "step", "row", "ustar", "stiffness", "angle", "next_angle", "moment", *WIND, "faces_moved", "closed_x", "closed_z",
          "iterations", "run_converged", "residual", "residual_max", "loop_status"]


def row_x(row):
    return pm.FIRST_ROW_X + (row - 1) * pm.PITCH


def clearance(angle):
    """The low edge's height of a table that turns about the middle of its chord."""
    return pm.AXIS - 0.5 * pm.CHORD * abs(math.sin(math.radians(angle)))


def tables_text(angles):
    """pv.file: the first row the wind meets first."""
    t = "# x y azimuth tilt length chord clearance\n"
    for row, angle in enumerate(angles, 1):
        t += f"{row_x(row)!r} {Y!r} {AZIMUTH!r} {angle!r} {pm.TABLE_LENGTH!r} {pm.CHORD!r} {clearance(angle)!r}\n"
    return t


def args(case, layout, max_iterations=None):
    ustar, _ = parameters(case)
    keys = [f"mesh.zlevels_file={os.path.normpath(os.path.join(MOMENT, 'zlevels.txt'))}", f"bc.inflow_ustar={ustar:g}",
            f"steady.max_iterations={max_iterations or MAX_ITERATIONS}", "io.plot_file=plt", "io.chk_file=chk"]
    if layout == "file":
        return keys + ["pv.layout=file", "pv.file=tables.txt"]
    return keys + ["pv.layout=rows", "pv.mount=tracker", f"pv.rows={ROWS}", f"pv.chord={pm.CHORD:g}",
                   f"pv.axis_height={pm.AXIS:g}", f"pv.azimuth={AZIMUTH:g}", f"pv.tracker_angle={COMMANDED:g}",
                   f"pv.center={0.5 * (row_x(1) + row_x(ROWS)):g} {Y:g}", "pv.tables=1",
                   f"pv.table_length={pm.TABLE_LENGTH:g}"]


def parameters(case):
    if case not in CASES:
        sys.exit(f"no case {case}; the cases are {', '.join(CASES)}")
    return CASES[case]


# --- the loop ------------------------------------------------------------------------------------------------------
def closed_set(angle):
    """The faces a table closes (docs/pv_arrays.rst, Blocked faces) at one place along the rows: ("x" or "z", i, k), the
    cell i, k below or before the face counted from the axis, which stands on a cell's corner."""
    dx, dz = 1.0 / pm.MESHES["table"][0], pm.MESHES["table"][1]
    slope, half = math.tan(math.radians(angle)), 0.5 * pm.CHORD * math.cos(math.radians(angle))
    nx, nz = round(pm.CHORD / dx), round(pm.CHORD / dz)

    def above(i, k):
        return (k + 0.5) * dz - slope * (i + 0.5) * dx >= 0
    out = set()
    for i in range(-nx, nx):
        for k in range(-nz, nz):
            if abs((i + 0.5) * dx) <= half and above(i, k) != above(i, k + 1):
                out.add(("z", i, k))
            if slope and abs((k + 0.5) * dz / slope) <= half and above(i, k) != above(i + 1, k):
                out.add(("x", i, k))
    return out


def run_loop(solve, stiffness, max_steps=MAX_STEPS, tell=lambda text: None, start=COMMANDED):
    """The steps [(angles, moments, next angles)] and how the loop ended. solve(step, angles) gives the moment of each
    table (N m, positive towards a larger angle). At least two runs, so that the last one is at turned tables."""
    angles, steps = [start] * ROWS, []
    while True:
        moments = solve(len(steps), angles)
        after = [COMMANDED + math.degrees(m / stiffness) for m in moments]
        steps.append((angles, moments, after))
        change = max(abs(b - a) for a, b in zip(angles, after))
        tell(f"step {len(steps) - 1}: angles {' '.join(f'{a:.3f}' for a in angles)}, "
             f"moments {' '.join(f'{m:.3f}' for m in moments)} N m, largest change next {change:.4f} degrees")
        if not all(abs(b) <= LARGEST for b in after):       # a NaN too
            return steps, "left_range"
        # the load can jump where the closed faces change, so the next angle has to close the same ones
        if len(steps) > 1 and change <= ANGLE_TOL and all(closed_set(a) == closed_set(b) for a, b in zip(angles, after)):
            return steps, "converged"
        # the closed faces change in steps with the angle: the loop can go round between two sets of them
        if any(max(abs(b - a) for a, b in zip(old, after)) <= 0.1 * ANGLE_TOL for old, _, _ in steps[:-1]):
            return steps, "cycle"
        if len(steps) == max_steps:
            return steps, "not_converged"
        angles = after


def step_dir(d, case, step):
    return os.path.join(d, case, f"step{step:02d}")


def read_csv(path, column):
    with open(path, newline="") as fh:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    if len(rows) != ROWS or column not in rows[0]:
        sys.exit(f"{path}: not {ROWS} tables with a column {column}")
    for row, r in enumerate(rows, 1):
        if abs(r["x"] - row_x(row)) > 1e-6:
            sys.exit(f"{path}: table {row} is at x = {r['x']}, not {row_x(row)}")
    return rows


def moments_of(d):
    """N m, positive towards a larger angle: the other sign than pv.force_file's (pv_moment.py, coefficients)."""
    return [-RHO * r["moment"] for r in read_csv(os.path.join(d, "loads.csv"), "moment")]


class Runs:
    """The solver runs under way: stop() ends them and lets no other start."""

    def __init__(self):
        self.lock, self.active, self.stopped = threading.Lock(), set(), False

    def call(self, cmd, cwd, log):
        with self.lock:
            if self.stopped:
                raise RuntimeError("stopped")
            proc = subprocess.Popen(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT)
            self.active.add(proc)
        rc = proc.wait()
        with self.lock:
            self.active.discard(proc)
        return rc

    def stop(self):
        with self.lock:
            self.stopped = True
            for proc in self.active:
                proc.terminate()


RUNS = Runs()


def solver(a, case, folder=None):
    def solve(step, angles):
        d = folder or step_dir(a.dir, case, step)
        os.makedirs(d, exist_ok=True)
        cmd = [a.mpiexec] + a.mpiexec_flag + ["-n", str(a.np), os.path.abspath(a.steer), os.path.join(HERE, "inputs_patch")]
        cmd += args(case, "file", a.max_iterations) + a.extra
        # a finished run of the same executable, deck, tables, keys and ranks is taken as it is, so an interrupted loop goes on
        exe, inputs = os.stat(a.steer), hashlib.sha256()
        for path in (os.path.join(HERE, "inputs_patch"), os.path.join(MOMENT, "zlevels.txt")):
            with open(path, "rb") as fh:
                inputs.update(fh.read())
        stamp = tables_text(angles) + " ".join(args(case, "file", a.max_iterations) + a.extra) + \
            f"\n{exe.st_size} {exe.st_mtime_ns} {inputs.hexdigest()} {a.np}\n"
        done = os.path.join(d, "done")
        if os.path.exists(done):
            with open(done) as fh:
                if fh.read() == stamp and not a.force:
                    return moments_of(d)
            os.remove(done)
        for name in os.listdir(d):                  # nothing of an earlier run is read as this one's
            path = os.path.join(d, name)
            if name in ("loads.csv", "wind.csv", "log"):
                os.remove(path)
            elif name.startswith(("plt", "chk")) and os.path.isdir(path):
                shutil.rmtree(path)
        with open(os.path.join(d, "tables.txt"), "w") as fh:
            fh.write(tables_text(angles))
        with open(os.path.join(d, "log"), "w") as log:
            rc = RUNS.call(cmd, d, log)
        if rc != 0:
            raise RuntimeError(f"{case} step {step}: exit code {rc}, see {d}/log")
        m = moments_of(d)
        with open(done, "w") as fh:
            fh.write(stamp)
        return m
    return solve


def check_launch(a):
    fixed = {k.split("=")[0] for case in CASES for k in args(case, "file")} | {"pv.force_file", "pv.table_wind_file"}
    for key in a.extra:
        if "=" not in key or key.split("=")[0].strip() in fixed:
            sys.exit(f"--extra {key}: must be KEY=VALUE with a key the loop does not set ({', '.join(sorted(fixed))})")
    found = shutil.which(a.mpiexec)
    if found is None or not os.path.isfile(a.steer):
        sys.exit(f"--mpiexec {a.mpiexec}: not found" if found is None else f"--steer {a.steer}: no such file")
    a.mpiexec = os.path.abspath(found)          # the runs start in their own folders


def at(a):
    ustar, stiffness = parameters(a.case)
    if not all(abs(t) <= LARGEST for t in a.angles):
        sys.exit(f"the angles must be within {LARGEST:g} degrees of 0 (got {a.angles})")
    check_launch(a)
    folder = os.path.join(a.dir, "_at_".join([a.case, "_".join(f"{t:g}" for t in a.angles)]))
    signal.signal(signal.SIGTERM, signal.default_int_handler)
    try:
        moments = solver(a, a.case, folder)(0, a.angles)
    except RuntimeError as e:
        sys.exit(str(e))
    except KeyboardInterrupt:
        RUNS.stop()
        raise
    given = [COMMANDED + math.degrees(m / stiffness) for m in moments]
    print(f"{a.case} at {' '.join(f'{t:g}' for t in a.angles)}: moments {' '.join(f'{m:.3f}' for m in moments)} N m, "
          f"next angles {' '.join(f'{t:.3f}' for t in given)}, faces that change "
          f"{' '.join(str(len(closed_set(t) ^ closed_set(b))) for t, b in zip(a.angles, given))}")
    return 0


def run(a):
    names = list(dict.fromkeys(a.cases or CASES))
    for case in names:
        parameters(case)
    check_launch(a)

    def one(case):
        ended = os.path.join(a.dir, case, "status")
        if os.path.exists(ended):
            os.remove(ended)
        try:
            steps, status = run_loop(solver(a, case), CASES[case][1], a.max_steps,
                                     lambda text: print(f"{case} {text}", flush=True), START.get(case, COMMANDED))
        except (RuntimeError, OSError, SystemExit) as e:
            print(f"{case}: {e}", flush=True)
            return False
        with open(ended, "w") as fh:
            fh.write(f"{status} {len(steps)}\n")
        print(f"{case}: {status} after {len(steps)} runs", flush=True)
        return status == ENDS.get(case, "converged")

    with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
        signal.signal(signal.SIGTERM, signal.default_int_handler)
        try:
            return 0 if all([f.result() for f in [pool.submit(one, case) for case in names]]) else 1
        except KeyboardInterrupt:
            RUNS.stop()                         # the pool then waits for the loops to end
            raise


# --- the results ---------------------------------------------------------------------------------------------------
def closed_faces(d):
    with open(os.path.join(d, "log")) as fh:
        for line in fh:
            if "blocked faces x, y, z:" in line:
                x, y, z = (int(n) for n in line.split("blocked faces x, y, z:")[1].split()[:3])
                if y != 0:
                    sys.exit(f"{d}/log: {y} closed faces along the rows: a tie of a table with the cells' centres")
                return x, z
    sys.exit(f"{d}/log: no count of blocked faces")


def collect(a):
    rows = []
    for case in list(dict.fromkeys(a.cases or CASES)):
        ustar, stiffness = parameters(case)
        ended = os.path.join(a.dir, case, "status")
        if not os.path.exists(ended):
            sys.exit(f"{ended}: missing: the case {case} has no finished loop")
        with open(ended) as fh:
            status, count = fh.read().split()
        for step in range(int(count)):
            d = step_dir(a.dir, case, step)
            with open(os.path.join(d, "tables.txt")) as fh:
                angles = [float(line.split()[3]) for line in fh if not line.startswith("#")]
            wind, moments = read_csv(os.path.join(d, "wind.csv"), "un2"), moments_of(d)
            its, r, held, conv = pm.read_log(d)
            cx, cz = closed_faces(d)
            sets = [closed_set(t) for t in angles]
            if [cx, cz] != [pm.CELLS_Y * sum(f[0] == c for q in sets for f in q) for c in "xz"]:
                sys.exit(f"{d}/log: closed faces {cx} along x, {cz} along z: not those of closed_set")
            for i in range(ROWS):
                rows.append(dict(case=case, step=step, row=i + 1, ustar=ustar, stiffness=stiffness, angle=angles[i],
                                 next_angle=COMMANDED + math.degrees(moments[i] / stiffness), moment=moments[i],
                                 faces_moved=len(sets[i] ^ closed_set(COMMANDED)),
                                 closed_x=cx, closed_z=cz, iterations=its, run_converged=conv, residual=r, residual_max=held,
                                 loop_status=status, **{k: wind[i][k] for k in WIND}))
        if status == "converged" and not all(abs(r["next_angle"] - r["angle"]) <= ANGLE_TOL for r in rows[-ROWS:]):
            sys.exit(f"{case}: the last run's angles still change by more than {ANGLE_TOL} degrees: not the runs of the "
                     f"loop that converged")
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(FIELDS)
        w.writerows([[f"{r[k]:.10g}" if isinstance(r[k], float) else r[k] for k in FIELDS] for r in rows])
    return 0


WHOLE = ("step", "row", "faces_moved", "closed_x", "closed_z", "iterations", "run_converged")


def read_results(path):
    """case -> its steps, each the list of its rows."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or list(rows[0]) != FIELDS:
        sys.exit(f"{path}: not a results file of pv_patch.py")
    out = {}
    for r in rows:
        o = {k: v if k in ("case", "loop_status") else int(v) if k in WHOLE else float(v) for k, v in r.items()}
        steps = out.setdefault(o["case"], [])
        if o["row"] == 1:
            steps.append([])
        if not steps or o["step"] != len(steps) - 1 or o["row"] != len(steps[-1]) + 1:
            sys.exit(f"{path}: case {o['case']}: step {o['step']} row {o['row']} is out of order")
        steps[-1].append(o)
    if any(len(s) != ROWS for steps in out.values() for s in steps):
        sys.exit(f"{path}: a step without {ROWS} rows")
    return out


def steady(r):
    """The moment table's rule for a run (pv_moment.py, steady)."""
    return pm.steady(dict(converged=r["run_converged"], residual_max=r["residual_max"]))


def model(first, curve):
    """The torsion tool's rows for the tables of a loop's first run."""
    import pv_torsion
    import pv_moment_table
    with tempfile.TemporaryDirectory() as d:
        wind = os.path.join(d, "wind.csv")
        with open(wind, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(pv_torsion.WIND_HEADER)
            w.writerows([[r["row"], row_x(r["row"]), Y] + [repr(r[k]) for k in WIND] for r in first])
        # the inertia, the damping and the arm do not enter the static answer
        a = pv_torsion.parser().parse_args(
            [wind, os.path.join(MOMENT, "moment_table.txt"), "--out", os.path.join(d, "out.csv"), "--geometry",
             repr(pm.CHORD), repr(pm.PITCH), repr(pm.AXIS), repr(pm.TABLE_LENGTH), "--azimuth", repr(AZIMUTH),
             "--angle", repr(COMMANDED), "--inertia", "60", "--stiffness", repr(first[0]["stiffness"]),
             "--damping-ratio", "0", "--arm", "0", "--air-density", repr(RHO), "--moment-curve", curve])
        pv_torsion.check(a)
        return pv_torsion.solve(a, pv_torsion.read_wind(wind), pv_moment_table.load(a.moment_table))


def cycle(steps):
    """The runs a loop that ended in a cycle goes round: from the one at the last run's next angles (the rule of run_loop)."""
    end = [r["next_angle"] for r in steps[-1]]
    for n in range(len(steps) - 2, -1, -1):
        if max(abs(r["angle"] - e) for r, e in zip(steps[n], end)) <= 0.1 * ANGLE_TOL:
            return steps[n:]
    sys.exit(f"{steps[0][0]['case']}: marked as a cycle, but no earlier run is at the last run's next angles")


def compare(a):
    results, ok = read_results(a.csv), True
    if not set(CASES) <= set(results):
        sys.exit(f"{a.csv}: no case {', '.join(c for c in CASES if c not in results)}")
    for case, steps in results.items():
        first, last = steps[0], steps[-1]
        status = last[0]["loop_status"]
        flow = all(steady(r) for s in steps for r in s)
        ok = ok and status == ENDS.get(case, "converged") and flow
        print(f"{case}: u* {first[0]['ustar']:g} m/s, K {first[0]['stiffness']:g} N m/rad: {status} after {len(steps)} runs, "
              f"every run steady: {'yes' if flow else 'NO'}")
        if case in START:
            other = results[case.split("_")[0]][-1]
            print(f"  from {START[case]:g} degrees: twists " + ", ".join(f"{r['angle'] - COMMANDED:.3f}" for r in last) +
                  ", against those from the commanded angle by " +
                  ", ".join(f"{r['angle'] - o['angle']:+.3f}" for r, o in zip(last, other)) + " degrees")
            first = results[case.split("_")[0]][0]      # the tool's answer is the one for the commanded angle
        if first[0]["stiffness"] >= 1e6:
            continue
        got = {curve: model(first, curve) for curve in TOLERANCE}
        if status == "cycle":
            print("  no answer, so no verdict. The runs the loop goes round: row, twists, moments | "
                  "twist, moment by " + ", ".join(got))
            for i in range(ROWS):
                print(f"  {i + 1:3d} " + " ".join(f"{s[i]['angle'] - COMMANDED:7.3f}" for s in cycle(steps)) + "  "
                      + " ".join(f"{s[i]['moment']:7.3f}" for s in cycle(steps)) + " | "
                      + ", ".join(f"{rows[i]['twist']:.3f} {rows[i]['moment']:.3f}" for rows in got.values()))
            continue
        # the moment table's at the commanded angle: a table too stiff to turn
        m0 = {curve: model([dict(f, stiffness=1e9) for f in first], curve)[0]["moment"] for curve in TOLERANCE}
        felt = []
        print("  row  twist   moment   un2 first  last   last/first | " +
              " | ".join(f"{c}: twist  ratio  moment  ratio" for c in got))
        for i in range(ROWS):
            f, r = first[i], last[i]
            twist = r["angle"] - COMMANDED
            text = f"  {i + 1:3d} {twist:6.3f} {r['moment']:8.3f} {f['un2']:9.4f} {r['un2']:8.4f} {r['un2'] / f['un2']:8.3f}   "
            for curve, rows in got.items():
                m = rows[i]
                still = math.degrees(f["moment"] / f["stiffness"])
                if i == 0:
                    felt.append(f"{curve} {m['twist'] - math.degrees(m0[curve] / f['stiffness']):.3f}")
                text += f"| {m['twist']:8.3f} {m['twist'] / twist:6.3f} {m['moment']:8.3f} {m['moment'] / r['moment']:6.3f} "
                if i == 0:
                    good = abs(m["twist"] / twist - 1) <= TOLERANCE[curve]      # False for a NaN
                    ok = ok and good
                    text += f"({'within' if good else 'OUTSIDE'} {TOLERANCE[curve]:g}) "
            print(text)
            if i == 0:
                print(f"      first run's moment {f['moment']:.3f} N m, by the moment table "
                      + ", ".join(f"{c} {m:.3f}" for c, m in m0.items()) + f"; twist beyond the first run's moment over K: "
                      f"{twist - still:.3f} degrees, " + ", ".join(felt))
    return 0 if ok else 1


def difference(name, x, y, rtol):
    e = abs(x - y) / max(abs(x), abs(y), 1e-300)
    good = e <= rtol
    if not good:
        print(f"{name}: {x:.10g} against {y:.10g}, relative difference {e:.3e}")
    return good


def stiff(a):
    steps = read_results(a.csv).get("stiff")
    if not steps or len(steps) < 2 or steps[-1][0]["loop_status"] != "converged":
        sys.exit(f"{a.csv}: no converged loop of the case stiff with two runs")
    ok = all([difference(f"row {f['row']} {k}", f[k], r[k], a.rtol)
              for f, r in zip(steps[0], steps[-1]) for k in ("moment", "un2", "angle")])
    print(f"stiff: the loads, the slab wind and the angles of runs 1 and {len(steps)} "
          f"{'agree' if ok else 'DIFFER'} (rtol {a.rtol:g})")
    return 0 if ok else 1


def turned(a):
    ok, seen = True, []
    for d in (a.turned, a.other):
        with open(os.path.join(d, "tables.txt")) as fh:
            angles = [float(line.split()[3]) for line in fh if not line.startswith("#")]
        sets, faces = [closed_set(t) for t in angles], closed_faces(d)
        if list(faces) != [pm.CELLS_Y * sum(f[0] == c for q in sets for f in q) for c in "xz"]:
            print(f"{d}: closed faces {faces}: not those of the angles {angles}")
            ok = False
        seen.append((sets, moments_of(d)))
    for row, (p, q, x, y) in enumerate(zip(seen[0][0], seen[1][0], seen[0][1], seen[1][1]), 1):
        apart = abs(x - y) / max(abs(x), abs(y), 1e-300)
        print(f"row {row}: {len(p ^ q)} other closed faces, moments {x:.3f} and {y:.3f} N m")
        ok = ok and p != q and apart >= 0.05
    print("the turned tables " + ("have other loads" if ok else "FAIL"))
    return 0 if ok else 1


def layouts(a):
    """The solver numbers the tables of pv.layout = rows from the lee row, pv.file from the first: put together by x."""
    ok = True
    for name, columns in (("loads.csv", ("Fx", "Fz", "moment")), ("wind.csv", ("un2", "k_slab"))):
        both = []
        for d in (a.rows, a.file):
            with open(os.path.join(d, name), newline="") as fh:
                both.append(sorted(csv.DictReader(fh), key=lambda r: float(r["x"])))
        if [len(b) for b in both] != [ROWS, ROWS]:
            sys.exit(f"{name}: not {ROWS} tables in both folders")
        for row, (p, q) in enumerate(zip(*both), 1):
            ok &= all([difference(f"row {row} {k}", float(p[k]), float(q[k]), a.rtol) for k in ("x",) + columns])
    print(f"the two layouts {'agree' if ok else 'DIFFER'} (rtol {a.rtol:g})")
    return 0 if ok else 1


def same(a):
    x, y = read_results(a.csv), read_results(a.other)
    if not set(y) <= set(x):
        sys.exit(f"{a.other}: a case that is not in {a.csv}")
    ok = True
    for case in y:
        for p, q in zip(x[case][-1], y[case][-1]):
            ok &= all([difference(f"{case} row {p['row']} {k}", p[k], q[k], a.rtol) for k in ("angle", "moment", "un2")])
    print(f"{', '.join(y)}: the last runs {'agree' if ok else 'DIFFER'} (rtol {a.rtol:g})")
    return 0 if ok else 1


# --- the self-test -------------------------------------------------------------------------------------------------
def selftest(_):
    bad = []

    def expect(what, got, want, tol=1e-12):
        good = got == want if isinstance(want, str) else abs(got - want) <= tol * max(1.0, abs(want))
        print(f"{'ok  ' if good else 'FAIL'} {what}: {got} (expected {want})")
        if not good:
            bad.append(what)

    # a moment linear in the angle, its own at each row: twist M0 / (K - M')
    K, m0, slope = 100.0, (10.0, 5.0, -4.0), (30.0, -20.0, 0.0)

    def linear(_, angles):
        return [m + s * math.radians(t - COMMANDED) for m, s, t in zip(m0, slope, angles)]
    steps, status = run_loop(linear, K)
    expect("linear moment: status", status, "converged")
    for i in range(ROWS):
        want = math.degrees(m0[i] / (K - slope[i]))
        # a change of at most ANGLE_TOL left leaves an error of at most ANGLE_TOL / (1 - M' / K)
        expect(f"linear moment, row {i + 1}: twist", steps[-1][0][i] - COMMANDED, want,
               ANGLE_TOL / (1 - slope[i] / K) / abs(want))
    # 12.98 and 13.02 degrees close different faces, 13.02 and 13.06 the same
    expect("closed faces at 10 degrees along x", sum(f[0] == "x" for f in closed_set(10.0)), 6)
    expect("closed faces at 10 degrees along z", sum(f[0] == "z" for f in closed_set(10.0)), 8)
    expect("closed faces that differ from 12.98 to 13.02 degrees", len(closed_set(12.98) ^ closed_set(13.02)) > 0, True)
    expect("closed faces that differ from 13.02 to 13.06 degrees", len(closed_set(13.02) ^ closed_set(13.06)), 0)
    turns = [2.98, 3.02, 3.02]
    steps, status = run_loop(lambda n, _: [K * math.radians(turns[n])] * ROWS, K, 3)
    expect("a small change across a change of the faces does not end the loop", len(steps), 3)
    steps, status = run_loop(linear, K, start=20.0)
    expect("a start from above: status", status, "converged")
    expect("a start from above: angle", steps[0][0][0], 20.0)
    expect("a start from above: twist", steps[-1][0][0] - COMMANDED, math.degrees(10.0 / 70.0), ANGLE_TOL / 0.7 / 8.0)
    # a stiff table: two runs, the second at the same angles to 1e-6 degrees
    steps, status = run_loop(linear, 1e9)
    expect("stiff table: runs", len(steps), 2)
    expect("stiff table: status", status, "converged")
    expect("stiff table: angle", steps[-1][0][0], COMMANDED + math.degrees(10.0 / 1e9), 1e-14)
    # a moment that falls as the table passes 12 degrees: no angle holds it, the loop goes round
    steps, status = run_loop(lambda _, t: [6.0 if x < 12.0 else 1.0 for x in t], K)
    expect("a moment that falls in a step: status", status, "cycle")
    # a moment that grows faster than the stiffness
    steps, status = run_loop(lambda _, t: [10.0 + 200.0 * math.radians(x - COMMANDED) for x in t], K)
    expect("a table that diverges: status", status, "left_range")
    steps, status = run_loop(lambda _, t: [float("nan")] * ROWS, K)
    expect("a moment that is not a number: status", status, "left_range")
    steps, status = run_loop(linear, 60.0, 3)
    expect("a slow loop: status", status, "not_converged")
    expect("a slow loop: runs", len(steps), 3)

    # the tables file: the axis stays 1.5 m above the ground whatever the angle and its sign
    lines = [[float(v) for v in t.split()] for t in tables_text([30.0, -30.0, 10.0]).splitlines()[1:]]
    for line, angle, x in zip(lines, (30.0, -30.0, 10.0), (30.0, 36.0, 42.0)):
        expect(f"tables file, {angle:g} degrees: x", line[0], x)
        expect(f"tables file, {angle:g} degrees: angle", line[3], angle)
        expect(f"tables file, {angle:g} degrees: axis", line[6] + 0.5 * line[5] * abs(math.sin(math.radians(line[3]))), 1.5)
    expect("tables file, 30 degrees: clearance", lines[0][6], 1.0)

    # a made-up run folder, through collect and back
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(step_dir(d, "u030", 0))
        with open(os.path.join(d, "u030", "status"), "w") as fh:
            fh.write("not_converged 1\n")
        s = step_dir(d, "u030", 0)
        with open(os.path.join(s, "tables.txt"), "w") as fh:
            fh.write(tables_text([11.0, 12.0, 13.0]))
        with open(os.path.join(s, "loads.csv"), "w") as fh:
            fh.write("table,x,moment\n1,30,-10\n2,36,-20\n3,42,30\n")
        with open(os.path.join(s, "wind.csv"), "w") as fh:
            fh.write("table,x,y,speed,direction,k,un2,k_slab\n1,30,4,1,2,3,4,5\n2,36,4,1,2,3,5,5\n3,42,4,1,2,3,6,5\n")
        faces = 2 * sum(f[0] == "x" for t in (11.0, 12.0, 13.0) for f in closed_set(t))
        with open(os.path.join(s, "log"), "w") as fh:
            fh.write(f"steer: pv panels: 3 tables; blocked faces x, y, z: {faces} 0 48\n"
                     "  10  8.0  zjacobi  1e-4  1e-4  1e-4  1e-4  1e-4  1e-4  1e-3\n")
        out = os.path.join(d, "r.csv")
        with open(os.path.join(s, "log")) as fh:
            log = fh.read()
        with open(os.path.join(s, "log"), "w") as fh:
            fh.write(log.replace(f"z: {faces} ", f"z: {faces + 2} "))
        try:
            collect(argparse.Namespace(cases=["u030"], dir=d, out=out))
            refused = 0
        except SystemExit:
            refused = 1
        expect("made-up run: a count of closed faces that is not the angles' is refused", refused, 1)
        with open(os.path.join(s, "log"), "w") as fh:
            fh.write(log)
        collect(argparse.Namespace(cases=["u030"], dir=d, out=out))
        got = read_results(out)["u030"][0]
        with open(os.path.join(d, "u030", "status"), "w") as fh:
            fh.write("converged 1\n")
        try:
            collect(argparse.Namespace(cases=["u030"], dir=d, out=out))
            refused = 0
        except SystemExit:
            refused = 1
        expect("made-up run: a converged loop whose angles still change is refused", refused, 1)
    expect("made-up run: the moment's sign and the density", got[0]["moment"], 12.25)
    expect("made-up run, row 3: moment", got[2]["moment"], -36.75)
    expect("made-up run, row 2: angle", got[1]["angle"], 12.0)
    expect("made-up run, row 2: un2", got[1]["un2"], 5.0)
    expect("made-up run, row 1: next angle", got[0]["next_angle"], COMMANDED + math.degrees(12.25 / 350.0), 1e-9)
    expect("made-up run: closed faces", got[0]["closed_x"] + 1000 * got[0]["closed_z"], 48000 + faces)
    expect("made-up run, row 1: faces moved", got[0]["faces_moved"], len(closed_set(11.0) ^ closed_set(10.0)))
    selftest_solver(expect)
    selftest_verdicts(expect)
    if bad:
        print(f"{len(bad)} failed")
    return 1 if bad else 0


FAKE = """import os, sys
keys = dict(k.split("=", 1) for k in sys.argv[5:])      # after -n 1 STEER DECK
rows = [l.split() for l in open(keys["pv.file"]) if not l.startswith("#")]
with open("loads.csv", "w") as f:       # a load that falls by 1 m5/s2 a degree from 10 at 10 degrees
    f.write("table,x,moment\\n" + "".join("%d,%s,%r\\n" % (i, r[0], float(r[3]) - 20) for i, r in enumerate(rows, 1)))
with open("runs", "a") as f:
    f.write("run\\n")
"""


def selftest_solver(expect):
    """The run of a step with a made-up solver: the turned angles are in the file it reads, and only a finished run of
    the same executable, deck and keys is taken as it is."""
    global HERE
    with tempfile.TemporaryDirectory() as d:
        exe, case = os.path.join(d, "steer"), os.path.join(d, "case")
        with open(exe, "w") as fh:
            fh.write("1")
        with open(os.path.join(d, "fake.py"), "w") as fh:
            fh.write(FAKE)
        os.mkdir(case)
        shutil.copy(os.path.join(HERE, "inputs_patch"), case)
        a = argparse.Namespace(dir=os.path.join(d, "runs"), np=1, steer=exe, max_iterations=None, extra=[], force=False,
                               mpiexec=sys.executable, mpiexec_flag=[os.path.join(d, "fake.py")])
        keep, HERE = HERE, case
        try:
            def loop():
                return run_loop(solver(a, "u030"), 350.0)

            def runs(step):
                with open(os.path.join(step_dir(a.dir, "u030", step), "runs")) as fh:
                    return len(fh.readlines())
            steps, status = loop()
            expect("made-up solver: status", status, "converged")
            # K twist = rho (10 - twist in degrees)
            expect("made-up solver: twist", steps[-1][0][1] - COMMANDED, RHO * 10 / (math.radians(350.0) + RHO), 0.05)
            for n in range(len(steps)):
                with open(os.path.join(step_dir(a.dir, "u030", n), "tables.txt")) as fh:
                    expect(f"made-up solver: the file of step {n} holds its angles",
                           float(fh.read().splitlines()[2].split()[3]), steps[n][0][1])
            loop()
            expect("made-up solver: a finished run is not repeated", runs(0), 1)
            a.extra = ["steady.cfl_max=4"]
            loop()
            expect("made-up solver: another key repeats it", runs(0), 2)
            with open(os.path.join(case, "inputs_patch"), "a") as fh:
                fh.write("# changed\n")
            loop()
            expect("made-up solver: another deck repeats it", runs(0), 3)
            with open(exe, "w") as fh:
                fh.write("another")
            loop()
            expect("made-up solver: another executable repeats it", runs(0), 4)
            a.force = True
            loop()
            expect("made-up solver: --force repeats it", runs(0), 5)
        finally:
            HERE = keep


def selftest_verdicts(expect):
    """The verdicts of stiff, same, layouts and compare on made-up files: what each has to accept and to refuse."""
    quiet = open(os.devnull, "w")

    def verdict(f, **k):
        keep, sys.stdout = sys.stdout, quiet
        try:
            return f(argparse.Namespace(**k))
        except SystemExit:
            return 2
        finally:
            sys.stdout = keep

    def results(path, case, steps, status="converged", held=1e-5, more=False, after=None):
        """steps: per step, per row, (angle, moment, un2); after: per step, the next angle of every row."""
        ustar, stiffness = CASES[case]
        with open(path, "a" if more else "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            if not more:
                w.writerow(FIELDS)
            for n, step in enumerate(steps):
                for row, (angle, moment, un2) in enumerate(step, 1):
                    w.writerow([case, n, row, ustar, stiffness, repr(angle),
                                repr(after[n] if after else angle), repr(moment), 1.0, 0.0, 0.1,
                                repr(un2), 0.1, 0, 36, 48, 3000, 0, 1e-5, held, status])
        return path

    with tempfile.TemporaryDirectory() as d:
        a, b = os.path.join(d, "a.csv"), os.path.join(d, "b.csv")
        one = [(10.0, 20.0, 4.0), (10.0, 12.0, 3.0), (10.0, 10.0, 2.0)]
        for i, what in enumerate(("angle", "moment", "un2")):
            off = [list(t) for t in one]
            off[2][i] *= 1.001
            results(a, "stiff", [one, off])
            expect(f"stiff: another {what} in row 3 is refused", verdict(stiff, csv=a, rtol=1e-5), 1)
            results(a, "u030", [off, one])
            results(b, "u030", [one])
            expect(f"same: another {what} in an earlier run does not count", verdict(same, csv=a, other=b, rtol=1e-5), 0)
            results(b, "u030", [off])
            expect(f"same: another {what} in row 3 is refused", verdict(same, csv=a, other=b, rtol=1e-5), 1)
        results(a, "stiff", [one, one])
        expect("stiff: the same loads are accepted", verdict(stiff, csv=a, rtol=1e-5), 0)
        results(a, "stiff", [one, [one[0], (10.0, float("nan"), 3.0), one[2]]])
        expect("stiff: a load that is not a number is refused", verdict(stiff, csv=a, rtol=1e-5), 1)
        results(a, "stiff", [one])
        expect("stiff: a loop of one run is refused", verdict(stiff, csv=a, rtol=1e-5), 2)

        # the rows' folder numbers the tables from the lee row
        for name, order in (("rows", (3, 2, 1)), ("file", (1, 2, 3)), ("other", (1, 3, 2))):
            os.mkdir(os.path.join(d, name))
            for f, head in (("loads.csv", "x,Fx,Fz,moment"), ("wind.csv", "x,un2,k_slab")):
                with open(os.path.join(d, name, f), "w") as fh:
                    fh.write(head + "\n" + "".join(
                        ",".join([repr(row_x(i))] + [str(r + 0.5)] * head.count(",")) + "\n"
                        for i, r in zip((3, 2, 1) if name == "rows" else (1, 2, 3), order)))
        rows, file, other = (os.path.join(d, n) for n in ("rows", "file", "other"))
        expect("layouts: the same tables in another order are accepted", verdict(layouts, rows=rows, file=file, rtol=1e-8), 0)
        def patch(name, angles, moments, faces=0):
            p = os.path.join(d, name)
            os.makedirs(p, exist_ok=True)
            x, z = (2 * sum(f[0] == c for t in angles for f in closed_set(t)) for c in "xz")
            for f, text in (("tables.txt", tables_text(angles)), ("log", f"blocked faces x, y, z: {x + faces} 0 {z}\n"),
                            ("loads.csv", "x,moment\n" + "".join(f"{row_x(i + 1)!r},{-m!r}\n" for i, m in enumerate(moments)))):
                with open(os.path.join(p, f), "w") as fh:
                    fh.write(text)
            return p
        flat, up = patch("flat", [10.0] * 3, [10.0] * 3), [12.0, 14.0, 15.0]
        expect("turned: other faces and loads are accepted", verdict(turned, turned=patch("t1", up, [11.0] * 3), other=flat), 0)
        expect("turned: one row with the same load is refused",
               verdict(turned, turned=patch("t2", up, [11.0, 11.0, 10.4]), other=flat), 1)
        expect("turned: faces that are not the angles' are refused",
               verdict(turned, turned=patch("t3", up, [11.0] * 3, 2), other=flat), 1)
        expect("turned: a row that closes the same faces is refused",
               verdict(turned, turned=patch("t4", [12.0, 14.0, 10.0], [11.0] * 3), other=flat), 1)
        expect("layouts: two tables exchanged are refused", verdict(layouts, rows=rows, file=other, rtol=1e-8), 1)

        try:
            import numpy  # noqa: F401
        except ImportError:
            print("numpy not found: the verdicts of compare are not tested")
            return
        # a loop that ends where the torsion tool puts the first row
        first = [dict(row=i + 1, stiffness=CASES["u030"][1], speed=1.0, direction=0.0, k=0.1, k_slab=0.1, un2=u)
                 for i, (_, _, u) in enumerate(one)]
        for curve in TOLERANCE:
            expect(f"model, {curve}: the row classes", " ".join(o["row"] for o in model(first, curve)),
                   "first interior interior")
        twist = {c: model(first, c)[0]["twist"] for c in TOLERANCE}

        def loop(t, other="cycle", back=18.8, above=None, **k):
            last = [(COMMANDED + t, 20.0, 3.0), (12.0, 12.0, 3.0), (12.0, 10.0, 2.0)]
            results(a, "u030", [one, last], **k)
            expect("compare: a file without the other cases is refused", verdict(compare, csv=a), 2)
            results(a, "stiff", [one, one], more=True)
            strong = [(x, m, u * 49 / 36) for x, m, u in one]
            top = model([dict(f, un2=f["un2"] * 49 / 36) for f in first], "turning")[0]["twist"]
            results(a, "u035", [strong, [(COMMANDED + top, 30.0, 4.0)] + last[1:]], more=True)
            # 10 -> 18.8 -> 19.5 -> 18.8: the last run gives the angles that the first one gave
            results(a, "u040", [one, [(18.8, 58.0, 5.0)] * ROWS, [(19.5, 53.0, 4.0)] * ROWS], other, more=True,
                    after=(18.8, 19.5, back))
            results(a, "u030_from20", [one, [(COMMANDED + (above or t), 20.0, 3.0)] + last[1:]], more=True)
            return verdict(compare, csv=a)
        near = twist["turning"]
        expect("compare: the tool's own answer is accepted", loop(near), 0)
        expect("compare: a loop that did not converge is refused", loop(near, status="not_converged"), 1)
        expect("compare: a cycle in a loop known to converge is refused", loop(near, status="cycle", after=(12.0, 10.0)), 1)
        expect("compare: the loop known to go round, marked as converged, is refused", loop(near, other="converged"), 1)
        expect("compare: a cycle whose runs do not go round is refused", loop(near, back=18.9), 2)
        loop(near)
        expect("the runs of a cycle", " ".join(f"{s[0]['angle']:g}" for s in cycle(read_results(a)["u040"])), "18.8 19.5")
        results(a, "u040", [[(18.8, 58.0, 5.0)] * ROWS, [(19.5, 53.0, 4.0)] * ROWS], "cycle", after=(19.5, 18.8))
        expect("the runs of a cycle from the first run on", len(cycle(read_results(a)["u040"])), 2)
        expect("compare: the loop from 20 degrees 16 % off turning is refused", loop(near, above=twist["turning"] / 1.16), 1)
        expect("compare: a run that is not steady is refused", loop(near, held=2e-4), 1)
        # each curve's tolerance on its own side: turning is the larger twist, the other the smaller
        expect("compare: turning 16 % too large is refused", loop(twist["turning"] / 1.16), 1)
        expect("compare: turning 14 % too large is accepted", loop(twist["turning"] / 1.14), 0)
        expect("compare: the default curve 26 % too small is refused",
               loop(twist["own_width_turning"] / 0.74), 1)


def show_args(a):
    print("\n".join(args(a.case, a.layout, a.max_iterations)))
    return 0


def write_tables(a):
    parameters(a.case)
    with open(a.out, "w") as fh:
        fh.write(tables_text([COMMANDED] * ROWS))
    return 0


def list_cases(_):
    for case, (ustar, stiffness) in CASES.items():
        print(f"{case:11s} u* {ustar:g} m/s, stiffness {stiffness:g} N m/rad, commanded angle {COMMANDED:g}, "
              f"first angle {START.get(case, COMMANDED):g} degrees")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)

    def whole(text):
        n = int(text)
        if n < 1:
            raise argparse.ArgumentTypeError(f"must be a whole number >= 1 (got {text})")
        return n
    def tolerance(text):
        v = float(text)
        if not (math.isfinite(v) and v >= 0):
            raise argparse.ArgumentTypeError(f"must be finite and >= 0 (got {text})")
        return v
    sub.add_parser("list").set_defaults(f=list_cases)
    sub.add_parser("selftest").set_defaults(f=selftest)
    p = sub.add_parser("args")
    p.add_argument("case")
    p.add_argument("--layout", choices=("file", "rows"), required=True)
    p.add_argument("--max-iterations", type=whole)
    p.set_defaults(f=show_args)
    p = sub.add_parser("tables")
    p.add_argument("case")
    p.add_argument("--out", required=True)
    p.set_defaults(f=write_tables)
    def launch(p):
        p.add_argument("--steer", required=True)
        p.add_argument("--np", type=whole, default=4)
        p.add_argument("--dir", default="pv_patch_runs")
        p.add_argument("--mpiexec", default="mpiexec", help="the launcher alone; its options go in --mpiexec-flag")
        p.add_argument("--mpiexec-flag", action="append", default=[], metavar="=FLAG")
        p.add_argument("--max-iterations", type=whole)
        p.add_argument("--force", action="store_true")
        p.add_argument("--extra", action="append", default=[], metavar="KEY=VALUE")
    p = sub.add_parser("run")
    p.add_argument("cases", nargs="*")
    launch(p)
    p.add_argument("--jobs", type=whole, default=1)
    p.add_argument("--max-steps", type=whole, default=MAX_STEPS)
    p.set_defaults(f=run)
    p = sub.add_parser("at")
    p.add_argument("case")
    p.add_argument("angles", nargs=ROWS, type=float)
    launch(p)
    p.set_defaults(f=at)
    p = sub.add_parser("turned")
    p.add_argument("turned")
    p.add_argument("other")
    p.set_defaults(f=turned)
    p = sub.add_parser("collect")
    p.add_argument("cases", nargs="*")
    p.add_argument("--dir", default="pv_patch_runs")
    p.add_argument("--out", required=True)
    p.set_defaults(f=collect)
    p = sub.add_parser("compare")
    p.add_argument("csv")
    p.set_defaults(f=compare)
    p = sub.add_parser("stiff")
    p.add_argument("csv")
    p.add_argument("--rtol", type=tolerance, default=1e-5)
    p.set_defaults(f=stiff)
    p = sub.add_parser("layouts")
    p.add_argument("rows")
    p.add_argument("file")
    p.add_argument("--rtol", type=tolerance, default=1e-8)
    p.set_defaults(f=layouts)
    p = sub.add_parser("same")
    p.add_argument("csv")
    p.add_argument("other")
    p.add_argument("--rtol", type=tolerance, default=1e-4)
    p.set_defaults(f=same)
    a = ap.parse_args()
    return a.f(a)


if __name__ == "__main__":
    sys.exit(main())
