#!/usr/bin/env python3
"""
The ten-row array as resolved plates and as a porous slab: the numbers of one run, and two runs against each other.

    pv_porous_compare.py numbers RUN_DIR --zlevels FILE --out numbers.csv
    pv_porous_compare.py compare REFERENCE.csv RUN.csv [--tolerance name=value ...]
    pv_porous_compare.py same A.csv B.csv [C.csv ...] --rtol 1e-6
    pv_porous_compare.py selftest

numbers reads a run's last plotfile, its turbulence plotfile and its log and writes one line per quantity
(name,value). The quantities do not depend on how the array is represented or on the mesh:

    u_ref, theta_ref           speed and potential temperature in the first column of cells at 10 m
    array_drag, array_lift     the array's force along x and z, per unit density, / (0.5 U_ref^2 A), A the tables'
                               area (one face)
    array_heat                 the panels' heat into the air / (absorbed light less the electrical yield)
    panel_dtheta_min, _max     the coolest and warmest panel temperature - theta_ref (K)
    slab_speed_rR              row R's unit cell (one pitch, centred on the row): mean speed in the slab the panels
                               stand in (low edge to top edge) / U_ref
    below_speed_rR             mean horizontal speed below the low edge / U_ref
    above_speed_rR             mean horizontal speed from the top edge to twice its height / U_ref
    layer_dtheta_rR, layer_dqv_rR   mean theta - theta_ref (K) and q_v - inflow q_v (kg/kg) below the top edge
    ground_cd_rR               mean u*^2 of the ground / U_ref^2
    wake_speed_xX_zZ           horizontal speed X m behind the last row's centre at Z m / U_ref
    *_mean                     the mean of a row quantity over rows 3 to 10

compare prints both runs' values and the difference of every quantity, and exits 1 when a quantity that has a
tolerance differs by more (relative to the reference, in percent; the temperatures and layer excesses relative to
the reference's value as well). README.md states the tolerances and what the runs give. same exits 1 unless every
quantity of the files agrees with the first file's to the relative tolerance (the same run on other ranks).
"""
import argparse
import csv
import math
import os
import sys

sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "PV_Array_Sweep"))
import pv_sweep  # noqa: E402  (the unit-cell means; its plotfile reader)

ROWS = 10
P = dict(pv_sweep.BASE)                 # the base case of the sweep: tilt 25, pitch 6, clearance 0.8
AREA = ROWS * pv_sweep.CHORD * pv_sweep.TABLE_LENGTH
ABSORBED = (0.9 - 0.2) * 800.0 * AREA   # W: (absorptance - efficiency) irradiance A, of the decks
MEAN_ROWS = range(3, ROWS + 1)
WAKE_X = (12.0, 30.0)                   # m behind the last row's centre
WAKE_Z = (1.0, 2.0, 5.0)
ROW_NAMES = ("slab_speed", "below_speed", "above_speed", "layer_dtheta", "layer_dqv", "ground_cd")

# The tolerances of the comparison, in percent of the reference (README.md, Expected Results).
# The stated tolerances (percent of the resolved run's value), about twice what the runs give (README.md). The lift,
# the ground's friction and the first two rows have none: README.md reports them.
TOLERANCE = {"array_drag": 5.0, "array_heat": 10.0, "panel_dtheta_max": 5.0, "panel_dtheta_min": 5.0,
             "slab_speed_mean": 5.0, "below_speed_mean": 5.0, "above_speed_mean": 5.0, "layer_dtheta_mean": 10.0,
             "layer_dqv_mean": 10.0, "wake_speed_x12_z5": 5.0, "wake_speed_x30_z2": 5.0, "wake_speed_x30_z5": 5.0}


def read_levels(path):
    with open(path) as f:
        return [float(line) for line in f if line.strip() and not line.lstrip().startswith("#")]


def log_numbers(path):
    """The array's force (x, z), heat (W) and panel temperatures (K) from the run's log."""
    force = heat = None
    with open(path) as f:
        for line in f:
            t = line.split()
            if line.startswith("steer: pv: load on the "):                       # resolved
                i = t.index("density)")
                force = (float(t[i + 1]), float(t[i + 3]))
            elif line.startswith("steer: pv: force on the porous array"):         # porous
                i = t.index("density)")
                force = (float(t[i + 1]), float(t[i + 3]))
            elif line.startswith("steer: pv: the panels give ") or line.startswith("steer: pv: the porous array gives "):
                i = t.index("W")
                j = t.index("temperatures")
                heat = (float(t[i - 1]), float(t[j + 1]), float(t[j + 3]))
    if force is None or heat is None:
        sys.exit(f"{path}: no line with the array's force or heat (a steady run with pv.theta_mode = energy_balance)")
    return force, heat


def numbers(run_dir, zn):
    pv_sweep.ROWS = ROWS
    hdr, f = pv_sweep.erf_plotfile.read_fields(pv_sweep.latest(os.path.join(run_dir, "plt")), ["u", "v", "w", "theta", "tke", "qv"])
    _, g = pv_sweep.erf_plotfile.read_fields(pv_sweep.latest(os.path.join(run_dir, "turb")), ["ustar"])
    nx, ny, nz = (hdr["hi"][d] - hdr["lo"][d] + 1 for d in range(3))
    if nz != len(zn) - 1:
        sys.exit(f"{run_dir}: {nz} layers, the levels file has {len(zn) - 1}")
    dx = (hdr["prob_hi"][0] - hdr["prob_lo"][0]) / nx
    xc = [hdr["prob_lo"][0] + (i + 0.5) * dx for i in range(nx)]
    ustar = [[g["ustar"][i][j][0] for j in range(ny)] for i in range(nx)]
    force, heat = log_numbers(os.path.join(run_dir, "log"))
    return derive(xc, zn, f, ustar, force, heat)


def derive(xc, zn, f, ustar, force, heat):
    """The quantities from the cell fields f[name][i][j][k], the ground's ustar[i][j] and the log's numbers."""
    pv_sweep.ROWS = ROWS
    nx, ny, nz = len(xc), len(ustar[0]), len(zn) - 1
    dx = xc[1] - xc[0]
    zc = [0.5 * (zn[k] + zn[k + 1]) for k in range(nz)]

    def ymean(field, i, k):
        return sum(field[i][j][k] for j in range(ny)) / ny

    def speed(i, k):
        return math.hypot(ymean(f["u"], i, k), ymean(f["v"], i, k))

    u_ref = pv_sweep.interp(zc, [speed(0, k) for k in range(nz)], pv_sweep.Z_REF)
    th_ref = pv_sweep.interp(zc, [ymean(f["theta"], 0, k) for k in range(nz)], pv_sweep.Z_REF)
    out = [("u_ref", u_ref), ("theta_ref", th_ref)]
    (fx, fz), (heat, tmin, tmax) = force, heat
    q = 0.5 * u_ref ** 2 * AREA
    out += [("array_drag", fx / q), ("array_lift", fz / q), ("array_heat", heat / ABSORBED),
            ("panel_dtheta_min", tmin - th_ref), ("panel_dtheta_max", tmax - th_ref)]
    xs, half, _ = pv_sweep.geometry(P)

    def unit_mean(r, column):
        """The mean of column(i) over row r's unit cell (one pitch centred on the row), by the columns' overlap."""
        lo, hi = xs[r - 1] - 0.5 * P["pitch"], xs[r - 1] + 0.5 * P["pitch"]
        acc = wsum = 0.0
        for i in range(nx):
            w = min(xc[i] + 0.5 * dx, hi) - max(xc[i] - 0.5 * dx, lo)
            if w > 1e-9 * dx:
                acc += w * column(i)
                wsum += w
        return acc / wsum

    kb = [k for k in range(nz) if zc[k] < P["clearance"]]
    depth = sum(zn[k + 1] - zn[k] for k in kb)

    def below(i):
        return sum((zn[k + 1] - zn[k]) * math.hypot(f["u"][i][j][k], f["v"][i][j][k]) for j in range(ny) for k in kb) / ny / depth

    rows = {n: [] for n in ROW_NAMES}
    for r in range(1, ROWS + 1):
        c = pv_sweep.unit_cell(P, r, xc, zn, f, ustar, u_ref, th_ref, pv_sweep.QV_IN)
        v = dict(slab_speed=c["slab_speed"], above_speed=c["speed_above"], layer_dtheta=c["dtheta_layer"],
                 layer_dqv=c["dqv_layer"], below_speed=unit_mean(r, below) / u_ref,
                 ground_cd=unit_mean(r, lambda i: sum(ustar[i][j] ** 2 for j in range(ny)) / ny) / u_ref ** 2)
        for n in ROW_NAMES:
            rows[n].append(v[n])
            out.append((f"{n}_r{r}", v[n]))
    for n in ROW_NAMES:
        out.append((f"{n}_mean", sum(rows[n][r - 1] for r in MEAN_ROWS) / len(MEAN_ROWS)))
    for wx in WAKE_X:
        x = xs[-1] + wx
        # linear between the two columns around x
        i = min(max(int((x - xc[0]) / dx), 0), nx - 2)
        t = (x - xc[i]) / dx
        for wz in WAKE_Z:
            s = [(1 - t) * speed(i, k) + t * speed(i + 1, k) for k in range(nz)]
            out.append((f"wake_speed_x{wx:g}_z{wz:g}", pv_sweep.interp(zc, s, wz) / u_ref))
    return out


def write(pairs, path):
    with open(path, "w", newline="") as fh:
        fh.write("name,value\n")
        for n, v in pairs:
            fh.write(f"{n},{v:.9e}\n")


def read(path):
    with open(path, newline="") as fh:
        return {r["name"]: float(r["value"]) for r in csv.DictReader(fh)}


def compare(ref, run, tol):
    """Lines of the comparison and the names beyond their tolerance."""
    lines, bad = [f"{'quantity':26s} {'reference':>13s} {'run':>13s} {'difference':>11s} {'tolerance':>10s}"], []
    missing = sorted(set(tol) - set(ref)) + sorted(set(ref) - set(run))
    if missing:
        sys.exit(f"quantities missing from a file: {', '.join(missing)}")
    for n, a in ref.items():
        b = run[n]
        d = 100.0 * (b - a) / abs(a) if a != 0 else float("inf") if b != a else 0.0
        t = tol.get(n)
        flag = ""
        if t is not None and not abs(d) <= t:
            bad.append(n)
            flag = "  beyond"
        lines.append(f"{n:26s} {a:13.6g} {b:13.6g} {d:+10.2f}% {'' if t is None else format(t, '9.3g') + '%':>10s}{flag}")
    return lines, bad


def same(files, rtol):
    """The quantities that differ from the first file's by more than rtol (relative to the larger magnitude)."""
    first = read(files[0])
    bad = []
    for other in files[1:]:
        o = read(other)
        if set(o) != set(first):
            sys.exit(f"{other}: not the quantities of {files[0]}")
        for n, a in first.items():
            if not abs(o[n] - a) <= rtol * max(abs(a), abs(o[n]), 1e-300):
                bad.append(f"{n}: {a:.9e} ({files[0]}), {o[n]:.9e} ({other})")
    return bad


def selftest():
    def expect(what, got, want, rtol=1e-12):
        if not abs(got - want) <= rtol * max(abs(want), 1e-30):
            sys.exit(f"selftest: {what}: {got!r}, expected {want!r}")

    import tempfile
    with tempfile.TemporaryDirectory() as d:
        for name, text, want in (
                ("resolved", "steer: pv: load on the 10 tables (per unit density) 250.5 -1e-11 -150.25 m^4/s^2, drag along the mean wind (1, 0) 250.5 m^4/s^2, to loads.csv\n"
                             "steer: pv: the panels give 18000.5 W to the air (negative: they cool it); table panel temperatures 328.5 to 338.25 K\n",
                 ((250.5, -150.25), (18000.5, 328.5, 338.25))),
                ("porous", "steer: pv: force on the porous array (per unit density) 260 2e-12 -170 m^4/s^2\n"
                           "steer: pv: the porous array gives 17000 W to the air (negative: it cools it); panel temperatures 327 to 339 K\n",
                 ((260.0, -170.0), (17000.0, 327.0, 339.0)))):
            p = os.path.join(d, name)
            with open(p, "w") as fh:
                fh.write("steer: something else\n" + text)
            got = log_numbers(p)
            for a, b in zip(got[0] + got[1], want[0] + want[1]):
                expect(f"{name} log", a, b)
        p = os.path.join(d, "n.csv")
        write([("a", 1.5), ("b", -2.0)], p)
        if read(p) != {"a": 1.5, "b": -2.0}:
            sys.exit("selftest: the numbers file")
        p2, p3 = os.path.join(d, "n2.csv"), os.path.join(d, "n3.csv")
        write([("a", 1.5 * (1 + 1e-8)), ("b", -2.0)], p2)
        write([("a", 1.5), ("b", float("nan"))], p3)
        if same([p, p2], 1e-6) or len(same([p, p2], 1e-9)) != 1 or len(same([p, p2, p3], 1e-6)) != 1:
            sys.exit("selftest: same")
    ref = {"array_drag": 2.0, "array_heat": 0.2, "other": 1.0}
    lines, bad = compare(ref, {"array_drag": 2.1, "array_heat": 0.26, "other": 5.0}, {"array_drag": 10.0, "array_heat": 15.0})
    if bad != ["array_heat"] or "+5.00%" not in lines[1] or "beyond" not in lines[2] or "beyond" in lines[3]:
        sys.exit(f"selftest: compare {bad} {lines}")
    _, bad = compare(ref, {"array_drag": float("nan"), "array_heat": 0.2, "other": 1.0}, {"array_drag": 10.0})
    if bad != ["array_drag"]:
        sys.exit("selftest: a NaN passes")
    # a wind that grows with height and along x, a warm and moist layer below 2 m, a ground with two frictions
    zn = pv_sweep.levels()
    nz = len(zn) - 1
    zc = [0.5 * (zn[k] + zn[k + 1]) for k in range(nz)]
    xc = [i + 0.5 for i in range(160)]
    ny, a = 2, 0.01

    def field(fn):
        return [[[fn(x, z) for z in zc] for _ in range(ny)] for x in xc]

    f = dict(u=field(lambda x, z: 3.0 * (1 + a * (x - 0.5)) * (z / 10.0) ** 0.5), v=field(lambda x, z: 4.0 * (1 + a * (x - 0.5)) * (z / 10.0) ** 0.5),
             w=field(lambda x, z: 0.0), theta=field(lambda x, z: 300.0 + (2.0 if z < 1.6 else 0.0)), tke=field(lambda x, z: 0.1),
             qv=field(lambda x, z: 0.008 + (0.001 if z < 1.6 else 0.0)))
    xs, half, top = pv_sweep.geometry(P)
    ust = [[(0.2 if any(abs(x - r) <= half for r in xs) else 0.4) * (1 + 0.02 * x) for _ in range(ny)] for x in xc]
    got = dict(derive(xc, zn, f, ust, (300.0, -120.0), (20000.0, 320.0, 335.0)))
    # the first column at 10 m: speed 5 (10 m lies between two cell centres; the profile is not linear there)
    k = max(k for k in range(nz) if zc[k] <= 10.0)
    t = (10.0 - zc[k]) / (zc[k + 1] - zc[k])
    u_ref = 5.0 * ((1 - t) * (zc[k] / 10) ** 0.5 + t * (zc[k + 1] / 10) ** 0.5)
    expect("u_ref", got["u_ref"], u_ref)
    expect("theta_ref", got["theta_ref"], 300.0)
    expect("array drag", got["array_drag"], 300.0 / (0.5 * u_ref ** 2 * 156.0))
    expect("array lift", got["array_lift"], -120.0 / (0.5 * u_ref ** 2 * 156.0))
    expect("array heat", got["array_heat"], 20000.0 / 87360.0)
    expect("coolest panel", got["panel_dtheta_min"], 20.0)
    expect("warmest panel", got["panel_dtheta_max"], 35.0)
    # row 4 (centre 48 m, columns 45.5 to 50.5; the wind's mean factor over the unit cell is 1 + a (48 - 0.5))
    fx4 = 1 + a * 47.5
    slab = [z for z in zc if 0.8 <= z < top]
    expect("slab speed of row 4", got["slab_speed_r4"], 5.0 * fx4 * sum((z / 10) ** 0.5 for z in slab) / len(slab) / u_ref, 1e-10)
    lay = [(zn[k + 1] - zn[k], zc[k]) for k in range(nz) if zc[k] < top]
    warm = sum(d for d, z in lay if z < 1.6) / sum(d for d, z in lay)
    expect("layer theta excess of row 4", got["layer_dtheta_r4"], 2.0 * warm, 1e-10)
    expect("layer vapour excess of row 4", got["layer_dqv_r4"], 0.001 * warm, 1e-9)
    # the columns whose centre is within the footprint's half width hold 0.2: the two around the row's centre
    cols = [45.5 + m for m in range(6)]
    expect("ground friction of row 4", got["ground_cd_r4"],
           sum(((0.2 if abs(x - 48.0) <= half else 0.4) * (1 + 0.02 * x)) ** 2 for x in cols) / 6 / u_ref ** 2, 1e-10)
    low = [(zn[k + 1] - zn[k], zc[k]) for k in range(nz) if zc[k] < 0.8]
    expect("speed below row 4", got["below_speed_r4"],
           5.0 * fx4 * sum(d * (z / 10) ** 0.5 for d, z in low) / sum(d for d, _ in low) / u_ref, 1e-10)
    above = [(zn[k + 1] - zn[k], zc[k]) for k in range(nz) if top <= zc[k] < 2 * top]
    expect("speed above row 4", got["above_speed_r4"],
           5.0 * fx4 * sum(d * (z / 10) ** 0.5 for d, z in above) / sum(d for d, _ in above) / u_ref, 1e-10)
    expect("mean over rows 3 to 10", got["slab_speed_mean"], sum(got[f"slab_speed_r{r}"] for r in range(3, 11)) / 8)
    # 12 m behind the last row (84 m): x = 96, between the columns at 95.5 and 96.5; at 2 m between two cell centres
    k2 = max(k for k in range(nz) if zc[k] <= 2.0)
    t2 = (2.0 - zc[k2]) / (zc[k2 + 1] - zc[k2])
    expect("wake speed", got["wake_speed_x12_z2"],
           5.0 * (1 + a * 95.5) * ((1 - t2) * (zc[k2] / 10) ** 0.5 + t2 * (zc[k2 + 1] / 10) ** 0.5) / u_ref, 1e-10)
    expect("panel area", AREA, 156.0)
    expect("absorbed", ABSORBED, 87360.0)
    for n in TOLERANCE:
        if not (n.startswith("wake_speed_") or n.endswith("_mean") or n in ("array_drag", "array_heat", "panel_dtheta_max", "panel_dtheta_min")):
            sys.exit(f"selftest: tolerance of an unknown quantity {n}")
    print("pv_porous_compare.py selftest: passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    n = sub.add_parser("numbers")
    n.add_argument("run_dir")
    n.add_argument("--zlevels", required=True)
    n.add_argument("--out", required=True)
    c = sub.add_parser("compare")
    c.add_argument("reference")
    c.add_argument("run")
    c.add_argument("--tolerance", action="append", default=[], metavar="NAME=PERCENT")
    s = sub.add_parser("same")
    s.add_argument("files", nargs="+")
    s.add_argument("--rtol", type=float, required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    if a.cmd == "selftest":
        return selftest()
    if a.cmd == "same":
        if len(a.files) < 2:
            sys.exit("same needs two files or more")
        bad = same(a.files, a.rtol)
        print("\n".join(bad) if bad else f"{len(a.files)} files agree to {a.rtol:g}")
        return 1 if bad else 0
    if a.cmd == "numbers":
        write(numbers(a.run_dir, read_levels(a.zlevels)), a.out)
        print(f"wrote {a.out}")
        return 0
    tol = dict(TOLERANCE)
    for t in a.tolerance:
        name, _, value = t.partition("=")
        tol[name] = float(value)
    lines, bad = compare(read(a.reference), read(a.run), tol)
    print("\n".join(lines))
    if bad:
        print(f"beyond the tolerance: {', '.join(bad)}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
