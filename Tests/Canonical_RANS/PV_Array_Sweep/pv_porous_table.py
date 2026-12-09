#!/usr/bin/env python3
"""
The coefficient table of the porous array model (pv.type = porous, pv.porous_table; docs/pv_arrays.rst) from the
sweep's table.

    pv_porous_table.py write sweep_results.csv --out porous_table.txt [--tilt 25 --pitch 6 --clearance 0.8]
    pv_porous_table.py check sweep_results.csv porous_table.txt [--tilt ...]   exit 1 unless the file is the one
                                                       write would make
    pv_porous_table.py list sweep_results.csv          the coefficients of every case of the sweep
    pv_porous_table.py selftest

The porous model takes from the air, per unit volume of the slab the panels stand in (low edge to top edge, the
whole pitch), 1/2 alpha |U| K_n u_n along the row normal and 1/2 alpha |U| K_t u_t along the rows, and gives it
2 alpha C_h |U| (T_panel - theta) of heat; alpha is the panels' area (one face) per unit volume, u_n the wind onto
the panels' low edge, |U| the speed. A resolved run gives the coefficients of its rows 5 to 7 by equating the slab's
sums with the tables' loads and heat:

    K_n = cf_panel_x / slab_speed_un         K_t = cf_panel_y / slab_speed_ut
    K_z = cf_panel_lift / slab_speed_un      C_h = ch_panel dtheta_panel / (slab_speed (dtheta_panel - slab_dtheta))

with the columns of README.md (slab_speed_un and slab_speed_ut are the slab's means of |U| u and |U| v over U_ref^2).
The table's angle is the slab's own wind angle, atan2(|slab_speed_ut|, slab_speed_un) from the direction onto the
low edge (180 degrees for the reversed wind): the solver reads the table at each face's wind angle.

A table is written for one array (tilt, pitch, clearance; the sweep's chord) from the cases with that array and the
base case's other parameters: for the base array these are base, dir30, dir60 and reverse; for any other array of
the sweep the one case that has it (one angle: every wind takes its coefficients). An angle without K_t (the wind
across the rows) takes that of the nearest angle that has one, or 0 when none has.
"""
import argparse
import csv
import math
import sys

CHORD = 2.0                       # the sweep's chord (pv_sweep.py)
OTHERS = ("ustar", "z0", "irradiance", "heat_flux", "canopy_height", "dx")   # at the base case's values


def coefficients(r):
    """angle (degrees), K_n, K_t (None across the rows), K_z, C_h of one row of the sweep's table."""
    sign = -1.0 if int(float(r["reverse"])) else 1.0
    un, ut, sp = float(r["slab_speed_un"]), float(r["slab_speed_ut"]), float(r["slab_speed"])
    mn = sign * un
    if un == 0 or sp <= 0:
        sys.exit(f"case {r['case']}: no wind across the rows in the slab")
    angle = math.degrees(math.atan2(abs(ut), mn))
    kn = float(r["cf_panel_x"]) / un
    kt = float(r["cf_panel_y"]) / ut if abs(ut) > 1e-6 * sp * sp else None
    kz = float(r["cf_panel_lift"]) / mn
    dtp, dts = float(r["dtheta_panel"]), float(r["slab_dtheta"])
    if dtp == dts:
        sys.exit(f"case {r['case']}: the panels are at the slab's temperature")
    ch = float(r["ch_panel"]) * dtp / (sp * (dtp - dts))
    return angle, kn, kt, kz, ch


def read(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    for need in ("slab_speed", "slab_speed_un", "slab_speed_ut", "slab_dtheta", "cf_panel_x", "cf_panel_y"):
        if not rows or need not in rows[0]:
            sys.exit(f"{path}: no column {need} (a table of pv_sweep.py collect)")
    return rows


def close(a, b):
    return abs(float(a) - float(b)) <= 1e-9 * max(abs(float(a)), abs(float(b)), 1e-30)


def select(rows, tilt, pitch, clearance):
    """The cases with the array and the base case's other parameters, in the order of their angle."""
    base = [r for r in rows if r["case"] == "base"]
    if len(base) != 1:
        sys.exit("the table has no base case")
    chosen = [r for r in rows
              if close(r["tilt"], tilt) and close(r["pitch"], pitch) and close(r["clearance"], clearance)
              and all(close(r[k], base[0][k]) for k in OTHERS)]
    if not chosen:
        sys.exit(f"no case with tilt {tilt:g}, pitch {pitch:g}, clearance {clearance:g} and the base case's other parameters")
    not_steady = [r["case"] for r in chosen if int(float(r["converged"])) != 1]
    if not_steady:
        sys.exit(f"not steady: {', '.join(not_steady)}")
    out = sorted(((coefficients(r), r["case"]) for r in chosen), key=lambda t: t[0][0])
    for (a, _), (b, _) in zip(out, out[1:]):
        if b[0] - a[0] < 0.5:
            sys.exit(f"two cases within 0.5 degrees of each other ({a[0]:g}, {b[0]:g})")
    return out


def fill_kt(table):
    """K_t of the angles without one: the nearest angle's, or 0."""
    have = [(c[0], c[2]) for c, _ in table if c[2] is not None]
    out = []
    for (angle, kn, kt, kz, ch), case in table:
        if kt is None:
            kt = min(have, key=lambda h: abs(h[0] - angle))[1] if have else 0.0
        out.append(((angle, kn, kt, kz, ch), case))
    return out


def check(table):
    for (angle, kn, kt, kz, ch), case in table:
        for name, v in (("K_n", kn), ("K_t", kt), ("C_h", ch)):
            if not (v >= 0 and math.isfinite(v)):
                sys.exit(f"case {case}: {name} = {v:g} is not a resistance (the slab's mean wind and the load disagree in sign)")
        if not math.isfinite(kz):
            sys.exit(f"case {case}: K_z is not finite")


def text(table, tilt, pitch, clearance, source):
    lines = ["# pv.porous_table: the porous array model's coefficients (docs/pv_arrays.rst), written by pv_porous_table.py",
             f"# from {source}; cases: " + ", ".join(case for _, case in table),
             "# geometry: tilt (degrees), pitch, chord, low edge above the ground (m)",
             f"geometry {tilt:.10g} {pitch:.10g} {CHORD:.10g} {clearance:.10g}",
             "# wind angle from the direction onto the low edge (degrees), K_n, K_t, K_z, C_h"]
    for (angle, kn, kt, kz, ch), _ in table:
        # an angle within round-off of 0 or 180 is that angle
        a = 0.0 if angle < 1e-6 else 180.0 if angle > 180 - 1e-6 else angle
        lines.append(f"{a:.6f} {kn:.9e} {kt:.9e} {kz:.9e} {ch:.9e}")
    return "\n".join(lines) + "\n"


def differs(stored, made):
    """Whether two table texts differ in a line that is not a comment."""
    def data(t):
        return [ln.split("#")[0].split() for ln in t.splitlines() if ln.split("#")[0].strip()]
    return data(stored) != data(made)


def selftest():
    def row(**kw):
        r = dict(case="base", reverse="0", tilt="25", pitch="6", clearance="0.8", ustar="0.3", z0="0.03", irradiance="800",
                 heat_flux="0.1", canopy_height="0", dx="1", converged="1", slab_speed="0.1", slab_speed_un="0.01",
                 slab_speed_ut="0", slab_dtheta="1", cf_panel_x="0.15", cf_panel_y="0", cf_panel_lift="-0.1",
                 dtheta_panel="41", ch_panel="0.0002")
        r.update({k: str(v) for k, v in kw.items()})
        return r

    def expect(what, got, want, rtol=1e-12):
        if not abs(got - want) <= rtol * max(abs(want), 1e-30):
            sys.exit(f"selftest: {what}: {got!r}, expected {want!r}")

    # head on: K_n = 0.15 / 0.01, K_z = -0.1 / 0.01, C_h = 0.0002 41 / (0.1 40), no K_t
    a, kn, kt, kz, ch = coefficients(row())
    expect("angle", a, 0.0)
    expect("K_n", kn, 15.0)
    expect("K_z", kz, -10.0)
    expect("C_h", ch, 0.0002 * 41 / (0.1 * 40))
    if kt is not None:
        sys.exit("selftest: K_t of a wind across the rows")
    # oblique: the slab's wind 60 degrees from the normal; K_t = 0.003 / (0.01 tan 60)
    ut = 0.01 * math.tan(math.radians(60))
    a, kn, kt, kz, ch = coefficients(row(case="dir30", slab_speed_ut=ut, cf_panel_y=0.003))
    expect("oblique angle", a, 60.0)
    expect("oblique K_t", kt, 0.003 / ut)
    # the wind from the other side of the rows: the same angle and K_t
    a2, _, kt2, _, _ = coefficients(row(case="dir30", slab_speed_ut=-ut, cf_panel_y=-0.003))
    expect("mirrored angle", a2, 60.0)
    expect("mirrored K_t", kt2, 0.003 / ut)
    # reversed: the wind onto the high edge, the load along it; 180 degrees, K_n > 0, the lift's sign kept
    a, kn, kt, kz, ch = coefficients(row(case="reverse", reverse=1, cf_panel_x=0.2, cf_panel_lift=0.05))
    expect("reversed angle", a, 180.0)
    expect("reversed K_n", kn, 20.0)
    expect("reversed K_z", kz, -5.0)
    # a slab whose mean wind runs against x: the high edge takes it; K_z is the lift over the signed normal wind
    a, kn, kt, kz, ch = coefficients(row(slab_speed_un=-0.01, cf_panel_x=-0.15))
    expect("backward angle", a, 180.0)
    expect("backward K_n", kn, 15.0)
    expect("backward K_z", kz, 10.0)
    # the selection: the array's cases at the base case's other parameters, in the order of the angle
    ut80 = 0.01 * math.tan(math.radians(80))
    rows = [row(), row(case="reverse", reverse=1, cf_panel_x=0.2), row(case="dir30", slab_speed_ut=ut, cf_panel_y=0.003),
            row(case="dir60", slab_speed_ut=ut80, cf_panel_y=0.004),
            row(case="ustar040", ustar=0.4), row(case="tilt10", tilt=10), row(case="fine", dx=0.5)]
    for need in ("slab_speed", "cf_panel_x"):
        assert need in rows[0]
    t = fill_kt(select(rows, 25, 6, 0.8))
    if [c for _, c in t] != ["base", "dir30", "dir60", "reverse"]:
        sys.exit(f"selftest: selected {[c for _, c in t]}")
    expect("K_t of the nearest angle (60) at the head-on angle", t[0][0][2], 0.003 / ut)
    expect("K_t of the nearest angle (80) at the reversed angle", t[3][0][2], 0.004 / ut80)
    one = fill_kt(select(rows, 10, 6, 0.8))
    if [c for _, c in one] != ["tilt10"] or one[0][0][2] != 0.0:
        sys.exit("selftest: the one-angle table")
    check(t)
    out = text(t, 25, 6, 0.8, "x.csv").splitlines()
    if out[3] != "geometry 25 6 2 0.8" or not out[5].startswith("0.000000 1.500000000e+01 ") or not out[8].startswith("180.000000 2.000000000e+01 "):
        sys.exit(f"selftest: the file's text {out}")
    same = text(t, 25, 6, 0.8, "y.csv")
    if differs("\n".join(out) + "\n", same) or not differs(same, same.replace("2.000000000e+01", "2.000000001e+01")) \
            or not differs(same, "\n".join(same.splitlines()[:-1]) + "\n"):
        sys.exit("selftest: differs")
    # refusals
    for bad, what in ((dict(converged=0), "not steady"), (dict(cf_panel_x=-0.15), "K_n")):
        try:
            check(fill_kt(select([row(**bad)], 25, 6, 0.8)))
        except SystemExit as e:
            if what not in str(e):
                sys.exit(f"selftest: {what}: {e}")
        else:
            sys.exit(f"selftest: {what} accepted")
    print("pv_porous_table.py selftest: passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("write")
    w.add_argument("results")
    w.add_argument("--out", required=True)
    c = sub.add_parser("check")
    c.add_argument("results")
    c.add_argument("table")
    for q in (w, c):
        q.add_argument("--tilt", type=float, default=25.0)
        q.add_argument("--pitch", type=float, default=6.0)
        q.add_argument("--clearance", type=float, default=0.8)
    ls = sub.add_parser("list")
    ls.add_argument("results")
    sub.add_parser("selftest")
    a = ap.parse_args()
    if a.cmd == "selftest":
        return selftest()
    rows = read(a.results)
    if a.cmd == "list":
        print("case,angle,K_n,K_t,K_z,C_h")
        for r in rows:
            angle, kn, kt, kz, ch = coefficients(r)
            print(f"{r['case']},{angle:.4f},{kn:.6g},{'' if kt is None else format(kt, '.6g')},{kz:.6g},{ch:.6g}")
        return 0
    table = fill_kt(select(rows, a.tilt, a.pitch, a.clearance))
    check(table)
    made = text(table, a.tilt, a.pitch, a.clearance, a.results.replace("\\", "/").split("/")[-1])
    if a.cmd == "check":
        with open(a.table) as f:
            stored = f.read()
        if differs(stored, made):
            print(f"{a.table} is not the table of {a.results}: write it again (pv_porous_table.py write)")
            return 1
        print(f"{a.table} is the table of {a.results}")
        return 0
    with open(a.out, "w") as f:
        f.write(made)
    print(f"wrote {a.out}: {len(table)} angle(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
