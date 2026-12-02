#!/usr/bin/env python3
"""Wind libraries for Askervein, Bolund and Big Southern Butte: the blend against direct runs and the ensemble
against the masts (case Library_Validation).

    library_validation.py prepare WNTOOLS WORKDIR      terrain files, masts.csv and the YAML files in WORKDIR
    library_validation.py blend WORKDIR [--site S]     blend check: the blend at the measured direction vs a direct run
    library_validation.py ensemble WORKDIR [--site S]  ensemble check: the ensemble range vs the measured mast speeds
    library_validation.py cost WORKDIR                 cost record: iterations per sector and per library

WNTOOLS is a checkout of windninja-tools (N. Wagenbrenner). WORKDIR holds the three case folders made by
tools/make_steer_case.py from askervein.yaml, bolund.yaml and butte.yaml; README.md gives the steps.
"""
import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))

# The measured cases: the direction of the direct run (degrees from), the inflow's reference speed and height,
# the masts' height and the upstream point (case frame, m from domain.center) where the inflow speed is taken.
SITES = {
    "askervein": dict(case_dir="askervein_library", center=(0.0, 0.0), cases={"210": dict(uref=8.9, agl=10.0)}),
    "bolund": dict(case_dir="bolund_library", center=(0.0, 0.0),
                   cases={"270": dict(uref=10.9, agl=5.0), "239": dict(uref=8.7, agl=5.0),
                          "90": dict(uref=7.6, agl=5.0)}),
    "bsb": dict(case_dir="butte_library", center=(9555.0, 11145.0), cases={"222": dict(uref=8.3, agl=3.0)}),
}
SECTORS = [5.0 + 10.0 * i for i in range(36)]
YAML = {"askervein": "askervein.yaml", "bolund": "bolund.yaml", "bsb": "butte.yaml"}
BOLUND_WATER = 0.75      # m: Bolund's water level in bolund.xyz (the blind comparison's case description)
SUMMIT_TOL = 100.0       # m: the Askervein summit lies within this of the hill-top mast HT
BOLUND_PAD_Y = 330.0     # m: bolund.xyz is padded with water out to |y| = this (the tif ends at |y| = 210 m)


# ---------------------------------------------------------------------------------------------------------------
def erf_grid_to_xyz(src, out):
    """extern_erf/askervein.txt (nx, ny, the x values, the y values, z with y fastest, as ERF and STEER read it)
    as x y z points."""
    with open(src) as f:
        vals = [float(v) for v in f.read().split()]
    nx, ny = int(vals[0]), int(vals[1])
    xs = vals[2:2 + nx]
    ys = vals[2 + nx:2 + nx + ny]
    zs = vals[2 + nx + ny:]
    if len(zs) != nx * ny:
        sys.exit(f"{src}: {len(zs)} heights, expected {nx} x {ny}")
    with open(out, "w") as f:
        f.write(f"# {os.path.basename(src)}: {nx} x {ny} points (the frame of the Askervein masts)\n")
        for i in range(nx):
            for j in range(ny):
                f.write(f"{xs[i]:.3f} {ys[j]:.3f} {zs[i * ny + j]:.3f}\n")
    return [(xs[i], ys[j], zs[i * ny + j]) for i in range(nx) for j in range(ny)]


def check_askervein_summit(points, masts_csv):
    """The summit of the written terrain lies at the hill-top mast HT (A0 of line A), within SUMMIT_TOL: a terrain
    read in the wrong order is the hill mirrored about y = x, with its summit about 830 m from HT."""
    with open(masts_csv) as f:
        ht = [r for r in csv.DictReader(f) if r["site"] == "askervein" and r["mast"] == "A0"]
    if not ht:
        sys.exit(f"{masts_csv}: no Askervein mast A0 (HT)")
    hx, hy = float(ht[0]["x"]), float(ht[0]["y"])
    sx, sy, sz = max(points, key=lambda p: p[2])
    dist = math.hypot(sx - hx, sy - hy)
    if dist > SUMMIT_TOL:
        sys.exit(f"askervein.xyz: the summit ({sx:.0f}, {sy:.0f}) m is {dist:.0f} m from HT ({hx:.0f}, {hy:.0f}) m, "
                 f"more than {SUMMIT_TOL:.0f} m; the terrain is not in the masts' frame")
    print(f"askervein.xyz: summit {sz:.1f} m at ({sx:.0f}, {sy:.0f}) m, {dist:.0f} m from HT")


def pad_bolund(path):
    """Extend bolund.xyz with water (z = 0.75 m) on the same 1 m spacing out to |y| = BOLUND_PAD_Y, so a square
    domain fits: the tif covers |y| <= 210 m only, and Bolund stands in the fjord there."""
    with open(path) as f:
        pts = [l for l in f if l.strip() and not l.startswith("#")]
    xs = sorted({float(l.split()[0]) for l in pts})
    ys = sorted({float(l.split()[1]) for l in pts})
    dy = ys[1] - ys[0]
    extra = []
    y = ys[-1] + dy
    while y <= BOLUND_PAD_Y + 1e-9:
        extra.append(y)
        y += dy
    y = ys[0] - dy
    while y >= -BOLUND_PAD_Y - 1e-9:
        extra.append(y)
        y -= dy
    with open(path, "a") as f:
        for y in extra:
            for x in xs:
                f.write(f"{x:.3f} {y:.3f} {BOLUND_WATER:.3f}\n")
    print(f"{path}: {len(extra)} rows of water added out to |y| = {BOLUND_PAD_Y} m")


def prepare(a):
    os.makedirs(a.workdir, exist_ok=True)
    wn = os.path.join(ROOT, "Tests", "Real_Terrain", "WindNinja2019", "windninja2019.py")
    subprocess.run([sys.executable, wn, "prepare", os.path.abspath(a.wntools), os.path.abspath(a.workdir)],
                   check=True)
    pad_bolund(os.path.join(a.workdir, "bolund.xyz"))
    pts = erf_grid_to_xyz(os.path.join(ROOT, "extern_erf", "askervein.txt"), os.path.join(a.workdir, "askervein.xyz"))
    check_askervein_summit(pts, os.path.join(a.workdir, "masts.csv"))
    for y in YAML.values():
        shutil.copyfile(os.path.join(HERE, y), os.path.join(a.workdir, y))
    print(f"{a.workdir}: terrain, masts.csv and the case files written")


# ---------------------------------------------------------------------------------------------------------------
# Pre-registered (README, written before the runs): the blend check's targets and the ensemble check's members.
UPSTREAM = {"askervein": 1800.0, "bolund": 180.0, "bsb": 3000.0}   # m upstream of domain.center along the case's
#                                         direction: where the wind is scaled to the case's inflow speed
BLEND_MAST_RMS = 0.02      # the blend check: RMS of |blend - direct| at the masts, over the inflow speed
BLEND_FIELD_RMS = 0.02     # the blend check: RMS over the interior columns, over the inflow speed
FACE_CELLS = 4             # columns next to each lateral face left out of the field statistics
SPREAD_DIRECTIONS = [-15.0, -10.0, -5.0, 0.0, 5.0, 10.0, 15.0]   # ensemble members: degrees about the case's
SPREAD_SPEEDS = [0.9, 1.0, 1.1]                                    # and times its inflow speed, equal weights
GRID_TOL = 1.0e-6          # m: the direct run's column centres must match the library's
THRESHOLDS = (0.25, 0.5, 1.0)   # m/s: columns where |blend - direct| exceeds each (counts reported)


def library_dir(workdir, site):
    return os.path.join(workdir, SITES[site]["case_dir"])


def upstream_point(site, direction):
    """(x, y) case frame: UPSTREAM[site] m from the domain centre towards where the wind comes from."""
    r = UPSTREAM[site]
    a = math.radians(direction)
    return (r * math.sin(a), r * math.cos(a))


def read_masts(workdir, site, case, x, y):
    """The case's masts inside the column centres x, y (case frame), and the number left out (outside them)."""
    path = os.path.join(workdir, "masts.csv")
    if not os.path.isfile(path):
        raise SystemExit("%s: not found; run library_validation.py prepare first" % path)
    with open(path) as f:
        rows = [r for r in csv.DictReader(f) if r["site"] == site and r["case"] == case]
    cx, cy = SITES[site]["center"]
    masts = [dict(r, xc=float(r["x"]) - cx, yc=float(r["y"]) - cy) for r in rows]
    bad = [m["mast"] for m in masts if abs(float(m["agl"]) - SITES[site]["cases"][case]["agl"]) > 1e-6]
    if bad:
        raise SystemExit("%s %s: masts %s are not at the case height %g m" % (site, case, ", ".join(bad),
                                                                          SITES[site]["cases"][case]["agl"]))
    inside = [m for m in masts if x[0] <= m["xc"] <= x[-1] and y[0] <= m["yc"] <= y[-1]]
    if not inside:
        raise SystemExit("%s %s: none of the %d masts is inside the domain's column centres" % (site, case, len(masts)))
    return inside, len(masts) - len(inside)


def direct_fields(workdir, site, case, height):
    """u, v (nx, ny) of the direct run at the case's direction and height, and the column centres."""
    from steer_library import index
    entry, stored, grid, _ = index.sector(os.path.join(library_dir(workdir, site), "dir_%03d" % int(case)),
                                          [height], None)
    if not entry["converged"]:
        raise SystemExit("%s %s: the direct run did not reach the steady verdict (%s)" % (site, case, entry["status"]))
    return stored["u"][0], stored["v"][0], grid["x"], grid["y"], entry


def scaled(u, v, x, y, site, case):
    """u, v scaled so that the horizontal speed at the upstream point is the case's inflow speed."""
    from steer_library.sample import at_point
    px, py = upstream_point(site, float(case))
    s = math.hypot(float(at_point(x, y, u, px, py)), float(at_point(x, y, v, px, py)))
    if not s > 0.0:
        raise SystemExit("%s %s: no wind at the upstream point (%g, %g) m" % (site, case, px, py))
    f = SITES[site]["cases"][case]["uref"] / s
    return u * f, v * f


def open_library(workdir, site):
    """The site's library; refused unless it holds exactly the 36 sectors (a direct run in it would make the
    blend at that direction the run itself)."""
    from steer_library import Library
    lib = Library(library_dir(workdir, site))
    dirs = sorted(float(s["direction"]) for s in lib.sectors)
    if dirs != SECTORS:
        raise SystemExit("%s: the library holds the sectors %s, not 5, 15, ..., 355; build it with --directions "
                         "$(seq 5 10 355)" % (library_dir(workdir, site), ", ".join("%g" % d for d in dirs)))
    return lib


def interior(a):
    return a[FACE_CELLS:-FACE_CELLS, FACE_CELLS:-FACE_CELLS]


def blend(a):
    import numpy as np
    from steer_library.sample import at_point
    ok = True
    if a.out:
        os.makedirs(a.out, exist_ok=True)
    print("Blend check: the 36-sector blend at the measured direction against the direct run")
    print("%-9s %4s %6s %9s %9s %9s %9s %9s  %s" % ("site", "case", "masts", "mast RMS", "mast max", "field RMS",
                                                    "field max", "ref", "columns |dS| > 0.25 / 0.5 / 1 m/s"))
    print("(masts: those inside the domain; the number outside it, left out, follows in brackets when any)")
    for site in ([a.site] if a.site else SITES):
        lib = open_library(a.workdir, site)
        for case, c in SITES[site]["cases"].items():
            h = c["agl"]
            du, dv, x, y, _ = direct_fields(a.workdir, site, case, h)
            if x.shape != lib.x.shape or y.shape != lib.y.shape or \
                    max(np.abs(x - lib.x).max(), np.abs(y - lib.y).max()) > GRID_TOL:
                raise SystemExit("%s %s: the direct run's mesh differs from the library's" % (site, case))
            du, dv = scaled(du, dv, x, y, site, case)
            w = lib.wind(float(case), 1.0, h)
            blu, blv = scaled(w["u"], w["v"], x, y, site, case)
            ds = np.hypot(blu, blv) - np.hypot(du, dv)
            dsi = interior(ds)
            masts, out = read_masts(a.workdir, site, case, x, y)
            dm = np.array([float(at_point(x, y, ds, m["xc"], m["yc"])) for m in masts])
            u0 = c["uref"]
            mast_rms, mast_max = float(np.sqrt(np.mean(dm ** 2))) / u0, float(np.abs(dm).max()) / u0
            f_rms, f_max = float(np.sqrt(np.mean(dsi ** 2))) / u0, float(np.abs(dsi).max()) / u0
            counts = " / ".join("%d" % int((np.abs(dsi) > t).sum()) for t in THRESHOLDS)
            m_ok, f_ok = mast_rms <= BLEND_MAST_RMS, f_rms <= BLEND_FIELD_RMS
            verdict = "pass" if m_ok and f_ok else "fail (mast)" if f_ok else "fail (field)" if m_ok else "fail"
            print("%-9s %4s %6s %8.2f%% %8.2f%% %8.2f%% %8.2f%% %8.2f  %s of %d  %s" % (
                site, case, "%d" % len(masts) + (" (%d)" % out if out else ""), 100 * mast_rms, 100 * mast_max,
                100 * f_rms, 100 * f_max, u0, counts, dsi.size, verdict))
            ok &= m_ok and f_ok
            if a.out:
                np.savez(os.path.join(a.out, "blend_%s_%s.npz" % (site, case)), x=x, y=y, ds=ds,
                         direct=np.hypot(du, dv), blend=np.hypot(blu, blv), ground=w["ground"])
    print("Blend check %s (targets: mast RMS <= %g %%, field RMS <= %g %%)"
          % ("PASS" if ok else "FAIL", 100 * BLEND_MAST_RMS, 100 * BLEND_FIELD_RMS))
    return 0 if ok else 1


def ensemble(a):
    import numpy as np
    from steer_library.sample import at_point
    print("Ensemble check: ensemble range at the masts (members: direction %+g to %+g degrees in 5, speed x %s)"
          % (SPREAD_DIRECTIONS[0], SPREAD_DIRECTIONS[-1], " ".join("%g" % s for s in SPREAD_SPEEDS)))
    rows = []
    if a.out:
        os.makedirs(a.out, exist_ok=True)
    for site in ([a.site] if a.site else SITES):
        lib = open_library(a.workdir, site)
        for case, c in SITES[site]["cases"].items():
            h, u0 = c["agl"], c["uref"]
            masts, out = read_masts(a.workdir, site, case, lib.x, lib.y)
            per_dir = []
            for dd in SPREAD_DIRECTIONS:
                d = (float(case) + dd) % 360.0
                w = lib.wind(d, 1.0, h)
                # each member is scaled at the upstream point of its own direction
                u, v = _scaled_dir(w, lib, site, d, u0)
                sp = np.hypot(u, v)      # the speed field interpolated to the masts, as in the blend check
                per_dir.append(np.array([float(at_point(lib.x, lib.y, sp, m["xc"], m["yc"])) for m in masts]))
            s_dir = np.array(per_dir)                                  # (directions, masts), at speed u0
            obs = np.array([float(m["speed"]) for m in masts])
            central = s_dir[SPREAD_DIRECTIONS.index(0.0)]
            lo_d, hi_d = s_dir.min(axis=0), s_dir.max(axis=0)
            lo_s, hi_s = lo_d * min(SPREAD_SPEEDS), hi_d * max(SPREAD_SPEEDS)
            in_d = (obs >= lo_d) & (obs <= hi_d)
            in_s = (obs >= lo_s) & (obs <= hi_s)
            in_v = (obs >= central * min(SPREAD_SPEEDS)) & (obs <= central * max(SPREAD_SPEEDS))
            rms = float(np.sqrt(np.mean((central - obs) ** 2)))
            print("%-9s %4s  masts %2d  central RMS %.2f m/s  inside (speed only) %2d = %3.0f %%  "
                  "(direction only) %2d = %3.0f %%  (direction and speed) %2d = %3.0f %%  mean width %.2f / %.2f m/s%s"
                  % (site, case, len(masts), rms, in_v.sum(), 100 * in_v.mean(), in_d.sum(), 100 * in_d.mean(),
                     in_s.sum(), 100 * in_s.mean(),
                     float((hi_d - lo_d).mean()), float((hi_s - lo_s).mean()),
                     "  (%d masts outside the domain left out)" % out if out else ""))
            for m, o, ce, a0, a1, b0, b1 in zip(masts, obs, central, lo_d, hi_d, lo_s, hi_s):
                rows.append(dict(site=site, case=case, mast=m["mast"], obs=o, central=ce, lo_dir=a0, hi_dir=a1,
                                 lo_all=b0, hi_all=b1))
    if a.out:
        with open(os.path.join(a.out, "ensemble_masts%s.csv" % ("_" + a.site if a.site else "")), "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            for r in rows:
                wr.writerow({k: ("%.4f" % v if isinstance(v, float) else v) for k, v in r.items()})
    return 0


def _scaled_dir(w, lib, site, direction, uref):
    """A member's wind scaled to uref at the upstream point of its own direction."""
    from steer_library.sample import at_point
    px, py = upstream_point(site, direction)
    s = math.hypot(float(at_point(lib.x, lib.y, w["u"], px, py)), float(at_point(lib.x, lib.y, w["v"], px, py)))
    if not s > 0.0:
        raise SystemExit("%s %g: no wind at the upstream point (%g, %g) m" % (site, direction, px, py))
    return w["u"] * uref / s, w["v"] * uref / s


COST_VERDICT = re.compile(r"^(?:steer|gust): (steady|not steady|diverged) after \d+ iterations \((\d+) over the run\)")


def cost(a):
    """Iterations per sector from each run's log: the verdict line's count over the run (a restart included) and
    the sum of the run's stage-account wall times. The coarse grid-sequencing levels are inside the count."""
    import numpy as np
    print("Cost record: iterations per sector")
    found = 0
    for site in SITES:
        d = library_dir(a.workdir, site)
        its, secs, ranks = [], [], set()
        for s in SECTORS:
            log = os.path.join(d, "dir_%03d" % int(s), "log.txt")
            n, wall = None, None
            if os.path.isfile(log):
                with open(log, encoding="utf-8", errors="replace") as fh:
                    for line in fh:
                        m = COST_VERDICT.match(line)
                        if m:
                            n = int(m.group(2))
                        elif line.startswith(("steer: stage account:", "gust: stage account:")):
                            wall = (wall or 0.0) + float(line.split(",")[1].split()[0])
                        elif line.startswith("MPI initialized with ") and "processes" in line:
                            ranks.add(int(line.split()[3]))
            if n is None:
                print("  %s: no verdict line (not run or not finished); not counted" % log)
                continue
            its.append(n)
            if wall is not None:
                secs.append(wall)
        if its:
            found += 1
            print("%-9s sectors %2d  iterations min %d median %d max %d total %d  wall %s (%d of %d runs)  ranks %s"
                  % (site, len(its), min(its), int(np.median(its)), max(its), sum(its),
                     "%.1f h" % (sum(secs) / 3600) if secs else "n/a", len(secs), len(its),
                     "/".join("%d" % r for r in sorted(ranks)) or "?"))
    return 0 if found == len(SITES) else 1


# ---------------------------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("wntools")
    p.add_argument("workdir")
    for name in ("blend", "ensemble"):
        q = sub.add_parser(name)
        q.add_argument("workdir")
        q.add_argument("--site", choices=list(SITES))
        q.add_argument("--out", help="folder for the npz / csv results")
    c = sub.add_parser("cost")
    c.add_argument("workdir")
    a = ap.parse_args(argv)
    from steer_library.index import LibraryError
    try:
        return {"prepare": prepare, "blend": blend, "ensemble": ensemble, "cost": cost}[a.cmd](a) or 0
    except LibraryError as err:
        sys.exit("library_validation.py %s: %s" % (a.cmd, err))


if __name__ == "__main__":
    sys.exit(main())
