#!/usr/bin/env python3
"""Big Southern Butte, the seven side-on library sectors: steady and unsteady runs at 128 m.

    butte_side_on.py decks WORK --executable STEER [--sectors 5 15 ...] [--levels N] [--limiter L]
                            [--cell-size DX] [--unsteady] [--overwrite]
    butte_side_on.py steady WORK
    butte_side_on.py unsteady WORK

decks     writes one case folder per sector in WORK from WORK/butte.yaml (the
          Library_Validation case file, which names bsb.xyz; both are written
          by ../Library_Validation/library_validation.py prepare) through
          tools/make_steer_case.py, with
          mesh.hierarchy_levels = N (default 1: no grid sequencing; the
          make_steer_case default for this mesh is 3), the limiter L (van_leer,
          the default, or van_albada), horizontal cells of DX m (default 128,
          the case file's) and at most 2000 iterations, plus the probe
          file probes.txt (a 20 x 20 grid at 3 m above the ground, 512 m apart).
          The folder is s<DDD>_<limiter>_l<N>, or s<DDD>_<limiter>_unst with
          --unsteady, with _<DX>m appended when DX is not 128;
          the unsteady deck (backward Euler, 10 s steps to 6000 s,
          running means from 2000 s, a checkpoint and a plotfile every 60 steps)
          drops the near-ground upwind blend (an unsteady run refuses it),
          steady.max_iterations and the grid hierarchy. --overwrite writes into
          case folders that exist.
steady    prints, for every steady run in WORK (any folder with dir_<DDD>/log.txt
          and inputs whose steady.stage is not unsteady), the setting, the
          verdict, the last printed iteration and r there, r at iteration 1000 of
          the finest level, and the smallest and largest r over its printed
          iterations 600 to 1000 (the log prints every 10th iteration).
unsteady  prints, for every unsteady run in WORK, at the 400 probes: the standard
          deviation of the 3 m speed from unsteady.average_start to the end
          (largest, and the number of probes above 0.1 and 0.25 m/s), the largest
          swing (highest minus lowest speed) over the last 1000 s, the difference
          of the means over the two halves of the averaging time (RMS and
          largest), the three probes with the largest standard deviation with
          their 500 s means, and the mean against each steady run of the same
          sector (its last iteration and the mean of its last 500 iterations, or
          of all after iteration 0 if it has fewer): RMS and the counts of probes
          with |dS| > 0.25, 0.5 and 1 m/s. A steady run of another cell size is
          marked: its probes fall in other cells.
          Every mean speed is the speed of the mean wind vector, hypot(mean u,
          mean v), as a steady RANS field gives it.
Needs numpy for steady and unsteady.
"""
import argparse
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
MAKE = os.path.join(REPO, "tools", "make_steer_case.py")
SECTORS = (5, 15, 25, 165, 175, 195, 345)
LIMITERS = ("van_leer", "van_albada")
PROBE_SPACING = 512.0      # m: 20 x 20 probes over the 10.24 km square, at cell-group centres
PROBE_COUNT = 20
PROBE_HEIGHT = 3.0         # m above the ground, the height of the Butte masts
KEY = re.compile(r"^\s*([A-Za-z_][\w.]*)\s*=\s*(.*?)\s*(#.*)?$")

UNSTEADY_KEYS = """# Unsteady run (butte_side_on.py decks --unsteady)
unsteady.dt                 = 10.
unsteady.stop_time          = 6000.
unsteady.average_start      = 2000.
unsteady.plot_interval      = 60
unsteady.checkpoint_interval = 60
unsteady.probes_file        = probes.txt
io.write_checkpoint         = 1
"""


def probe_lines():
    half = 0.5 * PROBE_SPACING * PROBE_COUNT
    xs = [-half + PROBE_SPACING * (i + 0.5) for i in range(PROBE_COUNT)]
    return ["%.1f %.1f %.1f\n" % (x, y, PROBE_HEIGHT) for y in xs for x in xs]


def deck_keys(path):
    keys = {}
    with open(path) as f:
        for line in f:
            m = KEY.match(line)
            if m:
                keys[m.group(1)] = m.group(2)
    return keys


def to_unsteady(path):
    """The unsteady deck of a steady deck written by make_steer_case (one sector, one level)."""
    out = []
    with open(path) as f:
        lines = f.readlines()
    for line in lines:
        m = KEY.match(line)
        key = m.group(1) if m else None
        if key in ("steady.max_iterations", "convection.hybrid_sigma_max", "convection.hybrid_height",
                   "mesh.hierarchy_levels", "steady.sequencing", "io.write_checkpoint"):
            continue
        if key == "steady.stage":
            line = "steady.stage                = unsteady\n"
        out.append(line)
    out.append(UNSTEADY_KEYS)
    with open(path, "w") as f:
        f.writelines(out)


def cmd_decks(a):
    work = os.path.abspath(a.work)
    case = os.path.join(work, "butte.yaml")
    for f in (case, os.path.join(work, "bsb.xyz")):
        if not os.path.isfile(f):
            sys.exit("decks: no %s (run ../Library_Validation/library_validation.py prepare first)" % f)
    if a.cell_size not in (64.0, 128.0, 256.0):
        sys.exit("decks: --cell-size must be 64, 128 or 256 (the probe grid, 512 m apart from 256 m off the "
                 "domain edge, then lies on cell faces of every mesh)")
    if not os.path.isfile(a.executable):
        sys.exit("decks: --executable: no file %s" % a.executable)
    bad = [d for d in a.sectors if not 0 <= d < 360]
    if bad:
        sys.exit("decks: --sectors: %s not in [0, 360)" % " ".join(str(d) for d in bad))
    if len(set(a.sectors)) != len(a.sectors):
        sys.exit("decks: --sectors: a sector is given twice")
    if a.unsteady and a.levels != 1:
        sys.exit("decks: --unsteady needs --levels 1 (an unsteady run refuses grid sequencing)")
    for d in a.sectors:
        name = "s%03d_%s_%s" % (d, a.limiter, "unst" if a.unsteady else "l%d" % a.levels)
        if a.cell_size != 128.0:
            name += "_%gm" % a.cell_size
        cmd = [sys.executable, MAKE, case, "--strict", "--quiet", "--directions", "%d" % d, "--name", name,
               "--output-dir", work, "--set", "mesh.hierarchy_levels=%d" % a.levels, "--cell-size", "%g" % a.cell_size,
               "--set", "solver.max_iterations=2000", "--set", "run.executable=%s" % os.path.abspath(a.executable)]
        if a.limiter != "van_leer":
            cmd += ["--set", "steer_inputs.convection.limiter=%s" % a.limiter]
        if a.overwrite:
            cmd.append("--overwrite")
        if subprocess.run(cmd, cwd=work).returncode:
            sys.exit("decks: make_steer_case.py refused sector %d (above); fix the cause and run again with "
                     "--overwrite" % d)
        run_dir = os.path.join(work, name, "dir_%03d" % d)
        with open(os.path.join(run_dir, "probes.txt"), "w") as f:
            f.writelines(probe_lines())
        inputs = os.path.join(run_dir, "inputs")
        if a.unsteady:
            to_unsteady(inputs)
        else:
            with open(inputs, "a") as f:
                f.write("steady.probes_file          = probes.txt\n")
        print("%s: %s" % (name, os.path.relpath(inputs, work)))


def runs(work, stage):
    for log in sorted(glob.glob(os.path.join(work, "*", "dir_*", "log.txt"))):
        run_dir = os.path.dirname(log)
        suffix = os.path.basename(run_dir)[4:]
        if not suffix.isdigit() or not os.path.isfile(os.path.join(run_dir, "inputs")):
            continue
        keys = deck_keys(os.path.join(run_dir, "inputs"))
        if (keys.get("steady.stage") == "unsteady") != (stage == "unsteady"):
            continue
        sector = int(suffix)
        try:
            dx = ((float(keys["mesh.prob_hi"].split()[0]) - float(keys["mesh.prob_lo"].split()[0]))
                  / float(keys["mesh.n_cell"].split()[0]))
        except (KeyError, ValueError, IndexError):
            continue
        setting = "%s, %s level(s), %g m" % (keys.get("convection.limiter", "van_leer"),
                                             keys.get("mesh.hierarchy_levels", "1"), dx)
        yield os.path.basename(os.path.dirname(run_dir)), sector, run_dir, keys, setting, dx


def finest_residuals(log):
    """(iteration, r) of the finest level: the residual rows without a 'level N:' prefix (coarse levels print one).

    A row whose iteration is not above the last one starts the rows again (a second run in the same log)."""
    rows = []
    with open(log) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 4 or not f[0].isdigit() or f[2] not in ("lusgs", "zjacobi"):
                continue
            try:
                row = (int(f[0]), float(f[-1]))
            except ValueError:
                continue
            if rows and row[0] <= rows[-1][0]:
                rows = []
            rows.append(row)
    return rows


def cmd_steady(a):
    print("%-22s %6s  %-30s %-38s %10s %10s %21s" % ("run", "sector", "setting", "verdict", "last it", "r 1000",
                                                    "r 600-1000 (min, max)"))
    for name, sector, run_dir, keys, setting, dx in runs(a.work, "steady"):
        log = os.path.join(run_dir, "log.txt")
        verdict = "stopped"
        with open(log) as fh:
            for line in fh:
                if re.match(r"^(?:steer|gust): (steady|not steady|diverged) after", line):
                    verdict = line[6:].split(" (")[0].strip()
        rows = finest_residuals(log)
        last = "%d %.1e" % rows[-1] if rows else "-"
        r1000 = [r for i, r in rows if i == 1000]
        window = [r for i, r in rows if 600 <= i <= 1000]
        print("%-22s %6d  %-30s %-38s %10s %10s %21s" % (
            name, sector, setting, verdict, last, "%.1e" % r1000[0] if r1000 else "-",
            "%.1e, %.1e" % (min(window), max(window)) if window else "-"))


def read_probes(csv):
    """(time or iteration, u, v, probe lines) of a STEER probe file, or None with fewer than two complete rows.

    A row with the wrong number of fields (a line still being written) is skipped."""
    import numpy as np
    header, rows, probes = None, [], []
    with open(csv) as fh:
        for line in fh:
            if line.startswith("# probe "):
                probes.append(line.split(":", 1)[1].split("->")[0].split())
                continue
            if line.startswith("#"):
                continue
            f = line.strip().split(",")
            if header is None:
                header = f
                continue
            if len(f) != len(header):
                continue
            try:
                rows.append([float(x) for x in f])
            except ValueError:
                continue
    if header is None or len(rows) < 2:
        return None
    data = np.array(rows)
    iu = [k for k, h in enumerate(header) if h.endswith("_u")]
    iv = [k for k, h in enumerate(header) if h.endswith("_v")]
    return data[:, 0], data[:, iu], data[:, iv], probes


def cmd_unsteady(a):
    import numpy as np
    def vmean(u, v, sel):
        return np.hypot(u[sel].mean(0), v[sel].mean(0))

    steady, cache = {}, {}
    for name, sector, run_dir, keys, setting, dx in runs(a.work, "steady"):
        csv = os.path.join(run_dir, "plt_steady_probes.csv")
        if os.path.isfile(csv):
            steady.setdefault(sector, []).append((name, setting, dx, csv))
    for name, sector, run_dir, keys, setting, dx in runs(a.work, "unsteady"):
        csv = os.path.join(run_dir, "plt_probes.csv")
        got = read_probes(csv) if os.path.isfile(csv) else None
        if got is None:
            print("%s: no probe rows" % name)
            continue
        t, u, v, probes = got
        start = float(keys.get("unsteady.average_start", "0"))
        s = np.hypot(u, v)
        m = t >= start
        if m.sum() < 2:
            print("%s: fewer than two steps after %g s" % (name, start))
            continue
        if not np.isfinite(s).all():
            print("%s: the probe file holds values that are not finite" % name)
            continue
        sd = s[m].std(0)
        mean = vmean(u, v, m)
        last = t >= t[-1] - 1000.0
        swing = s[last].max(0) - s[last].min(0)
        print("%s (sector %d, %s, to t = %.0f s)" % (name, sector, setting, t[-1]))
        print("  std of the 3 m speed from %g s: largest %.2f m/s, probes above 0.1 / 0.25 m/s: %d / %d" % (
            start, sd.max(), (sd > 0.1).sum(), (sd > 0.25).sum()))
        print("  largest swing over the last 1000 s: %.2f m/s" % swing.max())
        mid = 0.5 * (start + t[-1])
        m1, m2 = m & (t < mid), t >= mid
        if m1.any() and m2.any():
            h = vmean(u, v, m1) - vmean(u, v, m2)
            print("  mean %.0f-%.0f s minus mean %.0f-%.0f s: RMS %.2f, largest %.2f m/s" % (
                start, mid, mid, t[-1], np.sqrt(np.mean(h ** 2)), abs(h).max()))
        for q in np.argsort(sd)[::-1][:3]:
            means = []
            for b in np.arange(0.0, t[-1], 500.0):
                sel = (t >= b) & (t < b + 500.0)
                if sel.any():
                    means.append(vmean(u[:, q], v[:, q], sel))
            x, y = (float(c) / 1000.0 for c in probes[q][:2])
            print("  probe %d (%.2f, %.2f) km, std %.2f: 500 s means %s" % (
                q + 1, x, y, sd[q], " ".join("%.1f" % w for w in means)))
        for sname, ssetting, sdx, scsv in steady.get(sector, []):
            if scsv not in cache:
                cache[scsv] = read_probes(scsv)
            if cache[scsv] is None:
                print("  steady %s: no probe rows" % sname)
                continue
            it, su, sv, sprobes = cache[scsv]
            if [p[:3] for p in sprobes] != [p[:3] for p in probes]:
                print("  steady %s: other probe points, not compared" % sname)
                continue
            mark = "" if sdx == dx else " [other cell size: the probes fall in other cells]"
            n = min(500, len(it) - 1)
            for label, ss in (("last iteration %d" % it[-1], np.hypot(su[-1], sv[-1])),
                              ("mean of the last %d" % n, vmean(su, sv, slice(-n, None)))):
                d = ss - mean
                print("  steady %s (%s), %s: RMS %.2f m/s, |dS| > 0.25 / 0.5 / 1 m/s at %s probes%s" % (
                    sname, ssetting, label, np.sqrt(np.mean(d ** 2)),
                    " / ".join(str(int((abs(d) > c).sum())) for c in (0.25, 0.5, 1.0)), mark))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("decks")
    d.add_argument("work")
    d.add_argument("--sectors", type=int, nargs="+", default=list(SECTORS))
    d.add_argument("--levels", type=int, choices=(1, 2, 3), default=1)
    d.add_argument("--limiter", choices=LIMITERS, default="van_leer")
    d.add_argument("--cell-size", type=float, default=128.0)
    d.add_argument("--unsteady", action="store_true")
    d.add_argument("--overwrite", action="store_true")
    d.add_argument("--executable", required=True)
    for name in ("steady", "unsteady"):
        sub.add_parser(name).add_argument("work")
    a = p.parse_args()
    {"decks": cmd_decks, "steady": cmd_steady, "unsteady": cmd_unsteady}[a.cmd](a)


if __name__ == "__main__":
    main()
