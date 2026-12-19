#!/usr/bin/env python3
"""The veering hill with a column that turns 32 degrees: both face types at two box widths (README.md).

    strong_turning.py STEER OUTDIR [--np N] [--fresh]

Copies inputs_veering_hill_mio and inputs_veering_hill_io with z0 = 0.5 m, a 20 m cap on the length scale and
the geostrophic wind 16 degrees clockwise from x, and runs each on the decks' 5120 m box and on a 20480 m box
(256 x 256 x 32 cells), N ranks each (default 2), into OUTDIR/<faces>_<width>. Prints each run's iterations
and then, with compare_veering_hill.py, the differences from the wide mass inflow/outflow run over the central
5120 m x 5120 m. A run folder with a `done` file is read, not run again, unless --fresh is given.

Not a CTest: the two wide runs take about ten minutes each on two ranks.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

STRONG = {"bc.surface_z0": "0.5", "turb.max_geom_lscale": "20.",
          "forcing.ug": "9.613    # 10 m/s turned 16 degrees clockwise from x", "forcing.vg": "-2.756"}
WIDE = {"mesh.n_cell": "256 256 32", "mesh.prob_lo": "-10240. -10240. 0.", "mesh.prob_hi": "10240. 10240. 1600."}


def write_deck(src, dst, keys):
    """A copy of the deck with each key's line replaced (the reader refuses a key given twice)."""
    out, seen = [], set()
    for line in open(src).read().splitlines():
        key = line.split("=", 1)[0].strip()
        if key in keys and not line.lstrip().startswith("#"):
            out.append("%s = %s" % (key, keys[key]))
            seen.add(key)
        else:
            out.append(line)
    missing = set(keys) - seen
    if missing:
        sys.exit("%s: no line for %s" % (src, ", ".join(sorted(missing))))
    with open(dst, "w") as f:
        f.write("\n".join(out) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("steer"); p.add_argument("outdir")
    p.add_argument("--np", type=int, default=2); p.add_argument("--fresh", action="store_true")
    a = p.parse_args()
    steer = os.path.abspath(a.steer)
    runs = []
    for faces in ("mio", "io"):
        for width, extra in (("5km", {}), ("20km", WIDE)):
            cwd = os.path.join(a.outdir, "%s_%s" % (faces, width))
            os.makedirs(cwd, exist_ok=True)
            runs.append(cwd)
            if a.fresh or not os.path.exists(os.path.join(cwd, "done")):
                keys = dict(STRONG)
                keys.update(extra)
                write_deck(os.path.join(HERE, "inputs_veering_hill_%s" % faces), os.path.join(cwd, "inputs"), keys)
                for n in os.listdir(cwd):       # no plotfile of an earlier run may be read in place of this one's
                    if n == "done":
                        os.remove(os.path.join(cwd, n))
                    elif re.fullmatch(r"veering_plt\d+", n):
                        shutil.rmtree(os.path.join(cwd, n))
                cmd = ["mpiexec", "-n", str(a.np), steer, "inputs"] if a.np > 1 else [steer, "inputs"]
                with open(os.path.join(cwd, "log"), "w") as log:
                    rc = subprocess.call(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT)
                if rc != 0:
                    sys.exit("%s: steer exited with %d (see its log)" % (cwd, rc))
                open(os.path.join(cwd, "done"), "w").close()
            with open(os.path.join(cwd, "log")) as log:
                text = log.read()
            verdict = re.search(r"^steer: (steady after \d+ iterations|not steady after \d+ iterations)", text, re.M)
            print("%-10s %s" % (os.path.basename(cwd), verdict.group(1) if verdict else "no verdict"))
            sys.stdout.flush()
    ref = os.path.join(a.outdir, "mio_20km")
    others = [r for r in runs if r != ref]
    return subprocess.call([sys.executable, os.path.join(HERE, "compare_veering_hill.py"), "compare", ref] + others)


if __name__ == "__main__":
    sys.exit(main())
