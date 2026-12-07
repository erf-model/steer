#!/usr/bin/env python3
"""The CTests of Narrow_Bump_2D: the steady verdict on the terrain-following and the hybrid mesh.

    check_narrow_bump.py --set a32|a64 -- LAUNCHER... STEER DECK [FLAGS ...]

DECK is inputs_narrow_bump. The script writes the bumps with narrow_bump.py and runs, each in its own directory
(emptied first), the terrain-following run (tf) and the hybrid run (hy) of one height:
  a32  a = 32 m (81 deg): tf has no steady verdict within 1000 iterations (it diverges after 463, measured on
       4 ranks); hy "steady" within 2500 (1428).
  a64  a = 64 m (85 deg): tf no steady verdict within 600 (diverged after 216); hy "steady" within 3000 (1897).
The terrain-following run passes with "diverged" or "not steady": a change that only stops the divergence still
passes, one that makes the run steady fails and is to be reviewed and recorded in README.md. A steady run must
also end with exit code 0 (amrex.abort_on_unused_inputs and any later abort count). The terrain-following run drops
amrex.fpe_trap_invalid=1 from FLAGS, so that its overflow ends in STEER's verdict and not in the trap.
The exit code is the verdict.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import narrow_bump as nb  # noqa: E402

SETS = {"a32": (("tf_a32", "tf", 32, 1000, "no_steady"), ("hy_a32", "hy", 32, 2500, "steady")),
        "a64": (("tf_a64", "tf", 64, 600, "no_steady"), ("hy_a64", "hy", 64, 3000, "steady"))}


def main(argv):
    if len(argv) < 5 or argv[1] != "--set" or argv[2] not in SETS or argv[3] != "--":
        print(__doc__)
        return 2
    cmd = argv[4:]
    nb.prepare(os.getcwd())
    bad = []
    for name, mesh, a, limit, want in SETS[argv[2]]:
        shutil.rmtree(name, ignore_errors=True)
        os.makedirs(name)
        base = cmd
        if want == "no_steady":   # the run must reach its verdict, which the invalid-operation trap would stop
            base = [c for c in cmd if c != "amrex.fpe_trap_invalid=1"]
        full = base + nb.keys(mesh, a, "steady", limit)
        print("check_narrow_bump: in %s/: %s" % (name, " ".join(full)), flush=True)
        out = subprocess.run(full, cwd=name, check=False, capture_output=True, text=True, errors="replace")
        log = out.stdout + out.stderr
        with open(os.path.join(name, "log.txt"), "w") as f:
            f.write(log)
        m = nb.VERDICT.search(log)
        got = m.group(1) if m else "no verdict"
        its = int(m.group(2)) if m else None
        if want == "steady":
            good = got == "steady" and its <= limit and out.returncode == 0
            expect = "steady within %d, exit code 0" % limit
        else:
            good = got in ("diverged", "not steady") and its <= limit
            expect = "no steady verdict within %d" % limit
        print("  %s: %s %s after %s iterations, exit code %d (expected %s)"
              % ("ok" if good else "FAIL", name, got, its, out.returncode, expect))
        if not good:
            bad.append(name)
            sys.stdout.write(log[-3000:])
    if bad:
        print("check_narrow_bump: %d check(s) failed" % len(bad))
        return 1
    print("check_narrow_bump: all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
