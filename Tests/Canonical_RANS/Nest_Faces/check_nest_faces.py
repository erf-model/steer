#!/usr/bin/env python3
"""Run a parent or a nested patch to steady and check the patch against its parent.

    check_nest_faces.py parent PREFIX -- COMMAND [ARGS ...]
    check_nest_faces.py patch PARENT_PLOTFILE PREFIX OX OY TOL_VEL TOL_TKE NET_LO NET_HI -- COMMAND [ARGS ...]
    check_nest_faces.py open  PARENT_PLOTFILE PREFIX OX OY TOL_VEL TOL_TKE NET_LO NET_HI -- COMMAND [ARGS ...]
    check_nest_faces.py same FIELD PLOTFILE_A PLOTFILE_B
    check_nest_faces.py frozen PARENT_PLOTFILE PREFIX OX OY TOL_THETA MIN_RANGE TOL_VEL TOL_TKE -- COMMAND [ARGS ...]
    check_nest_faces.py held PARENT_PLOTFILE PREFIX OX OY TOL_HELD MIN_FREE MIN_W -- COMMAND [ARGS ...]

COMMAND is run with io.plot_file=PREFIX_plt io.chk_file=PREFIX_chk appended
(the decks do not name their outputs).

parent: COMMAND must reach the steady verdict; its last plotfile and
checkpoint are copied to
PREFIX_plt_final and PREFIX_chk_final, the names the patch decks use (the
step in the name depends on the iteration count).

patch: COMMAND is the patch at refinement 2 2 1
whose cell (0, 0) is the low corner of parent cell (OX, OY). Checked:

1. the log names the nest faces and the net flux through them, with
   NET_LO <= |net flux / flux entering| <= NET_HI, removed before the pressure
   solve;
2. the first pressure correction converges: the divergence after it is at
   most 1e-8 x the divergence before. With zero-gradient p' on every lateral
   face this needs a boundary flux with no net, so it fails if the net flux
   is left in;
3. the run reaches the steady verdict;
4. the patch keeps the parent's flow: the mean of u, v and w over the 2 x 2
   patch cells of every parent cell is within TOL_VEL (m/s) of the parent
   cell's value (PARENT_PLOTFILE), and that of k within TOL_TKE (m2/s2). On
   flat ground the tolerance is the steady tolerance of the two runs; over a
   hill it bounds what the finer cells change.

open: a patch with an outflow face beside its nest faces. Check 1 requires the
log to report the net flux as not removed (the outflow face carries it); the
other checks are those of patch.

frozen: a patch with simplec.theta = frozen, which holds the parent run's
theta. COMMAND (which gives neither steady.max_iterations nor
simplec.theta) is run twice with simplec.theta=frozen appended: for one
iteration (PREFIX_one) and to steady (PREFIX). Checked:

1. the log says theta is frozen at the parent run's theta;
2. the long run reaches the steady verdict, and theta's residual is 0 in
   every row of both logs (theta is data);
3. theta of the steady run equals theta of the one-iteration run bit for bit
   (it does not change over the iterations);
4. it is the parent's theta: every patch cell is within TOL_THETA (K) of
   the parent's theta interpolated bilinearly on its level (weights 3/4 and
   1/4 at ratio 2). A shift by one level or one parent cell fails;
5. the test is not vacuous: on every level theta varies by more than
   MIN_RANGE (K) across the patch. On the hill case the held field's least
   range is 0.022 K (top level); a theta set from the sounding by height
   above the ground has 0.0015 K on the first level and differs from the
   held field by up to 0.28 K, so it fails checks 4 and 5;
6. check 4 of patch (u, v, w, k against the parent, TOL_VEL and TOL_TKE).

held: a patch that holds its parent's wind above a height given per column (bc.rayleigh_reference = parent with
bc.rayleigh_zi_file and bc.rayleigh_parent_w = zero), with theta frozen. The checker writes the map PREFIX_zi.xyz
(zi from 150 m to 260 m across the patch; the layer starts at zi and is at full rate from 2 zi) and runs COMMAND,
which gives none of these keys and whose hill is twice as tall as the parent's (inputs_hill_patch_held), three
times to steady: with simplec.theta=frozen and no layer (PREFIX_free), with the layer (PREFIX_held), and with the
layer and simplec.theta=frozen_buoyant (PREFIX_buoyant). The comparisons leave out the two cells next to each lateral face (the parent's values enter
there). Checked:

1. the two runs with the map print the map's line, with its least and largest zi;
2. the three runs reach the steady verdict;
3. above 2 zi of each column, u and v of PREFIX_held are within TOL_HELD (m/s) of the parent's, interpolated
   bilinearly on the level, and the largest |w| is at most 0.6 of that of PREFIX_free (w relaxes towards 0, while
   the parent's u and v, held beside it, still ask for the parent's w);
4. the layer is what holds them: without it (PREFIX_free) the taller hill moves u or v there by at least MIN_FREE
   and |w| reaches at least MIN_FREE;
5. below zi the layer adds nothing: in PREFIX_held the taller hill moves u or v there by at least MIN_FREE, and every
   column has cells there;
6. theta of PREFIX_buoyant equals theta of PREFIX_held bit for bit (both hold the parent's);
7. the buoyancy force acts: the largest |w| difference between PREFIX_buoyant and PREFIX_held below zi is at
   least MIN_W (m/s).

same: FIELD of two plotfiles on the same cells is equal bit for bit (no run).

The patch's last plotfile is copied to PREFIX_plt_final (for fcompare).
The exit code is the verdict.
"""
import glob
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
sys.dont_write_bytecode = True
import erf_plotfile  # noqa: E402


def run(cmd):
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1800)
    print(proc.stdout)
    if proc.returncode != 0:
        raise SystemExit(f"check_nest_faces: the run exited {proc.returncode}")
    return proc.stdout


def named(prefix, cmd):
    """cmd with its outputs named; the outputs of an earlier run removed (the last one is found by name)."""
    for d in glob.glob(prefix + "_plt[0-9]*") + glob.glob(prefix + "_chk[0-9]*"):
        shutil.rmtree(d)
    return cmd + [f"io.plot_file={prefix}_plt", f"io.chk_file={prefix}_chk"]


def keep_last(prefix, kind):
    dirs = sorted(d for d in glob.glob(f"{prefix}_{kind}[0-9]*") if os.path.isdir(d))
    if not dirs:
        raise SystemExit(f"check_nest_faces: no {prefix}_{kind}NNNNN was written")
    final = f"{prefix}_{kind}_final"
    shutil.rmtree(final, ignore_errors=True)
    shutil.copytree(dirs[-1], final)
    return final


def need_steady(log, bad):
    if not re.search(r"^steer: steady after \d+ iterations", log, re.M):
        bad.append("the run did not reach the steady verdict")


def parent(prefix, cmd):
    bad = []
    need_steady(run(named(prefix, cmd)), bad)
    if not bad:
        keep_last(prefix, "plt")
        keep_last(prefix, "chk")
    return bad


def patch(parent_plt, prefix, ox, oy, tol_vel, tol_tke, net_lo, net_hi, cmd, removed=True):
    log = run(named(prefix, cmd))
    bad = []
    if not re.search(r"^steer: nest faces: .* take the parent's u, v, w, theta and k", log, re.M):
        bad.append("the log does not name the nest faces")
    verdict = "removed before the pressure solve" if removed else r"not removed \(an outflow face carries it\)"
    m = re.search(r"^steer: nest faces: net outward flux (\S+) of the flux entering; " + verdict, log, re.M)
    if not m:
        bad.append("the log does not report the net flux as " + verdict.replace("\\", ""))
    else:
        net = abs(float(m.group(1)))
        print(f"check_nest_faces: |net flux| / flux entering = {net:.3e} (allowed {net_lo:g} to {net_hi:g})")
        if not net_lo <= net <= net_hi:
            bad.append(f"|net flux| / flux entering = {net:.3e} is outside [{net_lo:g}, {net_hi:g}]")
    m = re.search(r"^steer: initializer: .* divergence (\S+) before, (\S+) after", log, re.M)
    if not m:
        bad.append("the log has no initializer line")
    else:
        before, after = float(m.group(1)), float(m.group(2))
        print(f"check_nest_faces: divergence {before:.3e} before, {after:.3e} after")
        if not after <= 1.0e-8 * before:
            bad.append(f"the first pressure correction left a divergence of {after:.3e} ({before:.3e} before)")
    need_steady(log, bad)
    if bad:
        return bad

    return two_by_two(parent_plt, keep_last(prefix, "plt"), ox, oy, tol_vel, tol_tke)


def two_by_two(parent_plt, final, ox, oy, tol_vel, tol_tke):
    """The mean of u, v, w and k over the 2 x 2 patch cells of every parent cell against the parent cell's value."""
    bad = []
    fields = ["u", "v", "w", "tke"]
    hp, P = erf_plotfile.read_fields(parent_plt, fields)
    hq, Q = erf_plotfile.read_fields(final, fields)
    nx, ny, nz = [hq["hi"][d] - hq["lo"][d] + 1 for d in range(3)]
    pn = [hp["hi"][d] - hp["lo"][d] + 1 for d in range(3)]
    if nx % 2 or ny % 2 or nz != pn[2] or ox + nx // 2 > pn[0] or oy + ny // 2 > pn[1]:
        return [f"the patch ({nx} x {ny} x {nz}) does not fit the parent {pn} at ({ox}, {oy})"]
    for f in fields:
        worst, where = 0.0, None
        for i in range(nx // 2):
            for j in range(ny // 2):
                for k in range(nz):
                    mean = 0.25 * (Q[f][2 * i][2 * j][k] + Q[f][2 * i + 1][2 * j][k]
                                   + Q[f][2 * i][2 * j + 1][k] + Q[f][2 * i + 1][2 * j + 1][k])
                    d = abs(mean - P[f][i + ox][j + oy][k])
                    if not d <= worst:   # a NaN is kept
                        worst, where = d, (i + ox, j + oy, k)
        tol = tol_tke if f == "tke" else tol_vel
        print(f"check_nest_faces: {f}: max |2 x 2 mean - parent| = {worst:.3e} at parent cell {where} (allowed {tol:g})")
        if not worst <= tol:
            bad.append(f"{f}: the patch differs from its parent by {worst:.3e} at parent cell {where} (allowed {tol:g})")
    return bad


def frozen(parent_plt, prefix, ox, oy, tol_theta, min_range, tol_vel, tol_tke, cmd):
    bad = []
    logs = {}
    for name, count in ((prefix + "_one", 1), (prefix, 2000)):
        logs[name] = run(named(name, cmd) + ["simplec.theta=frozen", f"steady.max_iterations={count}"])
        if not re.search(r"^steer: theta frozen at the parent run's theta \(bc\.nest_parent\), interpolated: min \S+, "
                         r"max \S+, mean \S+ K$", logs[name], re.M):
            bad.append(f"{name}: the log does not say theta is frozen at the parent run's theta")
        # The iteration table: Iter CFL solver u v w tke theta p r.
        rows = re.findall(r"^\s*\d+\s+\S+\s+[a-z_]+\s+\S+\s+\S+\s+\S+\s+\S+\s+(\S+)\s+\S+\s+\S+\s*$", logs[name], re.M)
        if not rows:
            bad.append(f"{name}: the log has no iteration rows")
        elif any(float(r) != 0.0 for r in rows):
            bad.append(f"{name}: theta's residual is not 0 in every iteration (theta was solved)")
    need_steady(logs[prefix], bad)
    if bad:
        return bad
    final = keep_last(prefix, "plt")
    one = keep_last(prefix + "_one", "plt")
    hq, Q = erf_plotfile.read_fields(final, ["theta"])
    _, O = erf_plotfile.read_fields(one, ["theta"])
    hp, P = erf_plotfile.read_fields(parent_plt, ["theta"])
    q, o, pt = Q["theta"], O["theta"], P["theta"]
    nx, ny, nz = [hq["hi"][d] - hq["lo"][d] + 1 for d in range(3)]
    pn = [hp["hi"][d] - hp["lo"][d] + 1 for d in range(3)]
    if nx % 2 or ny % 2 or nz != pn[2] or ox + nx // 2 > pn[0] or oy + ny // 2 > pn[1]:
        return [f"the patch ({nx} x {ny} x {nz}) does not fit the parent {pn} at ({ox}, {oy})"]
    moved = sum(1 for i in range(nx) for j in range(ny) for k in range(nz) if not q[i][j][k] == o[i][j][k])
    print(f"check_nest_faces: theta differs from the one-iteration run's in {moved} of {nx * ny * nz} cells")
    if moved:
        bad.append(f"theta changed over the iterations in {moved} cells")
    # The parent's theta, bilinear on each level at the patch's cell centres (ratio 2: weights 3/4 and 1/4).
    def nb(n, o):
        return (o + n // 2, o + n // 2 - 1) if n % 2 == 0 else (o + n // 2, o + n // 2 + 1)
    worst, where = 0.0, None
    for i in range(nx):
        i0, i1 = nb(i, ox)
        for j in range(ny):
            j0, j1 = nb(j, oy)
            for k in range(nz):
                b = 0.75 * (0.75 * pt[i0][j0][k] + 0.25 * pt[i1][j0][k]) + 0.25 * (0.75 * pt[i0][j1][k] + 0.25 * pt[i1][j1][k])
                d = abs(q[i][j][k] - b)
                if not d <= worst:   # a NaN is kept
                    worst, where = d, (i, j, k)
    print(f"check_nest_faces: theta: max |patch - bilinear(parent)| = {worst:.3e} K at patch cell {where} (allowed {tol_theta:g})")
    if not worst <= tol_theta:
        bad.append(f"theta: the patch differs from the parent's interpolated theta by {worst:.3e} K at patch cell {where} "
                   f"(allowed {tol_theta:g})")
    least = min(max(q[i][j][k] for i in range(nx) for j in range(ny)) - min(q[i][j][k] for i in range(nx) for j in range(ny))
                for k in range(nz))
    print(f"check_nest_faces: theta: least range on a level = {least:.3e} K (needed above {min_range:g})")
    if not least > min_range:
        bad.append(f"theta varies by only {least:.3e} K on a level (needed above {min_range:g}): the test is vacuous")
    return bad + two_by_two(parent_plt, final, ox, oy, tol_vel, tol_tke)


def held(parent_plt, prefix, ox, oy, tol_held, min_free, min_w, cmd):
    bad = []
    zi_file = prefix + "_zi.xyz"
    with open(zi_file, "w") as f:
        # Points 50 m apart, from 50 m outside the patch (400..1200 m by 300..900 m).
        for jy in range(15):
            for ix in range(19):
                x, y = 350.0 + 50.0 * ix, 250.0 + 50.0 * jy
                f.write(f"{x} {y} {150.0 + 0.1 * (x - 400.0) + 0.05 * (y - 300.0)}\n")
    layer = ["bc.rayleigh_zdamp=700.", "bc.rayleigh_dampcoef=0.2", "bc.rayleigh_fields=u v w tke", "bc.rayleigh_reference=parent",
             "bc.rayleigh_height=above_ground", f"bc.rayleigh_zi_file={zi_file}", "bc.rayleigh_parent_w=zero",
             "terrain.idw_neighbors=4"]   # the map alone makes the interpolation's keys valid on an analytic hill
    runs = {"free": ["simplec.theta=frozen"], "held": ["simplec.theta=frozen"] + layer,
            "buoyant": ["simplec.theta=frozen_buoyant"] + layer}
    F = {}
    for name, extra in runs.items():
        log = run(named(f"{prefix}_{name}", cmd) + extra + ["steady.max_iterations=3000"])
        if not re.search(r"^steer: steady after \d+ iterations", log, re.M):
            bad.append(f"{name}: the run did not reach the steady verdict")
        said = re.search(r"^steer: bc\.rayleigh_zi_file: the Rayleigh layer also starts at 1 zi above the ground, zi min (\S+), "
                         r"max (\S+) m$", log, re.M)
        if name != "free" and not said:
            bad.append(f"{name}: the log does not print the map's line")
        elif name != "free" and not (149.0 < float(said.group(1)) < 160.0 and 250.0 < float(said.group(2)) < 261.0):
            bad.append(f"{name}: the map's zi runs from {said.group(1)} to {said.group(2)} m, not from about 150 to 260 m")
        w_line = re.search(r"^steer: bc\.rayleigh_parent_w = zero: the parent's layer relaxes w towards 0$", log, re.M)
        if (name != "free") != bool(w_line):
            bad.append(f"{name}: the line of bc.rayleigh_parent_w = zero is {'missing' if name != 'free' else 'printed'}")
        b_line = re.search(r"^steer: simplec\.theta = frozen_buoyant: the w equation keeps the buoyancy force of the held theta$",
                           log, re.M)
        if (name == "buoyant") != bool(b_line):
            bad.append(f"{name}: the line of simplec.theta = frozen_buoyant is {'missing' if name == 'buoyant' else 'printed'}")
    if bad:
        return bad
    for name in runs:
        hq, F[name] = erf_plotfile.read_fields(keep_last(f"{prefix}_{name}", "plt"), ["u", "v", "w", "theta", "z"])
    hp, P = erf_plotfile.read_fields(parent_plt, ["u", "v"])
    nx, ny, nz = [hq["hi"][d] - hq["lo"][d] + 1 for d in range(3)]

    def nb(n, o):
        return (o + n // 2, o + n // 2 - 1) if n % 2 == 0 else (o + n // 2, o + n // 2 + 1)
    def worse(a, b):
        return a if not b > a else b   # a NaN is kept

    def off_parent(name, i, j, k, i0, i1, j0, j1):
        d = 0.0
        for c in ("u", "v"):
            p = P[c]
            b = 0.75 * (0.75 * p[i0][j0][k] + 0.25 * p[i1][j0][k]) + 0.25 * (0.75 * p[i0][j1][k] + 0.25 * p[i1][j1][k])
            d = worse(d, abs(F[name][c][i][j][k] - b))
        return d
    aloft = {"held": 0.0, "free": 0.0}
    w_aloft = {"held": 0.0, "free": 0.0}
    low = 0.0
    n_above = n_below = 0
    dw = 0.0
    thin = False
    z = F["held"]["z"]
    for i in range(2, nx - 2):
        i0, i1 = nb(i, ox)
        for j in range(2, ny - 2):
            j0, j1 = nb(j, oy)
            zi = 150.0 + 0.1 * (25.0 * (i + 0.5)) + 0.05 * (25.0 * (j + 0.5))
            ground = z[i][j][0] - 0.5 * (z[i][j][1] - z[i][j][0]) / 1.04   # the first cell's centre is half a cell up
            below = 0
            for k in range(nz):
                h = z[i][j][k] - ground
                if h < 0.95 * zi:
                    below += 1
                    dw = worse(dw, abs(F["buoyant"]["w"][i][j][k] - F["held"]["w"][i][j][k]))
                    low = worse(low, off_parent("held", i, j, k, i0, i1, j0, j1))
                if h > 2.05 * zi:
                    n_above += 1
                    for name in aloft:
                        aloft[name] = worse(aloft[name], off_parent(name, i, j, k, i0, i1, j0, j1))
                        w_aloft[name] = worse(w_aloft[name], abs(F[name]["w"][i][j][k]))
            n_below += below
            thin = thin or below == 0
    print(f"check_nest_faces: above 2 zi ({n_above} cells): max |u, v - parent| = {aloft['held']:.3e} m/s with the layer "
          f"(allowed {tol_held:g}), {aloft['free']:.3e} without it (needed at least {min_free:g}); max |w| = "
          f"{w_aloft['held']:.3e} with it (allowed 0.6 of the next), {w_aloft['free']:.3e} without it (needed at least {min_free:g})")
    print(f"check_nest_faces: below zi ({n_below} cells): max |u, v - parent| = {low:.3e} m/s with the layer (needed at least {min_free:g})")
    if n_above < 500:
        bad.append(f"only {n_above} cells lie above 2 zi: the test is vacuous")
    if not aloft["held"] <= tol_held:
        bad.append(f"above 2 zi the held run differs from the parent by {aloft['held']:.3e} m/s (allowed {tol_held:g})")
    if not w_aloft["held"] <= 0.6 * w_aloft["free"]:
        bad.append(f"above 2 zi |w| of the held run is {w_aloft['held']:.3e} m/s, above 0.6 of the free run's {w_aloft['free']:.3e}")
    if not (aloft["free"] >= min_free and w_aloft["free"] >= min_free):
        bad.append(f"without the layer the difference above 2 zi is {aloft['free']:.3e} m/s and |w| {w_aloft['free']:.3e} "
                   f"(needed {min_free:g}): the test does not show the layer")
    if not low >= min_free:
        bad.append(f"below zi the held run differs from the parent by only {low:.3e} m/s (needed {min_free:g}): the patch "
                   "does not keep its own flow over its own hill")
    if thin:
        bad.append("a column has no cell below zi")
    moved = sum(1 for i in range(nx) for j in range(ny) for k in range(nz)
                if not F["buoyant"]["theta"][i][j][k] == F["held"]["theta"][i][j][k])
    print(f"check_nest_faces: theta of the buoyant run differs from the held run's in {moved} cells; below zi ({n_below} cells) "
          f"max |w difference| = {dw:.3e} m/s (needed at least {min_w:g})")
    if moved:
        bad.append(f"theta differs between the buoyant and the held run in {moved} cells")
    if not dw >= min_w:
        bad.append(f"the buoyancy force changes w by only {dw:.3e} m/s below zi (needed {min_w:g})")
    return bad


def same(field, a, b):
    ha, A = erf_plotfile.read_fields(a, [field])
    hb, B = erf_plotfile.read_fields(b, [field])
    if ha["lo"] != hb["lo"] or ha["hi"] != hb["hi"]:
        return [f"{a} and {b} do not cover the same cells"]
    n = [ha["hi"][d] - ha["lo"][d] + 1 for d in range(3)]
    diff = sum(1 for i in range(n[0]) for j in range(n[1]) for k in range(n[2]) if not A[field][i][j][k] == B[field][i][j][k])
    print(f"check_nest_faces: {field} differs in {diff} of {n[0] * n[1] * n[2]} cells")
    return [f"{field} of {a} and {b} differs in {diff} cells"] if diff else []


def main(argv):
    if len(argv) == 4 and argv[0] == "same":
        bad = same(argv[1], argv[2], argv[3])
        for b in bad:
            print("check_nest_faces: FAIL:", b)
        print("check_nest_faces:", "FAIL" if bad else "PASS")
        return 1 if bad else 0
    if "--" not in argv or not argv:
        print(__doc__)
        return 2
    sep = argv.index("--")
    args, cmd = argv[:sep], argv[sep + 1:]
    if not cmd:
        print(__doc__)
        return 2
    if args[0] == "parent" and len(args) == 2:
        bad = parent(args[1], cmd)
    elif args[0] in ("patch", "open") and len(args) == 9:
        bad = patch(args[1], args[2], int(args[3]), int(args[4]), *[float(a) for a in args[5:9]], cmd,
                    removed=args[0] == "patch")
    elif args[0] == "frozen" and len(args) == 9:
        bad = frozen(args[1], args[2], int(args[3]), int(args[4]), float(args[5]), float(args[6]), float(args[7]), float(args[8]), cmd)
    elif args[0] == "held" and len(args) == 8:
        bad = held(args[1], args[2], int(args[3]), int(args[4]), float(args[5]), float(args[6]), float(args[7]), cmd)
    else:
        print(__doc__)
        return 2
    for b in bad:
        print("check_nest_faces: FAIL: " + b)
    if not bad:
        print("check_nest_faces: PASS")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
