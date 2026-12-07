#!/usr/bin/env python3
"""The Narrow_Bump_2D case: a bump 16 m wide at the base, z = a cos^2(pi (x - 800) / 16) for |x - 800| <= 8 m, at
heights a = 2 to 64 m, on a terrain-following mesh and on a hybrid mesh with the same levels.

    narrow_bump.py prepare OUTDIR
        bump<a>.xyz for every height: 2 m spacing in x and a row at every node y (y = 0 to 32 m, every 4 m), so
        that every node (every 4 m in x) lies on a data point and takes the bump's own height (the terrain
        interpolation returns a point's height at the point itself).
    narrow_bump.py run OUTDIR -- LAUNCHER... STEER
        Every run of the sweep, one after the other, in OUTDIR/<run>/ (a run with a log that ends in a verdict is
        skipped): tf_a<a> and hy_a<a> steady for every height; tfu_a64, the terrain-following mesh at a = 64 m on
        the unsteady stage; and three controls of tf_a32 at most 3000 iterations: a fixed CFL of 0.25 and of 0.1
        (steady.ser_exponent = 0), and simplec.alpha_p = 0.5 with the default CFL ramp.
    narrow_bump.py table OUTDIR
        The Markdown table of README.md from the logs.
    narrow_bump.py plot OUTDIR FIGDIR
        narrow_bump_residuals.png (r against the iteration at a = 16, 32 and 64 m) and narrow_bump_mesh.png (the
        cell centres and u near the bump at a = 32 m on both meshes; the terrain-following field is the one written
        when the run diverged).
"""
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DECK = os.path.join(HERE, "inputs_narrow_bump")
LEVELS = os.path.join(HERE, "zlevels_narrow_bump.txt")
XC, HALF, LX, DX = 800.0, 8.0, 2400.0, 4.0
HEIGHTS = (2, 4, 8, 16, 32, 64)
MAX_STEADY = 6000
HYBRID = ["terrain.representation=hybrid", "terrain.small_volfrac=0.1", "turb.shear_stencil=log_law"]
VERDICT = re.compile(r"steer: (steady|not steady|diverged) after (\d+) iterations")


def ground(x, a):
    s = abs(x - XC)
    return a * math.cos(0.5 * math.pi * s / HALF) ** 2 if s <= HALF else 0.0


def slope_deg(a):
    """The steepest slope of the profile a cos^2(pi s / 2 HALF), a pi / (2 HALF). The mesh report gives the slope
    between nodes, which is lower (76.0 deg at a = 32 m, 82.9 deg at a = 64 m)."""
    return math.degrees(math.atan(a * math.pi / (2.0 * HALF)))


def prepare(outdir):
    os.makedirs(outdir, exist_ok=True)
    for a in HEIGHTS:
        with open(os.path.join(outdir, f"bump{a}.xyz"), "w") as f:
            f.write(f"# narrow bump a = {a} m: z = a cos^2(pi (x - 800) / 16) for |x - 800| <= 8 m\n")
            for i in range(int(LX / 2) + 1):
                x = 2.0 * i
                for y in range(0, 36, 4):   # the node rows; ghost nodes take the periodic image
                    f.write(f"{x:.1f} {y:.1f} {ground(x, a):.5f}\n")


CONTROLS = {"cfl025": ["steady.ser_exponent=0", "steady.cfl0=0.25"],
            "cfl010": ["steady.ser_exponent=0", "steady.cfl0=0.1"],
            "alphap05": ["simplec.alpha_p=0.5"]}


def keys(mesh, a, stage="steady", max_iterations=MAX_STEADY, extra=()):
    """The command-line keys of one run (DECK gives the rest)."""
    out = [f"terrain.file=../bump{a}.xyz", f"mesh.zlevels_file={LEVELS}"]
    if stage == "steady":
        out += ["steady.stage=simplec", f"steady.max_iterations={max_iterations}",
                "convection.hybrid_sigma_max=0.1", f"convection.hybrid_height={2.5 * a:g}"]
    else:   # the unsteady stage refuses the near-ground blend
        out += ["steady.stage=unsteady", "unsteady.stop_time=600", "unsteady.cfl=1"]
    if mesh == "hy":
        out += HYBRID
    return out + list(extra)


def runs():
    out = []
    for a in reversed(HEIGHTS):
        out += [(f"tf_a{a}", "tf", a, "steady", ()), (f"hy_a{a}", "hy", a, "steady", ())]
    out.append(("tfu_a64", "tf", 64, "unsteady", ()))
    out += [(f"tf_a32_{n}", "tf", 32, "control", tuple(k)) for n, k in CONTROLS.items()]
    return out


def ended(log):
    """A log with a verdict (steady, not steady, diverged, or the unsteady stage's NaN stop)."""
    if not os.path.exists(log):
        return False
    with open(log, errors="replace") as f:
        text = f.read()
    return bool(VERDICT.search(text)) or "NaN or infinite" in text or "finalized" in text


def run(outdir, launch):
    for name, mesh, a, stage, extra in runs():
        d = os.path.join(outdir, name)
        log = os.path.join(d, "log.txt")
        if ended(log):
            print(f"{name}: done, skipped")
            continue
        shutil.rmtree(d, ignore_errors=True)   # no stale plotfiles from an unfinished run
        os.makedirs(d)
        if stage == "control":
            cmd = launch + [DECK] + keys(mesh, a, "steady", 3000, extra)
        else:
            cmd = launch + [DECK] + keys(mesh, a, stage)
        print(f"{name}: {' '.join(cmd)}", flush=True)
        with open(log, "w") as f:
            subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT, check=False)


def history(log):
    """(iteration, r) of every line of the iteration table."""
    out = []
    with open(log, errors="replace") as f:
        lines = f.readlines()
    for line in lines:
        p = line.split()
        if len(p) == 10 and p[0].isdigit() and p[2] in ("lusgs", "zjacobi"):
            out.append((int(p[0]), float(p[-1])))
    return out


def summary(log):
    with open(log, errors="replace") as f:
        text = f.read()
    m = VERDICT.search(text)
    step = re.search(r"max ground step / first layer thickness\s+= (\S+)", text)
    acct = re.search(r"stage account: (\d+) iterations, (\S+) s", text)
    unst = re.findall(r"steer: step (\d+): t = (\S+) s", text)
    return {"verdict": m.group(1) if m else ("NaN, stopped" if "NaN or infinite" in text else "none"),
            "iterations": int(m.group(2)) if m else None,
            "step": float(step.group(1)) if step else None,
            "seconds": float(acct.group(2)) if acct else None,
            "unsteady": (int(unst[-1][0]), float(unst[-1][1])) if unst else None}


def table(outdir):
    print("| a | Steepest slope (profile) | Ground step (first layers) | Terrain-following | Hybrid |")
    print("|---|---|---|---|---|")
    for a in HEIGHTS:
        tf = summary(os.path.join(outdir, f"tf_a{a}", "log.txt"))
        hy = summary(os.path.join(outdir, f"hy_a{a}", "log.txt"))

        def cell(s):
            if s["iterations"] is None:
                return "no verdict"
            text = f"{s['verdict']} after {s['iterations']}"
            return text if s["verdict"] == "steady" else f"**{text}**"
        print(f"| {a} m | {slope_deg(a):.1f}° | {tf['step']:.1f} | {cell(tf)} | {cell(hy)} |")
    u = summary(os.path.join(outdir, "tfu_a64", "log.txt"))
    if u["unsteady"]:
        print(f"\ntfu_a64 (unsteady): {u['verdict']} in physical step {u['unsteady'][0]} at t = {u['unsteady'][1]:g} s")
    for n, k in CONTROLS.items():
        log = os.path.join(outdir, f"tf_a32_{n}", "log.txt")
        if os.path.exists(log):
            s = summary(log)
            h = history(log)
            print(f"tf_a32_{n} ({' '.join(k)}): {s['verdict']} after {s['iterations']}; r at iteration 20: "
                  f"{dict(h).get(20, float('nan')):.3g}, last r {h[-1][1]:.3g}")


def plot(outdir, figdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
    import askervein_lines as al

    os.makedirs(figdir, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
    for ax, a in zip(axes, (16, 32, 64)):
        for mesh, label, style in (("tf", "terrain-following", "-"), ("hy", "hybrid", "--")):
            h = history(os.path.join(outdir, f"{mesh}_a{a}", "log.txt"))
            ax.semilogy([i for i, _ in h], [max(r, 1e-12) for _, r in h], style, label=label)
        ax.axhline(1e-4, color="0.6", lw=0.8)
        tf = summary(os.path.join(outdir, f"tf_a{a}", "log.txt"))
        if tf["verdict"] == "diverged":
            ax.annotate(f"terrain-following\ndiverged after {tf['iterations']}", xy=(0.35, 0.8),
                        xycoords="axes fraction", color="C0")
        ax.set_title(f"a = {a} m ({slope_deg(a):.0f} deg)")
        ax.set_xlabel("iteration")
        ax.set_ylim(1e-7, 1e3)
    axes[0].set_ylabel("r")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "narrow_bump_residuals.png"), dpi=150)
    plt.close(fig)

    a = 32
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, mesh, title in zip(axes, ("tf", "hy"), ("terrain-following", "hybrid")):
        cols = al.Columns(al.resolve(os.path.join(outdir, f"{mesh}_a{a}", "plt")))
        hd = cols.hdr
        i0, i1 = int((XC - 40.0) / DX) - 1, int((XC + 40.0) / DX) + 1
        j = (hd["hi"][1] - hd["lo"][1] + 1) // 2
        nk = 40
        xs, zs, us = [], [], []
        for i in range(i0, i1):
            u, _, z = cols.column(i, j)
            xs.append([(i + 0.5) * DX] * nk)
            zs.append(z[:nk])
            us.append(u[:nk])
        tr = lambda m: [list(r) for r in zip(*m)]  # noqa: E731
        X, Z, U = tr(xs), tr(zs), tr(us)
        norm = matplotlib.colors.TwoSlopeNorm(vmin=-4.0, vcenter=0.0, vmax=12.0)
        pc = ax.pcolormesh(X, Z, U, shading="gouraud", cmap="RdBu_r", norm=norm)
        for row_x, row_z in zip(X, Z):
            ax.plot(row_x, row_z, color="k", lw=0.25)
        gx = [XC - 40.0 + 0.5 * k for k in range(161)]
        ax.fill_between(gx, [ground(x, a) for x in gx], -5, color="0.35")
        st = summary(os.path.join(outdir, f"{mesh}_a{a}", "log.txt"))
        state = "steady" if st["verdict"] == "steady" else f"{st['verdict']}: last field"
        ax.set_title(f"{title}, a = {a} m\n({state}, iteration {st['iterations']})", fontsize=10)
        ax.set_xlabel("x (m)")
        ax.set_xlim(XC - 40.0, XC + 40.0)
        ax.set_ylim(0, 80)
        ax.set_aspect("equal")
    axes[0].set_ylabel("z (m)")
    fig.colorbar(pc, ax=axes, label="u (m/s); lines join the cell centres", shrink=0.85)
    fig.savefig(os.path.join(figdir, "narrow_bump_mesh.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def main(argv):
    if len(argv) >= 3 and argv[1] == "prepare":
        prepare(argv[2])
    elif len(argv) >= 5 and argv[1] == "run" and argv[3] == "--":
        prepare(argv[2])
        run(argv[2], argv[4:])
    elif len(argv) == 3 and argv[1] == "table":
        table(argv[2])
    elif len(argv) == 4 and argv[1] == "plot":
        plot(argv[2], argv[3])
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
