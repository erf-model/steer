"""A nested case for one HRRR hour (tools/make_hrrr_case.py): set-up, run and comparison with HRRR.

Three one-way runs with the same layers: p0 (1 km cells, its checkpoint filled with HRRR), p1 (500 m, the patch's
parent) and patch (125 m cells over fine terrain). docs/walkthroughs/weather_model.rst describes them.
"""
import datetime as dt
import contextlib
import glob
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import time

import numpy as np

from . import dem, hrrr
from .errors import CaseError

DZ0, STRETCH = 10.0, 1.08
#         name, half width, cell, terrain point spacing, terrain margin (m)
LEVELS = (("p0", 28000, 1000, 500, 4000), ("p1", 25000, 500, 250, 2000), ("patch", 12500, 125, 62.5, 1000))
HALF = 12500.0                             # half width of the patch
HZ = [0, 10, 40, 90, 175, 300, 450, 650, 850, 1000, 1250, 1500, 2000, 2500, 3000]      # then every 500 m
TOOLS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
POLL = 10.0                                # seconds between two looks at a running patch
STEPS = ("p0", "p1", "force", "patch")     # the order of a case's steps
STALL = "stopped at iteration"             # how the message of a patch that the tool stopped begins
GAP = 200                                  # iterations between the plotfiles of a patch that is being run
MOVING = (0.25, 0.5, 1.0)                  # m/s: the changes of the wind speed that are counted, column by column
MOST = 0.01                                # share of columns above MOVING[0] up to which the wind is kept
STEADY, WITH_CARE, NOT_STEADY = "steady", "steady with care", "not steady"


class Stalled(CaseError):
    """The patch was stopped because its residual no longer fell."""


class Busy(CaseError):
    """Another process is running the case."""


def read_log(folder):
    path = os.path.join(folder, "log.txt")
    if not os.path.exists(path):
        return ""
    with open(path, errors="replace") as f:
        return f.read()


def heights(z):
    """Cell-centre heights above ground: the first centre is half a layer up, and the second (1 + r/2) layers."""
    return z - z[0] + (z[1] - z[0]) / (1 + STRETCH)


def centres(n):
    x = -HALF + 2 * HALF / n * (np.arange(n) + 0.5)
    return np.meshgrid(x, x)


def last_plot(folder):
    """The plotfile with the highest number; not the plt00001.old.* that AMReX keeps of an earlier run."""
    p = [d for d in glob.glob(os.path.join(folder, "plt[0-9]*")) if re.search(r"plt\d+$", d)]
    return max(p, key=lambda d: int(re.search(r"\d+$", d)[0])) if p else None


def hold_height(zi, floor):
    """The height above ground from which a column is held to HRRR: HRRR's boundary-layer height, at least the floor."""
    return np.maximum(zi, floor)


def no_ground(hr, a, name):
    """Refuse a stable hour that is to take the ground's temperature from a cut-out that has none."""
    if a.stable_surface == "temperature" and hr.ground_theta() is None and np.median(hr.heat_flux()[hr.near]) < 0:
        raise CaseError(f"{name}: the ground cools (stable hour) and this cut-out has no ground temperature (it was "
                        "made before the tool kept it); give a cut-out that has one, or --stable-surface heat_flux")


def layers_top(n):
    return DZ0 * (STRETCH ** n - 1) / (STRETCH - 1)


def write_inputs(path, title, lines):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(f"# {title}\n# written by tools/make_hrrr_case.py\n")
        for ln in lines:
            f.write(ln + "\n" if ln.startswith("#") or not ln else "{:<28}= {}\n".format(*ln.split("=", 1)))


def cut_out(a, out, cycle, valid):
    """HRRR's cut-out of the case folder out, hrrr.npz: a.hrrr copied, or the download. Files left by a set-up that
    stopped are used again only for the same place and hour."""
    lat0, lon0 = a.lat, a.lon
    npz, asc = os.path.join(out, "hrrr.npz"), os.path.join(out, "dem.asc")
    if a.hrrr and not os.path.isfile(a.hrrr):
        raise CaseError(f"--hrrr: no file {a.hrrr}")
    if a.hrrr and os.path.realpath(a.hrrr) == os.path.realpath(npz):
        raise CaseError(f"--hrrr: {a.hrrr} is this case's own copy; leave --hrrr out, or give another --out")
    os.makedirs(out, exist_ok=True)
    request = dict(lat=lat0, lon=lon0, cycle=f"{cycle:%Y-%m-%d %H:%M}", lead=a.lead)
    asked = os.path.join(out, "request.json")
    if os.path.exists(npz) or os.path.exists(asc):
        try:
            with open(asked) as f:
                same = json.load(f) == request
        except (OSError, ValueError):
            same = False
        if not same:
            raise CaseError(f"--out: {out} holds hrrr.npz or dem.asc of another place or hour; give another folder, or "
                            "delete it")
    with open(asked, "w") as f:
        json.dump(request, f)

    if a.hrrr:
        shutil.copy(a.hrrr, npz)
        print(f"HRRR: {a.hrrr} (its hour is not checked against --valid)")
    elif not os.path.exists(npz):
        print(f"HRRR: cycle {cycle:%Y-%m-%d %H} UTC, {a.lead} h forecast, valid {valid:%Y-%m-%d %H} UTC", flush=True)
        grib = a.grib_dir or os.path.join(out, "_grib")
        with hrrr.LibraryMessages(os.path.join(out, "hrrr_fetch.log")):
            hrrr.fetch(f"{cycle:%Y-%m-%d %H:%M}", a.lead, lat0, lon0, npz, grib)
        if not a.grib_dir:
            shutil.rmtree(grib, ignore_errors=True)
    return npz


def terrain(a, out):
    """The terrain of the case folder out, dem.asc, 34 km around the centre: the download, or the file the hour driver
    shares between its hours (a.dem), linked."""
    lat0, lon0, asc = a.lat, a.lon, os.path.join(out, "dem.asc")
    shared = getattr(a, "dem", None)
    if shared and not os.path.exists(asc):
        try:
            os.symlink(os.path.relpath(shared, out), asc)
        except OSError:                            # no links on this file system
            shutil.copy(shared, asc)
    if not os.path.exists(asc):
        dlat, dlon = 34000.0 / 110950.0, 34000.0 / (111320.0 * math.cos(math.radians(lat0)))
        print("terrain: AWS Terrain Tiles", flush=True)
        dem.download((lat0 - dlat, lat0 + dlat, lon0 - dlon, lon0 + dlon), asc,
                     os.path.expanduser("~/.cache/steer/terrain_tiles"), sea_floor="zero",
                     date=f"{dt.date.today()}")
    return asc


def setup(a):
    """Write the case folder a.out: HRRR's cut-out and maps, the terrain, the three decks, run.sh and case.json."""
    lat0, lon0, out = a.lat, a.lon, os.path.abspath(a.out)
    if os.path.exists(os.path.join(out, "case.json")):
        raise CaseError(f"--out: {out} already holds a case; run it with --case {a.out} --run, or give another folder")
    try:
        valid = dt.datetime.strptime(a.valid, "%Y-%m-%d %H:%M")
    except ValueError:
        raise CaseError(f"--valid = '{a.valid}': write it as \"YYYY-MM-DD HH:00\" (UTC)")
    if valid.minute:
        raise CaseError(f"--valid = '{a.valid}': HRRR gives whole hours")
    cycle = valid - dt.timedelta(hours=a.lead)
    npz = cut_out(a, out, cycle, valid)
    asc = terrain(a, out)
    z = np.loadtxt(asc, skiprows=6)
    z = z[z > -1000]
    zero = math.floor(z.min() / 10.0) * 10.0
    relief = float(z.max() - zero)

    # HRRR's maps and numbers over the patch
    hr = hrrr.Hrrr(npz, lat0, lon0)
    m = hr.near
    if max(hr.x.min(), hr.y.min(), -hr.x.max(), -hr.y.max()) > -30000.0:
        raise CaseError(f"{a.hrrr or npz}: does not reach 30 km to every side of --lat {lat0}, --lon {lon0}")
    zi_max = float(hr.zi[m].max())
    deep = max(zi_max, getattr(a, "zi_all", 0.0))      # the hour driver: one mesh, that of its deepest hour
    layers = 42
    while layers_top(layers) < relief + max(3000.0, 1.5 * deep):           # the boundary layer and air above it
        layers += 1
    top = layers_top(layers)
    zdamp = max(0.7 * top, zi_max)         # held everywhere from here, by height above ground; never below HRRR's zi
    if top + 100.0 > hr.hg[-1]:
        hr = hrrr.Hrrr(npz, lat0, lon0, top)
    land = m & (hr.z0 > 0.005)             # water points would pull the one value of the parents far below the land's
    z0 = float(np.exp(np.log(hr.z0[land if land.sum() >= 4 else m]).mean()))
    hz = HZ + list(range(3500, int(top) + 500, 500))
    th = hr.mean_theta(HALF, zero, hz)
    q = hr.heat_flux()
    qm = float(np.median(q[m]))
    # The hold on the wind and turbulence starts at HRRR's boundary-layer height, and no lower than the floor: in
    # four night hours over steep ground a patch held from a shallow HRRR layer did not become steady, and did with a
    # floor of 300 m (docs/walkthroughs/weather_model.rst). The convection closure keeps HRRR's own height
    # (hrrr_zi.xyq).
    maps = [("zi", hr.zi, "%.2f"), ("z0", hr.z0, "%.5f"), ("flux", q, "%.6f")]
    hold = "zi"
    if a.hold_floor > 0:
        hold = "zi_hold"
        maps.append((hold, hold_height(hr.zi, a.hold_floor), "%.2f"))
    # A stable hour (the ground cools in the median over the patch): the surface layer takes the ground's temperature
    # from HRRR. A heat flux given to a stable surface layer has no friction velocity where the wind is light.
    ground = ["bc.surface_stability=heat_flux", f"bc.surface_heat_flux={qm:.4f}"]
    if qm < 0 and a.stable_surface == "temperature":
        no_ground(hr, a, a.hrrr or npz)
        theta_s = hr.ground_theta()
        maps.append(("thetas", theta_s, "%.4f"))
        ground = ["bc.surface_stability=surface_temperature", "bc.surface_temperature_file=../hrrr_thetas.xyq",
                  "bc.surface_stable_functions=qnse", "bc.surface_ustar_min=1.e-4"]
    for name, v, fmt in maps:
        np.savetxt(os.path.join(out, f"hrrr_{name}.xyq"), np.column_stack([hr.x, hr.y, v]), fmt=f"%.3f %.3f {fmt}",
                   header=f"x y {name}: HRRR points, metres from the centre (zi, zi_hold, z0 in m; flux in K m/s; "
                          "thetas in K)")

    # terrain files from the STEER case tool
    tmp = os.path.join(out, "_tool")
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    for lev, hw, cell, spacing, margin in LEVELS:
        with open(f"{tmp}/{lev}.yaml", "w") as f:
            f.write(f"""case: {{name: {lev}}}
domain: {{center_lat_lon: [{lat0}, {lon0}], half_width: {hw}, top: {top:.2f}}}
terrain: {{file: ../dem.asc, zero_level: {zero}, point_spacing: {spacing}, margin: {margin}}}
mesh: {{cell_size: {cell}, first_layer: {DZ0}, stretch_ratio: {STRETCH}, layers: {layers}, hierarchy_levels: 1}}
wind: {{speed: 8., height: 80., direction: 100.}}
surface: {{roughness: 0.05}}
""")
        r = subprocess.run([sys.executable, os.path.join(TOOLS, "make_steer_case.py"), f"{lev}.yaml", "--overwrite",
                            "--quiet"], cwd=tmp,
                           capture_output=True, text=True)
        if r.returncode:
            raise CaseError(f"the case tool failed for {lev}:\n{r.stdout}\n{r.stderr}")
        os.makedirs(os.path.join(out, lev), exist_ok=True)
        shutil.move(f"{tmp}/{lev}/terrain.xyz", os.path.join(out, lev, "terrain.xyz"))
    shutil.rmtree(tmp)
    patch_relief = float(np.ptp(np.loadtxt(os.path.join(out, "patch", "terrain.xyz"))[:, 2]))

    def common(hw, cell):
        n = int(2 * hw / cell)
        return [f"mesh.n_cell={n} {n} {layers}", f"mesh.prob_lo=-{hw}. -{hw}. 0.",
                f"mesh.prob_hi={hw}. {hw}. {top:.2f}",
                "mesh.max_grid_size=64", f"mesh.dz0={DZ0:g}.", f"mesh.stretch_ratio={STRETCH}",
                "terrain.type=xyz", "terrain.file=terrain.xyz", "terrain.smoothing=0",
                "bc.zlo=surface_layer", "bc.zhi=slip_wall",
                f"bc.rayleigh_zdamp={zdamp:.2f}", "bc.rayleigh_dampcoef=0.2", "io.write_checkpoint=1"]

    nest = [f"bc.{s}=nest" for s in ("xlo", "xhi", "ylo", "yhi")] + ["init.first_guess=nest"]
    mesh_only = ["steady.stage=none", "bc.theta_profile_z=0.", "bc.theta_profile=300."]
    write_inputs(f"{out}/p0/inputs", "p0: a mesh whose checkpoint is filled with HRRR; its own wind is not used",
                 common(28000, 1000) + mesh_only + [
                     f"bc.surface_z0={z0:.5g}", "bc.xlo=outflow", "bc.xhi=inflow", "bc.ylo=inflow", "bc.yhi=outflow",
                     "bc.inflow_profile=log_law", "bc.inflow_ustar=0.4445418031", "bc.inflow_z0=0.05",
                     "bc.inflow_direction=170.", "bc.rayleigh_fields=w", "init.first_guess=profile",
                     "init.alpha_h=1.", "init.alpha_v=0.5"])
    write_inputs(f"{out}/p1/inputs", "p1: HRRR on 500 m cells, the parent of the patch",
                 common(25000, 500) + mesh_only + nest + [
                     f"bc.surface_z0={z0:.5g}", "bc.rayleigh_fields=w", "bc.nest_parent=../p0/chk00000",
                     "terrain.nest_blend_width=2000."])
    hybrid = min(max(285.0, 2.5 * patch_relief), 0.4 * top)
    patch = common(12500, 125) + nest + [
        "bc.nest_parent=../p1/chk00000", "bc.nest_ratio=4", "terrain.nest_blend_width=1000.",
        "", "# Temperature: held to HRRR's; its buoyancy, or HRRR's pressure gradient, which contains it",
        "simplec.theta=" + ("frozen" if a.pressure_gradient else "frozen_buoyant"), f"forcing.theta0={round(th[1])}.",
        "bc.theta_profile_z=" + " ".join(f"{h}." for h in hz), "bc.theta_profile=" + " ".join(f"{v:.3f}" for v in th),
        "", "# Wind and turbulence above HRRR's boundary-layer height"
        + (f", and no lower than {a.hold_floor:g} m above ground" if a.hold_floor > 0 else "")
        + ": held to HRRR's, w towards zero",
        "bc.rayleigh_fields=u v w tke", "bc.rayleigh_reference=parent", "bc.rayleigh_height=above_ground",
        f"bc.rayleigh_zi_file=../hrrr_{hold}.xyq", "bc.rayleigh_zi_factor=1.", "bc.rayleigh_zi_depth=1.",
        "bc.rayleigh_parent_w=zero",
        "", "# Ground", "bc.surface_z0_file=../hrrr_z0.xyq", *ground, "bc.surface_heat_flux_file=../hrrr_flux.xyq",
        "", "# Turbulence", "turb.tke_floor=1e-06", "turb.max_geom_lscale=100.", "turb.realizability=0.309",
        "turb.nut_relax=0.5", f"turb.long_tail_length={a.long_tail:g}.", "turb.convective=zi_balance",
        "turb.convective_zi_file=../hrrr_zi.xyq", "convection.hybrid_sigma_max=0.1",
        f"convection.hybrid_height={hybrid:.0f}.",
        "", "# Forces", "forcing.coriolis=1", f"forcing.latitude={lat0}"]
    if a.pressure_gradient:
        patch.append("forcing.pressure_gradient_file=../hrrr_force.bin")
    patch += ["", "# Steady iteration", "steady.stage=simplec", "steady.sweep=lusgs", "steady.cfl_max=16.",
              "simplec.w_vnn_cap=16.", f"steady.max_iterations={a.max_iterations}", "io.turb_plot_file=turb"]
    write_inputs(f"{out}/patch/inputs", "patch: HRRR's hour over 125 m terrain", patch)
    if getattr(a, "fast", False):
        # The hour driver's first wind of every hour: the patch's first guess and no solve.
        mesh = [ln.replace("terrain.file=terrain.xyz", "terrain.file=../patch/terrain.xyz").replace(
            "io.write_checkpoint=1", "io.write_checkpoint=0") for ln in common(12500, 125)]
        write_inputs(f"{out}/fast/inputs", "fast: HRRR's wind over 125 m terrain, changed as little as possible to "
                     "conserve mass; no solve", mesh + mesh_only + nest + [
                         f"bc.surface_z0={z0:.5g}", "bc.rayleigh_fields=w", "bc.nest_parent=../p1/chk00000",
                         "bc.nest_ratio=4", "terrain.nest_blend_width=1000."])

    info = dict(lat=lat0, lon=lon0, valid=f"{valid:%Y-%m-%d %H:%M}", cycle=f"{cycle:%Y-%m-%d %H:%M}", lead=a.lead,
                hrrr_file=a.hrrr, layers=layers, top=round(top, 2), zero_level=zero,
                pressure_gradient=a.pressure_gradient, long_tail=a.long_tail, hold_floor=a.hold_floor,
                stable_surface=a.stable_surface, surface=ground[0].split("=")[1])
    with open(os.path.join(out, "case.json"), "w") as f:
        json.dump(info, f, indent=1)
    with open(os.path.join(out, "run.sh"), "w") as f:
        tool = shlex.quote(TOOLS + "/make_hrrr_case.py")
        f.write(f'#!/bin/bash\n# Runs what is left of this case and prints the comparison with HRRR.\n'
                f'"${{PYTHON:-{sys.executable}}}" {tool} \\\n'
                '    --case "$(cd "$(dirname "$0")" && pwd)" --run "$@"\n')
    os.chmod(os.path.join(out, "run.sh"), 0o755)

    zi = hr.zi[m]
    print(f"ground {z.min():.0f} to {z.max():.0f} m, patch relief {patch_relief:.0f} m; "
          f"{layers} layers up to {top:.0f} m")
    print(f"HRRR over the patch: boundary layer {zi.min():.0f} to {zi.max():.0f} m, heat flux {qm:.3f} K m/s, "
          f"roughness {z0:.3f} m")
    if a.hold_floor > 0 and (zi < a.hold_floor).any():
        print(f"the hold starts at {a.hold_floor:g} m above ground, not at HRRR's boundary-layer height, at "
              f"{100 * np.mean(zi < a.hold_floor):.0f} % of HRRR's points over the patch (--hold-floor)")
    if ground[0].endswith("=surface_temperature"):
        print("the ground cools (stable hour): the surface layer takes the ground's temperature from HRRR "
              "(--stable-surface)")
    elif qm < 0:
        print("WARNING: the ground cools (stable hour) and the surface layer takes HRRR's heat flux (--stable-surface "
              "heat_flux). One such hour over mountains stopped in the surface layer. Read the log before using the "
              "result.")
    elif (q[m] < 0).any():
        print(f"note: the ground cools at {100 * np.mean(q[m] < 0):.0f} % of HRRR's points over the patch")
    low = hr.h[:, m] < 3000.0
    if (hr.cloud[:, m][low] > hrrr.CLOUD).any():
        print("WARNING: HRRR has cloud water below 3 km here; the set-up is for dry air.")
    print("wrote", out)
    return out


def states(folder, n):
    """The plotfiles of the states that end at iteration n: n's and the two written before it by
    steady.plot_interval = GAP. Where n is not a multiple of GAP (a run that ended by itself) the one before those
    as well, so that the states always span 2 GAP iterations or more. None when one of them is missing."""
    m = GAP * ((n - 1) // GAP)
    first = m - GAP if n - m == GAP else m - 2 * GAP
    names = [os.path.join(folder, "plt%05d" % i) for i in list(range(first, m + 1, GAP)) + [n]]
    return names if first >= GAP and all(os.path.exists(os.path.join(p, "Header")) for p in names) else None


def ended(R, n):
    """Why a patch is stopped at iteration n, or "". R: its log's rows up to n as (iteration, largest velocity
    residual, r).
    frozen: r is at most 1e-4 over the last GAP iterations and was over the GAP iterations that ended 2 GAP
    earlier, and has fallen by less than a tenth between the two.
    stalled: from iteration 1200, r is above 1e-4 and the velocity residual is above 0.7 of its value 600 iterations
    earlier. Each value is a median over rows, so that one row does not decide."""
    def median(lo, hi, k):
        values = [row[k] for row in R if lo < row[0] <= hi]
        return statistics.median(values) if values else None

    r_now, r_then = median(n - GAP, n, 2), median(n - 3 * GAP, n - 2 * GAP, 2)
    if r_now is None or r_then is None:
        return ""
    if r_now <= 1e-4:
        if r_then <= 1e-4 and r_now > 0.9 * r_then:
            return f"frozen, residual r {r_now:.1e} against {r_then:.1e} {2 * GAP} iterations earlier"
        return ""
    now, then = median(n - 200, n, 1), median(n - 800, n - 600, 1)
    if n >= 1200 and then is not None and now > 0.7 * then:
        return f"stalled, residual {now:.1e} against {then:.1e} 600 iterations earlier"
    return ""


def movement(folder, n):
    """How much the wind of a patch still moves at iteration n: the largest change of the horizontal wind (the
    vector) between any two of its last states (states: three, or four), cell by cell, and its largest value in each
    column. None without the plotfiles."""
    names = states(folder, n)
    if names is None:
        return None
    fields = [hrrr.plotfile(p) for p in names]
    change = np.zeros(fields[0]["u"].shape)
    for a, A in enumerate(fields):                 # a wind that turns at one speed has changed too
        for B in fields[a + 1:]:
            change = np.maximum(change, np.hypot(A["u"] - B["u"], A["v"] - B["v"]))
    column = change.max(axis=0)
    j, i = np.unravel_index(column.argmax(), column.shape)
    k = change[:, j, i].argmax()
    return dict(states=[int(re.search(r"\d+$", p)[0]) for p in names], columns=int(column.size),
                over=[int((column > s).sum()) for s in MOVING], largest=float(column.max()),
                height=float(heights(fields[-1]["z"])[k, j, i]))


def moved(m):
    """One line of what movement found."""
    its = ", ".join(str(i) for i in m["states"][:-1]) + f" and {m['states'][-1]}"
    return (f"{m['over'][0]} of {m['columns']} columns changed by more than {MOVING[0]:g} m/s over iterations {its} "
            f"({m['over'][1]} by more than {MOVING[1]:g}, {m['over'][2]} by more than {MOVING[2]:g}); "
            f"largest change {m['largest']:.2f} m/s, {m['height']:.0f} m above ground")


def outcome(case):
    """What the last run of the case's patch ended as (patch/outcome.json): verdict, iterations, reason, moved. None
    for a patch that has not been run, or was run before the file was written."""
    try:
        with open(os.path.join(case, "patch", "outcome.json")) as f:
            out = json.load(f)
        return out if {"verdict", "iterations", "reason", "moved"} <= set(out) else None
    except (OSError, ValueError, TypeError):
        return None


def outcome_text(out):
    text = f"{out['verdict']} after {out['iterations']} iterations"
    notes = [out["reason"]] * bool(out["reason"]) + ([moved(out["moved"])] if out["moved"] else [])
    return text + (f" ({'; '.join(notes)})" if notes else "")


VERDICT = re.compile(r"(?:(?:not )?steady|diverged) after \d+ iterations")


def end(p):
    """Stop a solver and its ranks (its own process group); a rank that does not go within a minute is killed."""
    os.killpg(p.pid, signal.SIGTERM)
    try:
        p.wait(timeout=60)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        p.wait()


def solve(folder, a, watch=False):
    """Run STEER in a folder. With watch, the run writes a plotfile every GAP iterations (steady.plot_interval) and
    is stopped at one of them when it has stalled or is frozen (ended), once a later row is in the log (the plotfile
    is whole by then). Plotfiles older than the states that movement may compare are deleted as the run goes."""
    log = os.path.join(folder, "log.txt")
    for p in (glob.glob(f"{folder}/plt[0-9]*") + glob.glob(f"{folder}/chk[0-9]*") + glob.glob(f"{folder}/turb[0-9]*")):
        shutil.rmtree(p)                           # of an earlier run; AMReX would keep them under other names

    def stop(number, _):
        raise SystemExit(128 + number)

    # a closed terminal or a kill must reach the solver, which has its own process group
    old = {s: signal.signal(s, stop) for s in (signal.SIGTERM, signal.SIGHUP)}
    try:
        with open(log, "w") as f:
            p = subprocess.Popen(["mpiexec", "-n", str(a.ranks), a.steer, "inputs"]
                                 + [f"steady.plot_interval={GAP}"] * watch, cwd=folder, stdout=f,
                                 stderr=subprocess.STDOUT, start_new_session=True)
    except BaseException:                          # no launcher: the caller may go on, with its own handlers
        for s, handler in old.items():
            signal.signal(s, handler)
        raise
    row = re.compile(r"^\s*(\d+)\s+\S+\s+[a-z]\S*\s+(\S+)\s+(\S+)\s+(\S+)(?:\s+\S+){3}\s+(\S+)")
    why, seen = "", 0
    try:
        while p.poll() is None:
            time.sleep(POLL if watch else min(POLL, 1.0))
            if not watch:
                continue
            R = []
            for ln in read_log(folder).splitlines(True):
                g = row.match(ln) if ln.endswith("\n") else None
                if g:                              # the residual r is the 10th word; a share of cells may follow it
                    R.append((int(g[1]), max(float(g[i]) for i in (2, 3, 4)), float(g[5])))
            n = GAP * ((R[-1][0] - 1) // GAP) if R else 0
            if n <= seen:
                continue
            seen = n
            reason = ended([r for r in R if r[0] <= n], n)
            if reason and not VERDICT.search(read_log(folder)) and p.poll() is None:
                why = f"{STALL} {n}: {reason}"     # a run that has just ended by itself keeps its own verdict
                end(p)
                break
            for state in glob.glob(f"{folder}/plt[0-9]*"):
                if re.search(r"plt\d+$", state) and int(state[-5:]) < n - 2 * GAP:
                    shutil.rmtree(state, ignore_errors=True)
    except BaseException:
        if p.poll() is None:
            end(p)                                 # Ctrl-C: do not leave the solver behind
        raise
    finally:
        for s, handler in old.items():
            signal.signal(s, handler)
    text = read_log(folder)
    g = re.search(r"amrex::Abort[^\n]*", text)
    if g and "plot_interval" in g[0]:
        raise CaseError(f"the STEER of --steer ({a.steer}) does not know steady.plot_interval: build it from this "
                        "version of the repository")
    g = g[0] if g else (VERDICT.findall(text) or [""])[-1]
    return p.returncode == 0 and not why, why or (g[:300] if g else f"exit {p.returncode}")


def write_force(case, info):
    """HRRR's pressure-gradient force at the patch's cells; below 200 m above ground, its value at 200 m."""
    pl = last_plot(os.path.join(case, "heights"))
    h3 = heights(hrrr.plotfile(pl)["z"])
    x2, y2 = centres(h3.shape[2])
    hr = hrrr.Hrrr(os.path.join(case, "hrrr.npz"), info["lat"], info["lon"], info["top"])
    hr.pressure_force()
    hq = np.maximum(h3, 200.0)
    fx, fy = hr.at("pgx", x2, y2, hq), hr.at("pgy", x2, y2, hq)
    with open(os.path.join(case, "hrrr_force.bin"), "wb") as f:
        f.write(np.array(h3.shape[::-1], dtype="<i4").tobytes())
        f.write(np.concatenate([fx.ravel(), fy.ravel()]).astype("<f8").tobytes())


def run(case, info, a, parents_only=False):
    """Run what is left of the case (with parents_only, of p0 and p1). NAME.done holds the hash of the step's inputs:
    a step is run again when they have changed or a step before it was run (which takes the later steps' marks
    away)."""
    with locked(case):
        _run(case, info, a, parents_only)


@contextlib.contextmanager
def locked(case):
    """The case is this process's while the block runs; Busy when another process has it."""
    import fcntl
    with open(os.path.join(case, "run.lock"), "w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise Busy(f"--run: {case} is being run already")
        yield


def _run(case, info, a, parents_only=False):

    def step(name, label, sub, work):
        done, h = os.path.join(case, name + ".done"), hashlib.sha256()
        for part in ("inputs", "terrain.xyz"):
            with open(os.path.join(case, sub, part), "rb") as f:
                h.update(f.read())
        if os.path.exists(done):
            with open(done) as f:
                if f.read() == h.hexdigest():
                    print(f"{label}: present")
                    return
        for later in STEPS[STEPS.index(name):]:    # a step that fails leaves no later step marked as done
            if os.path.exists(os.path.join(case, later + ".done")):
                os.remove(os.path.join(case, later + ".done"))
        if os.path.exists(os.path.join(case, "patch", "outcome.json")):
            os.remove(os.path.join(case, "patch", "outcome.json"))      # nor the outcome of the patch it had
        t0 = time.time()
        note = work()
        with open(done, "w") as f:
            f.write(h.hexdigest())
        print(f"{label}: {note or 'done'} ({time.time() - t0:.0f} s)", flush=True)

    def steer_run(sub):
        ok, msg = solve(os.path.join(case, sub), a)
        if not ok:
            raise CaseError(f"{sub} failed: {msg} (see {case}/{sub}/log.txt)")

    def parent():
        steer_run("p0")
        hrrr.fill_parent(case, info)

    def cell_heights():
        os.makedirs(f"{case}/heights", exist_ok=True)
        shutil.copy(f"{case}/patch/terrain.xyz", f"{case}/heights/terrain.xyz")
        with open(f"{case}/patch/inputs") as f:
            t = "".join(ln for ln in f if not ln.startswith("forcing.pressure_gradient_file"))
        t = re.sub(r"(steady.max_iterations\s*=).*", r"\1 1", t)
        with open(f"{case}/heights/inputs", "w") as f:
            f.write(re.sub(r"(io.write_checkpoint\s*=).*", r"\1 0", t))
        steer_run("heights")
        write_force(case, info)

    def patch():
        folder, kept = f"{case}/patch", os.path.join(case, "patch", "outcome.json")
        ok, msg = solve(folder, a, watch=True)
        stopped = re.match(STALL + r" (\d+): (.*)", msg)
        if not ok and not stopped:
            raise CaseError(f"the patch did not finish: {msg} (see {case}/patch/log.txt)")
        if msg.startswith("diverged"):             # STEER ends such a run with status 0
            raise CaseError(f"the patch {msg} (see {case}/patch/log.txt)")
        g = re.match(r"(not )?steady after (\d+) iterations", msg)
        if not stopped and not g:
            return msg
        out = dict(verdict=STEADY, iterations=int(g[2]) if g else 0, reason="", moved=None)
        if stopped or g[1]:
            # STEER did not declare the patch steady: its wind is kept where it has stopped moving
            n = int(stopped[1]) if stopped else int(g[2])
            reason = stopped[2] if stopped else "steady.max_iterations reached"
            try:
                m = movement(folder, n)
            except (CaseError, OSError, ValueError, KeyError, IndexError) as e:
                m, reason = None, f"{reason}; its states could not be compared ({type(e).__name__}: {e})"
            care = m is not None and m["over"][0] <= MOST * m["columns"]
            out = dict(verdict=WITH_CARE if care else NOT_STEADY, iterations=n, moved=m, reason=reason)
        keep = os.path.join(folder, "plt%05d" % int(stopped[1])) if stopped else last_plot(folder)
        for old in glob.glob(f"{folder}/plt[0-9]*"):
            if re.search(r"plt\d+$", old) and old != keep:
                shutil.rmtree(old)                 # the earlier states, and one a stopped run was still writing
        with open(kept, "w") as f:
            json.dump(out, f, indent=1)
        if stopped and out["verdict"] == NOT_STEADY:
            raise Stalled(f"the patch did not finish: {STALL} {out['iterations']}: {out['reason']}" + (f"; {moved(out['moved'])}" if out["moved"] else "")
                          + f" (see {case}/patch/log.txt)")
        if out["verdict"] == NOT_STEADY:
            print("WARNING: the patch is not steady; its wind may still change. A larger steady.max_iterations in "
                  "patch/inputs, then --run, starts it again.")
        if out["verdict"] == WITH_CARE:
            print("WARNING: STEER did not declare the patch steady. Its wind is kept, to be used with care: it has "
                  f"stopped moving in all but {100 * MOST:g} % of the columns at most. That says the wind no longer "
                  "changes, not that it is right.")
        return outcome_text(out)

    step("p0", "p0 filled with HRRR", "p0", parent)
    step("p1", "p1", "p1", lambda: steer_run("p1"))
    if parents_only:
        return
    if info["pressure_gradient"]:
        step("force", "pressure-gradient force", "patch", cell_heights)
    step("patch", "patch", "patch", patch)


def fast(case, a):
    """Run the case's mass-consistent wind (fast/inputs; p1 must be there). Its result is fast/plt00000."""
    ok, msg = solve(os.path.join(case, "fast"), a)
    if not ok:
        raise CaseError(f"fast failed: {msg} (see {case}/fast/log.txt)")


def side_faces(case, sub="patch"):
    """What STEER added to the outward wind of every side face to close the mass balance (m/s), for p1 and the patch."""
    got = []
    for name in ("p1", sub):
        text = read_log(os.path.join(case, name))
        g = re.search(r"every nest face's outward velocity changed by (\S+) m/s", text)
        got.append(f"{name} {float(g[1]):+.2f}" if g else f"{name} none")
    return ", ".join(got)


def compare(case, info, sub="patch"):
    """The patch (or, sub = "fast", the mass-consistent wind) against HRRR by height above each model's ground, 2.5 km
    inside the faces, every 4th column. Prints the table, writes it (compare.txt, compare_fast.txt) and returns the
    10 m numbers."""
    from scipy.interpolate import LinearNDInterpolator
    pl = last_plot(os.path.join(case, sub))
    if not pl:
        raise CaseError(f"{case}/{sub} has no result yet")
    out = outcome(case) if sub == "patch" else None
    if out and out["verdict"] == NOT_STEADY and not os.path.exists(os.path.join(case, "patch.done")):
        raise CaseError(f"{case}/patch was stopped and is not steady ({outcome_text(out)}): its last state, "
                        f"{os.path.basename(pl)}, is not compared")
    F = hrrr.plotfile(pl)
    n = F["z"].shape[2]
    edge = int(2500 / (2 * HALF / n))
    sl = slice(edge, n - edge, 4)
    X, Y = (g[sl, sl] for g in centres(n))
    h = heights(F["z"])[:, sl, sl]
    sp = np.hypot(F["u"], F["v"])[:, sl, sl]
    hr = hrrr.Hrrr(os.path.join(case, "hrrr.npz"), info["lat"], info["lon"], info["top"])
    d = hr.d
    over = lambda v: LinearNDInterpolator(np.column_stack([hr.x, hr.y]), v)(X, Y)

    def at(z):
        z = np.broadcast_to(z, X.shape)
        return np.array([[np.interp(math.log(z[j, i]), np.log(h[:, j, i]), sp[:, j, i]) for i in range(X.shape[1])]
                         for j in range(X.shape[0])])

    rms = lambda e: math.sqrt(np.mean(e ** 2))
    log = read_log(os.path.join(case, sub))
    g = re.findall(r"(?:not )?steady after \d+ iterations", log)
    verdict = ("the mass-consistent wind, no solve" if sub == "fast" else outcome_text(out) if out
               else g[-1] if g else "no steady verdict")
    p10, h10 = at(10.0), over(np.hypot(d["sfc_u10"], d["sfc_v10"]).ravel())
    h1 = over(hr.h[0])
    p1, s1 = at(h1), over(np.hypot(d["nat_u"][0], d["nat_v"][0]).ravel())
    e = p10 - h10
    lines = [f"STEER {sub} against HRRR, valid {info['valid']} UTC: {verdict}",
             f"10 m wind: STEER {p10.mean():.2f}, HRRR {h10.mean():.2f} m/s; bias {e.mean():+.2f}, rms {rms(e):.2f}, "
             f"more than 1 m/s apart in {100 * np.mean(np.abs(e) > 1):.0f} %, "
             f"2 m/s in {100 * np.mean(np.abs(e) > 2):.0f} %"
             " of columns",
             f"HRRR's first level ({h1.mean():.1f} m): STEER {p1.mean():.2f}, HRRR {s1.mean():.2f} m/s; "
             f"bias {np.mean(p1 - s1):+.2f}, rms {rms(p1 - s1):.2f}",
             "height (m)   STEER    HRRR     rms"]
    hs = np.hypot(hr.horizontal("u", X, Y), hr.horizontal("v", X, Y))
    for z in (10, 30, 60, 100, 150, 250, 400, 600, 900, 1300, 1800, 2500):
        if z > h[-1].min():
            break
        p, q = at(float(z)), hs[:, :, int(z / hrrr.DH)]
        lines.append(f"{z:9d} {p.mean():8.2f} {q.mean():7.2f} {rms(p - q):7.2f}")
    lines.append(f"Outward wind added at the side faces to balance the mass (m/s): {side_faces(case, sub)}")
    lines.append("The difference is between two models; it is not an error against measurements.")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(case, "compare.txt" if sub == "patch" else f"compare_{sub}.txt"), "w") as f:
        f.write(text + "\n")
    return dict(steer_10m=float(p10.mean()), hrrr_10m=float(h10.mean()), bias=float(e.mean()), rms=rms(e))
