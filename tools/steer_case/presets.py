"""The mesh presets (``mesh.preset``) and the run without a solve (``solver.mode = mass_consistent``).

A preset asks for a number of horizontal cells, not for a cell size, so it
fits a domain of any extent. The counts and the rule for the size are those of
WindNinja's mass-conserving solver (src/ninja/mesh.cpp, Mesh::compute_cellsize;
a work of the US government, in the public domain):

    dx = (X + Y) / (2 sqrt(N)),

with X and Y the domain's lengths and N the target. The counts then go to the
nearest multiples of 8, as for ``mesh.cell_size``. The layers are STEER's own:
a first layer of 4 m and a growth ratio of at most 1.2, 1.15 or 1.1.

Without a solve STEER writes its first guess after the mass-consistent
adjustment to the terrain (``steady.stage = none``, ``init.projection = 1``),
as WindNinja's mass-conserving solver does. Two things differ from it: the vertical
weight of the adjustment (solver.initial_blend, 0.5 here and 1 in WindNinja's
neutral air), and the profile, which has one roughness for the whole domain.
"""
import math
import re

MESH = {"coarse": (4000, 1.2), "medium": (10000, 1.15), "fine": (20000, 1.1)}   # horizontal cells, growth ratio
FIRST_LAYER = 4.0         # m
VERTICAL = ("layers", "first_layer", "stretch_ratio")
FEW_CELLS = 24            # on the shorter side: noted below
HIGH_TERRAIN = 0.7        # of domain.top: noted above
TABLES = ("gryning", "low_level_jet")     # wind.profile: their tables hold k, no less than model.tke_floor
STEER_INPUTS = ("steady.stage", "init.projection", "init.first_guess")     # set by the mode
LOWEST_TOP = 10.0 * FIRST_LAYER          # m; below it the preset's layers are too few
TAG = "fast_"             # the output names of a run without a solve: fast_plt00000, fast_chk00000

# Keys that act in the solve alone. They choose how the steady state is reached or closed, so a run without a solve
# leaves them out of the deck and says so; what would be another flow is refused (check).
SOLVE_ONLY = ("model.", "solver.", "atmosphere.damping.", "output.turbulence_plotfile", "mesh.hierarchy_levels")
USED = ("solver.mode", "solver.initial_blend")


def cell_size(preset, length_x, length_y):
    """The horizontal cell size (m) of a preset over a domain of these lengths (m)."""
    # medium over a square is 100 cells, half-way between two multiples of 8: the last factor sends it up whatever
    # the round-off of the lengths
    return (length_x + length_y) / (2.0 * math.sqrt(MESH[preset][0])) * (1.0 - 1.0e-9)


def own_output(deck):
    """The folders a run without a solve writes, which its next run replaces; none under names of steer_inputs."""
    names = [deck.get("io.plot_file"), deck.get("io.chk_file")]
    return [name + "00000" for name in names if name and re.fullmatch(r"(\w[\w.-]*_)?%s(plt|chk)" % TAG, name)]


def mesh_choice(preset):
    """The case keys that switch a case to a preset, whatever mesh it has: {name: value or None (removed)}."""
    out = {"mesh.preset": preset, "mesh.cell_size": None}
    out.update(("mesh." + name, None) for name in VERTICAL)
    return out


def mesh_keys(case, frame, problems):
    """The mesh section with the preset's values in place of the keys it stands for."""
    m = dict(case["mesh"])
    preset = m["preset"]
    if preset is None:
        if m["cell_size"] is None:
            problems.append("mesh.cell_size: required (a number > 0), or mesh.preset")
            m["cell_size"] = frame.x_hi - frame.x_lo
        return m
    if m["cell_size"] is not None:
        problems.append("mesh.preset and mesh.cell_size are both given: use one")
    m["cell_size"] = cell_size(preset, frame.x_hi - frame.x_lo, frame.y_hi - frame.y_lo)
    top = case["domain"]["top"]
    if m["layers"] is not None and m["first_layer"] is None and m["stretch_ratio"] is None:
        if top is not None and top > m["layers"] * FIRST_LAYER:      # else uniform layers, thinner than the preset's first
            m["first_layer"] = FIRST_LAYER
    elif all(m[name] is None for name in VERTICAL):
        m["first_layer"], m["stretch_ratio"] = FIRST_LAYER, MESH[preset][1]
        if top is not None and top < LOWEST_TOP:
            problems.append("mesh.preset = %s: its first layer of %g m needs domain.top of at least %g m; give "
                            "mesh.layers" % (preset, FIRST_LAYER, LOWEST_TOP))
            m["layers"], m["first_layer"], m["stretch_ratio"] = 1, None, None
    return m


def check(case, given, problems, plan):
    """solver.mode = mass_consistent: refuses what only a solve can give; plan.unused lists the keys left out."""
    plan.mass_consistent = case["solver"]["mode"] == "mass_consistent"
    plan.unused = []
    if not plan.mass_consistent:
        return
    tag = "solver.mode = mass_consistent"
    if plan.drive != "inflow_only":
        problems.append("%s: not with wind.drive = %s (it needs a solve)" % (tag, plan.drive))
    if plan.theta != "neutral":
        problems.append("%s: not with atmosphere.theta = %s (the adjustment has no buoyancy, so no "
                        "stable wind.profile either)" % (tag, plan.theta))
    if plan.canopy is not None:
        problems.append("%s: not with surface.canopy or surface.landscape.trees = canopy (the drag acts in a solve)" % tag)
    if plan.buildings:
        problems.append("%s: not with surface.buildings (their walls act in a solve)" % tag)
    if case["nests"]:
        problems.append("%s: not with nests (use a smaller mesh.cell_size or a finer mesh.preset)" % tag)
    for key in STEER_INPUTS:
        if isinstance(case["steer_inputs"], dict) and key in case["steer_inputs"]:
            problems.append("steer_inputs.%s: not with %s (the mode sets it)" % (key, tag))
    plan.damping_start = None         # the Rayleigh layer acts in the solve: the terrain may reach into it
    plan.unused = sorted(k for k in given if k.startswith(SOLVE_ONLY) and k not in USED
                         and not (k == "model.tke_floor" and plan.profile in TABLES))
    if case["wind"]["upstream_roughness"] is not None:      # the profile's roughness; the ground's acts in the solve
        plan.unused += [k for k in ("surface.roughness", "surface.roughness_map.file", "surface.landscape.file")
                        if k in given]


def notes(plan):
    """The summary's notes on a preset's mesh and on a run without a solve."""
    out = []
    if plan.mesh_preset is not None and min(plan.nx, plan.ny) < FEW_CELLS:
        out.append("mesh.preset = %s: %d x %d cells over this long domain, few on the shorter side; mesh.cell_size gives more"
                   % (plan.mesh_preset, plan.nx, plan.ny))
    if not plan.mass_consistent:
        return out
    out.append("solver.mode = mass_consistent: no solve. The wind is the profile adjusted to the terrain so that it conserves "
           "mass; it has no wakes, no separation and no pressure or friction forces")
    if plan.unused:
        out.append("solver.mode = mass_consistent: not used without a solve: " + ", ".join(plan.unused))
    return out


def terrain_notes(plan, highest):
    """A note on terrain that leaves little air above it: the adjustment then speeds the wind up, or does not converge."""
    if not plan.mass_consistent or highest <= HIGH_TERRAIN * plan.top:
        return []
    return ["solver.mode = mass_consistent: the terrain reaches %.6g m, %.0f %% of domain.top; the wind has little room above "
            "it and the adjustment may not converge. Raise domain.top" % (highest, 100.0 * highest / plan.top)]
