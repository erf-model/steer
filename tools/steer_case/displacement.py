"""Heights above the vegetation, and the same heights above STEER's ground (``wind.height_above``).

WindNinja measures its input and output heights from the top of the vegetation; at z_v above it its log law is

    U = u* / kappa  ln((z_v + h - d) / z0),    z0 = 0.1 h,  d = 0.75 h  (landscape.py),

with h the vegetation's height and d its displacement height. STEER's law has no displacement height,

    U = u* / kappa  ln((z + z0) / z0),

z the height above the ground. The two are the same wind when

    z = z_v + h - d - z0 = z_v + 0.15 h = z_v + 1.5 z0,

(exactly so for this neutral law; other profiles get the same shift), so a height above vegetation that acts as roughness is raised by 1.5 z0 (:func:`offset`): 3 m for a 20 m forest,
1.5 cm for grass of z0 = 1 cm. STEER's ground then stands for the plane d + z0 above the soil. The solver is not changed:
in its wall law d = 15 m would lie above the first cells. Where the trees are a canopy (their drag acts in the solve)
the ground is the soil, and the height above them is h + z_v (steer_library/vegetation.py).
"""
import copy

from . import landscape

GROUND, VEGETATION = "ground", "vegetation"
PER_ROUGHNESS = (1.0 - landscape.D_PER_HEIGHT) / landscape.Z0_PER_HEIGHT - 1.0        # (h - d - z0) / z0


def offset(z0):
    """How far (m) a height above vegetation of roughness length z0 (a number or an array) lies above STEER's height
    of the same value."""
    return PER_ROUGHNESS * z0


def apply(case, given, problems, plan):
    """(case, given) with wind.height above STEER's ground; copies where they differ. plan.height_notes for the summary.
    case_resolved.yaml then holds the height the run used, with wind.height_above: ground."""
    plan.height_notes = []
    w = case["wind"]
    if w["height_above"] == GROUND:
        return case, given
    tag = "wind.height_above = vegetation"
    z0 = w["upstream_roughness"] if w["upstream_roughness"] is not None else case["surface"]["roughness"]
    refused = []
    if w["height"] is None:
        refused.append("%s has no effect without wind.height" % tag)
    canopy = case["surface"]["canopy"]
    if w["upstream_roughness"] is None and (canopy["height_file"] is not None or canopy["patches_file"] is not None):
        refused.append("%s: with a canopy, give wind.upstream_roughness (surface.roughness is that of the ground under the "
                       "trees)" % tag)
    if z0 == "auto":
        refused.append("%s: not with wind.upstream_roughness = auto (each direction would have another height above the "
                       "ground; give it a number)" % tag)
    if w["speed_grid"] is not None or w["direction_grid"] is not None:
        refused.append("%s: not with wind.speed_grid (the vegetation differs from cell to cell; give grids at a height "
                       "above the ground)" % tag)
    if w["profile"] == "low_level_jet":
        refused.append("%s: not with wind.profile = low_level_jet (wind.height is the jet's height above the ground)" % tag)
    problems += refused
    if refused or z0 is None:                                          # no z0: _resolve_wind says so
        return case, given
    out = copy.deepcopy(case)
    height = w["height"] + offset(z0)
    out["wind"].update(height=height, height_above=GROUND)
    plan.height_notes.append("wind.height = %.6g m above the vegetation is %.6g m above STEER's ground (1.5 z0 more, z0 = %.6g m "
                             "upwind); the run and case_resolved.yaml have the second%s"
                             % (w["height"], height, z0, "" if case["stability"]["time"] is None else
                                ", and stability.time takes the wind at 10 m above STEER's ground"))
    return out, given - {"wind.height_above"}
