"""The checker's own test: small decks that trip one check each, and siblings that do not.

A case is (name, base, deck text, present, absent[, extras]). `base` names one of the decks in BASES; the
text is added to it. `present` and `absent` list findings as "S key" or "S key checker", S being E (ERROR),
W (WARNING), A (ADVICE) or I (INFO). A case passes when every `present` finding is reported, no `absent` one
is, and no finding has the key "internal". `extras` is a dict: files (name -> text, written beside the deck),
dirs (directories made beside the deck), ranks, gpu, made_by_run, overrides.

    python3 tools/check_steer_inputs.py --self-test

tools/test_steer_input_checker.py runs the same table under unittest.
"""
import os
import struct
import tempfile

from . import check_deck
from .context import Options
from .findings import Severity

PLAIN = """mesh.n_cell = 16 16 8
mesh.prob_hi = 1600 1600 800
mesh.is_periodic = 1 1 0
"""
GUESS = PLAIN + "init.first_guess = profile\n"
SOLVE = GUESS + "steady.stage = simplec\n"
INFLOW = """mesh.n_cell = 16 16 8
mesh.prob_hi = 1600 1600 800
mesh.is_periodic = 0 1 0
bc.xlo = inflow
bc.xhi = outflow
init.first_guess = profile
steady.stage = simplec
"""
HILL = INFLOW + """terrain.type = agnesi
terrain.hill_height = 100
terrain.hill_half_width = 200
"""
NEST = """mesh.n_cell = 16 16 8
mesh.prob_lo = 400 400 0
mesh.prob_hi = 1200 1200 800
mesh.is_periodic = 0 0 0
bc.xlo = nest
bc.xhi = nest
bc.ylo = nest
bc.yhi = nest
init.first_guess = nest
bc.nest_parent = parent_chk
steady.stage = simplec
"""
UNSTEADY = GUESS + """steady.stage = unsteady
unsteady.dt = 1
unsteady.stop_time = 10
"""
BASES = {"plain": PLAIN, "guess": GUESS, "solve": SOLVE, "inflow": INFLOW, "hill": HILL, "nest": NEST,
         "unsteady": UNSTEADY}

PARENT = {"dirs": ("parent_chk",), "files": {"parent_chk/Header": "steer checkpoint\n"}}
TABLE = "0 0 0 300\n100 5 0 300\n800 10 0 300\n"
NEST_A = "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
JOINT = "STEER_JOINT 1\nfeedback %s\nexchanges %d\nouter 0x0p+0\nnest %s 0x0p+0 chk_a\n"
JOINT3 = "STEER_JOINT 3\nfeedback %s\nexchanges 4\nouter 0x0p+0\nwindow 0\n%snest a 0x0p+0 chk_a\n"
JOINT2 = "STEER_JOINT 2\nfeedback %s\nexchanges %d\nouter 0x0p+0\nwindow %s\nnest %s 0x0p+0 chk_a\n"

LARGE_XYZ = "mesh.n_cell = 128 128 32\nterrain.type = xyz\nterrain.file = t.xyz\n"
XYZ_FILE = "0 0 0\n1600 0 50\n0 1600 20\n1600 1600 80\n"
IMMERSED = "terrain.representation = immersed_forcing\nterrain.flat_height = 250\nbc.zlo = surface_layer\nsteady.sweep = zjacobi\n"

COLUMN = ("init.first_guess = column\nforcing.coriolis = 1\nforcing.latitude = 45\nforcing.geostrophic = 1\n"
          "forcing.ug = 10\nforcing.vg = 0\n")

LOWLAT = COLUMN.replace("forcing.latitude = 45", "forcing.latitude = 1.35")
EQUATOR = COLUMN.replace("forcing.latitude = 45", "forcing.latitude = 0")
SPONGE = "init.column_velocity_sponge_height = 600\n"

HYBRID_HILL = "terrain.type = agnesi\nterrain.hill_height = 100\nterrain.hill_half_width = 500\n"

PGF = "forcing.pressure_gradient_file = pg.bin\n"


def _pgf(nx, ny, nz):
    """A forcing.pressure_gradient_file of zeros for nx x ny x nz cells."""
    return struct.pack("<3i", nx, ny, nz) + bytes(16 * nx * ny * nz)


SLOPE = "steady.stage = none\ninit.slope_wind_file = s.bin\n"


def _slope(nx, ny):
    """An init.slope_wind_file of zeros for nx x ny columns."""
    return struct.pack("<2i", nx, ny) + bytes(24 * nx * ny)


CASES = [
    # --- the bases themselves ---------------------------------------------------------------------------
    ("base_plain", "plain", "", ["W steady.stage"], ["E *"]),
    ("base_guess", "guess", "steady.stage = none\n", [], ["E *", "W *"]),
    ("base_solve", "solve", "", ["I mesh.n_cell"], ["E *", "W *"]),
    ("base_inflow", "inflow", "", ["I bc.inflow_direction"], ["E *", "W *"]),
    ("base_hill", "hill", "", [], ["E *"]),
    ("base_nest", "nest", "", [], ["E *", "W *"], PARENT),
    ("base_unsteady", "unsteady", "", [], ["E *"]),
    # --- keys -------------------------------------------------------------------------------------------
    ("key_unknown", "solve", "steady.max_iteration = 10\n", ["E steady.max_iteration keys"], []),
    ("key_unknown_namespace", "solve", "stedy.max_iterations = 10\n", ["E stedy.max_iterations keys"], []),
    ("key_no_namespace", "solve", "max_iterations = 10\n", ["E max_iterations keys"], []),
    ("key_refavg", "solve", "refavg.file = a\n", ["E refavg.file keys"], []),
    ("key_amrex_passes", "solve", "amrex.fpe_trap_invalid = 1\n", [], ["E amrex.fpe_trap_invalid"]),
    ("key_repeated", "solve", "steady.max_iterations = 10\nsteady.max_iterations = 20\n",
     ["E steady.max_iterations keys"], []),
    ("key_once", "solve", "steady.max_iterations = 10\n", [], ["E steady.max_iterations"]),
    ("key_override_repeated", "solve", "steady.max_iterations = 10\n", ["E steady.max_iterations keys"], [],
     {"overrides": ("steady.max_iterations=20",)}),
    ("key_bc_not_read", "plain", "steady.stage = none\nbc.surface_z0 = 0.1\n", ["E bc.surface_z0 keys"], []),
    ("key_bc_read", "guess", "steady.stage = none\nbc.surface_z0 = 0.1\n", [], ["E bc.surface_z0"]),
    # --- values -----------------------------------------------------------------------------------------
    ("value_choice", "solve", "steady.sweep = jacobi\n", ["E steady.sweep values"], []),
    ("value_choice_ok", "solve", "steady.sweep = zjacobi\n", [], ["E steady.sweep"]),
    ("value_not_a_number", "solve", "steady.cfl_max = fast\n", ["E steady.cfl_max values"], []),
    ("value_range", "solve", "bc.surface_z0 = 0\n", ["E bc.surface_z0 values"], []),
    ("value_range_ok", "solve", "bc.surface_z0 = 0.03\n", [], ["E bc.surface_z0"]),
    # bc.theta_ref_height and turb.long_tail_ri_onset: their values and their no-effect rules
    ("theta_ref_height_bad", "solve", "bc.theta_profile_z = 0 1000\nbc.theta_profile = 300 310\nbc.theta_ref_height = terrain\n",
     ["E bc.theta_ref_height values"], []),
    ("theta_ref_height_ok", "solve", "bc.theta_profile_z = 0 1000\nbc.theta_profile = 300 310\nbc.theta_ref_height = absolute\n",
     [], ["E bc.theta_ref_height"]),
    ("theta_ref_height_uniform", "solve", "bc.theta_ref_height = absolute\n", ["E bc.theta_ref_height sounding"], []),
    ("cap_ramp_ok", "solve", "turb.realizability = 0.309\nturb.realizability_low = 0.25\n", [],
     ["E turb.realizability_low", "E turb.realizability_ramp_start", "E turb.realizability_ramp_end"]),
    ("cap_ramp_no_cap", "solve", "turb.realizability_low = 0.25\n", ["E turb.realizability_low turbulence"], []),
    ("cap_ramp_order", "solve", "turb.realizability = 0.309\nturb.realizability_low = 0.32\n", ["E turb.realizability_low turbulence"], []),
    ("cap_ramp_ends", "solve", "turb.realizability = 0.309\nturb.realizability_low = 0.25\nturb.realizability_ramp_end = 1.4\n",
     ["E turb.realizability_ramp_end turbulence"], []),
    ("cap_ramp_two_states", "solve", "turb.realizability = 0.309\nturb.realizability_low = 0.25\n"
     "turb.realizability_ramp_start = 1.05\nturb.realizability_ramp_end = 1.5\n", ["E turb.realizability_ramp_end turbulence"], []),
    ("cap_ramp_no_low", "solve", "turb.realizability_ramp_start = 1.6\n", ["E turb.realizability_ramp_start turbulence"], []),
    ("ri_onset_range", "solve", "turb.long_tail_length = 30\nturb.long_tail_ri_onset = 1e-7\n", ["E turb.long_tail_ri_onset values"], []),
    ("ri_onset_ok", "solve", "turb.long_tail_length = 30\nturb.long_tail_ri_onset = 0\n", [], ["E turb.long_tail_ri_onset"]),
    ("ri_onset_no_tail", "solve", "turb.long_tail_ri_onset = 0.02\n", ["E turb.long_tail_ri_onset turbulence"], []),
    # turb.convective: its values, the map it needs, the number of the other mode, and the held theta
    ("convective_bad", "solve", "turb.convective = on\n", ["E turb.convective values"], []),
    ("convective_no_map", "solve", "turb.convective = zi_fraction\n", ["E turb.convective turbulence"], []),
    ("convective_map_none", "solve", "turb.convective = none\nturb.convective_zi_file = zi.xyq\n",
     ["E turb.convective_zi_file turbulence"], []),
    ("convective_fraction_other_mode", "solve", "turb.convective_zi_file = zi.xyq\nturb.convective_fraction = 0.2\n",
     ["E turb.convective_fraction turbulence"], []),
    ("convective_theta_solved", "solve", "turb.convective_zi_file = zi.xyq\n", ["E turb.convective turbulence"], []),
    ("convective_off_ok", "solve", "turb.convective = none\n", [], ["E turb.convective"]),
    # init.slope_wind_file: the file, and the wind it needs
    ("slope_ok", "guess", SLOPE, [], ["E *", "W *"], {"files": {"s.bin": _slope(16, 16)}}),
    ("slope_missing", "guess", SLOPE, ["E init.slope_wind_file files"], []),
    ("slope_empty", "guess", "steady.stage = none\ninit.slope_wind_file = \"\"\n", ["E init.slope_wind_file files"], []),
    ("slope_other_mesh", "guess", SLOPE, ["E init.slope_wind_file files"], [], {"files": {"s.bin": _slope(16, 15)}}),
    ("slope_short", "guess", SLOPE, ["E init.slope_wind_file files"], [], {"files": {"s.bin": _slope(16, 16)[:-8]}}),
    ("slope_no_header", "guess", SLOPE, ["E init.slope_wind_file files"], [], {"files": {"s.bin": b"\x10\x00"}}),
    ("slope_no_wind", "plain", SLOPE, ["E init.slope_wind_file init"], [], {"files": {"s.bin": _slope(16, 16)}}),
    ("slope_restart", "plain", SLOPE + "io.restart = old00010\ninit.alpha_v = 0.5\nbc.surface_z0 = 0.1\n", [],
     ["E init.slope_wind_file", "E init.alpha_v", "E bc.surface_z0", "E io.restart"],
     {"files": {"s.bin": _slope(16, 16), "old00010/Header": "steer checkpoint\n"}, "dirs": ("old00010",)}),
    # forcing.pressure_gradient_file: the file's header and size against the mesh, and what it refuses
    ("pgf_ok", "solve", PGF, [], ["E forcing.pressure_gradient_file"], {"files": {"pg.bin": _pgf(16, 16, 8)}}),
    ("pgf_missing", "solve", PGF, ["E forcing.pressure_gradient_file files"], []),
    ("pgf_other_mesh", "solve", PGF, ["E forcing.pressure_gradient_file files"], [], {"files": {"pg.bin": _pgf(16, 8, 16)}}),
    ("pgf_short", "solve", PGF, ["E forcing.pressure_gradient_file files"], [], {"files": {"pg.bin": _pgf(16, 16, 8)[:-8]}}),
    ("pgf_no_header", "solve", PGF, ["E forcing.pressure_gradient_file files"], [], {"files": {"pg.bin": b"\x10\x00\x00\x00"}}),
    ("pgf_levels", "solve", PGF + "mesh.hierarchy_levels = 2\nmesh.max_grid_size = 8\n",
     ["E forcing.pressure_gradient_file forcing"], [], {"files": {"pg.bin": _pgf(16, 16, 8)}}),
    ("pgf_column", "solve", PGF + COLUMN, ["E forcing.pressure_gradient_file forcing"], [], {"files": {"pg.bin": _pgf(16, 16, 8)}}),
    ("pgf_immersed", "solve", PGF + IMMERSED, ["E forcing.pressure_gradient_file forcing"], [],
     {"files": {"pg.bin": _pgf(16, 16, 8)}}),
    ("pgf_long", "solve", PGF, ["E forcing.pressure_gradient_file files"], [], {"files": {"pg.bin": _pgf(16, 16, 8) + bytes(8)}}),
    ("pgf_abl_drive", "solve", PGF + "abl.drive = pressure_driven\n", ["E forcing.pressure_gradient_file forcing"], [],
     {"files": {"pg.bin": _pgf(16, 16, 8)}}),
    ("pgf_nests", "solve", PGF + NEST_A, ["E forcing.pressure_gradient_file forcing"], [], {"files": {"pg.bin": _pgf(16, 16, 8)}}),
    ("value_count", "solve", "mesh.max_grid_size = 8 8 8\n", ["E mesh.max_grid_size values"], []),
    ("value_flag", "solve", "io.write_plotfile = 2\n", ["E io.write_plotfile values"], []),
    ("value_tke_floor_small", "solve", "turb.tke_floor = 1e-20\n", ["E turb.tke_floor values"], []),
    ("value_tke_floor_zero", "solve", "turb.tke_floor = 0\n", [], ["E turb.tke_floor"]),
    # --- mesh -------------------------------------------------------------------------------------------
    ("mesh_corner_order", "plain", "mesh.prob_lo = 2000 0 0\n", ["E mesh.prob_hi mesh"], []),
    ("mesh_z_origin", "plain", "mesh.prob_lo = 0 0 10\n", ["E mesh.prob_lo mesh"], []),
    ("mesh_corner_ok", "plain", "mesh.prob_lo = -100 -100 0\n", [], ["E mesh.prob_lo", "E mesh.prob_hi"]),
    ("mesh_not_finite", "plain", "mesh.prob_lo = -inf 0 0\n", ["E mesh.prob_lo mesh"], []),
    ("mesh_z_periodic", "guess", "mesh.is_periodic = 1 1 1\n", ["E mesh.is_periodic mesh"], [],
     {"overrides": ()}),
    ("mesh_ratio_without_dz0", "plain", "mesh.stretch_ratio = 1.1\n", ["E mesh.stretch_ratio mesh"], []),
    ("mesh_ratio_with_dz0", "plain", "mesh.stretch_ratio = 1.1\nmesh.dz0 = 10\n",
     ["I mesh.stretch_ratio"], ["E mesh.stretch_ratio"]),
    ("mesh_dz0_too_thick", "plain", "mesh.dz0 = 200\n", ["E mesh.dz0 mesh"], []),
    ("mesh_dz0_ok", "plain", "mesh.dz0 = 20\n", ["I mesh.dz0"], ["E mesh.dz0"]),
    ("mesh_strong_stretch", "plain", "mesh.dz0 = 1\n", ["A mesh.dz0 mesh"], []),
    # STEER's Newton for the ratio (from 1.03) finds 4.85 for 8 layers from 0.01 m to 800 m, and fails for 0.001 m (6.81)
    # FILE = reads the named file in place, from the run's directory, as AMReX does
    ("file_include", "plain", "FILE = mesh.inc\n", [], ["E *"],
     {"drop": "mesh.n_cell mesh.prob_hi", "files": {"mesh.inc": "mesh.n_cell = 16 16 8\nmesh.prob_hi = 1600 1600 800\n"}}),
    ("file_include_checked", "plain", "FILE = mesh.inc\n", ["E mesh.dz0 mesh"], [], {"files": {"mesh.inc": "mesh.dz0 = 200\n"}}),
    ("file_include_missing", "plain", "FILE = nowhere.inc\n", ["E deck deck"], []),
    ("file_include_itself", "plain", "FILE = inputs\n", ["E deck deck"], []),
    ("mesh_newton_converges", "plain", "mesh.dz0 = 0.01\n", ["A mesh.dz0 mesh"], ["E mesh.dz0"]),
    ("mesh_newton_fails", "plain", "mesh.dz0 = 0.001\n", ["E mesh.dz0 mesh"], []),
    ("mesh_newton_ratio_given", "plain", "mesh.dz0 = 0.001\nmesh.stretch_ratio = 6.81\n", [], ["E mesh.dz0"]),
    # --- hierarchy and sequencing -----------------------------------------------------------------------
    ("levels_not_divisible", "solve", "mesh.n_cell = 18 16 8\nmesh.hierarchy_levels = 3\n",
     ["E mesh.n_cell hierarchy"], [], {"dedupe": "mesh.n_cell"}),
    ("levels_ok", "solve", "mesh.hierarchy_levels = 3\nmesh.max_grid_size = 8\n",
     ["I mesh.hierarchy_levels"], ["E mesh.n_cell", "E mesh.max_grid_size"]),
    ("levels_box_size", "solve", "mesh.hierarchy_levels = 3\nmesh.max_grid_size = 6\n",
     ["E mesh.max_grid_size hierarchy"], []),
    ("levels_one_cell", "solve", "mesh.hierarchy_levels = 5\nmesh.max_grid_size = 16\n",
     ["E mesh.hierarchy_levels hierarchy"], []),
    ("ratio4_ok", "solve", "mesh.hierarchy_levels = 2\nmesh.hierarchy_ratio = 4\nmesh.max_grid_size = 8\n",
     ["I mesh.hierarchy_levels"], ["E mesh.n_cell", "E mesh.max_grid_size", "E mesh.hierarchy_ratio"]),
    ("ratio4_box_size", "solve", "mesh.hierarchy_levels = 2\nmesh.hierarchy_ratio = 4\nmesh.max_grid_size = 6\n",
     ["E mesh.max_grid_size hierarchy"], []),
    ("ratio4_one_cell", "solve", "mesh.hierarchy_levels = 3\nmesh.hierarchy_ratio = 4\nmesh.max_grid_size = 16\n",
     ["E mesh.hierarchy_levels hierarchy"], []),
    ("ratio_one_level", "solve", "mesh.hierarchy_ratio = 4\n", ["E mesh.hierarchy_ratio hierarchy"], []),
    ("ratio_not_2_or_4", "solve", "mesh.hierarchy_levels = 2\nmesh.hierarchy_ratio = 3\nmesh.max_grid_size = 8\n",
     ["E mesh.hierarchy_ratio values"], ["I mesh.hierarchy_levels", "E mesh.n_cell", "E mesh.max_grid_size"]),
    # An invalid ratio with a sequencing deck: only the ratio is reported, as in STEER (no coarsest-level error).
    ("ratio_not_2_or_4_sequencing", "solve",
     "mesh.hierarchy_levels = 2\nmesh.hierarchy_ratio = 3\nmesh.max_grid_size = 8\nsteady.sequencing = 1\n",
     ["E mesh.hierarchy_ratio values"], ["I mesh.hierarchy_levels", "E steady.sequencing", "E mesh.n_cell"]),
    ("sequencing_needs_levels", "solve", "steady.sequencing = 1\n", ["E steady.sequencing hierarchy"], []),
    ("plot_interval_ok", "solve", "steady.plot_interval = 200\n", [], ["E steady.plot_interval"]),
    ("plot_interval_zero_anywhere", "solve", "steady.plot_interval = 0\nio.write_plotfile = 0\nsteady.sequencing = 1\n"
     "mesh.hierarchy_levels = 2\nmesh.max_grid_size = 8\n", [], ["E steady.plot_interval"]),
    ("plot_interval_negative", "solve", "steady.plot_interval = -1\n", ["E steady.plot_interval values"], []),
    ("plot_interval_no_plotfile", "solve", "steady.plot_interval = 5\nio.write_plotfile = 0\n",
     ["E steady.plot_interval steady"], []),
    ("plot_interval_sequencing", "solve", "steady.plot_interval = 5\nsteady.sequencing = 1\nmesh.hierarchy_levels = 2\n"
     "mesh.max_grid_size = 8\n", ["E steady.plot_interval steady"], []),
    ("plot_interval_unsteady", "solve", "steady.plot_interval = 5\nsteady.stage = unsteady\nunsteady.dt = 1\n"
     "unsteady.stop_time = 10\n", ["E steady.plot_interval unsteady"], []),
    ("sequencing_ok", "solve", "steady.sequencing = 1\nmesh.hierarchy_levels = 2\nmesh.max_grid_size = 8\n",
     [], ["E steady.sequencing"]),
    ("sequencing_drop_above_total", "solve",
     "steady.sequencing = 1\nmesh.hierarchy_levels = 2\nmesh.max_grid_size = 8\n"
     "steady.sequencing_drop_orders = 8\nsteady.residual_drop_orders = 4\n",
     ["E steady.sequencing_drop_orders hierarchy"], []),
    ("sequencing_key_alone", "solve", "steady.sequencing_drop_orders = 2\n",
     ["E steady.sequencing_drop_orders hierarchy"], []),
    ("levels_without_sequencing", "solve", "mesh.hierarchy_levels = 2\nmesh.max_grid_size = 8\n",
     ["A steady.sequencing hierarchy"], []),
    ("hierarchy_passes_alone", "solve", "terrain.hierarchy_passes = 2\n",
     ["E terrain.hierarchy_passes hierarchy"], []),
    # --- the immersed ground ----------------------------------------------------------------------------
    ("immersed_ok", "solve", IMMERSED, [], ["E *"]),
    ("immersed_first_layer", "solve", IMMERSED.replace("250", "50"), ["E terrain.flat_height immersed_terrain"], []),
    ("immersed_top_layer", "solve", IMMERSED.replace("250", "750"), ["E terrain.flat_height immersed_terrain"], []),
    ("immersed_no_height", "solve", IMMERSED.replace("terrain.flat_height = 250\n", ""),
     ["E terrain.flat_height immersed_terrain"], []),
    ("immersed_lusgs", "solve", IMMERSED.replace("zjacobi", "lusgs"), [], ["E steady.sweep"]),
    ("immersed_flat_no_advice", "solve", IMMERSED, [], ["W terrain.representation"]),
    ("immersed_hill_advice", "hill", IMMERSED, ["W terrain.representation immersed_terrain"], []),
    ("hybrid_hill_no_advice", "hill", IMMERSED.replace("immersed_forcing", "hybrid"), [], ["W terrain.representation"]),
    # App.cpp prints the advice on a fresh start only.
    ("immersed_hill_restart_no_advice", "hill", IMMERSED + "io.restart = old00010\n", [], ["W terrain.representation"],
     {"files": {"old00010/Header": "x\n"}}),
    # An immersed or hybrid ground needs mesh.hierarchy_levels = 1: no grid-sequencing advice for a large mesh.
    ("large_xyz_mesh_sequencing_advice", "solve", LARGE_XYZ, ["A mesh.hierarchy_levels"], [], {"files": {"t.xyz": XYZ_FILE}}),
    ("large_xyz_immersed_no_sequencing_advice", "solve", LARGE_XYZ + IMMERSED, [], ["A mesh.hierarchy_levels"],
     {"files": {"t.xyz": XYZ_FILE}}),
    ("large_xyz_hybrid_no_sequencing_advice", "solve", LARGE_XYZ + IMMERSED.replace("immersed_forcing", "hybrid"), [],
     ["A mesh.hierarchy_levels"], {"files": {"t.xyz": XYZ_FILE}}),
    ("immersed_z0_map", "solve", IMMERSED + "bc.surface_z0_file = z0.xyz\nterrain.idw_neighbors = 1\n", [], ["E *"],
     {"files": {"z0.xyz": "0 0 0.03\n800 0 0.3\n"}}),
    ("hybrid_z0_map", "solve", IMMERSED.replace("immersed_forcing", "hybrid") + "bc.surface_z0_file = z0.xyz\nterrain.idw_neighbors = 1\n", [], ["E *"],
     {"files": {"z0.xyz": "0 0 0.03\n800 0 0.3\n"}}),
    ("immersed_canopy", "solve", IMMERSED + "canopy.type = map\ncanopy.height_file = h.xyz\ncanopy.lai_file = lai.xyz\ncanopy.cd = 0.2\n", [], ["E *"],
     {"files": {"h.xyz": "0 0 20\n800 0 20\n", "lai.xyz": "0 0 3\n800 0 3\n"}}),
    ("immersed_canopy_heat", "solve", IMMERSED + "canopy.type = map\ncanopy.height_file = h.xyz\ncanopy.lai_file = lai.xyz\ncanopy.cd = 0.2\ncanopy.heat = fixed\ncanopy.leaf_theta = 300\n",
     ["E canopy.heat immersed_terrain"], [], {"files": {"h.xyz": "0 0 20\n800 0 20\n", "lai.xyz": "0 0 3\n800 0 3\n"}}),
    ("immersed_zref", "solve", IMMERSED + "bc.surface_zref = 20\n", ["E bc.surface_zref immersed_terrain"], []),
    ("immersed_wall_k", "solve", IMMERSED + "bc.surface_wall_k = source\n", ["E bc.surface_wall_k immersed_terrain"], []),
    # The column runs on one z0: under a map it needs init.column_z0, which has no effect without one.
    ("column_z0_map_missing", "solve", COLUMN + "bc.surface_z0_file = z0.xyz\n", ["E init.column_z0 init"], [],
     {"files": {"z0.xyz": "0 0 0.03\n1600 0 0.3\n"}}),
    ("column_z0_map_given", "solve", COLUMN + "bc.surface_z0_file = z0.xyz\ninit.column_z0 = 0.05\n", [],
     ["E init.column_z0"], {"files": {"z0.xyz": "0 0 0.03\n1600 0 0.3\n"}}),
    ("column_z0_without_map", "solve", COLUMN + "init.column_z0 = 0.05\n", ["E init.column_z0 init"], []),
    ("column_z0_negative", "solve", COLUMN + "bc.surface_z0_file = z0.xyz\ninit.column_z0 = -0.05\n",
     ["E init.column_z0"], [], {"files": {"z0.xyz": "0 0 0.03\n1600 0 0.3\n"}}),
    # The low-latitude column (ColumnSponge.H): below the cutoff it needs a sponge; cutoff 0 keeps Coriolis; latitude 0
    # is accepted for the sponge-driven column with an inflow face; a steady stable column is refused.
    ("lowlat_no_sponge", "solve", LOWLAT, ["E init.column_velocity_sponge_height init"], []),
    ("lowlat_sponge", "solve", LOWLAT + SPONGE, [], ["E init.column_velocity_sponge_height", "E forcing.latitude"]),
    ("lowlat_cutoff_zero", "solve", LOWLAT + "init.column_low_latitude_cutoff = 0\n", [],
     ["E init.column_velocity_sponge_height"]),
    ("lowlat_cutoff_range", "solve", LOWLAT + SPONGE + "init.column_low_latitude_cutoff = 31\n",
     ["E init.column_low_latitude_cutoff"], []),
    ("lowlat_stable_steady", "solve", LOWLAT + SPONGE + "init.column_mol = 200\n", ["E init.column_mol init"], []),
    ("equator_no_inflow", "solve", EQUATOR + SPONGE, ["E forcing.latitude forcing"], []),
    ("equator_inflow", "inflow", EQUATOR + SPONGE, [], ["E forcing.latitude"]),
    ("equator_no_column", "solve", "forcing.coriolis = 1\nforcing.geostrophic = 1\nforcing.ug = 10\n",
     ["E forcing.latitude forcing"], []),
    # The time-marching column: a given Obukhov length marches and holds; the held finish needs a non-neutral
    # surface; a marched L has no bulk Richardson bounds, and a heat-flux 3-D run takes the flux of the held column only.
    ("column_hold_neutral", "solve", COLUMN + "init.column_time = 3600\ninit.column_finish = hold_theta\n",
     ["E init.column_finish init"], []),
    ("column_hold_fixed_length", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\ninit.column_finish = hold_theta\n", [], ["E init.column_finish", "E init.column_mol"]),
    ("column_march_length_rib", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\ninit.column_rib_max = 0.1\n", ["E init.column_rib_max init"], []),
    ("column_march_length_flux_no_hold", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\nbc.surface_stability = heat_flux\n", ["E init.column_finish init"], []),
    ("column_march_length_flux_held", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\nbc.surface_stability = heat_flux\ninit.column_finish = hold_theta\n", [],
     ["E init.column_finish"]),
    # The stop at a first-cell theta: an unstable held column only, > 0.
    ("column_stop_theta_ok", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\ninit.column_finish = hold_theta\ninit.column_stop_theta = 300.8\n", [],
     ["E init.column_stop_theta"]),
    ("column_stop_theta_stable", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = 200\n"
     "init.column_time = 3600\ninit.column_finish = hold_theta\ninit.column_stop_theta = 300.8\n",
     ["E init.column_stop_theta init"], []),
    ("column_stop_theta_no_hold", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\ninit.column_stop_theta = 300.8\n", ["E init.column_stop_theta init"], []),
    ("column_stop_theta_zero", "solve", COLUMN + "init.column_stability = mol\ninit.column_mol = -200\n"
     "init.column_time = 3600\ninit.column_finish = hold_theta\ninit.column_stop_theta = 0\n",
     ["E init.column_stop_theta"], []),
    ("immersed_column_guess", "solve", IMMERSED + "init.first_guess = column\n",
     ["E init.first_guess immersed_terrain"], [], {"dedupe": "init.first_guess"}),
    ("lee_turn_body_fitted", "solve", "terrain.lee_turn = 0.25\n", ["E terrain.lee_turn immersed_terrain"], []),
    ("lee_turn_flat", "solve", IMMERSED + "terrain.lee_turn = 0.25\n", ["E terrain.lee_turn immersed_terrain"], []),
    ("lee_turn_ramp_off", "solve", IMMERSED + "terrain.type = agnesi\nterrain.hill_height = 100\nterrain.hill_half_width = 500\n"
     "terrain.lee_turn_ramp = 0.1\n", ["E terrain.lee_turn_ramp immersed_terrain"], []),
    ("immersed_arithmetic_mean", "solve", IMMERSED + "turb.face_mean = arithmetic\n", ["E turb.face_mean immersed_terrain"], []),
    ("hybrid_arithmetic_mean", "solve", IMMERSED.replace("immersed_forcing", "hybrid") + "turb.face_mean = arithmetic\n",
     ["E turb.face_mean immersed_terrain"], []),
    ("body_fitted_arithmetic_mean", "solve", "turb.face_mean = arithmetic\n", [], ["E turb.face_mean"]),
    ("lee_turn_hill", "solve", IMMERSED + "terrain.type = agnesi\nterrain.hill_height = 100\nterrain.hill_half_width = 500\n"
     "terrain.lee_turn = 0.25\nterrain.lee_turn_ramp = 0.1\n", [], ["E *"]),
    ("lee_turn_range", "solve", IMMERSED + "terrain.type = agnesi\nterrain.hill_height = 100\nterrain.hill_half_width = 500\n"
     "terrain.lee_turn = 0.3\n", ["E terrain.lee_turn"], []),
    ("immersed_keys_body_fitted", "solve", "terrain.flat_height = 250\n", ["E terrain.flat_height immersed_terrain"], []),
    ("immersed_hill", "solve", IMMERSED + "terrain.type = agnesi\nterrain.hill_height = 100\nterrain.hill_half_width = 500\n",
     [], ["E *"]),
    # Removed keys: unknown terrain keys, with their old default values too.
    ("immersed_slope_removed", "solve", IMMERSED + "terrain.immersed_slope = vertical\n", ["E terrain.immersed_slope keys"], []),
    ("immersed_side_walls_removed", "solve", IMMERSED + "terrain.immersed_side_walls = off\n",
     ["E terrain.immersed_side_walls keys"], []),
    ("immersed_wall_distance_removed", "solve", IMMERSED + "terrain.immersed_wall_distance = mean_height\n",
     ["E terrain.immersed_wall_distance keys"], []),
    ("immersed_open_faces", "inflow", IMMERSED, [], ["E mesh.is_periodic *"]),
    ("immersed_from_velocity", "inflow", IMMERSED + "bc.outflow_transport = from_velocity\n",
     ["E bc.outflow_transport immersed_terrain"], []),
    ("hybrid_ok", "solve", IMMERSED.replace("immersed_forcing", "hybrid").replace("250", "0")
     + "terrain.hybrid_half_width = 128\nterrain.smoothing = 1\n", [], ["E *"]),
    ("hybrid_no_height", "solve", IMMERSED.replace("immersed_forcing", "hybrid").replace("terrain.flat_height = 250\n", ""),
     [], ["E terrain.flat_height", "E terrain.hybrid_half_width"]),
    ("hybrid_negative_height", "solve", IMMERSED.replace("immersed_forcing", "hybrid").replace("250", "-1"),
     ["E terrain.flat_height"], []),
    ("hybrid_top_layer", "solve", IMMERSED.replace("immersed_forcing", "hybrid").replace("250", "750"),
     ["E terrain.flat_height immersed_terrain"], []),
    ("hybrid_width_too_wide", "solve", IMMERSED.replace("immersed_forcing", "hybrid") + "terrain.hybrid_half_width = 1e7\n",
     ["E terrain.hybrid_half_width immersed_terrain"], []),
    ("hybrid_width_not_hybrid", "solve", IMMERSED + "terrain.hybrid_half_width = 128\n",
     ["E terrain.hybrid_half_width immersed_terrain"], []),
    ("hybrid_flat_warns", "solve", IMMERSED.replace("immersed_forcing", "hybrid"),
     ["W terrain.representation immersed_terrain"], []),
    ("hybrid_hill_width_ok", "solve", IMMERSED.replace("immersed_forcing", "hybrid") + HYBRID_HILL
     + "terrain.hybrid_half_width = 128\n", [], ["W terrain.representation", "W terrain.hybrid_half_width"]),
    ("hybrid_width_below_a_cell", "solve", IMMERSED.replace("immersed_forcing", "hybrid") + HYBRID_HILL
     + "terrain.hybrid_half_width = 1\n", ["W terrain.hybrid_half_width immersed_terrain"], []),
    ("hybrid_hierarchy_key", "solve", IMMERSED.replace("immersed_forcing", "hybrid") + "terrain.hierarchy_passes = 2\n",
     ["E terrain.hierarchy_passes immersed_terrain"], []),
    # --- terrain ----------------------------------------------------------------------------------------
    ("terrain_file_missing_key", "solve", "terrain.type = xyz\n", ["E terrain.file terrain"], []),
    ("terrain_file_on_flat", "solve", "terrain.file = hill.xyz\n", ["E terrain.file terrain"], []),
    ("terrain_agnesi_needs_height", "solve", "terrain.type = agnesi\nterrain.hill_half_width = 200\n",
     ["E terrain.hill_height terrain"], ["E terrain.hill_half_width"]),
    ("terrain_hill_key_on_flat", "solve", "terrain.hill_height = 100\n", ["E terrain.hill_height terrain"], []),
    # --- layout -----------------------------------------------------------------------------------------
    ("layout_fewer_boxes_than_ranks", "solve", "", ["A mesh.max_grid_size layout"], [], {"ranks": 4}),
    ("layout_boxes_match_ranks", "solve", "mesh.max_grid_size = 8\nsteady.sweep = zjacobi\n", ["I mesh.max_grid_size"],
     ["A mesh.max_grid_size"], {"ranks": 4}),
    ("layout_gpu_default_sweep", "solve", "", ["A steady.sweep layout"], [], {"gpu": True}),
    ("layout_cpu_default_sweep", "solve", "", [], ["A steady.sweep"]),
    # --- faces ------------------------------------------------------------------------------------------
    ("face_periodic_on_open", "inflow", "bc.xlo = periodic\n", ["E bc.xlo faces"], [], {"dedupe": "bc.xlo"}),
    ("face_open_on_periodic", "solve", "bc.xlo = inflow\n", ["E bc.xlo faces"], []),
    ("face_ground_type_on_side", "inflow", "bc.xhi = surface_layer\n", ["E bc.xhi faces"], [],
     {"dedupe": "bc.xhi"}),
    ("face_nest_on_top", "solve", "bc.zhi = nest\n", ["E bc.zhi faces"], []),
    ("face_ground_inflow", "solve", "bc.zlo = inflow\n", ["E bc.zlo faces"], []),
    ("face_ground_ok", "solve", "bc.zlo = no_slip_wall\n", [], ["E bc.zlo"]),
    ("face_top_geostrophic_alone", "solve", "bc.zhi = geostrophic\n", ["E bc.zhi faces"], []),
    ("face_wall_velocity_alone", "solve", "bc.zhi_wall_velocity = 1 0 0\n", ["E bc.zhi_wall_velocity faces"], []),
    ("face_wall_velocity_normal", "solve", "bc.zhi = no_slip_wall\nbc.zhi_wall_velocity = 1 0 1\n",
     ["E bc.zhi_wall_velocity faces"], []),
    ("face_wall_velocity_ok", "solve", "bc.zhi = no_slip_wall\nbc.zhi_wall_velocity = 1 0 0\n",
     [], ["E bc.zhi_wall_velocity"]),
    ("face_outflow_transport_alone", "solve", "bc.outflow_transport = zero_gradient\n",
     ["E bc.outflow_transport faces"], []),
    ("face_mio_ok", "inflow", "bc.xhi = mass_inflow_outflow\nbc.mio_inflow_angle = 10\n", [],
     ["E bc.xhi", "E bc.mio_inflow_angle", "E bc.outflow_transport"], {"dedupe": "bc.xhi"}),
    ("face_mio_on_ground", "inflow", "bc.zlo = mass_inflow_outflow\n", ["E bc.zlo faces"], []),
    ("face_mio_angle_range", "inflow", "bc.xhi = mass_inflow_outflow\nbc.mio_inflow_angle = 91\n",
     ["E bc.mio_inflow_angle"], [], {"dedupe": "bc.xhi"}),
    ("face_mio_angle_alone", "inflow", "bc.mio_inflow_angle = 10\n", ["E bc.mio_inflow_angle faces"], []),
    ("face_mio_mlmg", "inflow", "bc.xhi = mass_inflow_outflow\nsolver.poisson_backend = mlmg\n",
     ["E solver.poisson_backend faces"], [], {"dedupe": "bc.xhi"}),
    ("face_mio_mlmg_free", "inflow", "bc.xhi = mass_inflow_outflow\nbc.mio_inflow_angle = 90\nsolver.poisson_backend = mlmg\n",
     [], ["E solver.poisson_backend"], {"dedupe": "bc.xhi"}),
    ("face_mio_nest_names", "inflow", "bc.xhi = mass_inflow_outflow\n" + NEST_A, ["E nest.names faces"], [],
     {"dedupe": "bc.xhi"}),
    ("face_mio_nest_face", "nest", "bc.xhi = mass_inflow_outflow\n", ["E bc.xhi faces"], [], {"dedupe": "bc.xhi"}),
    ("face_mio_vapour", "inflow", "bc.xhi = mass_inflow_outflow\nvapour.type = passive\nvapour.inflow_qv = 0.008\n"
     "vapour.ground_flux = 1e-5\n", ["E vapour.type faces"], [], {"dedupe": "bc.xhi"}),
    ("face_mio_transport", "inflow", "bc.xhi = mass_inflow_outflow\nbc.outflow_transport = from_velocity\n",
     [], ["E bc.outflow_transport"], {"dedupe": "bc.xhi"}),
    # --- inflow -----------------------------------------------------------------------------------------
    ("inflow_file_missing_key", "inflow", "bc.inflow_profile = file\n", ["E bc.inflow_file inflow"], []),
    ("inflow_z0_differs", "inflow", "bc.surface_z0 = 0.5\n", ["W bc.inflow_z0 inflow"], []),
    ("inflow_z0_equal", "inflow", "bc.surface_z0 = 0.5\nbc.inflow_z0 = 0.5\n", [], ["W bc.inflow_z0"]),
    ("inflow_z0_periodic_column", "solve", "bc.surface_z0 = 0.5\n", [], ["W bc.inflow_z0"]),
    ("inflow_z0_periodic_given", "solve", "bc.surface_z0 = 0.5\nbc.inflow_z0 = 0.03\n", ["W bc.inflow_z0 inflow"], []),
    ("inflow_z0_nest", "nest", "bc.surface_z0 = 0.5\n", [], ["W bc.inflow_z0"], PARENT),
    ("inflow_wind_along_faces", "inflow", "bc.inflow_direction = 90\n", ["W bc.xlo inflow"], []),
    ("inflow_wind_leaves", "inflow", "bc.inflow_direction = 180\n", ["W bc.xlo inflow", "W bc.xhi inflow"], []),
    ("inflow_wind_enters", "inflow", "bc.inflow_direction = 20\n", [], ["W bc.xlo", "W bc.xhi"]),
    # bc.inflow_profile = column: the run's own column (target wind included) is the faces' profile.
    ("inflow_column_ok", "inflow", "bc.inflow_profile = column\n" + COLUMN.replace("init.first_guess = column\n", "")
     .replace("forcing.coriolis", "init.first_guess = column\nforcing.coriolis")
     + "init.column_target_u = 7\ninit.column_target_height = 100\n", [],
     ["E bc.inflow_profile", "E init.column_target_u", "E bc.inflow_file", "E bc.sponge_width"]),
    ("inflow_column_target_face", "inflow", COLUMN + "init.column_target_u = 7\ninit.column_target_height = 100\n",
     ["E init.column_target_u init"], []),
    ("inflow_column_sponge", "inflow", "bc.inflow_profile = column\n" + COLUMN + "bc.sponge_width = 200\nbc.sponge_strength = 0.1\n"
     "init.column_target_u = 7\ninit.column_target_height = 100\n", [], ["E bc.sponge_width"]),
    ("inflow_column_no_guess", "inflow", "bc.inflow_profile = column\n", ["E bc.inflow_profile inflow"], []),
    ("inflow_column_no_face", "solve", "bc.inflow_profile = column\n" + COLUMN, ["E bc.inflow_profile inflow"], []),
    ("inflow_column_z0", "inflow", "bc.inflow_profile = column\nbc.inflow_z0 = 0.1\n" + COLUMN,
     ["E bc.inflow_z0 inflow"], []),
    ("inflow_column_direction", "inflow", "bc.inflow_profile = column\nbc.inflow_direction = 10\n" + COLUMN,
     ["E bc.inflow_direction inflow"], []),
    ("inflow_column_tke_length", "inflow", "bc.inflow_profile = column\nbc.inflow_tke_length = 10\n" + COLUMN,
     ["E bc.inflow_tke_length inflow"], []),
    ("inflow_column_rayleigh", "inflow", "bc.inflow_profile = column\nbc.rayleigh_zdamp = 200\n"
     "bc.rayleigh_fields = w tke\n" + COLUMN, ["E bc.rayleigh_fields inflow"], []),
    ("inflow_column_rayleigh_w", "inflow", "bc.inflow_profile = column\nbc.rayleigh_zdamp = 200\n"
     "bc.rayleigh_fields = w\n" + COLUMN, [], ["E bc.rayleigh_fields"]),
    ("inflow_column_geostrophic_column", "inflow", "bc.inflow_profile = column\nabl.drive = geostrophic_column\n"
     + COLUMN, [], ["E bc.inflow_profile"]),
    # geostrophic_inflow with the run's own column: the target wind stands for forcing.ug, forcing.vg.
    ("inflow_column_inflow_drive_target", "inflow", "bc.inflow_profile = column\nabl.drive = geostrophic_inflow\n"
     + COLUMN.replace("forcing.ug = 10", "forcing.ug = 0") + "init.column_target_u = 7\ninit.column_target_height = 100\n",
     [], ["E forcing.ug"]),
    ("inflow_column_inflow_drive_no_wind", "inflow", "bc.inflow_profile = column\nabl.drive = geostrophic_inflow\n"
     + COLUMN.replace("forcing.ug = 10", "forcing.ug = 0"), ["E forcing.ug"], []),
    # --- sounding ---------------------------------------------------------------------------------------
    ("sounding_lengths", "solve", "bc.theta_profile_z = 0 400 800\nbc.theta_profile = 300 302\n",
     ["E bc.theta_profile sounding"], []),
    ("sounding_order", "solve", "bc.theta_profile_z = 0 800 400\nbc.theta_profile = 300 302 304\n",
     ["E bc.theta_profile_z sounding"], []),
    ("sounding_ok", "solve", "bc.theta_profile_z = 0 400 800\nbc.theta_profile = 300 302 304\n",
     [], ["E bc.theta_profile", "E bc.theta_profile_z"]),
    ("sounding_terrain_no_layer", "hill", "bc.theta_profile_z = 0 800\nbc.theta_profile = 300 304\n",
     ["W bc.rayleigh_zdamp sounding"], []),
    ("sounding_terrain_layer", "hill", "bc.theta_profile_z = 0 800\nbc.theta_profile = 300 304\n"
     "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\n", ["I bc.rayleigh_zdamp"], ["W bc.rayleigh_zdamp"]),
    # --- damping ----------------------------------------------------------------------------------------
    ("rayleigh_too_deep", "inflow", "bc.rayleigh_zdamp = 900\nbc.rayleigh_dampcoef = 0.1\n",
     ["E bc.rayleigh_zdamp damping"], []),
    ("rayleigh_no_rate", "inflow", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0\n",
     ["E bc.rayleigh_zdamp damping"], []),
    ("rayleigh_rate_alone", "inflow", "bc.rayleigh_dampcoef = 0.1\n", ["E bc.rayleigh_dampcoef damping"], []),
    ("sponge_no_open_face", "solve", "bc.sponge_width = 100\nbc.sponge_strength = 0.1\n",
     ["E bc.sponge_width damping"], []),
    ("sponge_ok", "inflow", "bc.sponge_width = 100\nbc.sponge_strength = 0.1\n", [], ["E bc.sponge_width"]),
    ("sponge_strength_alone", "inflow", "bc.sponge_strength = 0.1\n", ["E bc.sponge_strength damping"], []),
    # --- surface ----------------------------------------------------------------------------------------
    ("surface_key_on_wall", "solve", "bc.zlo = no_slip_wall\nbc.surface_z0 = 0.1\n",
     ["E bc.surface_z0 surface"], []),
    ("surface_two_roughnesses", "solve", "bc.surface_z0 = 0.1\nbc.surface_z0_file = z0.xyz\n",
     ["E bc.surface_z0_file surface"], []),
    ("surface_flux_neutral", "solve", "bc.surface_heat_flux = 0.02\n", ["E bc.surface_heat_flux surface"], []),
    ("obukhov_ok", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length = 0.01\n", [],
     ["E bc.surface_inv_obukhov_length", "E bc.surface_stability"]),
    ("obukhov_range", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length = 1.5\n",
     ["E bc.surface_inv_obukhov_length"], []),
    ("obukhov_neutral", "solve", "bc.surface_inv_obukhov_length = 0.01\n", ["E bc.surface_inv_obukhov_length surface"], []),
    ("obukhov_file_neutral", "solve", "bc.surface_inv_obukhov_length_file = l.xyz\n",
     ["E bc.surface_inv_obukhov_length_file surface"], []),
    ("obukhov_both", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length = 0.01\n"
     "bc.surface_inv_obukhov_length_file = l.xyz\n", ["E bc.surface_inv_obukhov_length_file surface"], []),
    ("obukhov_flux", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length = 0.01\n"
     "bc.surface_heat_flux = 0.02\n",
     ["E bc.surface_heat_flux surface"], []),
    ("obukhov_flux_file_alone", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length = 0.01\n"
     "bc.surface_heat_flux_file = q.xyz\n",
     ["E bc.surface_heat_flux_file surface"], []),
    ("obukhov_no_length", "solve", "bc.surface_stability = obukhov_length\n", ["E bc.surface_stability surface"], []),
    ("skin_ok", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n", [],
     ["E bc.surface_temperature", "E bc.surface_stability"]),
    ("skin_range", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 120\n",
     ["E bc.surface_temperature"], []),
    ("skin_neutral", "solve", "bc.surface_temperature = 288\n", ["E bc.surface_temperature surface"], []),
    ("skin_file_neutral", "solve", "bc.surface_temperature_file = t.xyz\n", ["E bc.surface_temperature_file surface"], []),
    ("skin_both", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n"
     "bc.surface_temperature_file = t.xyz\n", ["E bc.surface_temperature_file surface"], []),
    ("skin_flux", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n"
     "bc.surface_heat_flux = 0.02\n", ["E bc.surface_heat_flux surface"], []),
    ("skin_flux_file_alone", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n"
     "bc.surface_heat_flux_file = q.xyz\n", ["E bc.surface_heat_flux_file surface"], []),
    ("skin_no_temperature", "solve", "bc.surface_stability = surface_temperature\n", ["E bc.surface_stability surface"], []),
    ("skin_fold", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n"
     "bc.surface_stable_limit = fold\n", ["E bc.surface_stable_limit surface"], []),
    ("skin_file_nests", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature_file = t.xyz\n"
     "nest.names = a\nnest.a.lo = 8 4\nnest.a.hi = 24 12\n", ["E bc.surface_temperature_file surface"], []),
    ("skin_qnse_roots", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n"
     "bc.surface_stable_functions = qnse\nbc.surface_qnse_am = 6\n", ["E bc.surface_qnse_am surface"], []),
    ("skin_gravity", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 288\n"
     "forcing.gravity = 0\n", ["E forcing.gravity surface"], []),
    ("skin_convective", "solve", "bc.surface_stability = surface_temperature\nbc.surface_temperature = 301\n"
     "simplec.theta = frozen\nturb.convective = zi_balance\nturb.convective_zi_file = zi.xyz\n",
     ["E turb.convective surface"], []),
    ("ustar_min_range", "solve", "bc.surface_ustar_min = 1.5\n", ["E bc.surface_ustar_min"], []),
    ("stable_limit_value", "solve", "bc.surface_stable_limit = cap\n", ["E bc.surface_stable_limit"], []),
    ("obukhov_fold", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length = 0.01\n"
     "bc.surface_stable_limit = fold\n",
     ["E bc.surface_stable_limit surface"], []),
    ("obukhov_file_nests", "solve", "bc.surface_stability = obukhov_length\nbc.surface_inv_obukhov_length_file = l.xyz\n"
     "nest.names = a\nnest.a.lo = 8 4\nnest.a.hi = 24 12\n", ["E bc.surface_inv_obukhov_length_file surface"], []),
    ("surface_flux_ok", "solve", "bc.surface_heat_flux = 0.02\nbc.surface_stability = surface_flux\n",
     [], ["E bc.surface_heat_flux"]),
    ("surface_qnse_neutral", "solve", "bc.surface_stable_functions = qnse\n",
     ["E bc.surface_stable_functions surface"], []),
    # --- nest -------------------------------------------------------------------------------------------
    ("nest_parent_missing_key", "nest", "", ["E bc.nest_parent nest"], [], {"drop": "bc.nest_parent"}),
    ("nest_parent_alone", "solve", "bc.nest_parent = parent_chk\n", ["E bc.nest_parent nest"], [], PARENT),
    ("nest_face_without_guess", "nest", "init.first_guess = profile\n", ["E bc.xlo nest"], [],
     dict(PARENT, drop="init.first_guess")),
    ("nest_with_sequencing", "nest", "steady.sequencing = 1\nmesh.hierarchy_levels = 2\nmesh.max_grid_size = 8\n",
     ["E steady.sequencing nest"], [], PARENT),
    ("nest_relax_too_wide", "nest", "bc.nest_relax_width = 8\n", ["E bc.nest_relax_width nest"], [], PARENT),
    ("nest_relax_ok", "nest", "bc.nest_relax_width = 3\n", [], ["E bc.nest_relax_width"], PARENT),
    ("nest_frozen_theta", "nest", "simplec.theta = frozen\n", [], ["E simplec.theta"], PARENT),
    ("nest_frozen_theta_unsteady", "nest",
     "simplec.theta = frozen\nsteady.stage = unsteady\nunsteady.dt = 1\nunsteady.stop_time = 10\n",
     ["E simplec.theta hierarchy"], [], dict(PARENT, drop="steady.stage")),
    ("nest_frozen_theta_canopy_blend", "nest",
     "simplec.theta = frozen\ncanopy.type = patches\ncanopy.file = c.txt\ncanopy.heat = fixed\ncanopy.leaf_theta = 302\n"
     "canopy.heat_frozen = blend\n", ["E canopy.heat_frozen"], [], dict(PARENT, files=dict(PARENT["files"], **{"c.txt": "1 800 800 20 200 0.2 3 0.8\n"}))),
    ("nest_ratio_ok", "nest", "bc.nest_ratio = 4\n", [], ["E bc.nest_ratio", "W bc.nest_ratio"], PARENT),
    # bc.rayleigh_reference: u, v and tke in the layer need the parent; the parent needs a nest face and the layer
    ("nest_rayleigh_uv_profile", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v\n", ["E bc.rayleigh_fields nest"], [], PARENT),
    ("nest_rayleigh_uv_parent", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v\nbc.rayleigh_reference = parent\n", [],
     ["E bc.rayleigh_fields", "E bc.rayleigh_reference"], PARENT),
    ("rayleigh_parent_no_nest", "inflow", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_reference = parent\n", ["E bc.rayleigh_reference nest"], []),
    ("rayleigh_reference_no_layer", "nest", "bc.rayleigh_reference = parent\n", ["E bc.rayleigh_reference damping"], [], PARENT),
    # The columns' layer and w's reference belong to the parent's layer; frozen_buoyant to a patch.
    ("rayleigh_zi_parent", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v w\nbc.rayleigh_reference = parent\nbc.rayleigh_zi_file = zi.xyz\n"
     "bc.rayleigh_zi_factor = 0.8\nbc.rayleigh_parent_w = zero\n", [],
     ["E bc.rayleigh_zi_file", "E bc.rayleigh_zi_factor", "E bc.rayleigh_parent_w"], PARENT),
    ("rayleigh_zi_no_parent", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = w\n"
     "bc.rayleigh_zi_file = zi.xyz\n", ["E bc.rayleigh_zi_file damping"], [], PARENT),
    ("rayleigh_zi_depth_no_file", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v w\nbc.rayleigh_reference = parent\nbc.rayleigh_zi_depth = 0.5\n",
     ["E bc.rayleigh_zi_depth damping"], [], PARENT),
    ("rayleigh_zi_depth_zero", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v w\nbc.rayleigh_reference = parent\nbc.rayleigh_zi_file = zi.xyz\n"
     "bc.rayleigh_zi_depth = 0\n", ["E bc.rayleigh_zi_depth values"], [], PARENT),
    ("rayleigh_parent_w_no_w", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v\n"
     "bc.rayleigh_reference = parent\nbc.rayleigh_parent_w = zero\n", ["E bc.rayleigh_parent_w damping"], [], PARENT),
    ("frozen_buoyant_patch", "nest", "simplec.theta = frozen_buoyant\n", [], ["E simplec.theta"], PARENT),
    ("frozen_buoyant_no_patch", "solve", "steady.sequencing = 1\nsimplec.theta = frozen_buoyant\n",
     ["E simplec.theta pressure"], []),
    ("rayleigh_reference_bad", "nest", "bc.rayleigh_zdamp = 200\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_reference = outer\n", ["E bc.rayleigh_reference values"], [], PARENT),
    ("nest_ratio_six", "nest", "bc.nest_ratio = 6\n", ["E bc.nest_ratio nest"], [], PARENT),
    ("nest_ratio_no_parent", "solve", "bc.nest_ratio = 4\n", ["E bc.nest_ratio nest"], []),
    ("nest_blend_too_wide", "nest", "terrain.nest_blend_width = 500\n",
     ["E terrain.nest_blend_width nest"], [], PARENT),
    ("nest_outflow_side", "nest", "bc.yhi = outflow\n", [], ["W bc.yhi", "I bc.inflow_direction"], dict(PARENT, drop="bc.yhi")),
    ("nest_slip_side", "nest", "bc.ylo = slip_wall\n", ["E bc.ylo nest"], [], dict(PARENT, drop="bc.ylo")),
    # --- files ------------------------------------------------------------------------------------------
    ("file_missing", "inflow", "bc.inflow_profile = file\nbc.inflow_file = table.dat\n",
     ["E bc.inflow_file files"], []),
    ("file_present", "inflow", "bc.inflow_profile = file\nbc.inflow_file = table.dat\n",
     [], ["E bc.inflow_file", "I bc.inflow_file"], {"files": {"table.dat": TABLE}}),
    ("file_made_by_run", "inflow", "bc.inflow_profile = file\nbc.inflow_file = column/table.dat\n",
     ["I bc.inflow_file files"], ["E bc.inflow_file"], {"made_by_run": ("column/table.dat",)}),
    ("file_made_by_run_pattern", "inflow", "bc.inflow_profile = file\nbc.inflow_file = column/table.dat\n",
     ["I bc.inflow_file files"], ["E bc.inflow_file"], {"made_by_run": ("column/*",)}),
    ("file_made_by_run_other", "inflow", "bc.inflow_profile = file\nbc.inflow_file = column/table.dat\n",
     ["E bc.inflow_file files"], ["I bc.inflow_file"], {"made_by_run": ("other/table.dat",)}),
    ("file_is_directory", "inflow", "bc.inflow_profile = file\nbc.inflow_file = column\n",
     ["E bc.inflow_file files"], [], {"dirs": ("column",)}),
    ("restart_missing", "plain", "steady.stage = none\nio.restart = chk00010\n", ["E io.restart files"], []),
    ("restart_no_header", "plain", "steady.stage = none\nio.restart = chk00010\n", ["E io.restart files"], [],
     {"dirs": ("chk00010",)}),
    ("restart_present", "plain", "steady.stage = none\nio.restart = old00010\n", [], ["E io.restart"],
     {"files": {"old00010/Header": "x\n"}}),
    ("nest_parent_missing", "nest", "", ["E bc.nest_parent files"], []),
    ("nest_parent_made_by_run", "nest", "", ["I bc.nest_parent files"], ["E bc.nest_parent"],
     {"made_by_run": ("parent_chk",)}),
    ("nest_parent_made_by_run_relative", "nest", "bc.nest_parent = ../parent/chk00000\n",
     ["I bc.nest_parent files"], ["E bc.nest_parent"],
     {"drop": "bc.nest_parent", "made_by_run": ("../parent/chk00000",)}),
    # --- output -----------------------------------------------------------------------------------------
    ("output_turb_plot_no_solve", "guess", "steady.stage = none\nio.turb_plot_file = turb\n",
     ["E io.turb_plot_file output"], []),
    ("output_turb_plot_solve", "solve", "io.turb_plot_file = turb\n", [], ["E io.turb_plot_file"]),
    ("output_column_file_alone", "solve", "io.column_guess_file = col.dat\n",
     ["E io.column_guess_file output"], []),
    ("output_overwrites_restart", "plain", "steady.stage = none\nio.restart = ./chk00010/\n",
     ["E io.chk_file output"], [], {"files": {"chk00010/Header": "x\n"}}),
    ("output_other_name", "plain", "steady.stage = none\nio.restart = chk00010\nio.chk_file = new\n",
     [], ["E io.chk_file"], {"files": {"chk00010/Header": "x\n"}}),
    ("output_no_checkpoint", "plain", "steady.stage = none\nio.restart = chk00010\nio.write_checkpoint = 0\n",
     [], ["E io.chk_file"], {"files": {"chk00010/Header": "x\n"}}),
    # --- init -------------------------------------------------------------------------------------------
    ("init_solve_without_guess", "plain", "steady.stage = simplec\n", ["E init.first_guess init"], []),
    ("init_solve_with_guess", "solve", "", [], ["E init.first_guess"]),
    # --- forcing ----------------------------------------------------------------------------------------
    ("forcing_geostrophic_without_coriolis", "solve", "forcing.geostrophic = 1\n",
     ["E forcing.geostrophic forcing"], []),
    ("forcing_coriolis_info", "solve", "forcing.coriolis = 1\nforcing.latitude = 45\n",
     ["I forcing.coriolis"], ["E forcing.coriolis"]),
    # --- turbulence -------------------------------------------------------------------------------------
    ("turb_lee_setting_advice", "hill", "", ["A * turbulence"], []),
    ("turb_no_advice_flat", "inflow", "", [], ["A * turbulence"]),
    # --- steady -----------------------------------------------------------------------------------------
    ("steady_key_without_stage", "guess", "steady.stage = none\nsteady.cfl = 5\n", ["E steady.cfl steady"], []),
    ("steady_key_with_stage", "solve", "steady.cfl_max = 5\n", [], ["E steady.cfl_max"]),
    ("steady_stage_not_given", "plain", "", ["W steady.stage steady"], []),
    ("steady_newton_key_alone", "solve", "steady.newton_gmres_restart = 30\n",
     ["E steady.newton_gmres_restart steady"], []),
    ("steady_many_orders", "solve", "steady.residual_drop_orders = 16\n",
     ["W steady.residual_drop_orders steady"], []),
    ("steady_usual_orders", "solve", "steady.residual_drop_orders = 4\n", [], ["W steady.residual_drop_orders"]),
    # --- unsteady ---------------------------------------------------------------------------------------
    ("unsteady_key_without_stage", "solve", "unsteady.dt = 1\n", ["E unsteady.dt unsteady"], []),
    ("unsteady_needs_dt", "unsteady", "", ["E unsteady.dt unsteady"], [], {"drop": "unsteady.dt"}),
    # --- pressure ---------------------------------------------------------------------------------------
    ("pressure_thin_cells", "hill", "mesh.dz0 = 1\n", ["A * pressure"], []),
    ("pressure_usual_cells", "hill", "", [], ["A * pressure", "W * pressure"]),
    # --- nests (nest.*) ----------------------------------------------------------------------------------
    ("nests_ok", "inflow", "nest.names = a b\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.b.lo = 1200 0\nnest.b.hi = 1400 1600\n", ["I nest.a.lo nests"], ["E *"]),
    ("nests_misaligned", "inflow", "nest.names = a\nnest.a.lo = 450 300\nnest.a.hi = 1200 900\n",
     ["E nest.a.lo nests"], []),
    ("nests_margin", "inflow", "nest.names = a\nnest.a.lo = 100 300\nnest.a.hi = 1200 900\n",
     ["E nest.a.lo nests"], []),
    ("nests_hi_not_above", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 400 900\n",
     ["E nest.a.hi nests"], []),
    ("nests_overlap", "inflow", "nest.names = a b\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.b.lo = 1100 300\nnest.b.hi = 1400 600\n", ["E nest.b.lo nests"], ["E nest.a.lo"]),
    ("nests_missing_corner", "inflow", "nest.names = a\nnest.a.lo = 400 300\n", ["E nest.a.hi nests"], []),
    ("nests_not_named", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.c.lo = 400 300\n", ["E nest.c.lo nests"], ["E nest.a.lo"]),
    ("nests_bad_name", "inflow", "nest.names = 9x\n", ["E nest.names nests"], []),
    ("nests_name_twice", "inflow", "nest.names = a a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n",
     ["E nest.names nests"], []),
    ("nests_unknown_key", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\nnest.a.ratio = 3\n",
     ["E nest.a.ratio keys"], []),
    ("nests_three_values", "inflow", "nest.names = a\nnest.a.lo = 400 300 0\nnest.a.hi = 1200 900\n",
     ["E nest.a.lo values"], []),
    ("nests_no_stage", "guess", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n",
     ["E nest.names nests"], []),
    ("nests_no_checkpoint", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "io.write_checkpoint = 0\n", ["E io.write_checkpoint nests"], []),
    ("nests_whole_domain", "solve", "nest.names = a\nnest.a.lo = 0 0\nnest.a.hi = 1600 1600\n",
     ["E nest.a.lo nests"], []),
    ("nests_narrow_box", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 500 900\nsteady.sweep = lusgs\n"
     "steady.line_ghosts = zero\nsteady.line_overlap = 4\n", ["E steady.line_overlap nests"], []),
    ("nests_wide_box", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 600 900\nsteady.sweep = lusgs\n"
     "steady.line_ghosts = zero\nsteady.line_overlap = 4\n", [], ["E steady.line_overlap"]),
    ("nests_hill_stf", "hill", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\nsteady.stage = simplec\n",
     ["E terrain.smoothing nests"], []),
    ("nests_hill_btf", "hill", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\nsteady.stage = simplec\n"
     "terrain.smoothing = 0\n", [], ["E terrain.smoothing"]),
    ("nests_feedback_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\n", [], ["E *"]),
    ("nests_feedback_value", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = average\n", ["E nest.feedback nests"], []),
    ("nests_inject_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\n", [], ["E *"]),
    ("nests_inject_factor", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\nnest.feedback_factor = 4\n", ["E nest.feedback_factor nests"], []),
    ("nests_inject_factor_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\nnest.feedback_factor = 0.25\n", [], ["E *"]),
    ("nests_inject_factor_one", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\nnest.feedback_factor = 1\n", [], ["E *"]),
    ("nests_inject_factor_zero", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\nnest.feedback_factor = 0\n", ["E nest.feedback_factor values"],
     ["E nest.feedback_factor nests"]),
    ("nests_inject_mlmg", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\nsolver.poisson_backend = mlmg\n", ["E solver.poisson_backend nests"], []),
    ("nests_relax_mlmg_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax\nsolver.poisson_backend = mlmg\n", [], ["E solver.poisson_backend nests"]),
    ("nests_inject_periodic", "inflow", "nest.names = a\nnest.a.lo = 400 0\nnest.a.hi = 1200 1600\n"
     "nest.feedback = inject\n", ["E nest.feedback nests"], []),
    ("nests_relax_periodic_ok", "inflow", "nest.names = a\nnest.a.lo = 400 0\nnest.a.hi = 1200 1600\n"
     "nest.feedback = relax\n", [], ["E nest.feedback"]),
    ("nests_inject_feedback_flux", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = inject\nnest.feedback_flux = nest\n", ["E nest.feedback_flux nests"], []),
    ("nests_inject_narrow", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 800 900\n"
     "nest.feedback = inject\n", ["E nest.feedback nests"], []),
    ("nests_feedback_no_nests", "inflow", "nest.feedback = defect\n", ["E nest.feedback nests"], []),
    ("nests_feedback_named_feedback", "inflow", "nest.names = feedback\n", ["E nest.names nests"], []),
    ("nests_feedback_newton", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nsteady.stage = simplec_newton\n", ["E nest.feedback nests"], []),
    ("nests_feedback_damping", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nbc.rayleigh_zdamp = 400\nbc.rayleigh_dampcoef = 0.2\nbc.rayleigh_fields = u w\n", ["E nest.feedback nests"], []),
    ("nests_feedback_damping_w", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nbc.rayleigh_zdamp = 400\nbc.rayleigh_dampcoef = 0.2\nbc.rayleigh_fields = w theta\n", [], ["E *"]),
    ("nests_feedback_narrow", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 800 900\n"
     "nest.feedback = defect\n", ["E nest.feedback nests"], []),
    ("nests_feedback_five_cells", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 900 900\n"
     "nest.feedback = defect\n", [], ["E *"]),
    ("nests_feedback_sponge", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nbc.sponge_width = 200\n", ["W nest.feedback nests"], ["E nest.feedback"]),
    ("nests_feedback_odd_boxes", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nmesh.max_grid_size = 7\n", ["E nest.feedback nests"], []),
    ("nests_relax_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax\nnest.feedback_factor = 4\n", [], ["E *"]),
    ("nests_relax_newton", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax\nsteady.stage = simplec_newton\n", ["E nest.feedback nests"], []),
    ("nests_relax_odd_boxes", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax\nmesh.max_grid_size = 7\n", ["E nest.feedback nests"], []),
    ("nests_relax_factor_zero", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax\nnest.feedback_factor = 0\n", ["E nest.feedback_factor values"], []),
    ("nests_relax_factor_with_defect", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nnest.feedback_factor = 2\n", ["E nest.feedback_factor nests"], []),
    ("nests_named_feedback_factor", "inflow", "nest.names = feedback_factor\n", ["E nest.names nests"], []),
    ("nests_named_feedback_flux", "inflow", "nest.names = feedback_flux\n", ["E nest.names nests"], []),
    # nest.damping: its values, its need of nest.names and of a layer on u, v or tke; outer lifts the joint run's
    # limit on bc.rayleigh_fields.
    ("nests_named_damping", "inflow", "nest.names = damping\n", ["E nest.names nests"], []),
    ("nests_damping_value", "inflow", NEST_A + "nest.damping = all\n", ["E nest.damping values"], []),
    ("nests_damping_no_names", "inflow", "nest.damping = outer\n", ["E nest.damping nests"], []),
    ("nests_damping_no_effect", "inflow", NEST_A + "nest.damping = outer\nbc.rayleigh_zdamp = 300\n"
     "bc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = w\n", ["E nest.damping nests"], []),
    ("nests_damping_outer_joint", "inflow", NEST_A + "nest.feedback = defect\nnest.damping = outer\n"
     "bc.rayleigh_zdamp = 300\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v w\n", [],
     ["E nest.feedback", "E nest.damping"]),
    ("nests_damping_default_joint", "inflow", NEST_A + "nest.feedback = defect\n"
     "bc.rayleigh_zdamp = 300\nbc.rayleigh_dampcoef = 0.1\nbc.rayleigh_fields = u v w\n",
     ["E nest.feedback nests"], []),
    ("nests_feedback_flux_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nnest.feedback_flux = nest\n", [], ["E *"]),
    ("nests_feedback_flux_value", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = defect\nnest.feedback_flux = fine\n", ["E nest.feedback_flux values"], []),
    ("nests_feedback_flux_with_relax", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax\nnest.feedback_flux = nest\n", ["E nest.feedback_flux nests"], []),
    # nest.feedback = relax_consistent: the factor and the refusals of relax.
    ("nests_relax_consistent_ok", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax_consistent\nnest.feedback_factor = 0.5\n", [], ["E *"]),
    ("nests_relax_consistent_factor_zero", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax_consistent\nnest.feedback_factor = 0\n", ["E nest.feedback_factor values"],
     ["E nest.feedback values"]),
    ("nests_relax_consistent_feedback_flux", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax_consistent\nnest.feedback_flux = nest\n", ["E nest.feedback_flux nests"],
     ["E nest.feedback values"]),
    ("nests_relax_consistent_newton", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = relax_consistent\nsteady.stage = simplec_newton\n", ["E nest.feedback nests"],
     ["E nest.feedback values"]),
    ("nests_joint_restart_relax_consistent", "inflow", NEST_A + "nest.feedback = relax_consistent\nio.restart = chk00010\n"
     "steady.max_iterations = 10\n", [], ["E nest.feedback", "E nest.names", "E steady.max_iterations", "E io.restart nests"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT % ("relax_consistent", 4, "a"), "chk_a/Header": "x\n"}}),
    # A joint restart (io.restart with nest.feedback): the checkpoint's joint record is read as the run reads it; a
    # checkpoint without one restarts the outer domain alone. (init.first_guess of the base is reported on io.restart.)
    ("nests_joint_restart_ok", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n"
     "steady.max_iterations = 10\n", [], ["E nest.feedback", "E nest.names", "E steady.max_iterations", "E io.restart nests"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT % ("relax", 4, "a"), "chk_a/Header": "x\n"}}),
    # Written while the solver was called GUST: the record starts GUST_JOINT and reads the same.
    ("nests_joint_restart_gust", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n"
     "steady.max_iterations = 10\n", [], ["E nest.feedback", "E nest.names", "E steady.max_iterations", "E io.restart nests"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": (JOINT % ("relax", 4, "a")).replace("STEER_JOINT", "GUST_JOINT"),
                "chk_a/Header": "x\n"}}),
    # Written on another system: \r\n line ends and trailing spaces are not part of the nest checkpoint's path.
    ("nests_joint_restart_crlf", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n", [],
     ["E io.restart nests", "E nest.names"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": (JOINT % ("relax", 4, "a")).replace("chk_a\n", "chk_a \t\n").replace("\n", "\r\n"),
                "chk_a/Header": "x\n"}}),
    # The record names chk_a, which is not in the directory the run starts in.
    ("nests_joint_restart_missing", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], ["E nest.names"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT % ("relax", 4, "a")}}),
    ("nests_joint_restart_feedback", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT % ("none", 4, "a"), "chk_a/Header": "x\n"}}),
    ("nests_joint_restart_no_record", "inflow", NEST_A + "nest.feedback = relax\nio.restart = chk00010\n",
     [], ["E nest.feedback", "E nest.names"], {"files": {"chk00010/Header": "x\n"}}),
    ("nests_joint_restart_names", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E nest.names nests"], [], {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT % ("defect", 4, "b")}}),
    ("nests_joint_restart_iterations", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n"
     "steady.max_iterations = 4\n", ["E steady.max_iterations nests"], ["E nest.names"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT % ("defect", 4, "a")}}),
    ("nests_joint_restart_version", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": "STEER_JOINT 4\nfeedback defect\nexchanges 4\n"
                                                              "outer 0x0p+0\nwindow 0\nnest a 0x0p+0 chk_a\n"}}),
    # Version 2 (the joint stop test's window, Source/JointRecord.H): a good record reads, a missing or bad window
    # line stops STEER.
    ("nests_joint_restart_v2", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     [], ["E io.restart nests", "E nest.names"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT2 % ("defect", 4, "2 0x1p-30 0x0p+0", "a"),
                "chk_a/Header": "x\n"}}),
    ("nests_joint_restart_v2_no_window", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": (JOINT % ("defect", 4, "a"))
                                                              .replace("STEER_JOINT 1", "STEER_JOINT 2"),
                "chk_a/Header": "x\n"}}),
    ("nests_joint_restart_v2_bad_window", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT2 % ("defect", 4, "2 0x1p-30", "a")}}),
    # Version 3 (nest.feedback_factor): 0 with defect, > 0 with the others; a missing or bad factor line stops STEER.
    ("nests_joint_restart_v3", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     [], ["E io.restart nests", "E nest.names"],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT3 % ("defect", "factor 0x0p+0\n"),
                "chk_a/Header": "x\n"}}),
    ("nests_joint_restart_v3_no_factor", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT3 % ("defect", ""), "chk_a/Header": "x\n"}}),
    ("nests_joint_restart_v3_huge_factor", "inflow", NEST_A + "nest.feedback = relax\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT3 % ("relax", "factor 0x1p+2000\n"),
                "chk_a/Header": "x\n"}}),
    ("nests_joint_restart_v3_bad_factor", "inflow", NEST_A + "nest.feedback = defect\nio.restart = chk00010\n",
     ["E io.restart nests"], [],
     {"files": {"chk00010/Header": "x\n", "chk00010/Joint": JOINT3 % ("relax", "factor 0x0p+0\n"),
                "chk_a/Header": "x\n"}}),
    ("nests_feedback_none_odd_boxes", "inflow", "nest.names = a\nnest.a.lo = 400 300\nnest.a.hi = 1200 900\n"
     "nest.feedback = none\nmesh.max_grid_size = 7\n", [], ["E nest.feedback"]),
    ("nests_periodic_strip", "solve", "nest.names = a\nnest.a.lo = 0 0\nnest.a.hi = 1600 1500\n",
     ["I nest.a.lo nests"], ["E *"]),
    # --- canopy and buildings ---------------------------------------------------------------------------
    ("canopy_key_without_type", "solve", "canopy.height = 15\n", ["E canopy.height canopy"], []),
    ("buildings_need_zjacobi", "solve", "buildings.type = immersed_forcing\nbuildings.file = b.txt\n",
     ["E steady.sweep buildings"], [], {"files": {"b.txt": "0 0 10 10 5\n"}}),
    ("buildings_zjacobi", "solve", "buildings.type = immersed_forcing\nbuildings.file = b.txt\n"
     "steady.sweep = zjacobi\n", [], ["E steady.sweep"], {"files": {"b.txt": "0 0 10 10 5\n"}}),
    # --- pv ---------------------------------------------------------------------------------------------
    ("pv_key_without_type", "guess", "pv.tilt = 20\n", ["E pv.tilt pv"], []),
    ("pv_porous", "solve", "pv.type = porous\npv.porous_table = t.txt\nsteady.sweep = lusgs\nsolver.poisson_backend = mlmg\n"
     "pv.rows = 3\npv.pitch = 6\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", [], ["E pv.type", "E pv.porous_table", "E steady.sweep", "E solver.poisson_backend", "E steady.stage"]),
    ("pv_porous_refusals", "solve", "pv.type = porous\npv.z0 = 1.e-3\npv.force_file = loads.csv\npv.theta_mode = ambient\n"
     "steady.stage = unsteady\nmesh.hierarchy_levels = 2\npv.rows = 3\npv.pitch = 6\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.porous_table pv", "E pv.z0 pv", "E pv.force_file pv", "E pv.theta_mode pv", "E steady.stage pv", "E mesh.hierarchy_levels pv"], []),
    ("pv_porous_one_row", "solve", "pv.type = porous\npv.porous_table = t.txt\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.rows pv"], []),
    ("pv_porous_no_stage", "guess", "steady.stage = none\npv.type = porous\npv.porous_table = t.txt\npv.rows = 3\npv.pitch = 6\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.type pv"], []),
    ("pv_porous_table_with_panels", "solve", "steady.sweep = zjacobi\npv.type = panels\npv.porous_table = t.txt\npv.rows = 3\npv.pitch = 6\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.porous_table pv"], []),
    ("pv_solve_zjacobi", "solve", "steady.sweep = zjacobi\npv.z0 = 1.e-3\npv.force_file = loads.csv\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     [], ["E pv.type", "E steady.sweep", "E pv.z0", "E pv.force_file"]),
    ("pv_solve_refusals", "solve", "steady.stage = simplec_newton\nsteady.sweep = lusgs\nsolver.poisson_backend = mlmg\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E steady.stage pv", "E steady.sweep pv", "E solver.poisson_backend pv"], []),
    ("pv_force_file_unsteady", "solve", "steady.stage = unsteady\nsteady.sweep = zjacobi\npv.force_file = loads.csv\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.force_file pv"], []),
    ("pv_table_wind_one_row", "solve", "steady.sweep = zjacobi\npv.table_wind_file = wind.csv\npv.pitch = 6\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     [], ["E pv.type", "E pv.pitch", "E pv.table_wind_file", "E steady.sweep"]),
    ("pv_table_wind_needs_pitch", "solve", "steady.sweep = zjacobi\npv.table_wind_file = wind.csv\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.pitch pv"], ["E pv.table_wind_file"]),
    ("pv_pitch_of_one_row_unused", "solve", "steady.sweep = zjacobi\npv.pitch = 6\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.pitch pv"], []),
    ("pv_table_wind_unsteady", "solve", "steady.stage = unsteady\nsteady.sweep = zjacobi\n"
     "pv.table_wind_file = a.csv\npv.pitch = 6\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.table_wind_file pv"], []),
    ("pv_table_wind_same_file", "solve", "steady.sweep = zjacobi\npv.force_file = a.csv\npv.table_wind_file = a.csv\npv.pitch = 6\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.table_wind_file pv"], ["E pv.force_file"]),
    ("pv_table_wind_without_stage", "guess", "steady.stage = none\npv.table_wind_file = wind.csv\npv.pitch = 6\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.table_wind_file pv"], ["E pv.pitch"]),
    ("pv_table_wind_file_layout", "solve", "steady.sweep = zjacobi\npv.type = panels\npv.layout = file\npv.file = t.txt\n"
     "pv.table_wind_file = wind.csv\npv.pitch = 6\n", [], ["E pv.type", "E pv.pitch", "E pv.table_wind_file", "E pv.file"], {"files": {"t.txt": "500 500 180 20 4 2 0.5\n"}}),
    ("pv_table_wind_overwrites_tables", "solve", "steady.sweep = zjacobi\npv.type = panels\npv.layout = file\npv.file = t.txt\n"
     "pv.table_wind_file = t.txt\npv.pitch = 6\n", ["E pv.table_wind_file pv"], [], {"files": {"t.txt": "500 500 180 20 4 2 0.5\n"}}),
    ("pv_file_layout_pitch_unused", "solve", "steady.sweep = zjacobi\npv.type = panels\npv.layout = file\npv.file = t.txt\n"
     "pv.pitch = 6\n", ["E pv.pitch pv"], [], {"files": {"t.txt": "500 500 180 20 4 2 0.5\n"}}),
    ("pv_z0_without_stage", "guess", "steady.stage = none\npv.z0 = 1.e-3\npv.force_file = loads.csv\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.z0 pv", "E pv.force_file pv"], []),
    ("pv_heat_balance", "solve", "steady.sweep = zjacobi\npv.theta_mode = energy_balance\npv.poa_irradiance = 800\n"
     "pv.absorptance = 0.9\npv.efficiency = 0.2\npv.emissivity = 0.85\npv.air_density = 1.1\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", [],
     ["E pv.theta_mode", "E pv.poa_irradiance", "E pv.absorptance", "E pv.efficiency", "E pv.emissivity",
      "E pv.air_density", "E pv.theta_panel"]),
    ("pv_heat_balance_missing", "solve", "steady.sweep = zjacobi\npv.theta_mode = energy_balance\npv.poa_irradiance = 800\n"
     "pv.absorptance = 0.2\npv.efficiency = 0.2\npv.theta_panel = 300\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.emissivity pv", "E pv.efficiency pv", "E pv.theta_panel pv"], ["E pv.poa_irradiance", "E pv.absorptance"]),
    ("pv_heat_ranges", "solve", "steady.sweep = zjacobi\npv.theta_mode = energy_balance\npv.poa_irradiance = 2500\n"
     "pv.absorptance = 0\npv.efficiency = 1\npv.emissivity = 1.2\npv.air_density = 2\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.poa_irradiance", "E pv.absorptance", "E pv.efficiency", "E pv.emissivity", "E pv.air_density"], []),
    ("pv_heat_none_refuses", "solve", "steady.sweep = zjacobi\npv.theta_mode = none\npv.air_density = 1.1\n"
     "pv.emissivity = 0.9\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.air_density pv", "E pv.emissivity pv"], ["E pv.theta_mode"]),
    ("pv_heat_frozen", "solve", "steady.sweep = zjacobi\nsteady.sequencing = 1\nsimplec.theta = frozen\npv.theta_mode = ambient\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.theta_mode pv"], []),
    ("pv_heat_balance_unsteady", "solve", "steady.stage = unsteady\nsteady.sweep = zjacobi\npv.theta_mode = energy_balance\n"
     "pv.poa_irradiance = 800\npv.absorptance = 0.9\npv.efficiency = 0.2\npv.emissivity = 0.85\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.theta_mode pv"], []),
    ("pv_heat_fixed_unsteady", "solve", "steady.stage = unsteady\nsteady.sweep = zjacobi\npv.theta_mode = fixed\n"
     "pv.theta_panel = 310\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", [], ["E pv.theta_mode"]),
    ("pv_shadow_ok", "solve", "steady.sweep = zjacobi\nbc.zlo = surface_layer\nbc.surface_stability = heat_flux\nbc.surface_heat_flux = 0.1\npv.sun_zenith = 30\npv.sun_azimuth = 180\npv.shaded_heat_flux = 0.02\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", [], ["E pv.sun_zenith", "E pv.sun_azimuth", "E pv.shaded_heat_flux"]),
    ("pv_shadow_missing", "solve", "steady.sweep = zjacobi\nbc.zlo = surface_layer\nbc.surface_stability = heat_flux\nbc.surface_heat_flux = 0.1\npv.sun_zenith = 30\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.sun_azimuth pv", "E pv.shaded_heat_flux pv"], []),
    ("pv_shadow_ranges", "solve", "steady.sweep = zjacobi\nbc.zlo = surface_layer\nbc.surface_stability = heat_flux\nbc.surface_heat_flux = 0.1\npv.sun_zenith = 86\npv.sun_azimuth = 360\npv.shaded_heat_flux = 1.5\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.sun_zenith", "E pv.sun_azimuth", "E pv.shaded_heat_flux"], []),
    ("pv_shadow_neutral", "solve", "steady.sweep = zjacobi\nbc.zlo = surface_layer\npv.sun_zenith = 30\npv.sun_azimuth = 180\npv.shaded_heat_flux = 0.02\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.sun_zenith pv"], []),
    ("pv_shadow_without_stage", "guess", "steady.stage = none\npv.sun_zenith = 30\npv.sun_azimuth = 180\npv.shaded_heat_flux = 0.02\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.sun_zenith pv"], []),
    ("pv_shadow_with_file", "solve", "steady.sweep = zjacobi\nbc.zlo = surface_layer\nbc.surface_stability = heat_flux\nbc.surface_heat_flux = 0.1\nbc.surface_heat_flux_file = q.xyz\npv.sun_zenith = 30\npv.sun_azimuth = 180\npv.shaded_heat_flux = 0.02\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.sun_zenith pv"], []),
    ("heat_flux_file_column_mol", "solve", "bc.zlo = surface_layer\nbc.surface_stability = heat_flux\n"
     "bc.surface_heat_flux_file = q.xyz\ninit.first_guess = column\ninit.column_stability = mol\ninit.column_mol = -200\n",
     ["E bc.surface_heat_flux_file init"], []),
    ("heat_flux_file_neutral", "solve", "bc.zlo = surface_layer\nbc.surface_heat_flux_file = q.xyz\n", ["E bc.surface_heat_flux_file surface"], []),
    ("heat_flux_file_nests", "solve", "bc.zlo = surface_layer\nbc.surface_stability = heat_flux\nbc.surface_heat_flux = 0.1\nbc.surface_heat_flux_file = q.xyz\nnest.names = a\n", ["E bc.surface_heat_flux_file surface"], []),
    ("mast_ok", "inflow", "mast.profile_files = m.txt\nmast.time_scale = 60\nmast.horizontal_radius = 2000\nmast.vertical_radius = 50\n", [], ["E mast.*", "W mast.*"], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_no_files", "inflow", "mast.time_scale = 60\n", ["E mast.time_scale mast"], []),
    ("mast_ranges", "inflow", "mast.profile_files = m.txt\nmast.time_scale = 0.5\nmast.horizontal_radius = 0\nmast.vertical_radius = 2e4\n",
     ["E mast.time_scale values", "E mast.horizontal_radius values", "E mast.vertical_radius values"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_twice", "inflow", "mast.profile_files = m.txt m.txt\n", ["E mast.profile_files mast"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_same_place", "inflow", "mast.profile_files = m.txt ./m.txt\n", ["E mast.profile_files files"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_two_places", "inflow", "mast.profile_files = m.txt n.txt\n", [], ["E mast.*", "W mast.*"], {"files": {"m.txt": "800 800\n10 3 1\n", "n.txt": "800 801\n10 3 1\n"}}),
    ("mast_no_stage", "guess", "steady.stage = none\nmast.profile_files = m.txt\n", ["E mast.profile_files mast"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_unsteady", "solve", "steady.stage = unsteady\nunsteady.dt = 1\nunsteady.stop_time = 10\nmast.profile_files = m.txt\n", ["E mast.profile_files mast"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_nests", "inflow", "nest.names = a\nmast.profile_files = m.txt\n", ["E mast.profile_files mast"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_hybrid", "inflow", "terrain.representation = hybrid\nmast.profile_files = m.txt\n", ["E mast.profile_files mast"], [], {"files": {"m.txt": "800 800\n10 3 1\n50 5 1\n"}}),
    ("mast_missing_file", "inflow", "mast.profile_files = m.txt\n", ["E mast.profile_files files"], []),
    ("mast_file_heights", "inflow", "mast.profile_files = m.txt\n", ["E mast.profile_files files"], [], {"files": {"m.txt": "800 800\n10 3 1\n10 5 1\n"}}),
    ("mast_file_columns", "inflow", "mast.profile_files = m.txt\n", ["E mast.profile_files files"], [], {"files": {"m.txt": "800 800\n10 3\n"}}),
    ("mast_file_outside", "inflow", "mast.profile_files = m.txt\n", ["E mast.profile_files files"], [], {"files": {"m.txt": "-1e6 800\n10 3 1\n"}}),
    ("vapour_ok", "inflow", "vapour.type = passive\nvapour.inflow_qv = 0.008\nvapour.ground_flux = 1e-5\n", [], ["E vapour.*", "E *"]),
    ("vapour_none_keys", "inflow", "vapour.inflow_qv = 0.008\n", ["E vapour.inflow_qv vapour"], []),
    ("vapour_without_stage", "guess", "steady.stage = none\nvapour.type = passive\n", ["E vapour.type vapour"], []),
    ("vapour_unsteady", "solve", "steady.stage = unsteady\nunsteady.dt = 1\nunsteady.stop_time = 10\nvapour.type = passive\n", ["E vapour.type vapour"], []),
    ("vapour_hybrid", "inflow", "terrain.representation = hybrid\nvapour.type = passive\n", ["E vapour.type vapour"], []),
    ("vapour_no_open_face", "solve", "vapour.type = passive\nvapour.ground_flux = 1e-5\n", ["E vapour.ground_flux vapour"], []),
    ("vapour_closed_transpiration_only", "solve", "vapour.type = passive\n", [], ["E vapour.*"]),
    ("vapour_range", "inflow", "vapour.type = passive\nvapour.inflow_qv = 0.2\nvapour.tolerance = 1\n", ["E vapour.inflow_qv", "E vapour.tolerance"], []),
    ("vapour_shadow_no_sun", "inflow", "vapour.type = passive\nvapour.shaded_ground_flux = 1e-5\n", ["E vapour.shaded_ground_flux vapour"], []),
    ("vapour_shadow_sun_only", "inflow", "vapour.type = passive\nvapour.shaded_ground_flux = 1e-5\npv.sun_zenith = 30\npv.sun_azimuth = 270\n"
     "pv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\nsteady.sweep = zjacobi\n", [], ["E pv.shaded_heat_flux", "E pv.sun_zenith", "E vapour.*"]),
    ("vapour_map_with_scalar", "inflow", "vapour.type = passive\nvapour.ground_flux = 1e-5\nvapour.ground_flux_file = e.xyz\nterrain.idw_neighbors = 1\n",
     ["E vapour.ground_flux vapour"], ["E terrain.idw_neighbors"], {"files": {"e.xyz": "800 800 1e-5\n"}}),
    ("vapour_map_range", "inflow", "vapour.type = passive\nvapour.ground_flux_file = e.xyz\nterrain.idw_neighbors = 1\n",
     ["E vapour.ground_flux_file files"], [], {"files": {"e.xyz": "800 800 0.01\n"}}),
    ("transpiration_without_vapour", "inflow", "canopy.type = patches\ncanopy.file = c.txt\ncanopy.transpiration = resistance\ncanopy.leaf_theta = 298\n",
     ["E canopy.transpiration canopy"], [], {"files": {"c.txt": "1 800 800 20 200 0.2 3 0.8\n"}}),
    ("transpiration_ok", "inflow", "vapour.type = passive\ncanopy.type = patches\ncanopy.file = c.txt\ncanopy.transpiration = resistance\ncanopy.leaf_theta = 298\n"
     "canopy.stomatal_conductance = 0.02\n", [], ["E canopy.*", "E vapour.*"], {"files": {"c.txt": "1 800 800 20 200 0.2 3 0.8\n"}}),
    ("transpiration_needs_leaf_theta", "inflow", "vapour.type = passive\ncanopy.type = patches\ncanopy.file = c.txt\ncanopy.transpiration = resistance\n",
     ["E canopy.leaf_theta canopy"], [], {"files": {"c.txt": "1 800 800 20 200 0.2 3 0.8\n"}}),
    ("conductance_without_transpiration", "inflow", "canopy.type = patches\ncanopy.file = c.txt\ncanopy.stomatal_conductance = 0.02\n",
     ["E canopy.stomatal_conductance canopy"], [], {"files": {"c.txt": "1 800 800 20 200 0.2 3 0.8\n"}}),
    ("pv_heat_without_stage", "guess", "steady.stage = none\npv.theta_mode = fixed\npv.theta_panel = 310\npv.type = panels\npv.rows = 1\npv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.theta_mode pv"], ["E pv.theta_panel"]),
    ("pv_geometry_without_stage", "guess", "steady.stage = none\npv.type = panels\npv.rows = 1\npv.chord = 2\n"
     "pv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", [], ["E pv.type"]),
    ("pv_rows_need_pitch", "guess", "steady.stage = none\npv.type = panels\npv.rows = 3\npv.chord = 2\n"
     "pv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n", ["E pv.pitch pv"], []),
    ("pv_pitch_below_run", "guess", "steady.stage = none\npv.type = panels\npv.rows = 3\npv.pitch = 1.5\n"
     "pv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.pitch pv"], []),
    ("pv_pitch_above_run", "guess", "steady.stage = none\npv.type = panels\npv.rows = 3\npv.pitch = 1.9\n"
     "pv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     [], ["E pv.pitch"]),
    ("pv_tracker_refuses_tilt", "guess", "steady.stage = none\npv.type = panels\npv.mount = tracker\npv.rows = 1\n"
     "pv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.tracker_angle = 30\n"
     "pv.axis_height = 0.4\n", ["E pv.tilt pv", "E pv.axis_height pv"], []),
    ("pv_file_refuses_rows_keys", "guess", "steady.stage = none\npv.type = panels\npv.layout = file\n"
     "pv.file = t.txt\npv.chord = 2\n", ["E pv.chord pv"], ["E pv.file"], {"files": {"t.txt": "1 1 180 20 4 2 0.5\n"}}),
    ("pv_needs_plotfile", "guess", "steady.stage = none\nio.write_plotfile = 0\npv.type = panels\npv.rows = 1\n"
     "pv.chord = 2\npv.table_length = 10\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E io.write_plotfile pv"], []),
    ("pv_table_cap", "guess", "steady.stage = none\npv.type = panels\npv.rows = 400\npv.pitch = 3\npv.tables = 300\n"
     "pv.chord = 2\npv.table_length = 1\npv.center = 500 500\npv.tilt = 25\npv.clearance = 0.5\n",
     ["E pv.rows pv"], []),
    # --- abl --------------------------------------------------------------------------------------------
    # --- turbulence --------------------------------------------------------------------------------------
    ("nut_relax_end_without_relax", "solve", "turb.nut_relax_end = 0.01\n", ["E turb.nut_relax_end turbulence"], []),
    ("nut_relax_end_range", "solve", "turb.nut_relax = 0.5\nturb.nut_relax_end = 1\n", ["E turb.nut_relax_end"], []),
    ("nut_relax_end_unsteady", "unsteady", "turb.nut_relax = 0.5\nturb.nut_relax_end = 0.01\n",
     ["E turb.nut_relax_end turbulence"], []),
    ("nut_relax_end_ok", "solve", "turb.nut_relax = 0.5\nturb.nut_relax_end = 0.01\n", [],
     ["E turb.nut_relax_end"]),
    ("shear_stencil_value", "solve", "turb.shear_stencil = foo\n", ["E turb.shear_stencil"], []),
    ("shear_stencil_tucker", "solve", "turb.shear_stencil = log_law\nturb.wall_distance = tucker\n",
     ["E turb.shear_stencil turbulence"], []),
    ("shear_stencil_central", "solve", "turb.shear_stencil = central\nturb.wall_distance = tucker\n", [],
     ["E turb.shear_stencil"]),
    # --- convection ---------------------------------------------------------------------------------------
    ("convection_blend_no_height", "solve", "turb.realizability = 0.309\nconvection.hybrid_sigma_max = 0.1\n",
     ["E convection.hybrid_height convection"], []),
    ("convection_blend_no_cap", "solve", "convection.hybrid_sigma_max = 0.1\nconvection.hybrid_height = 250\n",
     ["E convection.hybrid_sigma_max convection"], []),
    ("convection_blend_ok", "solve",
     "turb.realizability = 0.309\nconvection.hybrid_sigma_max = 0.1\nconvection.hybrid_height = 250\n",
     [], ["E convection.hybrid_height", "E convection.hybrid_sigma_max"]),
    ("abl_key_without_stage", "guess", "steady.stage = none\nabl.drive = geostrophic_column\n", ["E abl.drive abl"], []),
]

_SEVERITY = {"E": Severity.ERROR, "W": Severity.WARNING, "A": Severity.ADVICE, "I": Severity.INFO}


def _wanted(text):
    parts = text.split()
    return _SEVERITY[parts[0]], parts[1], parts[2] if len(parts) > 2 else None


def _matches(finding, wanted):
    severity, key, checker = wanted
    return (finding.severity == severity and (key == "*" or finding.key == key)
            and (checker is None or finding.checker == checker))


def _deck_text(base, text, extras):
    """The base deck with `text` added; a key the text gives again replaces the base's line."""
    again = set(line.split("=")[0].strip() for line in text.splitlines() if "=" in line)
    again.update(extras.get("drop", "").split())
    kept = [line for line in BASES[base].splitlines() if line.split("=")[0].strip() not in again]
    repeated = set()
    lines = []
    for line in text.splitlines():
        key = line.split("=")[0].strip()
        if key in extras.get("drop", "").split() and key not in repeated and text.count(key + " =") == 0:
            continue
        lines.append(line)
    return "\n".join(kept + lines) + "\n"


def run_case(case):
    """Run one case in a fresh directory. Returns (problems, findings): no problems means the case passed."""
    name, base, text, present, absent = case[:5]
    extras = case[5] if len(case) > 5 else {}
    with tempfile.TemporaryDirectory() as folder:
        for sub in extras.get("dirs", ()):
            os.makedirs(os.path.join(folder, sub), exist_ok=True)
        for rel, body in extras.get("files", {}).items():
            path = os.path.join(folder, rel)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "wb" if isinstance(body, bytes) else "w") as handle:
                handle.write(body)
        deck = os.path.join(folder, "inputs")
        with open(deck, "w") as handle:
            handle.write(_deck_text(base, text, extras))
        options = Options(ranks=extras.get("ranks"), gpu=extras.get("gpu", False), cwd=folder,
                          made_by_run=extras.get("made_by_run", ()))
        report = check_deck(deck, overrides=extras.get("overrides", ()), options=options)
    problems = []
    for item in present:
        if not any(_matches(f, _wanted(item)) for f in report.findings):
            problems.append("%s: expected '%s', not reported" % (name, item))
    for item in absent:
        hits = [f for f in report.findings if _matches(f, _wanted(item))]
        if hits:
            problems.append("%s: '%s' not expected, got: %s" % (name, item, hits[0].message))
    for f in report.findings:
        if f.key == "internal":
            problems.append("%s: internal error in checker %s: %s" % (name, f.checker, f.message))
    return problems, report.findings


def checkers_covered():
    """The checker names that some case expects a finding from (by its third field)."""
    names = set()
    for case in CASES:
        for item in case[3]:
            checker = _wanted(item)[2]
            if checker:
                names.add(checker)
    return names


def main(verbose=False, out=None):
    """Run every case; print the failures and a one-line summary. Returns 0 when all pass, else 1."""
    import sys
    out = out or sys.stdout
    failed = 0
    for case in CASES:
        problems, findings = run_case(case)
        if problems:
            failed += 1
            for line in problems:
                out.write("FAIL " + line + "\n")
            for f in findings:
                if verbose or f.severity != Severity.INFO:
                    out.write("       %s %s %s | %s\n" % (f.severity.label, f.checker, f.key, f.message[:100]))
    if failed:
        out.write("self-test: %d of %d cases failed\n" % (failed, len(CASES)))
        return 1
    out.write("self-test: %d cases passed\n" % len(CASES))
    return 0
