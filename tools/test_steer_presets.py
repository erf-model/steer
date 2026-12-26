"""Tests of the mesh presets and the run without a solve (tools/steer_case/presets.py; CTest steer_presets_selftest).

The cell sizes are worked by hand from the cell targets of WindNinja's mass-conserving solver (src/ninja/mesh.cpp);
the keys a deck without a solve may hold are those STEER accepts with steady.stage = none (Source/App.cpp).

    cd tools && python3 -m unittest -v test_steer_presets
"""
import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_steer_case  # noqa: E402
from steer_case import CaseError, build, dem, resolve, validate  # noqa: E402
from test_steer_case import base_case, changed, write_hill  # noqa: E402

# namespaces STEER refuses without a solve, and the single keys (App.cpp)
REFUSED = ("steady.", "simplec.", "turb.", "convection.", "abl.", "forcing.", "bc.rayleigh_", "io.turb_plot_file")


def preset_case(preset, **changes):
    out = changed(base_case(), mesh__preset=preset, mesh__cell_size=None, mesh__layers=None, mesh__first_layer=None)
    return changed(out, **changes)


def deck_dict(deck):
    return {key: deck.get(key) for key in deck.keys()}


def plan_of(raw, base="."):
    case, given = validate(raw)
    return resolve(case, given, base)


class PresetTests(unittest.TestCase):
    def problems(self, raw):
        with self.assertRaises(CaseError) as caught:
            plan_of(raw)
        return "\n".join(caught.exception.problems)

    def test_cell_counts_of_a_square(self):
        # sqrt(4000) = 63.2, sqrt(10000) = 100 (a half multiple goes up), sqrt(20000) = 141.4
        for preset, n in (("coarse", 64), ("medium", 104), ("fine", 144)):
            for half in (500.0, 830.0, 1013.0, 2000.0, 40000.0):                     # the counts do not depend on the extent
                plan = plan_of(preset_case(preset, domain__half_width=[half]))
                self.assertEqual((plan.nx, plan.ny), (n, n), (preset, half))

    def test_cell_counts_of_a_rectangle(self):
        # X = 2400, Y = 1200: dx = 3600 / (2 sqrt(4000)) = 28.46 m, so 84.3 x 42.2 -> 88 x 40
        plan = plan_of(preset_case("coarse", domain__half_width=[1200.0, 600.0]))
        self.assertEqual((plan.nx, plan.ny), (88, 40))

    def test_layers_of_a_preset(self):
        # n = ln(1 + 1000 (r - 1) / 4) / ln r, rounded up: 21.57, 26.08, 34.18
        for preset, layers, ratio in (("coarse", 22, 1.2), ("medium", 27, 1.15), ("fine", 35, 1.1)):
            plan = plan_of(preset_case(preset))
            self.assertEqual((plan.layers, plan.dz0), (layers, 4.0))
            self.assertLessEqual(plan.stretch_ratio, ratio)
            self.assertAlmostEqual(plan.top, 1000.0, delta=1e-6)

    def test_given_layers_replace_the_presets(self):
        plan = plan_of(preset_case("fine", mesh__layers=16, mesh__first_layer=8.0))
        self.assertEqual((plan.nx, plan.layers, plan.dz0), (144, 16, 8.0))
        plan = plan_of(preset_case("fine", mesh__layers=20))          # the count alone keeps the first layer
        self.assertEqual((plan.layers, plan.dz0), (20, 4.0))
        self.assertAlmostEqual(4.0 * (plan.stretch_ratio ** 20 - 1.0) / (plan.stretch_ratio - 1.0), 1000.0, delta=1e-6)
        plan = plan_of(preset_case("fine", mesh__layers=250))         # 250 x 4 m reach the top: uniform
        self.assertEqual((plan.layers, plan.dz0), (250, None))
        self.assertIn("mesh.first_layer = 8", self.problems(preset_case("fine", mesh__first_layer=8.0)))

    def test_refusals(self):
        self.assertIn("mesh.preset and mesh.cell_size", self.problems(preset_case("coarse", mesh__cell_size=50.0)))
        low = self.problems(preset_case("coarse", domain__top=39.0))
        self.assertIn("mesh.preset = coarse: its first layer of 4 m needs domain.top of at least 40 m", low)
        self.assertNotIn("mesh.first_layer", low)
        self.assertEqual(plan_of(preset_case("coarse", domain__top=40.0)).layers, 7)   # ln(1 + 40 * 0.2 / 4) / ln 1.2 = 6.03
        self.assertIn("mesh.cell_size: required", self.problems(changed(base_case(), mesh__cell_size=None)))
        with self.assertRaises(CaseError) as caught:
            validate(preset_case("medum"))
        self.assertIn("did you mean medium", str(caught.exception))

    def test_the_download_box_takes_the_presets_cells(self):
        raw = preset_case("coarse", domain__center_lat_lon=[45.0, 7.0])
        box = dem.box_for_case(*validate(raw))
        same = dem.box_for_case(*validate(changed(raw, terrain__margin=250.0)))   # 4 cells of 4000 / 64 = 62.5 m
        np.testing.assert_allclose(box, same, rtol=0, atol=1e-12)
        with self.assertRaisesRegex(CaseError, "mesh.cell_size"):
            dem.box_for_case(*validate(changed(raw, mesh__preset=None)))


class NoSolveTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name

    def tearDown(self):
        self._tmp.cleanup()

    def build(self, raw, **kw):
        case, given = validate(raw)
        return build(case, given, self.dir, **kw)

    def fast(self, **changes):
        return changed(base_case(), solver__mode="mass_consistent", **changes)

    def hill(self, **kw):
        path = os.path.join(self.dir, "hill.asc")
        center = write_hill(path, **kw)
        return {"domain__center": list(center), "terrain": {"file": path}}

    def test_the_deck_is_the_solved_runs_without_the_solves_keys(self):
        over = dict(self.hill(), wind__direction=240.0, mesh__hierarchy_levels=2)
        fast = self.build(self.fast(**over), dry_run=True)
        solved = self.build(changed(base_case(), **over), dry_run=True)
        a, b = (deck_dict(r.decks[0][1]) for r in (fast, solved))
        self.assertEqual(a.pop("steady.stage"), "none")
        self.assertEqual((a.pop("io.plot_file"), a.pop("io.chk_file")), ("fast_plt", "fast_chk"))
        left_out = {k for k in b if k.startswith(REFUSED)} | {"mesh.hierarchy_levels"}
        self.assertGreater(len(left_out), 12)
        self.assertEqual(a, {k: v for k, v in b.items() if k not in left_out})
        self.assertEqual((a["init.alpha_h"], a["init.alpha_v"]), (b["init.alpha_h"], b["init.alpha_v"]))

    def test_the_deck_checker_accepts_every_preset(self):
        over = self.hill()
        for preset in ("coarse", "medium", "fine"):
            for mode in ("steady", "mass_consistent"):
                raw = preset_case(preset, solver__mode=mode, case__name=preset + "_" + mode, **over)
                result = self.build(raw)
                self.assertEqual(len(result.reports), 1)
                self.assertEqual((result.errors, result.warnings), (0, 0), result.findings)

    def test_unused_keys_are_named_in_the_notes(self):
        result = self.build(self.fast(solver__cfl_max=8.0, solver__initial_blend=[1.0, 1.0], model__lee_setting="none",
                                      atmosphere__damping__start=600.0, output__turbulence_plotfile=True,
                                      mesh__hierarchy_levels=2, **self.hill()), dry_run=True)
        note = [n for n in result.notes if "not used" in n]
        self.assertEqual(len(note), 1)
        self.assertEqual(note[0].split(": ")[-1], "atmosphere.damping.start, mesh.hierarchy_levels, model.lee_setting, "
                         "output.turbulence_plotfile, solver.cfl_max")
        self.assertFalse([n for n in self.build(self.fast(), dry_run=True).notes if "not used" in n])
        self.assertFalse([n for n in self.build(base_case(), dry_run=True).notes if "mass_consistent" in n])

    def test_the_tke_floor_is_used_by_a_profile_table(self):
        def note(profile, **change):
            raw = self.fast(model__tke_floor=0.5, wind__profile=profile, **change)
            return [n for n in self.build(raw, dry_run=True).notes if "not used" in n]
        self.assertRegex(note("log_law")[0], r"model\.tke_floor")
        self.assertEqual(note("gryning", atmosphere__latitude=45.0), [])

    def test_the_grounds_roughness_is_named_when_the_profile_has_its_own(self):
        def note(**change):
            return [n for n in self.build(self.fast(**change), dry_run=True).notes if "not used" in n]
        self.assertEqual(note(), [])
        self.assertRegex(note(wind__upstream_roughness=0.1)[0], r": surface\.roughness$")

    def test_a_long_domain_with_few_cells_is_noted(self):
        """Aspect ratio 20: dx = 21000 / (2 sqrt(4000)) = 166 m, 1000 m of it -> 8 cells."""
        def notes(preset, half):
            return [n for n in self.build(preset_case(preset, domain__half_width=half), dry_run=True).notes if "few on" in n]
        self.assertIn("120 x 8 cells", notes("coarse", [10000.0, 500.0])[0])
        self.assertEqual(notes("coarse", [1200.0, 600.0]), [])

    def test_refusals_name_the_mode_and_the_key(self):
        open(os.path.join(self.dir, "f.txt"), "w").close()
        nest = [{"name": "a", "center": [0.0, 0.0], "half_width": [1000.0]}]
        for key, change in (
                ("wind.drive = couette", dict(wind__drive="couette")),
                ("wind.drive = geostrophic_column", dict(wind__drive="geostrophic_column", atmosphere__latitude=45.0)),
                ("atmosphere.theta = capped", dict(atmosphere__theta="capped", atmosphere__lapse_rate=0.003)),
                ("atmosphere.theta = surface_flux", dict(atmosphere__theta="surface_flux",
                                                         atmosphere__surface_heat_flux=0.1)),
                ("surface.canopy", dict(surface__canopy__patches_file="f.txt")),
                ("surface.buildings", dict(surface__buildings__file="f.txt")),
                ("nests", dict(nests=nest)),
                ("steer_inputs.steady.stage", dict(steer_inputs={"steady.stage": "simplec"})),
                ("steer_inputs.init.projection", dict(steer_inputs={"init.projection": 0})),
                ("steer_inputs.init.first_guess", dict(steer_inputs={"init.first_guess": "column"}))):
            with self.assertRaises(CaseError, msg=key) as caught:
                self.build(self.fast(**change), dry_run=True)
            self.assertEqual(len(caught.exception.problems), 1, caught.exception.problems)
            self.assertIn(key, caught.exception.problems[0])
            self.assertIn("mass_consistent", caught.exception.problems[0])
        with self.assertRaisesRegex(CaseError, "must be a mapping"):
            self.build(self.fast(steer_inputs=3), dry_run=True)

    def test_terrain_may_reach_the_rayleigh_layer_but_not_the_top(self):
        def notes(height):                                                   # the layer would start at 700 m
            return [n for n in self.build(self.fast(**self.hill(height=height)), dry_run=True).notes if "little room" in n]
        self.assertEqual(len(notes(800.0)), 1)
        self.assertEqual(notes(600.0), [])
        with self.assertRaisesRegex(CaseError, "the top of the domain"):
            self.build(self.fast(**self.hill(height=1100.0)), dry_run=True)

    def test_gridded_wind_equals_the_hand_removed_inputs(self):
        """solver.mode gives the decks of Tests/Infrastructure/Case_Setup/wind_grid_adjust.yaml, which names each key."""
        path = os.path.join(os.path.dirname(HERE), "Tests", "Infrastructure", "Case_Setup", "wind_grid_adjust.yaml")
        with open(path, encoding="utf-8") as handle:
            raw = yaml.safe_load(handle)
        for name, value in (("speed.asc", 8.0), ("direction.asc", 240.0)):
            with open(os.path.join(self.dir, name), "w", encoding="utf-8") as out:
                out.write("ncols 4\nnrows 4\nxllcorner -1000\nyllcorner -1000\ncellsize 500\nNODATA_value -9999\n")
                out.write(("%g %g %g %g\n" % ((value,) * 4)) * 4)
        by_hand = self.build(raw, dry_run=True)
        raw = {k: v for k, v in raw.items() if k not in ("steer_inputs", "model")}
        raw["solver"] = {"mode": "mass_consistent"}
        by_mode = self.build(raw, dry_run=True)
        self.assertEqual([d[0] for d in by_mode.decks], [d[0] for d in by_hand.decks])
        for one, two in zip(by_mode.decks, by_hand.decks):
            a, b = deck_dict(one[1]), deck_dict(two[1])
            if one[0] == "inputs":
                self.assertEqual((a.pop("io.plot_file"), a.pop("io.chk_file")), ("fast_plt", "fast_chk"))
            self.assertEqual(a, b, one[0])

    def test_a_second_run_replaces_the_first_ones_output_alone(self):
        """run.sh and the window's steps remove fast_plt00000 and fast_chk00000; a solved run's plotfiles stay."""
        from steer_window import runplan
        steer = os.path.join(self.dir, "steer")
        with open(steer, "w", encoding="utf-8") as out:
            out.write("#!/bin/bash\n[ ! -e fast_plt00000 ] || exit 7\nmkdir fast_plt00000 fast_chk00000\n")
        os.chmod(steer, 0o755)
        result = self.build(self.fast(), check=False)
        kept = os.path.join(result.case_dir, "plt00012")
        os.mkdir(kept)
        if os.name != "nt":
            for _ in range(2):
                ran = subprocess.run(["bash", os.path.join(result.case_dir, "run.sh")], capture_output=True, text=True,
                                     env=dict(os.environ, STEER=steer, MPI=""))
                self.assertEqual(ran.returncode, 0, ran.stderr)
            self.assertTrue(os.path.isdir(os.path.join(result.case_dir, "fast_plt00000")))
        for name in ("fast_plt00000", "fast_chk00000"):
            os.makedirs(os.path.join(result.case_dir, name), exist_ok=True)
        self.assertEqual(len(list(runplan.steps(result.case_dir, result.runs))), 1)
        self.assertFalse([n for n in os.listdir(result.case_dir) if n.startswith("fast_")])
        self.assertTrue(os.path.isdir(kept))

    def test_only_the_modes_own_names_are_removed(self):
        for change, names in ((dict(output__prefix="a"), ["a_fast_plt00000", "a_fast_chk00000"]),
                              (dict(steer_inputs={"io.plot_file": "results/plt"}), ["fast_chk00000"])):
            self.assertEqual(self.build(self.fast(**change), dry_run=True).runs[0]["own_output"], names)
        solved = self.build(base_case(), dry_run=True)
        self.assertEqual(solved.runs[0]["own_output"], [])


class OptionTests(unittest.TestCase):
    def deck(self, *options, raw=None):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "case.yaml")
            with open(path, "w", encoding="utf-8") as out:
                yaml.safe_dump(raw or base_case(), out)
            text, err = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(text), contextlib.redirect_stderr(err):
                status = make_steer_case.main([path, "--dry-run"] + list(options))
            return status, text.getvalue() + err.getvalue()

    def test_fast_and_mesh_preset_replace_the_files_mesh(self):
        status, text = self.deck("--fast", "--mesh-preset", "coarse")
        self.assertEqual(status, 0, text)
        self.assertRegex(text, r"mesh\.n_cell\s+= 64 64 22")
        self.assertRegex(text, r"steady\.stage\s+= none")

    def test_cell_size_replaces_a_preset(self):
        raw = preset_case("fine", mesh__layers=16, mesh__first_layer=8.0)
        status, text = self.deck("--cell-size", "250", raw=raw)
        self.assertEqual(status, 0, text)
        self.assertRegex(text, r"mesh\.n_cell\s+= 16 16 16")

    def test_both_options_are_refused(self):
        with self.assertRaises(SystemExit) as caught:
            self.deck("--mesh-preset", "coarse", "--cell-size", "50")
        self.assertEqual(caught.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
