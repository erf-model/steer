"""tools/make_hrrr_hours.py on HRRR cut-outs made here and a stand-in for mpiexec: no network and no STEER.

The cut-outs, the terrain and the plotfiles are those of test_hrrr_case.py."""
import csv
import json
import os
import stat
import sys
import types
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import make_hrrr_case  # noqa: E402
import make_hrrr_hours  # noqa: E402
import test_hrrr_case as T  # noqa: E402
from steer_case import CaseError, dem, hrrr, hrrr_case, hrrr_hours  # noqa: E402
from steer_case.deck import read_deck  # noqa: E402

LAT, LON = T.LAT, T.LON
STAGE = ("forcing.", "convection.", "simplec.", "turb.")       # what STEER refuses without a stage


def text_of(*path):
    with open(os.path.join(*path), encoding="utf-8") as f:
        return f.read()


def one(deck, key):
    return " ".join(str(v) for v in deck[key]) if isinstance(deck[key], (list, tuple)) else str(deck[key])


class SetupTests(T.Folder):
    """The set-up on the made-up ridge of test_hrrr_case.py."""

    def setUp(self):
        super().setUp()
        self.cuts, self.out, self.downloads = os.path.join(self.dir, "cuts"), os.path.join(self.dir, "seq"), []
        os.makedirs(self.cuts)

    def cut(self, name, **change):
        np.savez(os.path.join(self.cuts, name + ".npz"), **T.cut_out(**change))

    def download(self, box, out, *args, **kw):
        self.downloads.append(out)
        T.CaseTests.download(None, box, out, *args, **kw)

    def command(self, *args):
        with mock.patch.object(dem, "download", self.download):
            return T.quiet(make_hrrr_hours.main, [str(a) for a in args])

    def make(self, *args):
        return self.command("--lat", LAT, "--lon", LON, "--out", self.out, "--hrrr-dir", self.cuts, *args)

    def info(self, name):
        with open(os.path.join(self.out, name, "case.json")) as f:
            return json.load(f)

    def test_hours_from_a_first_hour(self):
        """Three hours across midnight, each from the cycle two hours before it; the terrain is fetched once."""
        names = ["20240227_23", "20240228_00", "20240228_01"]
        for n in names:
            self.cut(n)
        status, text = self.make("--first", "2024-02-27 23:00", "--hours", 3, "--lead", 2)
        self.assertEqual(status, 0)
        self.assertEqual([(self.info(n)["valid"], self.info(n)["cycle"], self.info(n)["lead"]) for n in names],
                         [("2024-02-27 23:00", "2024-02-27 21:00", 2), ("2024-02-28 00:00", "2024-02-27 22:00", 2),
                          ("2024-02-28 01:00", "2024-02-27 23:00", 2)])
        self.assertEqual(self.downloads, [os.path.join(self.out, "dem.asc")])
        for n in names:
            self.assertTrue(os.path.samefile(os.path.join(self.out, n, "dem.asc"), self.downloads[0]))
            for sub in ("p0", "p1", "patch", "fast"):
                self.assertTrue(os.path.isfile(os.path.join(self.out, n, sub, "inputs")), (n, sub))
            self.assertFalse(os.path.exists(os.path.join(self.out, n, "run.sh")))   # the hours are run from the sequence
        with open(os.path.join(self.out, "hours.json")) as f:
            self.assertEqual([h["name"] for h in json.load(f)["hours"]], names)
        self.assertRegex(text_of(self.out, "run.sh"),
                         r'(?s)PYTHON:-.*make_hrrr_hours.py.*--case .* --run "\$@"\n$')
        self.assertIn("wrote 3 hours", text)
        self.assertIn("next: STEER=", text)

    def test_hours_of_one_cycle(self):
        for n in ("20240227_23", "20240228_00"):
            self.cut(n)
        self.make("--cycle", "2024-02-27 22:00", "--hours", 2)
        self.assertEqual([(self.info(n)["cycle"], self.info(n)["lead"]) for n in ("20240227_23", "20240228_00")],
                         [("2024-02-27 22:00", 1), ("2024-02-27 22:00", 2)])

    def test_one_mesh_for_all_hours(self):
        """Boundary layers of 2900 m and 900 m over 303 m of relief: alone the second hour has 44 layers (the decks' test
        of test_hrrr_case.py), the first needs 303 + 1.5 x 2900 = 4653 m, which 48 layers reach (4901.3 m; 47: 4529 m)."""
        self.cut("20240227_21", sfc_blh=T.cut_out()["sfc_blh"] + 2000)       # the deep hour is not the last one
        self.cut("20240227_22")
        text = self.make("--first", "2024-02-27 21:00", "--hours", 2)[1]
        top = 10.0 * (1.08 ** 48 - 1) / 0.08
        self.assertAlmostEqual(top, 4901.3, delta=0.05)
        for n in ("20240227_21", "20240227_22"):
            for sub, cells in (("p0", 56), ("p1", 100), ("patch", 200), ("fast", 200)):
                deck = read_deck(os.path.join(self.out, n, sub, "inputs"))
                self.assertEqual(one(deck, "mesh.n_cell"), "%d %d 48" % (cells, cells), (n, sub))
                self.assertEqual(float(deck["mesh.prob_hi"][2]), round(top, 2))
            self.assertEqual(self.info(n)["layers"], 48)
        self.assertIn("a boundary layer up to 2900 m", text)

    def test_the_mass_consistent_deck(self):
        """The patch's mesh, terrain, faces and parent; no stage and none of the keys that need one."""
        self.cut("20240227_21")
        self.make("--first", "2024-02-27 21:00", "--hours", 1)
        case = os.path.join(self.out, "20240227_21")
        fast, patch = (read_deck(os.path.join(case, n, "inputs")) for n in ("fast", "patch"))
        for key in fast:
            if key.startswith(("mesh.", "terrain.")) and key != "terrain.file" or key in (
                    "bc.xlo", "bc.xhi", "bc.ylo", "bc.yhi", "bc.zlo", "bc.zhi", "bc.nest_parent", "bc.nest_ratio",
                    "init.first_guess", "bc.rayleigh_zdamp"):
                self.assertEqual(fast[key], patch[key], key)
        want = {"steady.stage": "none", "bc.nest_parent": "../p1/chk00000", "bc.nest_ratio": "4",
                "init.first_guess": "nest", "bc.xlo": "nest", "bc.yhi": "nest", "terrain.file": "../patch/terrain.xyz",
                "io.write_checkpoint": "0", "terrain.nest_blend_width": "1000.", "bc.rayleigh_fields": "w"}
        self.assertEqual({k: one(fast, k) for k in want}, want)
        self.assertEqual([k for k in fast if k.startswith(STAGE) or k.startswith("io.turb")], [])
        self.assertEqual(one(patch, "io.write_checkpoint"), "1")
        root = os.path.dirname(os.path.dirname(os.path.abspath(make_hrrr_hours.__file__)))
        reference = text_of(root, "Tests", "inputs_reference")
        for key in fast:
            self.assertRegex(reference, r"(?m)^\W*%s\b" % key.replace(".", r"\."), key)

    def test_one_hour_alone_has_no_such_deck(self):
        """make_hrrr_case.py writes what it wrote before."""
        self.cut("x")
        out = os.path.join(self.dir, "alone")
        with mock.patch.object(dem, "download", self.download):
            T.quiet(make_hrrr_case.main, ["--lat", str(LAT), "--lon", str(LON), "--valid", "2024-02-27 21:00",
                                          "--out", out, "--hrrr", os.path.join(self.cuts, "x.npz")])
        self.assertFalse(os.path.exists(os.path.join(out, "fast")))
        self.assertFalse(os.path.islink(os.path.join(out, "dem.asc")))

    def test_a_set_up_that_stopped_goes_on(self):
        for n in ("20240227_21", "20240227_22"):
            self.cut(n)
        args = ["--first", "2024-02-27 21:00", "--hours", 2]
        real, seen = hrrr_case.setup, []

        def stops(a):
            seen.append(a.valid)
            if len(seen) == 2:
                raise CaseError("stopped here")
            return real(a)

        with mock.patch.object(hrrr_case, "setup", stops), self.assertRaisesRegex(CaseError, "stopped here"):
            self.make(*args)
        self.assertFalse(os.path.exists(os.path.join(self.out, "run.sh")))
        with self.assertRaisesRegex(CaseError, "holds another sequence"):
            self.make("--first", "2024-02-27 21:00", "--hours", 3)
        with self.assertRaisesRegex(CaseError, "is not set up"):
            hrrr_hours.run(self.out, types.SimpleNamespace(retry=False))
        text = self.make(*args)[1]
        self.assertIn("20240227_21: present", text)
        self.assertNotIn("20240227_22: present", text)
        self.assertTrue(os.path.exists(os.path.join(self.out, "20240227_22", "case.json")))
        self.assertEqual(len(self.downloads), 1)
        self.assertIn("20240227_22: present", self.make(*args)[1])

    def test_the_hold_floor_of_every_hour(self):
        """--hold-floor goes to every hour; a folder written before the options had no floor and the heat flux
        in stable hours, so it goes on with --hold-floor 0 --stable-surface heat_flux and not with the defaults."""
        for n in ("20240227_21", "20240227_22"):
            self.cut(n, sfc_blh=np.full_like(T.cut_out()["sfc_blh"], 40.0))
        args = ["--first", "2024-02-27 21:00", "--hours", 2]
        self.make(*args, "--hold-floor", 120)
        for n in ("20240227_21", "20240227_22"):
            self.assertEqual(self.info(n)["hold_floor"], 120.0)
            self.assertEqual(self.info(n)["stable_surface"], "temperature")
            self.assertEqual(set(np.loadtxt(os.path.join(self.out, n, "hrrr_zi_hold.xyq"))[:, 2]), {120.0})
            self.assertRegex(text_of(self.out, n, "patch", "inputs"), r"bc.rayleigh_zi_file\s*= ../hrrr_zi_hold.xyq\n")
        with self.assertRaisesRegex(CaseError, "holds another sequence"):
            self.make(*args)                                     # the default, 300 m, is another request
        self.assertIn("20240227_22: present", self.make(*args, "--hold-floor", 120)[1])
        asked = os.path.join(self.out, "hours.json")
        with open(asked) as f:
            request = json.load(f)
        self.assertEqual(request.pop("hold_floor"), 120.0)
        self.assertEqual(request.pop("stable_surface"), "temperature")
        with open(asked, "w") as f:                              # as a folder of before the option
            json.dump(request, f)
        with self.assertRaisesRegex(CaseError, "holds another sequence"):
            self.make(*args)
        with self.assertRaisesRegex(CaseError, "holds another sequence.*--hold-floor 0 --stable-surface heat_flux"):
            self.make(*args, "--hold-floor", 0)
        self.assertIn("20240227_21: present", self.make(*args, "--hold-floor", 0, "--stable-surface", "heat_flux")[1])

    def test_a_stable_hour_without_the_ground_temperature(self):
        """Refused before any hour is written, and the folder then takes the request with the heat flux."""
        self.cut("20240227_21")
        old = T.cut_out(sfc_ishf=T.cut_out()["sfc_ishf"] - 260)
        del old["sfc_tskin"]
        np.savez(os.path.join(self.cuts, "20240227_22.npz"), **old)
        args = ["--first", "2024-02-27 21:00", "--hours", 2]
        with self.assertRaisesRegex(CaseError, "20240227_22.*has no ground temperature.*--stable-surface heat_flux"):
            self.make(*args)
        self.assertFalse(os.path.exists(self.out))
        self.make(*args, "--stable-surface", "heat_flux")
        self.assertEqual(self.info("20240227_22")["surface"], "heat_flux")
        self.assertRegex(text_of(self.out, "20240227_22", "patch", "inputs"), r"bc.surface_heat_flux\s*= -0\.")

    def test_hours_kept_from_other_cut_outs(self):
        """A set-up stops at the second hour, whose cut-out is then replaced by one with a deeper boundary layer: the
        first hour, kept, has 44 layers and the second would have 48."""
        for n in ("20240227_21", "20240227_22"):
            self.cut(n)
        args = ["--first", "2024-02-27 21:00", "--hours", 2]
        real, seen = hrrr_case.setup, []

        def stops(a):
            seen.append(a.valid)
            if len(seen) == 2:
                raise CaseError("stopped here")
            return real(a)

        with mock.patch.object(hrrr_case, "setup", stops), self.assertRaisesRegex(CaseError, "stopped here"):
            self.make(*args)
        self.cut("20240227_22", sfc_blh=T.cut_out()["sfc_blh"] + 2000)
        with self.assertRaisesRegex(CaseError, r"do not have one mesh \(44 layers up to 3569.5 m: 20240227_21; "
                                               r"48 layers up to 4901.32 m: 20240227_22\)"):
            self.make(*args)
        self.assertFalse(os.path.exists(os.path.join(self.out, "run.sh")))

    def test_a_damaged_request_file(self):
        self.cut("20240227_21")
        self.make("--first", "2024-02-27 21:00", "--hours", 1)
        with open(os.path.join(self.out, "hours.json"), "w") as f:
            f.write('{"lat": 39.0, "ho')
        for text in (None, "[]"):                                # cut short; whole, but not a request
            if text:
                with open(os.path.join(self.out, "hours.json"), "w") as f:
                    f.write(text)
            for args in (["--case", self.out, "--table"],
                         ["--lat", LAT, "--lon", LON, "--out", self.out, "--first", "2024-02-27 21:00", "--hours", 1]):
                with self.assertRaisesRegex(CaseError, "hours.json is damaged"):
                    self.command(*args)

    def test_status_2_for_a_refused_request(self):
        import subprocess
        r = subprocess.run([sys.executable, make_hrrr_hours.__file__, "--case", self.dir, "--table"],
                           capture_output=True, text=True)
        self.assertEqual((r.returncode, r.stdout), (2, ""))
        self.assertRegex(r.stderr, r"(?m)^make_hrrr_hours: --case: .* has no hours.json")

    def test_refusals(self):
        self.cut("20240227_21")
        full = {"--lat": LAT, "--lon": LON, "--first": "2024-02-27 21:00", "--hours": 1, "--out": self.out,
                "--hrrr-dir": self.cuts}
        other = os.path.join(self.dir, "other")
        os.makedirs(other)
        open(os.path.join(other, "notes.txt"), "w").close()
        for change, words in (({"--hours": None}, "missing --hours"), ({"--lon": 104.0}, "the longitude is negative"),
                              ({"--first": None}, "one of the two"), ({"--cycle": "2024-02-27 20:00"}, "one of the two"),
                              ({"--first": "2024-02-27"}, "--first = '2024-02-27'"),
                              ({"--first": "2024-02-27 21:30"}, "whole hours"),
                              ({"--hours": 0}, "--hours = 0"), ({"--hours": 49}, "--hours = 49"),
                              ({"--first": None, "--cycle": "2024-02-27 20:00", "--hours": 19}, "1 to 18 with --cycle"),
                              ({"--first": None, "--cycle": "2024-02-27 20:00", "--lead": 2}, "--lead is for --first"),
                              ({"--lead": 0}, "--lead = 0"), ({"--lead": 19}, "--lead = 19"),
                              ({"--hours": 2}, "has no 20240227_22.npz"),
                              ({"--hrrr-dir": "/no/folder"}, "--hrrr-dir: no folder"),
                              ({"--grib-dir": "g"}, "leave out --grib-dir"),
                              ({"--long-tail": -1}, "--long-tail"), ({"--max-iterations": 0}, "--max-iterations = 0"),
                              ({"--hold-floor": -1}, "--hold-floor"), ({"--hold-floor": 2001}, "--hold-floor"),
                              ({"--hold-floor": "nan"}, "--hold-floor"),
                              ({"--stable-surface": "skin"}, "--stable-surface = skin"), ({"--hold-floor": 0.5}, "--hold-floor"),
                              ({"--ranks": 2}, "--ranks is for --run"), ({"--retry": ""}, "--retry is for --run"),
                              ({"--steer": "/x/steer"}, "--steer is for --run"),
                              ({"--table": ""}, "--table needs hours"),
                              ({"--out": other}, "is not empty and holds no sequence"),
                              ({"--case": self.dir}, "leave out --lat")):
            args = [str(v) for kv in {**full, **change}.items() if kv[1] is not None for v in kv if v != ""]
            with self.assertRaises(CaseError, msg=change) as caught:
                self.command(*args)
            self.assertIn(words, str(caught.exception))
        self.assertFalse(os.path.exists(self.out))               # a refused request writes nothing
        for args, words in ((["--long-tail", 30, "--run"], "leave out --long-tail"), ([], "say what to do"),
                            (["--hold-floor", 30, "--run"], "leave out --hold-floor"),
                            (["--stable-surface", "heat_flux", "--run"], "leave out --stable-surface"),
                            (["--table", "--run"], "leave out --run"), (["--table"], "has no hours.json")):
            with self.assertRaisesRegex(CaseError, words):
                self.command("--case", self.dir, *args)


@unittest.skipIf(os.name == "nt", "the run step is for Linux and macOS")
class RunTests(T.Folder):
    """The run of three hours with a stand-in for mpiexec that records its calls and prints the log it is told to; the
    comparison with HRRR is replaced by its sub-folder's name and fixed numbers (6.25 m/s for a patch, 7.5 m/s for a
    mass-consistent wind)."""
    NAMES = ("20240227_21", "20240227_22", "20240227_23")
    LINE = "%s -n 3 /x/steer inputs"

    def setUp(self):
        super().setUp()
        hours = [dict(name=n, valid="2024-02-27 %s:00" % n[-2:], lead=1) for n in self.NAMES]
        with open(os.path.join(self.dir, "hours.json"), "w") as f:
            json.dump(dict(lat=LAT, lon=LON, hours=hours), f)
        for n in self.NAMES:
            for sub in ("p0", "p1", "patch", "fast"):
                os.makedirs(os.path.join(self.dir, n, sub))
                with open(os.path.join(self.dir, n, sub, "inputs"), "w") as f:
                    f.write("steady.max_iterations       = 4000\nio.write_checkpoint         = 1\n")
                open(os.path.join(self.dir, n, sub, "terrain.xyz"), "w").close()
            with open(os.path.join(self.dir, n, "case.json"), "w") as f:
                json.dump(dict(pressure_gradient=False, valid=n), f)
        bin_dir = os.path.join(self.dir, "bin")
        os.makedirs(bin_dir)
        with open(os.path.join(bin_dir, "mpiexec"), "w") as f:
            f.write('#!/bin/sh\necho "$(basename "$PWD") $*" >> ../calls.txt\n'
                    'echo "$(basename "$(dirname "$PWD")") $(basename "$PWD")" >> ../../order.txt\n'
                    '[ -f say.sh ] && exec sh ./say.sh\nexit 0\n')
        os.chmod(os.path.join(bin_dir, "mpiexec"), stat.S_IRWXU)
        self.compared = []

        def compare(case, info, sub="patch"):
            self.compared.append((os.path.basename(case), sub))
            return dict(steer_10m=6.25 if sub == "patch" else 7.5, hrrr_10m=5.0, bias=1.25, rms=1.50049)

        for patch in (mock.patch.dict(os.environ, PATH=bin_dir + os.pathsep + os.environ["PATH"]),
                      mock.patch.object(hrrr_case, "POLL", 0.05),
                      mock.patch.object(hrrr, "fill_parent", lambda *a: None),
                      mock.patch.object(hrrr_case, "compare", compare)):
            patch.start()
            self.addCleanup(patch.stop)
        for n in self.NAMES:
            self.say(n, "patch", "echo 'steer: steady after 12 iterations (12 over the run)'\n")

    def say(self, name, sub, script):
        with open(os.path.join(self.dir, name, sub, "say.sh"), "w") as f:
            f.write(script)

    def calls(self, name):
        path = os.path.join(self.dir, name, "calls.txt")
        text = [ln.split()[0] for ln in text_of(path).split("\n")[:-1]] if os.path.exists(path) else []
        if text:
            os.remove(path)
        return text

    def stalled(self, name, moving=None):
        """A patch whose residual stays at 1e-3 over 2000 iterations, then waits to be stopped. With moving, it leaves
        its states, in which that many of 400 columns still change by more than 0.25 m/s."""
        with open(os.path.join(self.dir, name, "patch", "rows.txt"), "w") as f:
            for n in range(10, 2001, 10):
                f.write("  %d  1.6e+01  lusgs  1.000e-03  5.000e-04  3.333e-04  1e-3  0.0  1e-7  2.000e-03\n" % n)
        states = "" if moving is None else T.write_states(os.path.join(self.dir, name, "patch"), moving,
                                                          (1400, 1600, 1800))
        self.say(name, "patch", states + "cat rows.txt\nexec sleep 20\n")

    def go(self, retry=False):
        a = types.SimpleNamespace(ranks=3, steer="/x/steer", retry=retry)
        return T.quiet(hrrr_hours.run, self.dir, a)

    def test_steady_stalled_and_aborted(self):
        """The first hour is steady, the second stalls and the third aborts. Every hour gets its mass-consistent wind
        before the first solve starts; then every patch is run, in order, and the steady one's wind takes its place."""
        a, b, c = self.NAMES
        self.say(a, "patch", "cp ../../hours.csv ../../seen.csv\necho 'steer: steady after 12 iterations (12 over the run)'\n")
        self.stalled(b)
        self.say(c, "patch", "echo 'amrex::Abort::0::steer: surface layer: no u* !!!'\nexit 6\n")
        rows, text = self.go()
        self.assertEqual(text_of(self.dir, "order.txt").split("\n")[:-1],
                         ["%s %s" % (n, sub) for n in self.NAMES for sub in ("p0", "p1", "fast")]
                         + ["%s patch" % n for n in self.NAMES])
        with open(os.path.join(self.dir, "seen.csv"), newline="") as f:     # the table when the first solve started
            seen = list(csv.DictReader(f))
        self.assertEqual([(r["valid_utc"], r["verdict"], r["wind"], r["steer_10m"], r["fast_10m"]) for r in seen],
                         [("2024-02-27 %d:00" % h, "pending", "mass_consistent", "7.5", "7.5") for h in (21, 22, 23)])
        self.assertEqual([(r["valid_utc"], r["verdict"], r["iterations"], r["wind"]) for r in rows],
                         [("2024-02-27 21:00", "steady", 12, "solve"),
                          ("2024-02-27 22:00", "not steady", 1800, "mass_consistent"),
                          ("2024-02-27 23:00", "aborted", "", "mass_consistent")])
        self.assertEqual(self.compared, [(a, "fast"), (b, "fast"), (c, "fast"), (a, "patch")])
        self.assertEqual([(r["steer_10m"], r["fast_10m"]) for r in rows], [(6.25, 7.5), (7.5, 7.5), (7.5, 7.5)])
        self.assertEqual((rows[0]["hrrr_10m"], rows[0]["bias"], rows[0]["rms"], rows[0]["note"]), (5.0, 1.25, 1.5, ""))
        self.assertRegex(rows[1]["note"], r"^stalled, residual 1\.0e-03 against 1\.0e-03 600 iterations earlier$")
        self.assertIn("amrex::Abort::0::steer: surface layer: no u*", rows[2]["note"])
        for n in self.NAMES:
            self.assertEqual(self.calls(n), ["p0", "p1", "fast", "patch"])
        lines = text.strip().split("\n")
        self.assertEqual(lines[0], "the mass-consistent wind of every hour")
        pending = [lines.index("2024-02-27 %d:00 UTC: solve pending; 10 m wind 7.50 m/s (HRRR 5.00), mass-consistent" % h)
                   for h in (21, 22, 23)]
        self.assertLess(max(pending), lines.index("the steady solve of every hour"))
        self.assertIn("2024-02-27 21:00 UTC: steady after 12 iterations; 10 m wind 6.25 m/s (HRRR 5.00)", lines)
        self.assertTrue(any(ln.startswith("2024-02-27 22:00 UTC: not steady after 1800 iterations; 10 m wind 7.50 m/s "
                                          "(HRRR 5.00), mass-consistent; stalled") for ln in lines), text)
        with open(os.path.join(self.dir, "hours.csv"), newline="") as f:
            table = list(csv.DictReader(f))
        self.assertEqual(list(table[0]), list(hrrr_hours.COLUMNS))
        self.assertEqual([(r["verdict"], r["iterations"], r["wind"], r["steer_10m"]) for r in table],
                         [("steady", "12", "solve", "6.25"), ("not steady", "1800", "mass_consistent", "7.5"),
                          ("aborted", "", "mass_consistent", "7.5")])
        self.assertEqual(hrrr_hours.summary(rows, 3), "3 of 3 hours run: 1 steady, 0 steady with care, 1 not steady, 1 aborted, 0 with the "
                         "solve pending; wind from the solve in 1, mass-consistent in 2, none in 0")

    def test_a_patch_whose_wind_has_stopped_moving(self):
        """A stopped patch in which 1 % of the columns still move is steady with care and gives the hour's wind; with
        more, it is not steady and the hour keeps the mass-consistent wind. Both rows say how many."""
        a, b, c = self.NAMES
        self.stalled(b, 4)
        self.stalled(c, 5)
        rows, text = self.go()
        self.assertEqual([(r["verdict"], r["iterations"], r["wind"], r["steer_10m"], r["moving"]) for r in rows],
                         [("steady", 12, "solve", 6.25, ""), ("steady with care", 1800, "solve", 6.25, 1.0),
                          ("not steady", 1800, "mass_consistent", 7.5, 1.25)])
        self.assertEqual(self.compared[3:], [(a, "patch"), (b, "patch")])
        for row, count in ((rows[1], 4), (rows[2], 5)):
            self.assertRegex(row["note"], r"^stalled, residual 1\.0e-03 against 1\.0e-03 600 iterations earlier; %d of "
                             r"400 columns changed by more than 0\.25 m/s over iterations 1400, 1600 and 1800 \(0 by more "
                             r"than 0\.5, 0 by more than 1\); largest change 0\.30 m/s, 27 m above ground$" % count)
        self.assertIn("2024-02-27 22:00 UTC: steady with care after 1800 iterations; 10 m wind 6.25 m/s (HRRR 5.00); "
                      "stalled", text)
        self.assertEqual(hrrr_hours.summary(rows, 3), "3 of 3 hours run: 1 steady, 1 steady with care, 1 not steady, 0 "
                         "aborted, 0 with the solve pending; wind from the solve in 2, mass-consistent in 1, none in 0")
        with open(os.path.join(self.dir, "hours.csv"), newline="") as f:
            self.assertEqual([r["moving"] for r in csv.DictReader(f)], ["", "1.0", "1.25"])
        self.assertTrue(os.path.exists(os.path.join(self.dir, b, "patch.done")))
        self.assertFalse(os.path.exists(os.path.join(self.dir, c, "patch.done")))
        for n in self.NAMES:
            self.calls(n)
        # --retry: the hour whose patch was stopped and still moved is run again; the one kept with care is not
        rows = self.go(retry=True)[0]
        self.assertEqual([self.calls(n) for n in self.NAMES], [[], [], ["fast", "patch"]])
        self.assertEqual(rows[1]["verdict"], "steady with care")

    def test_a_patch_kept_with_care_that_could_not_be_compared(self):
        """Its row keeps the mass-consistent wind, and --retry gives the hour a new row."""
        a = self.NAMES[0]
        self.stalled(a, 0)
        seen = []

        def compare(case, info, sub="patch"):
            seen.append((os.path.basename(case), sub))
            if seen.count((a, "patch")) == 1 and seen[-1] == (a, "patch"):
                raise ValueError("no such level")
            return dict(steer_10m=6.25 if sub == "patch" else 7.5, hrrr_10m=5.0, bias=1.25, rms=1.5)

        with mock.patch.object(hrrr_case, "compare", compare):
            row = self.go()[0][0]
            self.assertEqual((row["verdict"], row["wind"], row["moving"]), ("steady with care", "mass_consistent", 0.0))
            self.assertIn("ValueError: no such level", row["note"])
            self.calls(a)
            row = self.go(retry=True)[0][0]
        self.assertEqual(self.calls(a), ["fast"])                # the patch is present: compared again, not run again
        self.assertEqual((row["verdict"], row["wind"], row["moving"]), ("steady with care", "solve", 0.0))

    def test_an_hour_run_before_the_outcome_was_kept(self):
        """Its patch is present and has no outcome file: the row comes from the last verdict of STEER's log."""
        a = self.NAMES[0]
        self.go()
        for name in ("verdict.json", os.path.join("patch", "outcome.json")):
            os.remove(os.path.join(self.dir, a, name))
        self.calls(a)
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["iterations"], row["wind"], row["moving"]), ("steady", 12, "solve", ""))
        self.assertNotIn("patch", self.calls(a))

    def test_a_row_kept_from_before_the_moving_column(self):
        """--table and a later --run take it as it is; its place in the table is empty."""
        a = self.NAMES[0]
        self.go()
        path = os.path.join(self.dir, a, "verdict.json")
        with open(path) as f:
            kept = json.load(f)
        del kept["moving"]
        with open(path, "w") as f:
            json.dump(kept, f)
        rows = hrrr_hours.table(self.dir)
        self.assertNotIn("moving", rows[0])
        with open(os.path.join(self.dir, "hours.csv"), newline="") as f:
            self.assertEqual([(r["verdict"], r["moving"]) for r in csv.DictReader(f)][0], ("steady", ""))
        self.calls(a)
        self.assertEqual(self.go()[0][0]["verdict"], "steady")
        self.assertEqual(self.calls(a), [])

    def test_the_last_iteration_reached(self):
        a = self.NAMES[0]
        self.say(a, "patch", "echo 'steer: not steady after 4000 iterations (4000 over the run)'\n")
        self.say(a, "fast", "echo '  10 Poisson iterations (gmres_mlmg, reltol 1.000e-10), divergence 8.942174001e+00 "
                            "before, 4.295631026e-02 after'\n")
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["iterations"], row["wind"], row["note"]),
                         ("not steady", 4000, "mass_consistent", "mass-consistent wind: divergence 8.9e+00 before, "
                          "4.3e-02 after; steady.max_iterations reached"))
        self.assertEqual(self.calls(a), ["p0", "p1", "fast", "patch"])

    def test_a_patch_without_a_verdict(self):
        a = self.NAMES[0]
        self.say(a, "patch", "echo 'steer: done'\n")
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["wind"]), ("aborted", "mass_consistent"))
        self.assertIn("no steady verdict", row["note"])

    def test_a_failed_parent_leaves_no_wind_and_the_next_hour_is_run(self):
        a, b, _ = self.NAMES
        self.say(a, "p1", "echo 'amrex::Abort::0::bc.nest_parent !!!'\nexit 6\n")
        rows = self.go()[0]
        self.assertEqual([(r["verdict"], r["wind"], r["steer_10m"]) for r in rows[:2]],
                         [("aborted", "none", ""), ("steady", "solve", 6.25)])
        self.assertIn("p1 failed", rows[0]["note"])
        self.assertEqual(self.calls(a), ["p0", "p1"])            # no mass-consistent run and no solve without the parent
        self.assertEqual(self.calls(b), ["p0", "p1", "fast", "patch"])
        self.assertEqual(self.compared[0], (b, "fast"))
        self.assertIn("no wind", hrrr_hours.line(rows[0]))
        self.assertIn("none in 1", hrrr_hours.summary(rows, 3))

    def test_a_failed_mass_consistent_run(self):
        """Its hour has no wind unless the patch becomes steady."""
        a, b, _ = self.NAMES
        self.say(a, "patch", "echo 'steer: not steady after 9 iterations'\n")
        for n in (a, b):
            self.say(n, "fast", "echo 'amrex::Abort::0::terrain.file !!!'\nexit 6\n")
        rows = self.go()[0]
        self.assertEqual((rows[0]["verdict"], rows[0]["iterations"], rows[0]["wind"], rows[0]["steer_10m"]),
                         ("not steady", 9, "none", ""))
        self.assertRegex(rows[0]["note"], r"^fast failed: amrex::Abort::0::terrain.file.*; steady.max_iterations reached$")
        self.assertEqual((rows[1]["verdict"], rows[1]["wind"], rows[1]["steer_10m"], rows[1]["fast_10m"]),
                         ("steady", "solve", 6.25, ""))

    def test_what_is_run_again(self):
        a, b, c = self.NAMES
        self.stalled(b)
        self.say(c, "patch", "echo 'steer: not steady after 4000 iterations'\n")
        first = self.go()[0]
        for n in self.NAMES:
            self.calls(n)
        rows, text = self.go()                                   # nothing has changed: nothing is run
        self.assertEqual([self.calls(n) for n in self.NAMES], [[], [], []])
        self.assertEqual(rows, first)
        self.assertEqual(text.count("(present)"), 3)
        self.assertNotIn("the steady solve of every hour", text)
        self.say(b, "patch", "echo 'steer: steady after 300 iterations'\n")
        rows = self.go(retry=True)[0]                            # the stopped hour alone, from its first wind
        self.assertEqual([self.calls(n) for n in self.NAMES], [[], ["fast", "patch"], []])
        self.assertEqual([(r["verdict"], r["wind"]) for r in rows],
                         [("steady", "solve"), ("steady", "solve"), ("not steady", "mass_consistent")])
        with open(os.path.join(self.dir, c, "patch", "inputs"), "a") as f:
            f.write("steady.max_iterations = 8000\n")
        self.say(c, "patch", "echo 'steer: steady after 5200 iterations'\n")
        rows = self.go()[0]                                      # an edited deck: its hour alone
        self.assertEqual([self.calls(n) for n in self.NAMES], [[], [], ["fast", "patch"]])
        self.assertEqual((rows[2]["verdict"], rows[2]["iterations"], rows[2]["wind"]), ("steady", 5200, "solve"))
        with open(os.path.join(self.dir, a, "fast", "inputs"), "a") as f:
            f.write("bc.rayleigh_dampcoef = 0.3\n")
        self.go()                                                # the mass-consistent deck counts too
        self.assertEqual(self.calls(a), ["fast"])                # ... and the solve of that hour is present
        self.assertEqual(self.compared[-1], (a, "patch"))
        with open(os.path.join(self.dir, b, "patch", "terrain.xyz"), "a") as f:
            f.write("0. 0. 1.\n")
        self.go()                                                # and the terrain
        self.assertEqual([self.calls(n) for n in self.NAMES], [[], ["fast", "patch"], []])

    def test_a_run_stopped_between_the_stages(self):
        """Every hour has its first wind; the run that follows only solves."""
        with mock.patch.object(hrrr_hours, "solved_wind", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.go()
        rows = hrrr_hours.table(self.dir)
        self.assertEqual([(r["verdict"], r["wind"], r["steer_10m"]) for r in rows], [("pending", "mass_consistent", 7.5)] * 3)
        self.assertIn("3 with the solve pending", hrrr_hours.summary(rows, 3))
        for n in self.NAMES:
            self.calls(n)
        rows, text = self.go()
        self.assertEqual([self.calls(n) for n in self.NAMES], [["patch"]] * 3)
        self.assertEqual(text.count("(present)"), 3)
        self.assertEqual([(r["verdict"], r["wind"], r["steer_10m"], r["fast_10m"]) for r in rows],
                         [("steady", "solve", 6.25, 7.5)] * 3)

    def test_a_parent_that_fails_when_run_again(self):
        """The parent of an earlier run is not used: after p0 fails, p1 is no longer marked as done."""
        a = self.NAMES[0]
        self.go()
        self.calls(a)
        os.makedirs(os.path.join(self.dir, a, "fast", "plt00000"))      # the first wind of the run before
        with open(os.path.join(self.dir, a, "p0", "inputs"), "a") as f:
            f.write("bc.surface_z0 = 0.2\n")
        self.say(a, "p0", "echo 'amrex::Abort::0::bc.surface_z0 !!!'\nexit 6\n")
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["wind"]), ("aborted", "none"))
        self.assertEqual(self.calls(a), ["p0"])
        self.assertEqual([os.path.exists(os.path.join(self.dir, a, n + ".done")) for n in ("p0", "p1", "patch")],
                         [False, False, False])
        self.assertFalse(os.path.exists(os.path.join(self.dir, a, "fast", "plt00000")))

    def test_an_error_in_a_solve_that_is_not_a_refusal(self):
        """The force file of the first hour cannot be written: the hour keeps its first wind, the others are solved."""
        a, b, _ = self.NAMES
        with open(os.path.join(self.dir, a, "case.json"), "w") as f:
            json.dump(dict(pressure_gradient=True, valid=a), f)

        def force(case, info):
            raise ValueError("operands could not be broadcast together")

        with mock.patch.object(hrrr_case, "write_force", force):
            rows = self.go()[0]
        self.assertEqual([(r["verdict"], r["wind"]) for r in rows],
                         [("aborted", "mass_consistent"), ("steady", "solve"), ("steady", "solve")])
        self.assertEqual(rows[0]["note"], "ValueError: operands could not be broadcast together")
        self.assertEqual(self.calls(a), ["p0", "p1", "fast", "heights"])

    def test_errors_that_are_not_refusals(self):
        """Whatever fails in an hour goes to its row, and the other hours are run: a parent that cannot be filled, and
        comparisons that cannot be made (of a steady patch: the row keeps the mass-consistent wind)."""
        a, b, c = self.NAMES

        def fill(case, info):
            if os.path.basename(case) == a:
                raise ValueError("cannot reshape array of size 7")

        def compare(case, info, sub="patch"):
            if (os.path.basename(case), sub) in ((b, "patch"), (c, "fast")):
                raise FileNotFoundError("Level_0/Cell_H")
            return dict(steer_10m=6.25 if sub == "patch" else 7.5, hrrr_10m=5.0, bias=1.25, rms=1.5)

        with mock.patch.object(hrrr, "fill_parent", fill), mock.patch.object(hrrr_case, "compare", compare):
            rows = self.go()[0]
        self.assertEqual([(r["verdict"], r["wind"], r["steer_10m"], r["fast_10m"]) for r in rows],
                         [("aborted", "none", "", ""), ("steady", "mass_consistent", 7.5, 7.5), ("steady", "solve", 6.25, "")])
        self.assertEqual([r["note"] for r in rows], ["ValueError: cannot reshape array of size 7"] + ["FileNotFoundError: Level_0/Cell_H"] * 2)
        self.assertEqual(self.calls(a), ["p0"])

    def test_an_hour_that_another_process_runs(self):
        """It gets no row, and the sequence stops there."""
        import fcntl
        a, b, _ = self.NAMES
        with open(os.path.join(self.dir, b, "run.lock"), "w") as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            with self.assertRaisesRegex(CaseError, "20240227_22 is being run already"):
                self.go()
        self.assertTrue(os.path.exists(os.path.join(self.dir, a, "verdict.json")))
        self.assertFalse(os.path.exists(os.path.join(self.dir, b, "verdict.json")))
        self.assertEqual(self.calls(b), [])

    def test_a_damaged_row(self):
        """A row that cannot be read is no row: its hour is looked at again, and --table leaves it out."""
        a, b, c = self.NAMES
        first = self.go()[0]
        for name, text in ((a, '{\n "valid_utc": "2024-02'), (b, '{"verdict": "steady"}'), (c, "[1, 2]")):
            with open(os.path.join(self.dir, name, "verdict.json"), "w") as f:
                f.write(text)
        self.assertEqual(hrrr_hours.table(self.dir), [])
        del self.compared[:]
        rows, text = self.go()
        self.assertEqual([{k: v for k, v in r.items() if k != "seconds"} for r in rows],
                         [{k: v for k, v in r.items() if k != "seconds"} for r in first])
        self.assertEqual(len(self.compared), 6)                  # each hour's two winds
        self.assertNotIn("(present)", text)
        self.assertEqual(hrrr_hours.table(self.dir), rows)

    def test_a_row_is_written_whole(self):
        path = os.path.join(self.dir, "row.json")
        hrrr_hours.write_json(path, dict(verdict="steady"))
        with mock.patch.object(json, "dump", side_effect=KeyboardInterrupt), self.assertRaises(KeyboardInterrupt):
            hrrr_hours.write_json(path, dict(verdict="aborted"))
        self.assertEqual(json.loads(text_of(path)), dict(verdict="steady"))

    def test_retry_of_a_failed_mass_consistent_run(self):
        a = self.NAMES[0]
        self.say(a, "patch", "echo 'steer: not steady after 9 iterations'\n")
        self.say(a, "fast", "exit 3\n")
        self.assertEqual(self.go()[0][0]["wind"], "none")
        os.remove(os.path.join(self.dir, a, "fast", "say.sh"))
        self.calls(a)
        self.assertEqual(self.go()[0][0]["wind"], "none")       # without --retry the row is kept
        self.assertEqual(self.calls(a), [])
        row = self.go(retry=True)[0][0]
        self.assertEqual((row["verdict"], row["wind"], row["steer_10m"]), ("not steady", "mass_consistent", 7.5))
        self.assertEqual(self.calls(a), ["fast"])

    def test_an_hour_finished_from_its_own_folder(self):
        """make_hrrr_case.py --case HOUR --run after a failed parent: the sequence sees the steps that are now done."""
        a = self.NAMES[0]
        self.say(a, "p1", "exit 6\n")
        self.assertEqual(self.go()[0][0]["wind"], "none")
        os.remove(os.path.join(self.dir, a, "p1", "say.sh"))
        T.quiet(hrrr_case.run, os.path.join(self.dir, a), dict(pressure_gradient=False),
                types.SimpleNamespace(ranks=3, steer="/x/steer"))
        rows, text = self.go()
        self.assertEqual((rows[0]["verdict"], rows[0]["wind"]), ("steady", "solve"))
        self.assertEqual(text.count("(present)"), 2)

    def test_files_of_an_earlier_run_of_the_hour(self):
        """They are deleted before the hour is run again."""
        a = self.NAMES[0]
        self.stalled(a)
        self.go()
        case = os.path.join(self.dir, a)
        os.makedirs(os.path.join(case, "fast", "plt00000"))
        for name in ("compare_fast.txt", "compare.txt"):
            open(os.path.join(case, name), "w").close()
        self.say(a, "patch", "echo 'steer: steady after 300 iterations'\n")
        self.assertEqual(self.go(retry=True)[0][0]["wind"], "solve")
        self.assertEqual([os.path.exists(os.path.join(case, n)) for n in ("fast/plt00000", "compare_fast.txt",
                                                                          "compare.txt")], [False, False, False])

    def test_a_stalled_patch_whose_launcher_exits_with_0(self):
        a = self.NAMES[0]
        self.stalled(a)
        self.say(a, "patch", "trap 'exit 0' TERM\ncat rows.txt\nsleep 20 &\nwait\n")
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["iterations"], row["wind"]), ("not steady", 1800, "mass_consistent"))
        self.assertFalse(os.path.exists(os.path.join(self.dir, a, "patch.done")))

    def test_a_patch_that_diverged(self):
        """STEER ends such a run with status 0: the hour is aborted, its patch is not marked as done, --retry runs it."""
        a = self.NAMES[0]
        self.say(a, "patch", "echo 'steer: diverged after 57 iterations (57 over the run)'\n")
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["iterations"], row["wind"]), ("aborted", "", "mass_consistent"))
        self.assertIn("the patch diverged after 57 iterations", row["note"])
        self.assertFalse(os.path.exists(os.path.join(self.dir, a, "patch.done")))
        self.calls(a)
        self.say(a, "patch", "echo 'steer: steady after 300 iterations'\n")
        row = self.go(retry=True)[0][0]
        self.assertEqual((row["verdict"], row["iterations"], row["wind"]), ("steady", 300, "solve"))
        self.assertEqual(self.calls(a), ["fast", "patch"])

    def test_the_last_verdict_of_a_log(self):
        a = self.NAMES[0]
        self.say(a, "patch", "echo 'steer: steady after 3 iterations'\necho 'steer: not steady after 4000 iterations'\n")
        row = self.go()[0][0]
        self.assertEqual((row["verdict"], row["iterations"]), ("not steady", 4000))

    def test_retry_of_a_steady_patch_that_was_not_compared(self):
        """A comparison that failed from outside (a full disk): --retry makes it again, without a second solve."""
        a = self.NAMES[0]
        good, failed = hrrr_case.compare, []

        def compare(case, info, sub="patch"):
            if (os.path.basename(case), sub) == (a, "patch") and not failed:
                failed.append(1)
                raise OSError("No space left on device")
            return good(case, info, sub)

        with mock.patch.object(hrrr_case, "compare", compare):
            row = self.go()[0][0]
            self.assertEqual((row["verdict"], row["wind"], row["note"]),
                             ("steady", "mass_consistent", "OSError: No space left on device"))
            self.calls(a)
            self.assertEqual(self.go()[0][0]["wind"], "mass_consistent")     # without --retry the row is kept
            self.assertEqual(self.calls(a), [])
            row = self.go(retry=True)[0][0]
        self.assertEqual((row["verdict"], row["iterations"], row["wind"], row["steer_10m"], row["note"]),
                         ("steady", 12, "solve", 6.25, ""))
        self.assertEqual(self.calls(a), ["fast"])

    def table_now(self):
        with open(os.path.join(self.dir, "hours.csv"), newline="") as f:
            return [(r["valid_utc"][-5:], r["verdict"], r["wind"]) for r in csv.DictReader(f)]

    def test_an_hour_another_process_runs_keeps_its_files(self):
        """The hour is found busy before anything of it is deleted, and the table keeps every row."""
        import fcntl
        a, b, _ = self.NAMES
        self.go()
        os.makedirs(os.path.join(self.dir, b, "fast", "plt00000"))
        open(os.path.join(self.dir, b, "compare.txt"), "w").close()
        with open(os.path.join(self.dir, b, "patch", "inputs"), "a") as f:
            f.write("steady.max_iterations = 8000\n")
        with open(os.path.join(self.dir, b, "run.lock"), "w") as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            with self.assertRaisesRegex(CaseError, "20240227_22 is being run already"):
                self.go()
        self.assertEqual([os.path.exists(os.path.join(self.dir, b, n)) for n in ("verdict.json", "compare.txt",
                                                                                 "fast/plt00000")], [True] * 3)
        self.assertEqual(self.table_now(), [("%d:00" % h, "steady", "solve") for h in (21, 22, 23)])

    def test_an_hour_that_another_process_takes_between_the_stages(self):
        """The solve of that hour is not started; it keeps its first wind and the solve stays pending."""
        import fcntl
        a, b, c = self.NAMES
        first, held = hrrr_hours.first_wind, []

        def first_wind(case, *args):
            row = first(case, *args)
            if os.path.basename(case) == c:
                held.append(open(os.path.join(self.dir, b, "run.lock"), "w"))
                fcntl.flock(held[0], fcntl.LOCK_EX)
            return row

        try:
            with mock.patch.object(hrrr_hours, "first_wind", first_wind), \
                    self.assertRaisesRegex(CaseError, "20240227_22 is being run already"):
                self.go()
        finally:
            held[0].close()
        self.assertEqual(self.table_now(), [("21:00", "steady", "solve"), ("22:00", "pending", "mass_consistent"),
                                            ("23:00", "pending", "mass_consistent")])
        self.assertEqual(self.calls(b), ["p0", "p1", "fast"])

    def test_a_run_stopped_in_an_hour_that_is_run_again(self):
        """The table keeps the rows of the other hours; the hour that was being run again has no row, here or in its
        folder."""
        a, b, c = self.NAMES
        self.go()
        with open(os.path.join(self.dir, b, "patch", "inputs"), "a") as f:
            f.write("steady.max_iterations = 8000\n")
        with mock.patch.object(hrrr_case, "fast", side_effect=KeyboardInterrupt), self.assertRaises(KeyboardInterrupt):
            self.go()
        self.assertEqual(self.table_now(), [("21:00", "steady", "solve"), ("23:00", "steady", "solve")])
        self.assertFalse(os.path.exists(os.path.join(self.dir, b, "verdict.json")))
        self.assertEqual([r["valid_utc"][-5:] for r in hrrr_hours.table(self.dir)], ["21:00", "23:00"])
        self.assertEqual([r[0] for r in self.go()[0] and self.table_now()], ["21:00", "22:00", "23:00"])

    def test_the_table_is_written_whole(self):
        self.go()
        before = text_of(self.dir, "hours.csv")
        with mock.patch.object(csv.DictWriter, "writerows", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            hrrr_hours.write_table(self.dir, [])
        self.assertEqual(text_of(self.dir, "hours.csv"), before)

    def test_a_solve_that_was_stopped(self):
        """The next run goes on with the solve: the first wind of the hour is not made again, though the force step
        has finished since."""
        a = self.NAMES[0]
        with open(os.path.join(self.dir, a, "case.json"), "w") as f:
            json.dump(dict(pressure_gradient=True, valid=a), f)
        solve = hrrr_case.solve

        def stopped(folder, *args, **kw):
            if folder.endswith(os.path.join(a, "patch")):
                raise KeyboardInterrupt
            return solve(folder, *args, **kw)

        with mock.patch.object(hrrr_case, "write_force", lambda *args: None):
            with mock.patch.object(hrrr_case, "solve", stopped), self.assertRaises(KeyboardInterrupt):
                self.go()
            self.assertEqual(self.calls(a), ["p0", "p1", "fast", "heights"])
            self.assertTrue(os.path.exists(os.path.join(self.dir, a, "force.done")))
            rows, text = self.go()
        self.assertEqual(self.calls(a), ["patch"])
        self.assertEqual((rows[0]["verdict"], rows[0]["wind"]), ("steady", "solve"))

    def test_an_hour_folder_that_is_not_whole(self):
        """Refused before any hour is run."""
        a, b, c = self.NAMES
        os.remove(os.path.join(self.dir, b, "fast", "inputs"))
        with self.assertRaisesRegex(CaseError, r"^--run: .*20240227_22 is not whole \(FileNotFoundError.*fast/inputs"):
            self.go()
        self.assertEqual(self.calls(a), [])
        with open(os.path.join(self.dir, b, "fast", "inputs"), "w") as f, \
                open(os.path.join(self.dir, c, "case.json"), "w") as g:
            g.write('{"pressure_gra')
        with self.assertRaisesRegex(CaseError, r"^--run: .*20240227_23/case.json is damaged"):
            self.go()
        self.assertEqual(self.calls(a), [])

    def test_no_launcher(self):
        """Every hour is aborted with the reason, and the tool's signal handlers are as before."""
        import signal
        import subprocess
        before = signal.getsignal(signal.SIGTERM)
        with mock.patch.object(subprocess, "Popen", side_effect=FileNotFoundError("mpiexec")):
            rows = self.go()[0]
        self.assertEqual([(r["verdict"], r["wind"], r["note"]) for r in rows],
                         [("aborted", "none", "FileNotFoundError: mpiexec")] * 3)
        self.assertIs(signal.getsignal(signal.SIGTERM), before)

    def test_one_run_at_a_time(self):
        import fcntl
        with open(os.path.join(self.dir, "hours.lock"), "w") as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            with self.assertRaisesRegex(CaseError, "is being run already"):
                self.go()
        self.assertEqual(self.calls(self.NAMES[0]), [])

    def test_the_command_and_its_table(self):
        """The exit status is 1 while an hour has no wind; --table prints the rows of the hours run so far."""
        a = self.NAMES[0]
        steer = os.path.join(self.dir, "bin", "mpiexec")         # any program that exists
        status, text = T.quiet(make_hrrr_hours.main, ["--case", self.dir, "--table"])
        self.assertEqual(status, 1)
        self.assertIn("0 of 3 hours run", text)
        self.say(a, "p0", "exit 3\n")
        status, text = T.quiet(make_hrrr_hours.main, ["--case", self.dir, "--run", "--steer", steer, "--ranks", "3"])
        self.assertEqual(status, 1)
        self.assertIn("3 of 3 hours run: 2 steady, 0 steady with care, 0 not steady, 1 aborted, 0 with the solve pending", text)
        os.remove(os.path.join(self.dir, a, "p0", "say.sh"))
        status, text = T.quiet(make_hrrr_hours.main, ["--case", self.dir, "--run", "--retry", "--steer", steer])
        self.assertEqual(status, 0)
        self.assertEqual(self.calls(self.NAMES[1]), ["p0", "p1", "fast", "patch"])     # once: --retry left it alone
        os.remove(os.path.join(self.dir, "hours.csv"))
        status, text = T.quiet(make_hrrr_hours.main, ["--case", self.dir, "--table"])
        self.assertEqual(status, 0)
        with open(os.path.join(self.dir, "hours.csv"), newline="") as f:
            self.assertEqual([r["verdict"] for r in csv.DictReader(f)], ["steady"] * 3)
        self.assertEqual(text.count("UTC: steady after 12 iterations; 10 m wind 6.25 m/s (HRRR 5.00)\n"), 3)
        self.assertIn("table: " + os.path.join(self.dir, "hours.csv"), text)


class CompareTests(T.Folder):
    """The comparison of the mass-consistent wind: its own plotfile and its own file, and the numbers of the table."""

    def test_the_numbers_and_the_folder(self):
        npz = os.path.join(self.dir, "hrrr.npz")
        np.savez(npz, **T.cut_out(nat_u=T.LOG_LAW(T.HEIGHTS)[:, None, None] + 0 * T.cut_out()["nat_u"],
                                  sfc_u10=np.full(T.cut_out()["lat"].shape, 5.0)))
        T.write_plotfile(os.path.join(self.dir, "fast", "plt00000"), factor=4 / 3)
        T.write_plotfile(os.path.join(self.dir, "patch", "plt00030"), factor=1.0)
        for sub, log in (("fast", "steer: nest faces: every nest face's outward velocity changed by 2.5e-01 m/s\n"),
                         ("patch", "steer: not steady after 30 iterations\n")):
            with open(os.path.join(self.dir, sub, "log.txt"), "w") as f:
                f.write(log)
        info = dict(lat=LAT, lon=LON, top=457.0, valid="2024-02-27 21:00")
        got, text = T.quiet(hrrr_case.compare, self.dir, info, "fast")
        self.assertIn("STEER fast against HRRR, valid 2024-02-27 21:00 UTC: the mass-consistent wind, no solve", text)
        self.assertIn("p1 none, fast +0.25", text)
        self.assertEqual({k: round(v, 2) for k, v in got.items()}, dict(steer_10m=6.67, hrrr_10m=5.0, bias=1.67, rms=1.67))
        self.assertEqual(text_of(self.dir, "compare_fast.txt"), text)
        self.assertFalse(os.path.exists(os.path.join(self.dir, "compare.txt")))
        got, text = T.quiet(hrrr_case.compare, self.dir, info)
        self.assertIn("STEER patch against HRRR, valid 2024-02-27 21:00 UTC: not steady after 30 iterations", text)
        self.assertEqual({k: round(v, 2) for k, v in got.items()}, dict(steer_10m=5.0, hrrr_10m=5.0, bias=0.0, rms=0.0))


if __name__ == "__main__":
    unittest.main()
