#!/usr/bin/env python3
"""The one-line mutants of the HRRR case tool (tools/steer_case/hrrr.py and hrrr_case.py), each run against
tools/test_hrrr_case.py in a scratch copy of tools/ (the runner is gryning_mutants.py's). Every mutant must make a test
fail.

    python3 tools/hrrr_case_mutants.py [H1 C2 ...]
"""
import sys

import gryning_mutants

H, C = "hrrr.py", "hrrr_case.py"
M = [
 ("H1", H, "the grid's turning the wrong way", "e = gx * np.cos(self._a) + gy * np.sin(self._a)", "e = gx * np.cos(self._a) - gy * np.sin(self._a)"),
 ("H2", H, "no turning from earth to UTM", "return e * np.cos(self._c) - n * np.sin(self._c), e * np.sin(self._c) + n * np.cos(self._c)", "return e, n"),
 ("H3", H, "HRRR's central meridian", "(lon + 97.5)", "(lon + 95.0)"),
 ("H4", H, "HRRR's own height field", "self.h, self.ground = h,", 'self.h, self.ground = f("nat_gh") - s("sfc_orog"),'),
 ("H5", H, "the sign of w", "w = -f(", "w = f("),
 ("H6", H, "w with the dry temperature", "RD * T * (1 + 0.61 * q) / (p * G)", "RD * T / (p * G)"),
 ("H7", H, "theta without the vapour", "KAPPA * (1 + 0.61 * q)\n", "KAPPA\n"),
 ("H8", H, "w not falling to the ground", "a[0, c] * self.hg[below] / h[0, c]", "a[0, c]"),
 ("H9", H, "no log law below the first level", 'if name in ("u", "v"):', 'if name in ():'),
 ("H10", H, "no floor on the turbulence", 'np.maximum(f("nat_tke"), 1e-4)', 'f("nat_tke")'),
 ("H11", H, "the latent flux left out", '+ 0.61 * thv2 * s("slhtf")', '+ 0.0 * thv2 * s("slhtf")'),
 ("H12", H, "the pressure force's sign", "fi[:, j, i] = -(", "fi[:, j, i] = ("),
 ("H13", H, "the force along terrain, not at constant altitude", "v = np.interp(z, g, l)", "v = l.copy()"),
 ("H14", H, "no continuation below a neighbour's ground", "lo = z < g[0]", "lo = z < -1e9"),
 ("H15", H, "a one-sided cell in the force", "/ ((ib - ia) * dx)", "/ (2.5 * dx)"),
 ("H16", H, "x and y swapped in the table's lookup", "np.column_stack([x2.ravel(), y2.ravel()])", "np.column_stack([y2.ravel(), x2.ravel()])"),
 ("H17", H, "the level below, not the interpolation", "return (1 - t) * g[", "t = 0 * t\n        return (1 - t) * g["),
 ("H18", H, "the parent filled one cell to the side", "= \\\n                g[k0:k1 + 1, j0:j1 + 1, i0:i1 + 1]", "= \\\n                np.roll(g, 1, 2)[k0:k1 + 1, j0:j1 + 1, i0:i1 + 1]"),
 ("H19", H, "u at the cell centres", '("u", xn, yc,', '("u", xn + 0.5 * (xn[1] - xn[0]), yc,'),
 ("H20", H, "heights above sea level in the parent", "agl = zn - zn[:1]", "agl = zn - zn.min()"),
 ("H22", H, "single precision read as double", '"<f4" if "(4 3 2 1)" in line', '"<f8" if "(4 3 2 1)" in line'),
 ("H23", H, "the cut-out shifted by one point", "slice(j - n, j + n + 1), slice(i - n, i + n + 1)", "slice(j - n, j + n + 1), slice(i - n + 1, i + n + 2)"),
 ("H24", H, "the grid's edge not checked", "if min(j - n, i - n) < 0 or j + n >= lat.shape[0] or i + n >= lat.shape[1]:", "if False:"),
 ("H25", H, "the sensible flux as temperature, not theta", "* (1e5 / ps) ** KAPPA * (1 + 0.61 * q2) +", "* (1 + 0.61 * q2) +"),
 ("H26", H, "mean theta by height above ground", "z - self.ground[c], self.hg", "z - lowest, self.hg"),
 ("H27", H, "levels without the layer mean", "0.5 * (tv[1:] + tv[:-1])", "0.6 * (tv[1:] + tv[:-1])"),
 ("H28", H, "a damaged cut-out not caught", "(OSError, ValueError, zipfile.BadZipFile)", "(MemoryError,)"),
 ("C1", C, "the layers stop at the relief plus 2000 m", "max(3000.0, 1.5 * deep)", "max(2000.0, 1.5 * deep)"),
 ("C2", C, "the damping from half the top", "max(0.7 * top, zi_max)", "max(0.5 * top, zi_max)"),
 ("C3", C, "the parent of the patch", '"bc.nest_parent=../p1/chk00000", "bc.nest_ratio=4"', '"bc.nest_parent=../p0/chk00000", "bc.nest_ratio=4"'),
 ("C4", C, "the cycle after the hour", "cycle = valid - dt.", "cycle = valid + dt."),
 ("C5", C, "no night warning", "    if qm < 0:", "    if False:"),
 ("C6", C, "cloud at every height counts", "low = hr.h[:, m] < 3000.0", "low = hr.h[:, m] < 30000.0"),
 ("C7", C, "the force's option ignored", "    if a.pressure_gradient:", "    if False:"),
 ("C8", C, "the cut-out's reach not checked", "> -30000.0", "> 1.0e9"),
 ("C9", C, "an existing case overwritten", 'if os.path.exists(os.path.join(out, "case.json")):', "if False:"),
 ("C10", C, "minutes ignored", "    if valid.minute:", "    if False:"),
 ("C11", C, "the force's value at the ground", "np.maximum(h3, 200.0)", "np.maximum(h3, 0.0)"),
 ("C12", C, "F_y first", "[fx.ravel(), fy.ravel()]", "[fy.ravel(), fx.ravel()]"),
 ("C13", C, "the first centre a full layer up", "return z - z[0] + (z[1] - z[0]) / (1 + STRETCH)", "return z - z[0] + (z[1] - z[0]) / (STRETCH)"),
 ("C14", C, "a converged run stopped as stalled", " and R[-1][2] > 1e-4 and", " and"),
 ("C15", C, "a stalled run left alone", "if now > 0.7 * then", "if now > 7.0 * then"),
 ("C16", C, "a finished step run again", "        if os.path.exists(done):\n            with open(done) as f:", "        if False:\n            with open(done) as f:"),
 ("C17", C, "a failed run taken as done", "        if not ok:\n            raise CaseError(f\"{sub}", "        if False:\n            raise CaseError(f\"{sub}"),
 ("C18", C, "an unfinished run's files kept", "        shutil.rmtree(p) ", "        pass "),
 ("C19", C, "the heights run solves in full", 'r"\\1 1"', 'r"\\1 4000"'),
 ("C20", C, "the comparison's rms without the square root", "math.sqrt(np.mean(e ** 2))", "np.mean(e ** 2)"),
 ("C21", C, "the 10 m wind in the lowest cell", "p10, h10 = at(10.0)", "p10, h10 = at(5.0)"),
 ("C22", C, "a shallow top over a deep boundary layer", "max(3000.0, 1.5 * deep)", "3000.0"),
 ("C23", C, "held inside the boundary layer", "max(0.7 * top, zi_max)", "0.5 * top"),
 ("C24", C, "the force together with the buoyancy", '"frozen" if a.pressure_gradient else', '"frozen_buoyant" if a.pressure_gradient else'),
 ("C25", C, "files of another hour used", "same = json.load(f) == request", "same = True"),
 ("C26", C, "an edited deck not run again", "if f.read() == h.hexdigest():", "if True:"),
 ("C28", C, "the solver left behind", "{s: signal.signal(s, stop) for s in (signal.SIGTERM, signal.SIGHUP)}", "{}"),
 ("C29", C, "two runs of one case", "fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)", "pass"),
 ("C30", C, "an old plotfile compared", 'if re.search(r"plt\\d+$", d)', "if True"),
 ("C31", C, "the heat-flux map's sign", '("flux", q, ', '("flux", -q, '),
 ("C32", C, "no word on an unsteady patch", 'if msg.startswith("not steady"):', "if False:"),
]

if __name__ == "__main__":
    gryning_mutants.main(set(sys.argv[1:]), M, "test_hrrr_case")
