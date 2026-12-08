#!/usr/bin/env python3
"""
The one-line mutants of the PV array sweep's scripts (Tests/Canonical_RANS/PV_Array_Sweep/pv_sweep.py and
pv_fit.py), each run against that script's self-test in a scratch copy. Every mutant must make the self-test
fail. The table is in docs/testing.rst.

    python3 tools/pv_sweep_mutants.py [S1 F3 ...]
"""
import os
import shutil
import subprocess
import sys
import tempfile

CASE = os.path.join("Tests", "Canonical_RANS", "PV_Array_Sweep")
S, F = "pv_sweep.py", "pv_fit.py"
M = [
 ("S1", S, "the footprint as wide as the chord at any tilt", "    half = 0.5 * CHORD * math.cos(beta)\n    top", "    half = 0.5 * CHORD\n    top"),
 ("S2", S, "the top edge at the clearance", "    top = p[\"clearance\"] + CHORD * math.sin(beta)", "    top = p[\"clearance\"]"),
 ("S3", S, "a reversed panel keeps its low edge to the wind", "    from_low = (half - s) if p[\"reverse\"] else (s + half)", "    from_low = s + half"),
 ("S4", S, "the panel's height by the sine, not the tangent", "    return p[\"clearance\"] + from_low * math.tan(beta)", "    return p[\"clearance\"] + from_low * math.sin(beta)"),
 ("S5", S, "the shadow without the clearance's shift", "+ p[\"clearance\"] * tan_z", "+ 0.0 * tan_z"),
 ("S6", S, "the shaded share not bounded by 1", "    return min((high - low) * TABLE_LENGTH / 8.0 / p[\"pitch\"], 1.0)", "    return (high - low) * TABLE_LENGTH / 8.0 / p[\"pitch\"]"),
 ("S7", S, "the region above starts one layer late", "                if z >= top:\n                    name = \"above\"", "                if z >= top + 0.1:\n                    name = \"above\""),
 ("S8", S, "cells above a panel counted as between the rows", "                    name = None                    # above", "                    name = \"between\"             # above"),
 ("S9", S, "the speed from u alone", "                s = math.hypot(f[\"u\"][i][j][k], f[\"v\"][i][j][k])", "                s = abs(f[\"u\"][i][j][k])"),
 ("S10", S, "the speed weighted 1.1 times above layer 10", "                    acc[name][1] += dz * s", "                    acc[name][1] += dz * s * (1.1 if k > 10 else 1.0)"),
 ("S11", S, "downward flow counted in the ventilation", "min(ktop + 1, nz - 1)]), 0.0)", "min(ktop + 1, nz - 1)]), -1.0e30)"),
 ("S12", S, "the unit cell one pitch wide on each side", "        wx = (min(xc[i] + 0.5 * dx, xr + 0.5 * pitch) - max(xc[i] - 0.5 * dx, xr - 0.5 * pitch)) / dx", "        wx = (min(xc[i] + 0.5 * dx, xr + pitch) - max(xc[i] - 0.5 * dx, xr - pitch)) / dx"),
 ("S21", S, "a column half inside the unit cell dropped", "        if wx <= 1e-9:", "        if wx <= 0.75:"),
 ("S22", S, "the ventilation one layer above the layer's top", "    ktop = max(k for k in range(nz) if 0.5 * (zn[k] + zn[k + 1]) < top)", "    ktop = max(k for k in range(nz) if zn[k] < top - 1e-9)"),
 ("S23", S, "a column half inside the unit cell counted whole", "        if wx <= 1e-9:", "        wx = 1.0 if wx > 1e-9 else 0.0\n        if wx <= 1e-9:"),
 ("S13", S, "the layer's excess against 300 K, not the reference", "    out[\"dtheta_layer\"] = layer_th / layer_v - th_ref", "    out[\"dtheta_layer\"] = layer_th / layer_v - 300.0"),
 ("S14", S, "the panel's heat over one face", "    out[\"ch_panel\"] = heat / (RHO * CP * 2 * area_t * u_ref * d_t)", "    out[\"ch_panel\"] = heat / (RHO * CP * area_t * u_ref * d_t)"),
 ("S15", S, "loads over the dynamic pressure without the half", "    drag = sum(t[\"drag\"] for t in tables) / n / (0.5 * u_ref ** 2 * area_t)", "    drag = sum(t[\"drag\"] for t in tables) / n / (u_ref ** 2 * area_t)"),
 ("S16", S, "the ground's vapour flux without the shadow", "    e_ground = VAPOUR_FLUX * (1 - f_shade + SHADE_RATIO * f_shade)", "    e_ground = VAPOUR_FLUX"),
 ("S17", S, "the panels' heat left out of the layer's heat", "    out[\"ch_layer\"] = (q_ground + q_panel) /", "    out[\"ch_layer\"] = (q_ground) /"),
 ("S18", S, "the ground's mean of u*, not of its square", "            ust[where][1] += wx * ustar[i][j] ** 2", "            ust[where][1] += wx * ustar[i][j]"),
 ("S19", S, "the row change against the last row", "    out[\"row_change_speed_under\"] = cells[-1][\"speed_under\"] / cells[0][\"speed_under\"] - 1", "    out[\"row_change_speed_under\"] = cells[0][\"speed_under\"] / cells[-1][\"speed_under\"] - 1"),
 ("S20", S, "the reference value from the nearest cell below", "            return f[k] + t * (f[k + 1] - f[k])", "            return f[k]"),
 ("F1", F, "a power law in the value, not its ratio to the base", "        return math.log(value / base)", "        return math.log(value)"),
 ("F2", F, "the direction's variable the angle itself", "        return math.log(math.cos(math.radians(value)))", "        return math.radians(value)"),
 ("F3", F, "the heat flux's variable not relative", "        return (value - base) / abs(base)", "        return value - base"),
 ("F4", F, "the mean of the cases' slopes, not least squares", "            n = sum(x * y for x, y in zip(xs, ys)) / sxx", "            n = sum(y / x for x, y in zip(xs, ys)) / len(xs)"),
 ("F5", F, "coefficients that are not positive fitted", "any(not (r[c] > 0 and math.isfinite(r[c])) for r in used)", "any(not math.isfinite(r[c]) for r in used)"),
 ("F6", F, "the reversed case's factor inverted", "        rel[\"reverse\"] = rev[0][c] / base[c] if", "        rel[\"reverse\"] = base[c] / rev[0][c] if"),
 ("F7", F, "the stated uncertainty the rms, not the largest error", "                worst = max(worst, e)", "                worst = max(worst, e / 2)"),
 ("F8", F, "the prediction without the base value", "    return rel[\"base\"] * math.exp(s)", "    return math.exp(s)"),
 ("F9", F, "the reversed case fitted as a base point", "    fitted = [r for r in rows if r[\"parameter\"] in XI or r[\"case\"] == \"base\"]", "    fitted = rows"),
 ("F10", F, "the count of cases without the base", "        rel = {\"base\": base[c], \"n\": {}, \"range\": {}, \"cases\": 1}", "        rel = {\"base\": base[c], \"n\": {}, \"range\": {}, \"cases\": 0}"),
]


def run(selected):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    survived = []
    unknown = selected - {m[0] for m in M}
    if unknown:
        raise SystemExit(f"no mutant named {sorted(unknown)}")
    for tag, name, what, old, new in M:
        if selected and tag not in selected:
            continue
        src = open(os.path.join(root, CASE, name)).read()
        if src.count(old) != 1:
            raise SystemExit(f"{tag}: the line to mutate is not found once in {name}: {old!r}")
        with tempfile.TemporaryDirectory() as d:
            case = os.path.join(d, CASE)
            os.makedirs(case)
            shutil.copytree(os.path.join(root, "extern_erf"), os.path.join(d, "extern_erf"))
            for other in (S, F):
                shutil.copy(os.path.join(root, CASE, other), case)
            open(os.path.join(case, name), "w").write(src.replace(old, new))
            r = subprocess.run([sys.executable, os.path.join(case, name), "selftest"], capture_output=True, text=True,
                               env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
        out = r.stdout + r.stderr
        if r.returncode != 0 and "FAIL" not in out:
            raise SystemExit(f"{tag}: the self-test did not run:\n{out[-2000:]}")
        killed = r.returncode != 0
        print(f"{tag:4s} {'killed' if killed else 'SURVIVED':8s} {what}")
        if not killed:
            survived.append(tag)
    if survived:
        raise SystemExit(f"{len(survived)} mutant(s) survived: {' '.join(survived)}")


if __name__ == "__main__":
    run(set(sys.argv[1:]))
