#!/usr/bin/env python3
"""
The one-line mutants of the PV array sweep's scripts (Tests/Canonical_RANS/PV_Array_Sweep/pv_sweep.py, pv_fit.py
and pv_porous_table.py) and of the porous array's comparison (Tests/Canonical_RANS/PV_Porous_Array/
pv_porous_compare.py), each run against that script's self-test in a scratch copy. Every mutant must make the
self-test fail. The tables are in docs/testing.rst.

    python3 tools/pv_sweep_mutants.py [S1 F3 T2 C1 ...]
"""
import os
import shutil
import subprocess
import sys
import tempfile

CASE = os.path.join("Tests", "Canonical_RANS", "PV_Array_Sweep")
COMPARE = os.path.join("Tests", "Canonical_RANS", "PV_Porous_Array")
S, F, T, C = "pv_sweep.py", "pv_fit.py", "pv_porous_table.py", os.path.join("..", "PV_Porous_Array", "pv_porous_compare.py")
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
 ("S24", S, "the slab from the ground, not the low edge", "                if p[\"clearance\"] <= z < top:", "                if z < top:"),
 ("S25", S, "the slab's speed without w", "                    s3 = math.sqrt(f[\"u\"][i][j][k] ** 2 + f[\"v\"][i][j][k] ** 2 + f[\"w\"][i][j][k] ** 2)", "                    s3 = math.sqrt(f[\"u\"][i][j][k] ** 2 + f[\"v\"][i][j][k] ** 2)"),
 ("S26", S, "the slab's |U| u from v", "                    slab[2] += dz * s3 * f[\"u\"][i][j][k]", "                    slab[2] += dz * s3 * f[\"v\"][i][j][k]"),
 ("S27", S, "the slab's theta at 300 K", "                    slab[4] += dz * f[\"theta\"][i][j][k]", "                    slab[4] += dz * 300.0"),
 ("S28", S, "the load along x the drag along the wind", "    out[\"cf_panel_x\"] = sum(t[\"Fx\"] for t in tables) / n / q_dyn", "    out[\"cf_panel_x\"] = sum(t[\"drag\"] for t in tables) / n / q_dyn"),
 ("S29", S, "the first row's load an interior table's", "    out[\"cf_panel_x_edge\"] = edge_table[\"Fx\"] / q_dyn if edge_table else nan", "    out[\"cf_panel_x_edge\"] = tables[0][\"Fx\"] / q_dyn if edge_table else nan"),
 ("S30", S, "the first row's slab the interior rows'", "    out[\"slab_speed_un_edge\"] = edge[\"slab_speed_un\"]", "    out[\"slab_speed_un_edge\"] = row[\"slab_speed_un\"]"),
 ("S31", S, "the air's density 1.2 kg/m3, not the solver's default", "RHO = 1.225 ", "RHO = 1.2   "),
 ("T1", T, "the reversed wind's normal not turned", "    sign = -1.0 if int(float(r[\"reverse\"])) else 1.0", "    sign = 1.0"),
 ("T2", T, "the wind's angle signed", "    angle = math.degrees(math.atan2(abs(ut), mn))", "    angle = math.degrees(math.atan2(ut, mn))"),
 ("T3", T, "K_z over the size of the normal wind", "    kz = float(r[\"cf_panel_lift\"]) / mn", "    kz = float(r[\"cf_panel_lift\"]) / abs(un)"),
 ("T4", T, "C_h against the inflow's temperature, not the slab's", "    ch = float(r[\"ch_panel\"]) * dtp / (sp * (dtp - dts))", "    ch = float(r[\"ch_panel\"]) * dtp / (sp * dtp)"),
 ("T5", T, "C_h over the reference speed, not the slab's", "/ (sp * (dtp - dts))", "/ (dtp - dts)"),
 ("T6", T, "K_t zero, not missing, for a wind across the rows", "if abs(ut) > 1e-6 * sp * sp else None", "if abs(ut) > 1e-6 * sp * sp else 0.0"),
 ("T7", T, "cases with other parameters selected", "              and all(close(r[k], base[0][k]) for k in OTHERS)]", "              ]"),
 ("T8", T, "another array's cases selected", "              if close(r[\"tilt\"], tilt) and", "              if"),
 ("T9", T, "a missing K_t from the farthest angle", "            kt = min(have, key=lambda h: abs(h[0] - angle))[1] if have else 0.0", "            kt = max(have, key=lambda h: abs(h[0] - angle))[1] if have else 0.0"),
 ("T10", T, "a case that is not steady accepted", "    if not_steady:", "    if False:"),
 ("T11", T, "a negative K_n accepted", "            if not (v >= 0 and math.isfinite(v)):", "            if not math.isfinite(v):"),
 ("T12", T, "the geometry line with the chord before the pitch", "f\"geometry {tilt:.10g} {pitch:.10g} {CHORD:.10g} {clearance:.10g}\"", "f\"geometry {tilt:.10g} {CHORD:.10g} {pitch:.10g} {clearance:.10g}\""),
 ("T13", T, "the table's rows not in the order of the angle", "    out = sorted(((coefficients(r), r[\"case\"]) for r in chosen), key=lambda t: t[0][0])", "    out = [(coefficients(r), r[\"case\"]) for r in chosen]"),
 ("T14", T, "a stored table compared by its line count", "    return data(stored) != data(made)", "    return len(data(stored)) != len(data(made))"),
 ("C13", C, "a NaN agrees between ranks", "            if not abs(o[n] - a) <= rtol * max(abs(a), abs(o[n]), 1e-300):", "            if abs(o[n] - a) > rtol * max(abs(a), abs(o[n]), 1e-300):"),
 ("C14", C, "only the second file compared with the first", "    for other in files[1:]:", "    for other in files[1:2]:"),
 ("C1", C, "the array's force over the dynamic pressure without the half", "    q = 0.5 * u_ref ** 2 * AREA", "    q = u_ref ** 2 * AREA"),
 ("C2", C, "the lift read from the force's y component", "                force = (float(t[i + 1]), float(t[i + 3]))\n            elif line.startswith(\"steer: pv: force on the porous array\")", "                force = (float(t[i + 1]), float(t[i + 2]))\n            elif line.startswith(\"steer: pv: force on the porous array\")"),
 ("C3", C, "the heat over the irradiance, not the absorbed light less the yield", "ABSORBED = (0.9 - 0.2) * 800.0 * AREA", "ABSORBED = 800.0 * AREA"),
 ("C4", C, "the panel temperatures not referred to the inflow", "(\"panel_dtheta_min\", tmin - th_ref)", "(\"panel_dtheta_min\", tmin)"),
 ("C5", C, "the ground's friction the mean of u*, squared", "ground_cd=unit_mean(r, lambda i: sum(ustar[i][j] ** 2 for j in range(ny)) / ny) / u_ref ** 2)", "ground_cd=unit_mean(r, lambda i: sum(ustar[i][j] for j in range(ny)) / ny) ** 2 / u_ref ** 2)"),
 ("C15", C, "the unit cell two pitches wide", "        lo, hi = xs[r - 1] - 0.5 * P[\"pitch\"], xs[r - 1] + 0.5 * P[\"pitch\"]", "        lo, hi = xs[r - 1] - P[\"pitch\"], xs[r - 1] + P[\"pitch\"]"),
 ("C16", C, "the speed below the low edge to the top edge", "    kb = [k for k in range(nz) if zc[k] < P[\"clearance\"]]", "    kb = [k for k in range(nz) if zc[k] < 2 * P[\"clearance\"]]"),
 ("C6", C, "the mean over every row, the first two included", "MEAN_ROWS = range(3, ROWS + 1)", "MEAN_ROWS = range(1, ROWS + 1)"),
 ("C7", C, "the wake's speed at the column before the point", "            s = [(1 - t) * speed(i, k) + t * speed(i + 1, k) for k in range(nz)]", "            s = [speed(i, k) for k in range(nz)]"),
 ("C8", C, "the wake's distance from the first row", "        x = xs[-1] + wx", "        x = xs[0] + wx"),
 ("C9", C, "the rows of the sweep's eight", "    pv_sweep.ROWS = ROWS\n    nx, ny, nz = len(xc)", "    pv_sweep.ROWS = 8\n    nx, ny, nz = len(xc)"),
 ("C10", C, "a difference beyond its tolerance not reported", "        if t is not None and not abs(d) <= t:", "        if t is not None and abs(d) > 10 * t:"),
 ("C11", C, "a NaN within every tolerance", "        if t is not None and not abs(d) <= t:", "        if t is not None and abs(d) > t:"),
 ("C12", C, "the difference relative to the run, not the reference", "        d = 100.0 * (b - a) / abs(a) if a != 0", "        d = 100.0 * (b - a) / abs(b) if a != 0"),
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
            os.makedirs(os.path.join(d, COMPARE))
            for other in (S, F, T, C):
                shutil.copy(os.path.join(root, CASE, other), os.path.join(case, other))
            open(os.path.join(case, name), "w").write(src.replace(old, new))
            r = subprocess.run([sys.executable, os.path.join(case, name), "selftest"], capture_output=True, text=True,
                               env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
        out = r.stdout + r.stderr
        if r.returncode != 0 and ("No module named" in out or "can't open file" in out):
            raise SystemExit(f"{tag}: the self-test did not run:\n{out[-2000:]}")
        killed = r.returncode != 0
        print(f"{tag:4s} {'killed' if killed else 'SURVIVED':8s} {what}")
        if not killed:
            survived.append(tag)
    if survived:
        raise SystemExit(f"{len(survived)} mutant(s) survived: {' '.join(survived)}")


if __name__ == "__main__":
    run(set(sys.argv[1:]))
