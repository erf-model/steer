#!/usr/bin/env python3
"""Transport relationships from the PV array sweep: fits of each coefficient of sweep_results.csv.

    pv_fit.py fit   RESULTS OUT          write the relationships (CSV) fitted to RESULTS
    pv_fit.py check RESULTS RELATIONS    refit RESULTS and compare with RELATIONS; every sweep point within the
                                         stated uncertainty of its coefficient
    pv_fit.py selftest                   the fitter on exact power laws (closed form)

The sweep varies one parameter at a time about a base case (pv_sweep.py). For a coefficient C > 0 and a parameter p
with the transformed variable xi_p (0 at the base case), the fit is

    C = C_base * exp(sum over p of n_p * xi_p),

each n_p by least squares through the base point over that parameter's cases: n_p = sum(xi y) / sum(xi^2) with
y = ln(C / C_base). With xi = ln(p / p_base) this is a power law, C ~ p^n. The transforms (XI below):

    tilt, pitch, clearance, speed, roughness, irradiance   xi = ln(p / p_base)       a power law
    direction (0 to below 90 degrees from the row normal)   xi = ln(cos(direction))   a power of the cosine
    heat_flux (the sunlit ground's, K m/s)                  xi = (q - q_base) / |q_base|   an exponential
    canopy (the vegetation's height, m)                     xi = h - h_base           an exponential

The reversed wind (the case "reverse": the wind onto the panels' high edge) is one case with no variable: its
factor C_reverse / C_base is written as it is.

Uncertainty of a coefficient: the largest |C_fit / C - 1| over the cases of the sweep, and the rms of the same.
Applicability: the range each parameter was swept over. Outside it, and for two parameters changed together, the
relationship is not tested: the sweep holds no case with two parameters off the base.

Standard library only. The exit code of check and selftest is the verdict.
"""
import argparse
import csv
import math
import sys

# parameter -> (column of sweep_results.csv, transform name)
XI = {
    "tilt": ("tilt", "log"),
    "pitch": ("pitch", "log"),
    "clearance": ("clearance", "log"),
    "speed": ("u_ref", "log"),
    "roughness": ("z0", "log"),
    "irradiance": ("irradiance", "log"),
    "direction": ("direction", "logcos"),
    "heat_flux": ("heat_flux", "linear_rel"),
    "canopy": ("canopy_height", "linear"),
}
FORM = {"log": "C ~ (p/p_base)^n", "logcos": "C ~ cos(direction)^n", "linear_rel": "C ~ exp(n (q - q_base)/|q_base|)",
        "linear": "C ~ exp(n (h - h_base))"}
# columns of sweep_results.csv that are not coefficients
META = {"case", "parameter", "tilt", "pitch", "clearance", "ustar", "u_ref", "z0", "irradiance", "direction",
        "reverse", "heat_flux", "canopy_height", "dx", "iterations", "converged", "residual", "vapour_converged",
        "row_change_speed_under", "row_change_dqv_layer",
        # the porous array model's columns (pv_porous_table.py reads them from the table's rows)
        "slab_speed", "slab_speed_un", "slab_speed_ut", "slab_dtheta", "cf_panel_x", "cf_panel_y",
        "cf_panel_x_edge", "cf_panel_lift_edge", "slab_speed_un_edge"}


def xi(kind, value, base):
    if kind == "log":
        return math.log(value / base)
    if kind == "logcos":
        return math.log(math.cos(math.radians(value)))
    if kind == "linear_rel":
        return (value - base) / abs(base)
    return value - base


def read_results(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"{path}: no cases")
    out = []
    for r in rows:
        d = {}
        for k, v in r.items():
            if k in ("case", "parameter"):
                d[k] = v
            else:
                d[k] = float(v) if v not in ("", "nan") else float("nan")
        out.append(d)
    base = [r for r in out if r["case"] == "base"]
    if len(base) != 1:
        sys.exit(f"{path}: needs exactly one case named base")
    return out, base[0]


def fit(rows, base):
    """Return {coefficient: dict} for every coefficient column that is positive and finite in every fitted case."""
    fitted = [r for r in rows if r["parameter"] in XI or r["case"] == "base"]
    coefficients = [k for k in rows[0] if k not in META]
    out = {}
    for c in coefficients:
        used = [r for r in fitted if r["converged"] == 1 and r["vapour_converged"] == 1]
        if base["converged"] != 1 or any(not (r[c] > 0 and math.isfinite(r[c])) for r in used):
            continue
        rel = {"base": base[c], "n": {}, "range": {}, "cases": 1}
        worst, sq, npts = 0.0, 0.0, 0
        for p, (col, kind) in XI.items():
            pts = [r for r in used if r["parameter"] == p]
            if not pts:
                continue
            xs = [xi(kind, r[col], base[col]) for r in pts]
            ys = [math.log(r[c] / base[c]) for r in pts]
            sxx = sum(x * x for x in xs)
            if sxx == 0:
                sys.exit(f"parameter {p}: every case is at the base value")
            n = sum(x * y for x, y in zip(xs, ys)) / sxx
            rel["n"][p] = n
            vals = [r[col] for r in pts] + [base[col]]
            rel["range"][p] = (min(vals), max(vals))
            for x, y in zip(xs, ys):
                e = abs(math.exp(n * x - y) - 1)
                worst = max(worst, e)
                sq += e * e
                npts += 1
            rel["cases"] += len(pts)
        rev = [r for r in rows if r["parameter"] == "reverse" and r["converged"] == 1]
        rel["reverse"] = rev[0][c] / base[c] if rev and rev[0][c] > 0 and math.isfinite(rev[0][c]) else float("nan")
        rel["max_error"] = worst
        rel["rms_error"] = math.sqrt(sq / npts) if npts else 0.0
        out[c] = rel
    return out


def predict(rel, base, case, only=None):
    """The fitted coefficient for a case that differs from the base in the swept parameters (in one with only)."""
    s = 0.0
    for p, n in rel["n"].items():
        if only and p != only:
            continue
        col, kind = XI[p]
        s += n * xi(kind, case[col], base[col])
    return rel["base"] * math.exp(s)


def write(rels, base, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["coefficient", "term", "form", "value", "low", "high"])
        for c, rel in rels.items():
            w.writerow([c, "base", "C_base", f"{rel['base']:.9e}", "", ""])
            for p, n in rel["n"].items():
                lo, hi = rel["range"][p]
                w.writerow([c, p, FORM[XI[p][1]], f"{n:.9e}", f"{lo:.9g}", f"{hi:.9g}"])
            w.writerow([c, "reverse", "C_reverse / C_base", f"{rel['reverse']:.9e}", "", ""])
            w.writerow([c, "max_error", "largest |C_fit/C - 1| over the sweep", f"{rel['max_error']:.9e}", "", ""])
            w.writerow([c, "rms_error", "rms of C_fit/C - 1 over the sweep", f"{rel['rms_error']:.9e}", "", ""])
            w.writerow([c, "cases", "cases fitted", str(rel["cases"]), "", ""])


def read_relations(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    out = {}
    for r in rows:
        out.setdefault(r["coefficient"], {})[r["term"]] = float(r["value"])
    return out


def close(a, b, rtol):
    if math.isnan(a) and math.isnan(b):
        return True
    return abs(a - b) <= rtol * max(abs(a), abs(b), 1e-300)


def check(results, relations, rtol):
    rows, base = read_results(results)
    rels = fit(rows, base)
    stored = read_relations(relations)
    ok = True
    if set(rels) != set(stored):
        print(f"coefficients differ: refit {sorted(rels)}, file {sorted(stored)}")
        ok = False
    for c in sorted(set(rels) & set(stored)):
        rel, st = rels[c], stored[c]
        mine = {"base": rel["base"], "reverse": rel["reverse"], "max_error": rel["max_error"],
                "rms_error": rel["rms_error"], "cases": float(rel["cases"])}
        mine.update(rel["n"])
        if set(mine) != set(st):
            print(f"{c}: terms differ: refit {sorted(mine)}, file {sorted(st)}")
            ok = False
            continue
        for term, v in mine.items():
            if not close(v, st[term], rtol if term not in ("max_error", "rms_error") else 1e-3):
                print(f"{c}: {term} refits to {v:.9e}, the file holds {st[term]:.9e}")
                ok = False
        # every case of the sweep within the coefficient's stated uncertainty, from the stored numbers alone
        stored_rel = {"base": st["base"], "n": {p: st[p] for p in rel["n"] if p in st}}
        worst, where = 0.0, "base"
        for r in rows:
            if r["parameter"] not in XI or r["converged"] != 1:
                continue
            e = abs(predict(stored_rel, base, r, only=r["parameter"]) / r[c] - 1)
            if e > worst:
                worst, where = e, r["case"]
        bound = st["max_error"] * (1 + 1e-3) + 1e-9
        print(f"{c}: {rel['cases']} cases, largest error of the stored fit {worst:.3e} at {where} "
              f"(stated {st['max_error']:.3e})")
        if worst > bound:
            ok = False
    return 0 if ok else 1


def selftest():
    """Exact power laws in, the exponents out: C = 0.02 tilt^0.5 pitch^-1.5 cos(direction)^2 exp(0.3 (q-q0)/q0)."""
    base = dict(tilt=25.0, pitch=6.0, clearance=0.8, u_ref=4.0, z0=0.03, irradiance=800.0, direction=0.0,
                heat_flux=0.1, canopy_height=0.0)

    def c_of(d):
        return (0.02 * d["tilt"] ** 0.5 * d["pitch"] ** -1.5 * math.cos(math.radians(d["direction"])) ** 2
                * math.exp(0.3 * (d["heat_flux"] - 0.1) / 0.1))

    rows = []

    def add(name, parameter, **change):
        d = dict(base)
        d.update(change)
        d.update(case=name, parameter=parameter, converged=1.0, vapour_converged=1.0, coefficient=c_of(d), negative=-1.0,
                 changes_sign=-1.0 if parameter == "reverse" else 1.0)
        rows.append(d)

    add("base", "base")
    add("tilt10", "tilt", tilt=10.0)
    add("tilt35", "tilt", tilt=35.0)
    add("pitch4", "pitch", pitch=4.0)
    add("pitch9", "pitch", pitch=9.0)
    add("dir30", "direction", direction=30.0)
    add("dir60", "direction", direction=60.0)
    add("q0", "heat_flux", heat_flux=0.0)
    add("q02", "heat_flux", heat_flux=0.2)
    add("reverse", "reverse")
    rows[-1]["coefficient"] *= 1.25
    rels = fit(rows, rows[0])
    ok = True
    if "negative" in rels:
        print("a coefficient that is not positive was fitted")
        ok = False
    # a coefficient that changes sign only in the reversed case is still fitted; its reverse factor is not given
    sign = rels.get("changes_sign")
    if sign is None or not math.isnan(sign["reverse"]) or abs(sign["n"]["tilt"]) > 1e-12:
        print("the coefficient that changes sign in the reversed case is not fitted as expected")
        ok = False
    rel = rels.get("coefficient")
    if rel is None:
        print("the positive coefficient was not fitted")
        return 1
    want = {"tilt": 0.5, "pitch": -1.5, "direction": 2.0, "heat_flux": 0.3}
    for p, n in want.items():
        got = rel["n"].get(p, float("nan"))
        print(f"{p}: exponent {got:.12f}, exact {n}")
        ok = ok and abs(got - n) < 1e-10
    print(f"reverse factor {rel['reverse']:.12f}, exact 1.25; largest error {rel['max_error']:.2e}; cases {rel['cases']}")
    ok = ok and abs(rel["reverse"] - 1.25) < 1e-12 and rel["max_error"] < 1e-10 and rel["cases"] == 9
    # a law that is not a power law leaves an error, and the stated uncertainty is that error
    rows[1]["coefficient"] *= 1.1
    rel = fit(rows, rows[0])["coefficient"]
    n = rel["n"]["tilt"]
    x1, x2 = math.log(10 / 25), math.log(35 / 25)
    y1 = 0.5 * x1 + math.log(1.1)
    n_exact = (x1 * y1 + x2 * 0.5 * x2) / (x1 * x1 + x2 * x2)
    e_exact = max(abs(math.exp(n_exact * x1 - y1) - 1), abs(math.exp(n_exact * x2 - 0.5 * x2) - 1))
    print(f"perturbed tilt case: exponent {n:.12f} (least squares {n_exact:.12f}), largest error "
          f"{rel['max_error']:.6e} (exact {e_exact:.6e})")
    ok = ok and abs(n - n_exact) < 1e-12 and abs(rel["max_error"] - e_exact) < 1e-12
    case = dict(base, tilt=35.0, direction=30.0)
    rel = fit(rows[:1] + rows[2:], rows[0])["coefficient"]
    p = predict(rel, rows[0], case)
    print(f"prediction for tilt 35, direction 30: {p:.12e}, exact {c_of(case):.12e}")
    ok = ok and abs(p / c_of(case) - 1) < 1e-10
    print("selftest", "passed" if ok else "FAILED")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["fit", "check", "selftest"])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--rtol", type=float, default=1e-6, help="check: tolerance on the refitted numbers")
    a = ap.parse_args()
    if a.mode == "selftest":
        return selftest()
    if len(a.files) != 2:
        sys.exit(f"{a.mode} needs two files")
    if a.mode == "fit":
        rows, base = read_results(a.files[0])
        rels = fit(rows, base)
        write(rels, base, a.files[1])
        for c, rel in rels.items():
            terms = ", ".join(f"{p} {n:+.3f}" for p, n in rel["n"].items())
            print(f"{c}: base {rel['base']:.4e}; {terms}; reverse x{rel['reverse']:.3f}; "
                  f"largest error {100 * rel['max_error']:.1f} %, rms {100 * rel['rms_error']:.1f} %")
        return 0
    return check(a.files[0], a.files[1], a.rtol)


if __name__ == "__main__":
    sys.exit(main())
