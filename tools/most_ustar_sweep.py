#!/usr/bin/env python3
"""
The MOST friction-velocity solve with a heat flux (Source/SurfaceLayer.cpp, columns()), mirrored in Python,
against an independent root finder.

    F(u) = u - kappa U / max(ln((d + z0)/z0) - psi_m(zeta), m),   zeta = clamp(-d kappa g q / (theta0 max(u, 1e-3)^3), +-100)

The mirror runs main's solve (Newton, the step u - F/2 where the slope is not positive) and the solve with the kept
bracket (the bisection step and the round-off two-cycle stop), in double and in single precision (numpy float32,
the solver's amrex::Real), for Businger-Dyer and QNSE, both denominator floors (m = min(ln, 1) or 1).

Two parts:
  grid    a regular grid of q (both signs), U, d (= z_ref), z0: failures of each solve, and how many converged
          answers of main's solve the new one changes (bit for bit) and by how much;
  random  log-uniform random cases, each checked against every root of F (a 3000-point scan in ln u, each sign
          change by Brent's method): the worst relative distance to the nearest root and the most passes.

    python3 tools/most_ustar_sweep.py [--random N] [--seed S]

Needs numpy and scipy. kappa = 0.41, g = 9.81, theta0 = 300 (the defaults); ERF's Businger-Dyer psi_m and
QNSE's default coefficients (2.5, 0.2).
"""
import argparse
import math

import numpy as np
from scipy.optimize import brentq

KAPPA, G, THETA0 = 0.41, 9.81, 300.0
MAX_PASSES = 50


def psi_m(z, qnse, dt):
    """psi_m of zeta (Source/StabilityFunctions.H)."""
    if z > 0:
        if qnse:
            return -((dt(2.5) - dt(0.2)) / dt(0.2)) * np.log(dt(1) + dt(0.2) * z)
        return dt(-5) * z
    x = np.sqrt(np.sqrt(dt(1) - dt(16) * z))
    return (dt(2) * np.log(dt(0.5) * (1 + x)) + np.log(dt(0.5) * (1 + x * x)) - dt(2) * np.arctan(x)
            + dt(math.pi / 2))


def relation(U, d, z0, q, qnse, one, dt):
    """F, the neutral first guess, and the bracket ends lower() and upper() (MostRelation)."""
    k, U, d, z0, gq = dt(KAPPA), dt(U), dt(d), dt(z0), dt(G / THETA0 * q)
    lz = np.log((d + z0) / z0)
    m = dt(1) if one else min(lz, dt(1))

    def F(u):
        uf = max(u, dt(0.001))
        zeta = max(min(d * (-k * gq / (uf * uf * uf)), dt(100)), dt(-100))
        return u - k * U / max(lz - psi_m(zeta, qnse, dt), m)

    return F, k * U / max(lz, m), k * U / max(lz - psi_m(dt(100), qnse, dt), m), k * U / m


def solve(F, u, lo, hi, dt, new):
    """main's solve (new = False) or the bracketed one (new = True): (u*, passes); u* = nan without convergence."""
    eps = np.finfo(dt).eps
    tol, hrel = dt(64) * eps, np.sqrt(eps)
    a, b = lo, hi
    prev, fprev = u, dt(0)
    for it in range(MAX_PASSES):
        fu = F(u)
        du = hrel * u
        fp = (F(u + du) - fu) / du
        if new:
            if fu <= 0 and u <= b:
                a = max(a, u)
            if fu >= 0 and u >= a:
                b = min(b, u)
            nxt = np.sqrt(a * b)
            if fp > 0:
                nxt = max(dt(0.5) * u, min(dt(2) * u, u - fu / fp))
        else:
            nxt = u - fu / fp if fp > 0 else u - dt(0.5) * fu
            nxt = max(dt(0.5) * u, min(dt(2) * u, nxt))
        step = abs(nxt - u)
        conv = step <= tol * nxt
        if new and not conv:
            conv = it > 0 and nxt == prev and (fu < 0) != (fprev < 0) and step <= hrel * nxt
        prev, fprev, u = u, fu, nxt
        if conv:
            return u, it + 1
    return float('nan'), MAX_PASSES


def roots(F, lo, hi):
    """Every root of F (double) on [lo, hi], by a scan in ln u and Brent's method on each sign change."""
    us = np.geomspace(lo * (1 - 1e-12), hi * (1 + 1e-12), 3000)
    fs = [float(F(x)) for x in us]
    r = []
    for i in range(len(us) - 1):
        if fs[i] == 0:
            r.append(float(us[i]))
        elif fs[i] * fs[i + 1] < 0:
            r.append(brentq(lambda x: float(F(x)), us[i], us[i + 1], xtol=1e-300, rtol=1e-15))
    if fs[-1] == 0:
        r.append(float(us[-1]))
    return r


def grid():
    qs = np.r_[np.linspace(-0.15, -0.01, 15), 0.0, np.linspace(0.01, 0.3, 6)]
    Us, ds, z0s = np.geomspace(0.1, 10.7, 24), np.geomspace(0.01, 20, 12), np.geomspace(1e-4, 1.0, 10)
    print("grid: q in [-0.15, 0.3] K m/s (22), U in [0.1, 10.7] m/s (24), d in [0.01, 20] m (12), "
          "z0 in [1e-4, 1] m (10)")
    print("precision | functions | floor | cases | main fails | new fails | changed | largest change | most passes")
    for dt in (np.float64, np.float32):
        for qnse in (False, True):
            for one in (False, True):
                n = nmain = fn = ch = mx = 0
                big = 0.0
                for q in qs:
                    for U in Us:
                        for d in ds:
                            for z0 in z0s:
                                n += 1
                                F, u0, lo, hi = relation(U, d, z0, q, qnse, one, dt)
                                uo, _ = solve(F, u0, lo, hi, dt, False)
                                un, it = solve(F, u0, lo, hi, dt, True)
                                nmain += not np.isfinite(uo)
                                fn += not np.isfinite(un)
                                if np.isfinite(un):
                                    mx = max(mx, it)
                                if np.isfinite(uo) and np.isfinite(un) and un != uo:
                                    ch += 1
                                    big = max(big, abs(float(un) - float(uo)) / float(uo))
                print(f"{dt.__name__} | {'qnse' if qnse else 'businger_dyer'} | {'one' if one else 'log_law'} | "
                      f"{n} | {nmain} | {fn} | {ch} | {big:.2e} | {mx}", flush=True)


def random_cases(N, seed):
    rng = np.random.default_rng(seed)
    print(f"random: {N} cases per row; q in [-0.5, 0.5] K m/s (45 %), [-0.15, -0.001] (45 %), 0 (10 %); "
          "U in [0.1, 30] m/s, d in [1e-3, 200] m, z0 in [1e-5, 3] m, log-uniform")
    print("functions | floor | several roots | main fails (double) | new fails (double, float) | "
          "worst error (double, float) | most passes (double, float)")
    for qnse in (False, True):
        for one in (False, True):
            multi = nmain = fd = ff = itd = itf = 0
            ed = ef = 0.0
            for _ in range(N):
                pick = rng.uniform()
                q = rng.uniform(-0.5, 0.5) if pick < 0.45 else (rng.uniform(-0.15, -0.001) if pick < 0.9 else 0.0)
                U, d, z0 = (math.exp(rng.uniform(math.log(a), math.log(b))) for a, b in ((0.1, 30), (1e-3, 200),
                                                                                         (1e-5, 3)))
                F, u0, lo, hi = relation(U, d, z0, q, qnse, one, np.float64)
                r = roots(F, lo, hi)
                if not r:
                    raise SystemExit(f"no root in the bracket: q {q} U {U} d {d} z0 {z0}")
                multi += len(r) > 1

                def err(u):
                    return min(abs(float(u) - x) / x for x in r)
                nmain += not np.isfinite(solve(F, u0, lo, hi, np.float64, False)[0])
                u, it = solve(F, u0, lo, hi, np.float64, True)
                if np.isfinite(u):
                    ed, itd = max(ed, err(u)), max(itd, it)
                else:
                    fd += 1
                Ff, u0f, lof, hif = relation(U, d, z0, q, qnse, one, np.float32)
                u, it = solve(Ff, u0f, lof, hif, np.float32, True)
                if np.isfinite(u):
                    ef, itf = max(ef, err(u)), max(itf, it)
                else:
                    ff += 1
            print(f"{'qnse' if qnse else 'businger_dyer'} | {'one' if one else 'log_law'} | {multi} | {nmain} | "
                  f"{fd}, {ff} | {ed:.1e}, {ef:.1e} | {itd}, {itf}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--random", type=int, default=5000, help="random cases per row (default 5000)")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    grid()
    random_cases(args.random, args.seed)
