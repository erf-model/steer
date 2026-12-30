#!/usr/bin/env python3
"""Checks of a run with bc.surface_stability = surface_temperature, from its turbulence plotfile (io.turb_plot_file).

map OUT [--slope S --offset O]
       write "x y theta_s" points on the deck's cell centres, theta_s = O + S x (K), for bc.surface_temperature_file
       with terrain.idw_neighbors = 1.
check PLOT --z0 Z [--theta-s V | --slope S --offset O] [--theta0 T --gravity G --kappa K --rtol R]
       in every ground column, from the first cell's wind speed U, potential temperature theta and height d:
       Ri_b = g d (theta - theta_s) / (theta0 U^2); zeta = d/L from zeta D_h = Ri_b D_m^2 with
       D = max(ln((d + z0)/z0) - psi(zeta), min(ln, 1)), solved here by bisection (the closed form Ri_b ln / (1 - 5 Ri_b) is also
       checked on the stable side); u* = kappa U / D_m and the plotfile's surface_heat_flux = -u* kappa
       (theta - theta_s) / D_h (compared relative to the flux of a 1 K difference where the column's is smaller). psi is Businger-Dyer's: -5 zeta when stable; psi_m = 2 ln((1 + x)/2) +
       ln((1 + x^2)/2) - 2 atan(x) + pi/2 and psi_h = 2 ln((1 + x^2)/2) with x = (1 - 16 zeta)^(1/4) otherwise.
"""
import argparse
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402

NX, NY, DX, DY = 24, 16, 5.0, 5.0


def psi(zeta):
    """psi_m, psi_h."""
    if zeta >= 0:
        return -5.0 * zeta, -5.0 * zeta
    x = (1.0 - 16.0 * zeta) ** 0.25
    return (2.0 * math.log((1.0 + x) / 2.0) + math.log((1.0 + x * x) / 2.0) - 2.0 * math.atan(x) + math.pi / 2.0,
            2.0 * math.log((1.0 + x * x) / 2.0))


def denominators(zeta, lz):
    """D_m, D_h = max(ln - psi, m) with the floor m = min(ln, 1) of bc.surface_denominator_floor = log_law."""
    pm, ph = psi(zeta)
    m = min(lz, 1.0)
    return max(lz - pm, m), max(lz - ph, m)


def zeta_of(rib, lz):
    """The root of zeta D_h = Ri_b D_m^2 on the side of Ri_b's sign, at most 100 in size."""
    if rib == 0:
        return 0.0
    sgn = 1.0 if rib > 0 else -1.0

    def g(s):
        dm, dh = denominators(sgn * s, lz)
        return sgn * (sgn * s * dh - rib * dm * dm)
    if g(100.0) <= 0:
        return sgn * 100.0
    lo, hi = 0.0, 100.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return sgn * 0.5 * (lo + hi)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["map", "check"])
    ap.add_argument("name", help="map: the file to write; check: the plotfile prefix (the last one written is read)")
    ap.add_argument("--theta-s", type=float)
    ap.add_argument("--slope", type=float, default=0.0)
    ap.add_argument("--offset", type=float, default=0.0)
    ap.add_argument("--z0", type=float)
    ap.add_argument("--theta0", type=float, default=300.0)
    ap.add_argument("--gravity", type=float, default=9.81)
    ap.add_argument("--kappa", type=float, default=0.41)
    ap.add_argument("--rtol", type=float, default=1e-9)
    a = ap.parse_args()
    if a.mode == "check" and a.z0 is None:
        ap.error("check needs --z0")
    theta_s = (lambda x: a.theta_s) if a.theta_s is not None else (lambda x: a.offset + a.slope * x)
    if a.mode == "map":
        with open(a.name, "w") as f:
            f.write("# x y theta_s (K)\n")
            for i in range(NX):
                for j in range(NY):
                    x = (i + 0.5) * DX
                    f.write(f"{x!r} {(j + 0.5) * DY!r} {theta_s(x)!r}\n")
        print(f"wrote {a.name}: {NX * NY} points")
        return
    names = sorted(glob.glob(a.name + "[0-9]*"))
    if not names:
        sys.exit(f"no plotfile {a.name}NNNNN")
    hdr, d = erf_plotfile.read_fields(names[-1], ["x_velocity", "y_velocity", "theta", "ustar", "surface_heat_flux",
                                                  "z_phys"])
    plo, dx = hdr["prob_lo"], hdr["dx"]
    worst_u = worst_q = worst_c = 0.0
    n = stable = 0
    for i in range(len(d["ustar"])):
        for j in range(len(d["ustar"][i])):
            ts = theta_s(plo[0] + (i + 0.5) * dx[0])
            dist = d["z_phys"][i][j][0] - plo[2]
            speed = max(math.hypot(d["x_velocity"][i][j][0], d["y_velocity"][i][j][0]), 0.1)   # the wall model's floor
            dth = d["theta"][i][j][0] - ts
            lz = math.log((dist + a.z0) / a.z0)
            rib = a.gravity * dist * dth / (a.theta0 * speed * speed)
            zeta = zeta_of(rib, lz)
            if 0 < rib < 100.0 / (lz + 500.0):   # below the bound zeta = 100
                closed = rib * lz / (1.0 - 5.0 * rib)
                worst_c = max(worst_c, abs(zeta - closed) / closed)
            dm, dh = denominators(zeta, lz)
            us = a.kappa * speed / dm
            q = -us * a.kappa * dth / dh
            worst_u = max(worst_u, abs(d["ustar"][i][j][0] - us) / us)
            # Relative to the flux of a 1 K difference where the column's own is smaller (theta - theta_s passes
            # through zero along the map, and its round-off does not).
            worst_q = max(worst_q, abs(d["surface_heat_flux"][i][j][0] - q) / max(abs(q), us * a.kappa / dh))
            n += 1
            stable += dth > 0
    print(f"{names[-1]}: {n} columns ({stable} stable); largest relative difference of u* {worst_u:.3e}, "
          f"of the flux {worst_q:.3e}, of the stable closed form {worst_c:.3e} (tolerance {a.rtol:g})")
    if worst_u > a.rtol or worst_q > a.rtol or worst_c > 1e-9:
        sys.exit("FAIL")
    print("PASS")


if __name__ == "__main__":
    main()
