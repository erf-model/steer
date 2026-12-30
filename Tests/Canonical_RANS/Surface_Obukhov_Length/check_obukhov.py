#!/usr/bin/env python3
"""Checks of a run with bc.surface_stability = obukhov_length, from its turbulence plotfile (io.turb_plot_file).

map OUT [--slope S --offset O]
       write "x y 1/L" points on the deck's cell centres, 1/L = O + S x (1/m), for bc.surface_inv_obukhov_length_file
       with terrain.idw_neighbors = 1.
check PLOT --z0 Z [--inv-l V | --slope S --offset O] [--theta0 T --gravity G --kappa K --rtol R]
       in every ground column: u* = kappa U / (ln((d + z0)/z0) - psi_m(d/L)) with U the first cell's wind speed
       and d its height, and the plotfile's surface_heat_flux = -u*^3 theta0 / (kappa g L). psi_m is Businger-Dyer's:
       -5 zeta when stable, 2 ln((1 + x)/2) + ln((1 + x^2)/2) - 2 atan(x) + pi/2 with x = (1 - 16 zeta)^(1/4) otherwise.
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


def psi_m(zeta):
    if zeta >= 0:
        return -5.0 * zeta
    x = (1.0 - 16.0 * zeta) ** 0.25
    return 2.0 * math.log((1.0 + x) / 2.0) + math.log((1.0 + x * x) / 2.0) - 2.0 * math.atan(x) + math.pi / 2.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["map", "check"])
    ap.add_argument("name", help="map: the file to write; check: the plotfile prefix (the last one written is read)")
    ap.add_argument("--inv-l", type=float)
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
    inv_l = (lambda x: a.inv_l) if a.inv_l is not None else (lambda x: a.offset + a.slope * x)
    if a.mode == "map":
        with open(a.name, "w") as f:
            f.write("# x y 1/L (1/m)\n")
            for i in range(NX):
                for j in range(NY):
                    x = (i + 0.5) * DX
                    f.write(f"{x!r} {(j + 0.5) * DY!r} {inv_l(x)!r}\n")
        print(f"wrote {a.name}: {NX * NY} points")
        return
    names = sorted(glob.glob(a.name + "[0-9]*"))
    if not names:
        sys.exit(f"no plotfile {a.name}NNNNN")
    hdr, d = erf_plotfile.read_fields(names[-1], ["x_velocity", "y_velocity", "ustar", "surface_heat_flux", "z_phys"])
    plo, dx = hdr["prob_lo"], hdr["dx"]
    worst_u = worst_q = 0.0
    n = stable = 0
    for i in range(len(d["ustar"])):
        for j in range(len(d["ustar"][i])):
            il = inv_l(plo[0] + (i + 0.5) * dx[0])
            dist = d["z_phys"][i][j][0] - plo[2]
            speed = math.hypot(d["x_velocity"][i][j][0], d["y_velocity"][i][j][0])
            us = a.kappa * speed / (math.log((dist + a.z0) / a.z0) - psi_m(dist * il))
            q = -us ** 3 * a.theta0 * il / (a.kappa * a.gravity)
            worst_u = max(worst_u, abs(d["ustar"][i][j][0] - us) / us)
            worst_q = max(worst_q, abs(d["surface_heat_flux"][i][j][0] - q) / max(abs(q), 1e-30) if q != 0
                          else abs(d["surface_heat_flux"][i][j][0]))
            n += 1
            stable += il > 0
    print(f"{names[-1]}: {n} columns ({stable} stable); largest relative difference of u* {worst_u:.3e}, "
          f"of the flux {worst_q:.3e} (tolerance {a.rtol:g})")
    if worst_u > a.rtol or worst_q > a.rtol:
        sys.exit("FAIL")
    print("PASS")


if __name__ == "__main__":
    main()
