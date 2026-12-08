#!/usr/bin/env python3
"""Checks of the ground's heat flux under the tables' shadow (pv.sun_zenith, GroundHeatFlux.H) from a turbulence
plotfile (io.turb_plot_file), whose first layer holds the field surface_heat_flux.

    check_ground_shadow.py shade PLOTFILE --qsun Q --qshade Q --area A --xc X [--rtol R] [--xtol T]
    check_ground_shadow.py value PLOTFILE --theta T [--rtol R]
    check_ground_shadow.py xyz   PLOTFILE --out FILE
    check_ground_shadow.py same  PLOTFILE --other PLOTFILE

shade: the shaded ground area, (q_sun A_ground - sum q dA) / (q_sun - q_shade), equals A within rtol (default 1e-9),
       and the shaded share's centroid in x equals X within xtol (default 0.05 m: the share is placed at cell
       centres). For one row of tables of length L, chord w and tilt b facing the sun at zenith z, the area is
       n L w cos(z - b) / cos(z) and the centroid is the tables' x moved by eta_c tan(z) away from the sun, eta_c
       the tables' centre height (inputs_heat: 35.42944 m^2 and 15 + 0.97262 tan 30 = 15.56154 m).
value: the mean theta of the first layer equals T within rtol (default 1e-7): a pinned number of the deck.
xyz:   write the first layer's surface_heat_flux as "x y q" points at the cell centres (17 digits), for a run with
       bc.surface_heat_flux_file and terrain.idw_neighbors = 1, which then holds the same map.
same:  theta and surface_heat_flux of the two runs' last plotfiles are equal at every cell (the file run against the
       shadow run it was written from: the same map, so the same answer).

The exit code is the verdict.
"""
import argparse
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402


def latest(prefix):
    names = sorted(glob.glob(prefix + "[0-9]*"))
    if not names:
        sys.exit(f"no plotfile {prefix}NNNNN")
    return names[-1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["shade", "value", "xyz", "same"])
    ap.add_argument("plotfile", help="the plotfile prefix (the last one written is read)")
    ap.add_argument("--qsun", type=float)
    ap.add_argument("--qshade", type=float)
    ap.add_argument("--area", type=float)
    ap.add_argument("--xc", type=float)
    ap.add_argument("--theta", type=float)
    ap.add_argument("--rtol", type=float)
    ap.add_argument("--xtol", type=float, default=0.05)
    ap.add_argument("--out")
    ap.add_argument("--other")
    a = ap.parse_args()
    name = latest(a.plotfile)
    hdr, d = erf_plotfile.read_fields(name, ["theta", "surface_heat_flux"] if a.mode != "value" else ["theta"])
    nx, ny = [hdr["hi"][n] - hdr["lo"][n] + 1 for n in range(2)]
    plo, phi = hdr["prob_lo"], hdr["prob_hi"]
    dx = (phi[0] - plo[0]) / nx
    dy = (phi[1] - plo[1]) / ny
    if a.mode == "same":
        if a.other is None:
            sys.exit("same needs --other")
        other = latest(a.other)
        _, e = erf_plotfile.read_fields(other, ["theta", "surface_heat_flux"])
        nz = hdr["hi"][2] - hdr["lo"][2] + 1
        diff = 0
        for f in ("theta", "surface_heat_flux"):
            diff += sum(d[f][i][j][k] != e[f][i][j][k] for i in range(nx) for j in range(ny) for k in range(nz))
        print(f"{name} against {other}: {diff} values differ")
        return 0 if diff == 0 else 1
    if a.mode == "xyz":
        if a.out is None:
            sys.exit("xyz needs --out")
        with open(a.out, "w") as f:
            for j in range(ny):
                for i in range(nx):
                    f.write(f"{plo[0] + (i + 0.5) * dx!r} {plo[1] + (j + 0.5) * dy!r} {d['surface_heat_flux'][i][j][0]!r}\n")
        print(f"{name}: wrote {nx * ny} points to {a.out}")
        return 0
    if a.mode == "value":
        rtol = 1e-7 if a.rtol is None else a.rtol
        mean = sum(d["theta"][i][j][0] for i in range(nx) for j in range(ny)) / (nx * ny)
        print(f"{name}: mean theta of the first layer {mean:.9f} K, pinned {a.theta:.9f} K")
        return 0 if abs(mean - a.theta) <= rtol * abs(a.theta) else 1
    for key in ("qsun", "qshade", "area", "xc"):
        if getattr(a, key) is None:
            sys.exit(f"shade needs --{key}")
    rtol = 1e-9 if a.rtol is None else a.rtol
    q = d["surface_heat_flux"]
    cell = dx * dy
    shade = [[(a.qsun - q[i][j][0]) / (a.qsun - a.qshade) for j in range(ny)] for i in range(nx)]
    area = sum(shade[i][j] for i in range(nx) for j in range(ny)) * cell
    xc = sum(shade[i][j] * (plo[0] + (i + 0.5) * dx) for i in range(nx) for j in range(ny)) * cell / area
    lo = min(min(r) for r in shade)
    hi = max(max(r) for r in shade)
    print(f"{name}: shaded area {area:.9f} m^2 (expected {a.area:.9f}), centroid x {xc:.5f} m (expected {a.xc:.5f}), "
          f"share in [{lo:.3g}, {hi:.3g}]")
    ok = abs(area - a.area) <= rtol * a.area and abs(xc - a.xc) <= a.xtol and lo >= -1e-12 and hi <= 1 + 1e-12
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
