#!/usr/bin/env python3
"""Write a forcing.pressure_gradient_file with one force in every cell (docs/inputs.rst, forcing).

    make_pressure_gradient_file.py NX NY NZ FX FY OUT

The file: 3 little-endian int32 (nx ny nz), then nx*ny*nz little-endian float64 of F_x (m/s2) with k outermost and i
innermost, then the same of F_y. A file for a real case holds a different value in each cell, in the same order.
"""
import struct
import sys


def main(argv):
    if len(argv) != 7:
        raise SystemExit(__doc__)
    nx, ny, nz = (int(a) for a in argv[1:4])
    fx, fy = float(argv[4]), float(argv[5])
    n = nx * ny * nz
    with open(argv[6], "wb") as out:
        out.write(struct.pack("<3i", nx, ny, nz))
        out.write(struct.pack("<%dd" % n, *([fx] * n)))
        out.write(struct.pack("<%dd" % n, *([fy] * n)))


if __name__ == "__main__":
    main(sys.argv)
