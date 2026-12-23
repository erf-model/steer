"""Write hill.asc: a 60 m Gaussian hill on 4 km x 4 km of flat ground, as an ESRI ASCII grid."""
import math

CELLS, SIZE = 160, 25.0      # cells per side, cell size (m)
HEIGHT, WIDTH = 60.0, 200.0  # hill height and Gaussian width (m)
CENTRE = 2000.0              # the hilltop, x = y (m)

with open("hill.asc", "w") as out:
    out.write(f"ncols {CELLS}\nnrows {CELLS}\nxllcorner 0\nyllcorner 0\ncellsize {SIZE}\nNODATA_value -9999\n")
    for j in reversed(range(CELLS)):
        y = (j + 0.5)*SIZE - CENTRE
        row = []
        for i in range(CELLS):
            x = (i + 0.5)*SIZE - CENTRE
            row.append("%.4f" % (HEIGHT*math.exp(-(x*x + y*y)/(2*WIDTH**2))))
        out.write(" ".join(row) + "\n")
