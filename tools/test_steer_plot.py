"""Self-test of tools/steer_plot.py on hand-made plotfiles with closed-form fields.

    python3 -m unittest -v test_steer_plot        (from tools/; CTest steer_plot_selftest)

The plotfile is written here, box by box, in the format STEER writes: a terrain-following mesh over a sloping
ground with stretched layers, two boxes of unequal size stored out of order. The fields are linear in the height
above the ground (u), in the absolute height (v) and in x and y (theta), so every slice has an exact answer.
"""
import os
import shutil
import struct
import sys
import tempfile
import unittest

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import steer_plot  # noqa: E402

NX, NY, NZ = 6, 5, 8
LO, HI = (-300.0, -100.0, 0.0), (300.0, 400.0, 400.0)
DX = [(HI[d] - LO[d]) / n for d, n in enumerate((NX, NY, NZ))]


def ground(x, y):
    return 10.0 + 0.01 * x + 0.02 * y


def mesh():
    """Cell-centre x, y [nx, ny, 1], cell-centre height and detJ [nx, ny, nz]."""
    x = (LO[0] + (np.arange(NX) + 0.5) * DX[0])[:, None, None]
    y = (LO[1] + (np.arange(NY) + 0.5) * DX[1])[None, :, None]
    s = (np.arange(NZ + 1) / NZ) ** 1.5                         # stretched layers
    g = ground(x, y)
    faces = g + s[None, None, :] * (HI[2] - g)
    z = 0.5 * (faces[:, :, :-1] + faces[:, :, 1:])
    return x, y, z, (faces[:, :, 1:] - faces[:, :, :-1]) / DX[2]


def fields():
    x, y, z, detj = mesh()
    agl = z - ground(x, y)
    one = np.ones_like(z)
    return {"u": 2.0 + 0.01 * agl, "v": 3.0 - 0.005 * z, "w": 0.1 * one * np.sign(x),
            "theta": (300.0 + 0.001 * x + 0.002 * y) * one, "z": z, "detJ": detj}


TWO_BOXES = (((2, 0, 0), (NX - 1, NY - 1, NZ - 1)), ((0, 0, 0), (1, NY - 1, NZ - 1)))
# Split in x, y and z, of unequal sizes.
SIX_BOXES = (((0, 0, 0), (3, 1, 2)), ((4, 0, 0), (5, 1, 2)), ((0, 2, 0), (5, 4, 2)),
             ((0, 0, 3), (0, 4, 7)), ((1, 0, 3), (5, 2, 7)), ((1, 3, 3), (5, 4, 7)))


def write_plotfile(path, data, real="d", boxes=TWO_BOXES, ghost=0, finest=0):
    """A single-level plotfile of the cell arrays data[name][i, j, k]. The FABs are stored in the given order
    in one file, and the BoxArray lists the boxes in the reverse order. With `ghost` every FAB is that many
    cells larger than its box on each side (filled with a value no cell has)."""
    names = list(data)
    os.makedirs(os.path.join(path, "Level_0"))
    with open(os.path.join(path, "Header"), "w") as h:
        h.write("HyperCLaw-V1.1\n%d\n%s\n3\n0\n%d\n" % (len(names), "\n".join(names), finest))
        h.write("%r %r %r \n%r %r %r \n\n" % (LO + HI))
        h.write("((0,0,0) (%d,%d,%d) (0,0,0)) \n7 \n%r %r %r \n0\n0\n" % ((NX - 1, NY - 1, NZ - 1) + tuple(DX)))
    size = struct.calcsize(real)
    order = " ".join(str(b) for b in (range(size, 0, -1) if sys.byteorder == "little" else range(1, size + 1)))
    offsets = []
    with open(os.path.join(path, "Level_0", "Cell_D_00000"), "wb") as f:
        for lo, hi in boxes:
            offsets.append(f.tell())
            flo, fhi = tuple(v - ghost for v in lo), tuple(v + ghost for v in hi)
            f.write(("FAB ((8, (64 11 52 0 1 12 0 1023)),(%d, (%s)))((%d,%d,%d) (%d,%d,%d) (0,0,0)) %d\n"
                     % ((size, order) + flo + fhi + (len(names),))).encode())
            for n in names:
                block = np.full(tuple(b - a + 1 for a, b in zip(flo, fhi)), -777.0)
                inner = tuple(slice(ghost, ghost + b - a + 1) for a, b in zip(lo, hi))
                block[inner] = data[n][lo[0]:hi[0] + 1, lo[1]:hi[1] + 1, lo[2]:hi[2] + 1]
                f.write(np.ascontiguousarray(block.transpose(2, 1, 0), dtype=real).tobytes())
    listed = list(zip(boxes, offsets))[::-1]
    with open(os.path.join(path, "Level_0", "Cell_H"), "w") as h:
        h.write("1\n1\n%d\n%d\n(%d 0\n" % (len(names), ghost, len(boxes)))
        for (lo, hi), _ in listed:
            h.write("((%d,%d,%d) (%d,%d,%d) (0,0,0))\n" % (lo + hi))
        h.write(")\n%d\n" % len(boxes))
        for _, off in listed:
            h.write("FabOnDisk: Cell_D_00000 %d\n" % off)


def quiet(call, *args):
    """call(*args) with what it prints kept out of the test log; returns (result, the text)."""
    import contextlib
    import io
    text = io.StringIO()
    with contextlib.redirect_stdout(text):
        result = call(*args)
    return result, text.getvalue()


class SteerPlotTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="steer_plot_selftest_")
        cls.addClassCleanup(shutil.rmtree, cls.dir, True)
        cls.data = fields()
        write_plotfile(os.path.join(cls.dir, "run", "plt00007"), cls.data)
        cls.zero = {k: (v if k in ("z", "detJ") else 0.0 * v) for k, v in cls.data.items()}
        write_plotfile(os.path.join(cls.dir, "run", "plt00003"), cls.zero)
        x, y, z, _ = mesh()
        turb = {"Kmv": 0.4 * (z - ground(x, y)), "z_phys": z}
        write_plotfile(os.path.join(cls.dir, "run", "turb00009"), turb)
        os.makedirs(os.path.join(cls.dir, "run", "chk00007"))
        with open(os.path.join(cls.dir, "run", "chk00007", "Header"), "w") as h:
            h.write("steer checkpoint\nreal_bytes 8\n")
        write_plotfile(os.path.join(cls.dir, "single", "plt00001"), cls.data, real="f", boxes=SIX_BOXES, ghost=2)
        cls.plt7 = steer_plot.Run(os.path.join(cls.dir, "run"))
        cls.x, cls.y, cls.z, _ = mesh()

    def tearDown(self):
        plt.close("all")

    # ---- reading ---------------------------------------------------------------------------------------
    def test_run_folder_gives_the_last_solution_plotfile(self):
        self.assertEqual(os.path.basename(self.plt7.path), "plt00007")     # not plt00003, turb00009 or chk00007

    def test_fields_keep_their_cells_across_boxes(self):
        for name in ("u", "v", "w", "theta"):
            np.testing.assert_allclose(self.plt7.field(name), self.data[name], rtol=0, atol=1e-12)
        self.assertEqual(self.plt7.shape, (NX, NY, NZ))

    def test_single_precision_ghost_cells_and_boxes_split_in_x_y_and_z(self):
        run = steer_plot.Run(os.path.join(self.dir, "single", "plt00001"))
        for name in ("u", "v", "theta"):
            np.testing.assert_allclose(run.field(name), self.data[name], rtol=1e-6)

    def test_run_folder_with_nests_and_many_steps(self):
        d = os.path.join(self.dir, "nests")
        zero = self.zero
        for name in ("plt99999", "plt100000", "plt_inner100000", "plt_n2100000"):
            write_plotfile(os.path.join(d, name), self.data if name == "plt100000" else zero)
        self.assertEqual(os.path.basename(steer_plot.find_plotfile(d)), "plt100000")   # the outer domain's last
        self.assertEqual(os.path.basename(steer_plot.find_plotfile(os.path.join(d, "plt_inner100000") + os.sep)),
                         "plt_inner100000")
        write_plotfile(os.path.join(d, "other00001"), zero)
        with self.assertRaisesRegex(steer_plot.PlotError, "several plotfile series"):
            steer_plot.find_plotfile(d)

    def test_plotfiles_that_are_refused(self):
        with self.assertRaisesRegex(steer_plot.PlotError, "not a readable plotfile"):
            steer_plot.Run(os.path.join(self.dir, "run", "chk00007"))
        path = os.path.join(self.dir, "hole", "plt00001")
        write_plotfile(path, self.data, boxes=SIX_BOXES[:-1])
        with self.assertRaisesRegex(steer_plot.PlotError, "do not cover the domain"):
            steer_plot.Run(path)
        path = os.path.join(self.dir, "cut", "plt00001")
        write_plotfile(path, self.data)
        fab = os.path.join(path, "Level_0", "Cell_D_00000")
        with open(fab, "r+b") as f:
            f.truncate(os.path.getsize(fab) - 64)
        with self.assertRaisesRegex(steer_plot.PlotError, "not a readable plotfile"):
            steer_plot.Run(path)
        path = os.path.join(self.dir, "amr", "plt00001")
        write_plotfile(path, self.data, finest=1)
        with self.assertRaisesRegex(steer_plot.PlotError, "refined levels"):
            steer_plot.Run(path)
        path = os.path.join(self.dir, "folded", "plt00001")
        data = dict(self.data)
        data["z"] = self.data["z"][:, :, ::-1].copy()
        write_plotfile(path, data)
        with self.assertRaisesRegex(steer_plot.PlotError, "not a mesh"):
            steer_plot.Run(path)

    def test_mesh_from_z_and_detj(self):
        np.testing.assert_allclose(self.plt7.ground, ground(self.x, self.y)[:, :, 0], atol=1e-10)
        np.testing.assert_allclose(self.plt7.z_hi[:, :, -1], HI[2], atol=1e-10)
        np.testing.assert_allclose(self.plt7.z_hi[:, :, :-1], self.plt7.z_lo[:, :, 1:], atol=1e-10)
        np.testing.assert_allclose(self.plt7.x, self.x[:, 0, 0])
        np.testing.assert_allclose(self.plt7.y, self.y[0, :, 0])

    def test_turbulence_plotfile_needs_the_mesh(self):
        turb = os.path.join(self.dir, "run", "turb00009")
        with self.assertRaisesRegex(steer_plot.PlotError, "mesh"):
            steer_plot.Run(turb)
        run = steer_plot.Run(turb, mesh=os.path.join(self.dir, "run"))
        np.testing.assert_allclose(run.at_height("Kmv", height=50.0), 20.0, atol=1e-10)
        self.assertNotIn("speed", run.variables())
        self.assertIn("detJ", run.variables())
        global LO
        keep, LO = LO, (0.0, 0.0, 0.0)               # the same cells on another domain
        try:
            write_plotfile(os.path.join(self.dir, "moved", "plt00001"), self.data)
        finally:
            LO = keep
        with self.assertRaisesRegex(steer_plot.PlotError, "--mesh .* another domain"):
            steer_plot.Run(turb, mesh=os.path.join(self.dir, "moved", "plt00001"))

    # ---- slices ----------------------------------------------------------------------------------------
    def test_height_above_the_ground_follows_the_terrain(self):
        np.testing.assert_allclose(self.plt7.at_height("u", height=80.0), 2.8, atol=1e-12)
        np.testing.assert_allclose(self.plt7.at_height("agl", height=80.0), 80.0, atol=1e-10)
        s = self.plt7.at_height("speed", height=80.0)        # of the cells' speeds, not of interpolated u and v
        k = (self.plt7.agl[2, 3] <= 80.0).sum() - 1
        a = self.plt7.agl[2, 3]
        w = (80.0 - a[k]) / (a[k + 1] - a[k])
        sp = np.hypot(self.data["u"], self.data["v"])[2, 3]
        self.assertAlmostEqual(s[2, 3], (1 - w) * sp[k] + w * sp[k + 1], places=12)
        v = self.plt7.at_height("v", height=80.0)        # v is linear in z, so it shows the ground under the slice
        np.testing.assert_allclose(v, 3.0 - 0.005 * (80.0 + self.plt7.ground), atol=1e-12)

    def test_absolute_height(self):
        np.testing.assert_allclose(self.plt7.at_height("v", height=200.0, absolute=True), 2.0, atol=1e-12)
        u = self.plt7.at_height("u", height=200.0, absolute=True)
        np.testing.assert_allclose(u, 2.0 + 0.01 * (200.0 - self.plt7.ground), atol=1e-12)

    def test_blank_outside_the_cell_centres(self):
        first = self.plt7.agl[:, :, 0]
        self.assertTrue(np.isnan(self.plt7.at_height("u", height=0.5 * first.min())).all())
        self.assertTrue(np.isnan(self.plt7.at_height("u", height=399.0)).all())
        low = self.plt7.at_height("u", height=float(np.median(self.z[:, :, 0])), absolute=True)
        self.assertTrue(np.isnan(low).any() and np.isfinite(low).any())     # blank where the ground is higher
        self.assertTrue(np.isnan(self.plt7.at_height("u", height=5.0, absolute=True)).all())   # under every ground
        for k in (0, NZ - 1):                         # exactly at the lowest and at the highest centre: a value
            h = float(self.plt7.agl[1, 1, k])
            self.assertEqual(self.plt7.at_height("u", height=h)[1, 1], self.data["u"][1, 1, k])

    def test_level_and_terrain(self):
        np.testing.assert_allclose(self.plt7.at_height("theta", level=3), self.data["theta"][:, :, 3], atol=1e-12)
        np.testing.assert_allclose(self.plt7.at_height("terrain"), self.plt7.ground)
        got = self.plt7.at_height("theta", level=3)
        got[:] = 0.0                                  # what is returned is a copy
        agl, z, col = self.plt7.column("theta", 0.0, 0.0)
        col[:] = 0.0
        np.testing.assert_allclose(self.plt7.field("theta"), self.data["theta"], atol=1e-12)

    def test_direction_is_where_the_wind_comes_from(self):
        d = steer_plot.wind_direction(np.array([1.0, 0.0, -1.0, 0.0, -1.0]), np.array([0.0, 1.0, 0.0, -1.0, -1.0]))
        np.testing.assert_allclose(d, [270.0, 180.0, 90.0, 0.0, 45.0], atol=1e-12)

    def test_direction_is_interpolated_through_u_and_v(self):
        data = dict(self.data)
        k = np.arange(NZ)[None, None, :] * np.ones_like(self.z)
        ang = np.radians(np.where(k % 2 == 0, 350.0, 10.0))          # from 350 and from 10 degrees, alternately
        data["u"], data["v"] = -np.sin(ang), -np.cos(ang)
        path = os.path.join(self.dir, "wrap", "plt00001")
        write_plotfile(path, data)
        run = steer_plot.Run(path)
        mid = 0.5 * (run.agl[0, 0, 2] + run.agl[0, 0, 3])
        d = run.at_height("direction", height=float(mid))[0, 0]
        self.assertLess(min(d, 360.0 - d), 1e-9)                     # 0 (north), not the 180 of averaged angles
        np.testing.assert_allclose(run.field("direction")[:, :, 0], 350.0, atol=1e-9)

    def test_section_is_the_row_of_cells_on_its_own_heights(self):
        s, s2d, z2d, values, g = self.plt7.section("u", "xz", 120.0)          # y = 120 is in row 2 (100 to 200)
        self.assertEqual((s, values.shape, z2d.shape), ("x", (NX, NZ), (NX + 1, NZ + 1)))
        np.testing.assert_allclose(values, self.data["u"][:, 2, :], atol=1e-12)
        np.testing.assert_allclose(s2d[:, 0], LO[0] + np.arange(NX + 1) * DX[0])
        np.testing.assert_allclose(g[1:-1], ground(s2d[1:-1, 0], 150.0), atol=1e-10)   # linear ground: exact
        np.testing.assert_allclose(z2d[:, -1], HI[2], atol=1e-10)
        s, s2d, z2d, values, g = self.plt7.section("v", "yz", -299.0)
        self.assertEqual((s, values.shape), ("y", (NY, NZ)))
        np.testing.assert_allclose(values, self.data["v"][0, :, :], atol=1e-12)
        np.testing.assert_allclose(s2d[:, 0], LO[1] + np.arange(NY + 1) * DX[1])

    def test_cell_index_at_the_domain_edges(self):
        self.assertEqual((self.plt7.index_x(LO[0]), self.plt7.index_x(HI[0]), self.plt7.index_y(HI[1])),
                         (0, NX - 1, NY - 1))
        self.assertEqual(self.plt7.index_x(-100.0), 2)                # a cell's low edge belongs to the cell
        self.assertEqual((self.plt7.index_x(-1.0), self.plt7.index_y(199.0)), (2, 2))    # the cell, not the nearest
        for bad in (HI[0] + 1.0, LO[0] - 1.0, float("nan")):
            with self.assertRaisesRegex(steer_plot.PlotError, "--x"):
                self.plt7.index_x(bad)

    # ---- pictures --------------------------------------------------------------------------------------
    def test_xy_picture_carries_the_slice_the_limits_and_the_colormap(self):
        fig, ax, values = steer_plot.plot_xy(self.plt7, "v", height=80.0, cmap="magma", vmin=1.0, vmax=4.0)
        mesh_ = ax.collections[0]
        self.assertEqual(mesh_.get_cmap().name, "magma")
        self.assertEqual(tuple(mesh_.get_clim()), (1.0, 4.0))
        np.testing.assert_allclose(np.asarray(mesh_.get_array()).reshape(NY, NX), values.T)
        xy = mesh_.get_coordinates()                                  # [ny+1, nx+1, 2]: the cell edges
        np.testing.assert_allclose(xy[0, :, 0], LO[0] + np.arange(NX + 1) * DX[0])
        np.testing.assert_allclose(xy[:, 0, 1], LO[1] + np.arange(NY + 1) * DX[1])
        self.assertEqual(len(fig.axes), 2)                            # the slice and its colour bar
        self.assertGreater(len(ax.collections), 1)                    # ground contours over the slice
        _, ax2, _ = steer_plot.plot_xy(self.plt7, "v", height=80.0, terrain_contours=False, colorbar=False)
        self.assertEqual((len(ax2.collections), len(ax2.figure.axes)), (1, 1))
        self.assertEqual((ax.get_xlabel(), ax.get_ylabel()), ("x (m)", "y (m)"))

    def test_default_colours_follow_the_variable(self):
        _, ax, values = steer_plot.plot_xy(self.plt7, "w", level=0)
        self.assertEqual(ax.collections[0].get_cmap().name, "RdBu_r")
        self.assertEqual(tuple(ax.collections[0].get_clim()), (-0.1, 0.1))           # symmetric about zero
        _, ax, values = steer_plot.plot_xy(self.plt7, "v", level=0)       # v > 0 everywhere here: one hue
        self.assertGreater(float(values.min()), 0.0)
        self.assertEqual(ax.collections[0].get_cmap().name, "viridis")
        self.assertEqual(tuple(ax.collections[0].get_clim()), (float(values.min()), float(values.max())))
        self.assertEqual(steer_plot.colour_limits("z_velocity", np.array([-1.0, 3.0])), (-3.0, 3.0))
        self.assertEqual(steer_plot.default_cmap("z_velocity", np.array([-1.0, 3.0])), "RdBu_r")
        self.assertEqual(steer_plot.colour_limits("theta", np.array([-1.0, 3.0])), (-1.0, 3.0))
        _, ax, _ = steer_plot.plot_xy(self.plt7, "direction", height=80.0)
        self.assertEqual((ax.collections[0].get_cmap().name, tuple(ax.collections[0].get_clim())),
                         ("twilight", (0.0, 360.0)))
        _, ax, values = steer_plot.plot_xy(self.plt7, "speed", height=80.0, vmax=9.0)
        self.assertEqual(ax.collections[0].get_cmap().name, "viridis")
        self.assertEqual(tuple(ax.collections[0].get_clim()), (float(values.min()), 9.0))

    def test_section_picture(self):
        fig, ax, values = steer_plot.plot_section(self.plt7, "u", "xz", 120.0, zmax=300.0, vmin=2.0, vmax=6.0)
        self.assertEqual((ax.get_xlabel(), ax.get_ylabel(), ax.get_ylim()[1]), ("x (m)", "z (m)", 300.0))
        self.assertEqual(tuple(ax.collections[0].get_clim()), (2.0, 6.0))
        np.testing.assert_allclose(np.asarray(ax.collections[0].get_array()).reshape(NX, NZ), values)
        _, ax, values = steer_plot.plot_section(self.plt7, "u", "xz", 120.0, zmax=100.0)
        z2d = self.plt7.section("u", "xz", 120.0)[2]
        seen = values[0.5 * (z2d[:-1, :-1] + z2d[1:, :-1]) < 100.0]   # limits from the cells in the picture
        self.assertEqual(tuple(ax.collections[0].get_clim()), (float(seen.min()), float(seen.max())))
        self.assertLess(float(seen.max()), float(values.max()))
        _, ax, _ = steer_plot.plot_section(self.plt7, "u", "yz", 120.0)
        np.testing.assert_allclose(ax.collections[0].get_coordinates()[:, 0, 0], LO[1] + np.arange(NY + 1) * DX[1])

    def test_profile_and_line_data(self):
        other = steer_plot.Run(os.path.join(self.dir, "run", "plt00003"), label="zeros")
        fig, ax, out = steer_plot.plot_profile([self.plt7, other], "u", 10.0, 120.0)
        self.assertEqual(len(ax.lines), 2)
        np.testing.assert_allclose(ax.lines[0].get_xdata(), self.data["u"][3, 2, :])
        np.testing.assert_allclose(ax.lines[0].get_ydata(), self.plt7.agl[3, 2, :])
        self.assertEqual([t.get_text() for t in ax.get_legend().get_texts()][1], "zeros")
        fig, ax, out = steer_plot.plot_line(self.plt7, "theta", "x", 120.0, height=80.0)
        np.testing.assert_allclose(ax.lines[0].get_xdata(), self.plt7.x)
        np.testing.assert_allclose(ax.lines[0].get_ydata(), 300.0 + 0.001 * self.plt7.x + 0.002 * 150.0, atol=1e-10)
        fig, ax, out = steer_plot.plot_line(self.plt7, "v", "y", 10.0, height=200.0, absolute=True)
        np.testing.assert_allclose(out[0][1], 2.0, atol=1e-12)
        fig, ax, out = steer_plot.plot_line(self.plt7, "theta", "y", 150.0, level=1)     # x = 150: column 4
        np.testing.assert_allclose(out[0][0], self.plt7.y)
        np.testing.assert_allclose(out[0][1], 300.0 + 0.001 * 150.0 + 0.002 * self.plt7.y, atol=1e-10)
        fig, ax, out = steer_plot.plot_profile(self.plt7, "v", 10.0, 120.0, absolute=True, zmax=150.0)
        np.testing.assert_allclose(out[0][0], self.z[3, 2, :])
        self.assertEqual((ax.get_ylabel(), ax.get_ylim()[1]), ("z (m)", 150.0))
        low = self.data["v"][3, 2, :][self.z[3, 2, :] <= 150.0]
        self.assertTrue(low.min() - 0.5 < ax.get_xlim()[0] < low.min() and low.max() < ax.get_xlim()[1])
        fig, ax, out = steer_plot.plot_line(self.plt7, "terrain", "x", 120.0)
        np.testing.assert_allclose(out[0][1], self.plt7.ground[:, 2])

    # ---- requests that are refused ---------------------------------------------------------------------
    def test_refusals_name_the_argument(self):
        r = self.plt7
        for pattern, call in (
                ("--height", lambda: r.at_height("u")),
                ("--height", lambda: r.at_height("u", height=80.0, level=1)),
                ("--height", lambda: r.at_height("terrain", height=float("nan"))),
                ("--height 0 is outside", lambda: steer_plot.plot_line(r, "u", "x", 0.0, height=0.0)),
                ("--level", lambda: r.at_height("u", level=2.0)),
                ("--level", lambda: r.at_height("u", level=True)),
                ("--vmin 50 must be below the highest", lambda: steer_plot.plot_xy(r, "u", height=80.0, vmin=50.0)),
                ("--vmax -1 must be above the lowest", lambda: steer_plot.plot_xy(r, "u", height=80.0, vmax=-1.0)),
                ("--zmax", lambda: steer_plot.plot_profile(r, "u", 0.0, 0.0, zmax=1.0)),
                ("--cmap", lambda: steer_plot.plot_xy(r, "u", height=80.0, cmap="nope")),
                ("--height", lambda: r.at_height("u", height=-1.0)),
                ("--height", lambda: r.at_height("u", height=float("nan"))),
                ("--level", lambda: r.at_height("u", level=NZ)),
                ("--absolute", lambda: r.at_height("u", level=1, absolute=True)),
                ("--var", lambda: r.field("nope")),
                ("--y", lambda: r.section("u", "xz", 1e9)),
                ("--vmin", lambda: steer_plot.plot_xy(r, "u", height=80.0, vmin=5.0, vmax=5.0)),
                ("--vmax", lambda: steer_plot.plot_xy(r, "u", height=80.0, vmax=float("nan"))),
                ("--zmax", lambda: steer_plot.plot_section(r, "u", "xz", 0.0, zmax=-5.0)),
                ("--along", lambda: steer_plot.plot_line(r, "u", "z", 0.0, height=80.0)),
                ("--height 5 is outside", lambda: steer_plot.plot_xy(r, "u", height=5.0, absolute=True)),
                ("terrain", lambda: steer_plot.plot_section(r, "terrain", "xz", 0.0))):
            with self.assertRaisesRegex(steer_plot.PlotError, pattern):
                call()
        self.assertEqual(plt.get_fignums(), [])       # a refused request leaves no figure behind

    def test_command_line(self):
        run = os.path.join(self.dir, "run")
        out = os.path.join(self.dir, "p.png")
        for args in (["xy", run, "--var", "speed", "--height", "80"],
                     ["xz", run, "--var", "w", "--y", "0", "--cmap", "PuOr", "--vmin", "-1", "--vmax", "1"],
                     ["yz", run, "--var", "theta", "--x", "0", "--zmax", "200"],
                     ["profile", run, run, "--var", "direction", "--x", "0", "--y", "0", "--label", "a",
                      "--label", "b"],
                     ["line", run, "--var", "terrain", "--along", "y", "--x", "0"],
                     ["xy", run, "--var", "terrain"]):
            if os.path.exists(out):
                os.remove(out)
            self.assertEqual(quiet(steer_plot.main, args + ["-o", out])[0], 0)
            with open(out, "rb") as f:
                self.assertEqual(f.read(8), b"\x89PNG\r\n\x1a\n")
        for pattern, args in (("--cmap", ["xy", run, "--var", "u", "--height", "80", "--cmap", "nope"]),
                              ("--y", ["line", run, "--var", "u", "--along", "x", "--x", "0", "--height", "80"]),
                              ("--label", ["profile", run, "--var", "u", "--x", "0", "--y", "0", "--label", "a",
                                           "--label", "b"]),
                              ("--dpi", ["xy", run, "--var", "u", "--height", "80", "--dpi", "0"]),
                              ("--dpi", ["xy", run, "--var", "u", "--height", "80", "--dpi", "inf"]),
                              ("not a readable plotfile", ["xy", os.path.join(run, "chk00007"), "--var", "u",
                                                           "--height", "80"]),
                              ("no such plotfile", ["xy", run + "_none", "--var", "u", "--height", "80"])):
            with self.assertRaises(SystemExit) as stop:
                steer_plot.main(args + ["-o", out])
            self.assertIn(pattern, str(stop.exception))
        with self.assertRaises(SystemExit) as stop:
            steer_plot.main(["xy", run, "--var", "u", "--height", "80", "-o", os.path.join(self.dir, "none", "p.png")])
        self.assertIn("-o ", str(stop.exception))
        self.assertEqual(plt.get_fignums(), [])       # written or refused, the command line keeps no figure
        self.assertIn("%d x %d x %d" % (NX, NY, NZ), steer_plot.info(self.plt7))

    # ---- solid cells -----------------------------------------------------------------------------------
    def test_blank_solid(self):
        """Columns with 0 to 3 solid cells (building_beta = 1) and a cut cell (0.99) above them."""
        depth = np.add.outer(np.arange(NX), np.arange(NY)) % 4
        k = np.arange(NZ)[None, None, :]
        beta = np.where(k < depth[:, :, None], 1.0, np.where(k == depth[:, :, None], 0.99, 0.0))
        solid = beta == 1.0
        path = os.path.join(self.dir, "immersed", "plt00001")
        write_plotfile(path, dict(self.data, building_beta=beta))
        raw, run = steer_plot.Run(path), steer_plot.Run(path, blank_solid=True)
        self.assertIsNone(raw.solid)
        np.testing.assert_array_equal(run.field("u"), self.data["u"])          # field() is not blanked

        for level in (0, 2, 3):
            got = run.at_height("u", level=level)
            np.testing.assert_array_equal(np.isnan(got), solid[:, :, level])
            np.testing.assert_array_equal(got[~solid[:, :, level]], self.data["u"][:, :, level][~solid[:, :, level]])
        h = 60.0                                   # blank exactly where the cell centre below it is solid
        below = (run.agl <= h).sum(axis=2) - 1
        blank = np.take_along_axis(solid, below[:, :, None], axis=2)[:, :, 0]
        self.assertTrue(blank.any() and not blank.all())
        for var in ("u", "speed", "direction"):
            got, plain = run.at_height(var, height=h), raw.at_height(var, height=h)
            np.testing.assert_array_equal(np.isnan(got), blank)
            np.testing.assert_array_equal(got[~blank], plain[~blank])
        differ = 0                                 # the same for heights above the datum
        for hz in np.linspace(40.0, 120.0, 17):
            below = (run.z <= hz).sum(axis=2) - 1
            blank = (below < 0) | np.take_along_axis(solid, np.maximum(below, 0)[:, :, None], axis=2)[:, :, 0]
            np.testing.assert_array_equal(np.isnan(run.at_height("u", height=hz, absolute=True)), blank)
            differ += np.any(np.isnan(run.at_height("u", height=hz)) != blank)
        self.assertGreater(differ, 0)              # else the two kinds of height are not told apart
        np.testing.assert_array_equal(run.at_height("terrain"), raw.at_height("terrain"))
        i, j = np.argwhere(depth == 3)[0]
        centre = run.agl[i, j, 3]                  # the open cell on the solid ones, at its centre
        for off, open_ in ((0.0, True), (-1e-6, True), (-0.5, False)):       # m; round-off, then a real weight
            self.assertEqual(np.isfinite(run.at_height("u", height=centre + off)[i, j]), open_)
        np.testing.assert_array_equal(np.isnan(run.column("u", self.x[i, 0, 0], self.y[0, j, 0])[2]), np.arange(NZ) < 3)
        for plane, at, cut in (("xz", self.y[0, 1, 0], solid[:, 1]), ("yz", self.x[4, 0, 0], solid[4])):
            _, ax, values = steer_plot.plot_section(run, "u", plane, at)
            np.testing.assert_array_equal(np.isnan(values), cut)
            shade = ax.collections[1].get_array()                  # the solid cells, in the ground's colour
            self.assertEqual(matplotlib.colors.to_hex(ax.collections[1].get_cmap()(0)), steer_plot.GROUND_COLOUR)
            self.assertEqual(ax.collections[0].get_clim(), (np.nanmin(values), np.nanmax(values)))
            np.testing.assert_array_equal(~np.ma.getmaskarray(shade).reshape(cut.shape), cut)

        # A plotfile without the variable: --mesh's is used; with none anywhere the picture is the plain one.
        turb = steer_plot.Run(os.path.join(self.dir, "run", "turb00009"), mesh=path, blank_solid=True)
        np.testing.assert_array_equal(np.isnan(turb.at_height("Kmv", level=1)), solid[:, :, 1])
        own = os.path.join(self.dir, "own_fraction", "plt00001")       # the plotfile's own comes first
        write_plotfile(own, dict(self.data, building_beta=0.0 * beta))
        self.assertFalse(steer_plot.Run(own, mesh=path, blank_solid=True).solid.any())
        none = steer_plot.Run(os.path.join(self.dir, "run"), blank_solid=True)
        self.assertIsNone(none.solid)
        np.testing.assert_array_equal(none.at_height("u", height=h), self.plt7.at_height("u", height=h))

        import contextlib
        import io
        out = os.path.join(self.dir, "solid.png")
        for folder, noted in (("immersed", False), ("run", True)):
            for args in (["xz", "--y", "0"], ["yz", "--x", "0"], ["xy", "--height", "60"],
                         ["profile", "--x", "0", "--y", "0"], ["line", "--along", "x", "--y", "0", "--level", "3"]):
                err = io.StringIO()
                with contextlib.redirect_stderr(err):
                    quiet(steer_plot.main, [args[0], os.path.join(self.dir, folder), "--var", "u", "--blank-solid",
                                            "-o", out] + args[1:])
                self.assertEqual("no building_beta" in err.getvalue(), noted)
        full = os.path.join(self.dir, "all_solid", "plt00001")
        write_plotfile(full, dict(self.data, building_beta=np.ones_like(beta)))
        full = steer_plot.Run(full, blank_solid=True)
        plt.close("all")
        for pattern, call in (
                ("60 m above the ground is inside solid.*--blank-solid",
                 lambda: steer_plot.plot_xy(full, "u", height=h)),
                ("--height 9999 is outside.* to ", lambda: steer_plot.plot_xy(full, "u", height=9999.0)),
                ("section are solid.*--blank-solid", lambda: steer_plot.plot_section(full, "u", "xz", 0.0)),
                ("below --zmax 20 .*--blank-solid", lambda: steer_plot.plot_section(full, "u", "yz", 0.0, zmax=20.0)),
                ("column; .*--blank-solid", lambda: steer_plot.plot_profile(full, "u", 0.0, 0.0)),
                ("column below --zmax 50; ", lambda: steer_plot.plot_profile(full, "u", 0.0, 0.0, zmax=50.0)),
                ("level 1 is inside solid", lambda: steer_plot.plot_line(full, "u", "x", 0.0, level=1)),
                ("line: level 1 has no value.*--blank-solid",
                 lambda: steer_plot.plot_line([full, full], "u", "x", 0.0, level=1))):
            with self.assertRaisesRegex(steer_plot.PlotError, pattern):
                call()
        self.assertEqual(plt.get_fignums(), [])

        # Beside a run with values a solid run is an empty line; a value between two blanks gets a marker.
        _, ax, out2 = steer_plot.plot_line([none, full], "u", "x", 0.0, level=1)
        self.assertEqual([int(np.isfinite(a).sum()) for _, a in out2], [NX, 0])
        self.assertEqual(ax.lines[0].get_marker(), "None")
        street = np.ones_like(beta)
        street[2] = 0.0
        write_plotfile(os.path.join(self.dir, "street", "plt00001"), dict(self.data, building_beta=street))
        _, ax, _ = steer_plot.plot_line(steer_plot.Run(os.path.join(self.dir, "street"), blank_solid=True), "u", "x",
                                        0.0, level=1)
        self.assertEqual((ax.lines[0].get_marker(), ax.lines[0].get_markevery()), ("o", [2]))

        err = io.StringIO()                         # the note names every plotfile without the variable
        with contextlib.redirect_stderr(err):
            quiet(steer_plot.main, ["line", path, os.path.join(self.dir, "run"), "--var", "u", "--along", "x", "--y",
                                    "0", "--level", "3", "--blank-solid", "-o", out])
        self.assertEqual(err.getvalue().count("no building_beta"), 1)
        self.assertIn("plt00007", err.getvalue())

    # ---- notebooks -------------------------------------------------------------------------------------
    def test_jupyter_notebook_cells_run(self):
        """The code cells of notebooks/steer_plot.ipynb, run in order in one namespace on the hand-made run."""
        import json
        book = os.path.join(os.path.dirname(os.path.abspath(__file__)), "notebooks", "steer_plot.ipynb")
        with open(book) as f:
            nb = json.load(f)
        cells = ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"]
        self.assertGreaterEqual(len(cells), 6)
        for c in nb["cells"]:
            self.assertFalse(c.get("outputs"), "the notebook is committed without outputs")
        here, old = os.getcwd(), os.environ.get("STEER_PLOTFILE")
        os.environ["STEER_PLOTFILE"] = os.path.join(self.dir, "run")
        os.chdir(os.path.dirname(book))
        try:
            space = {"__name__": "__main__"}
            for n, src in enumerate(cells):
                quiet(exec, compile(src, "%s cell %d" % (os.path.basename(book), n), "exec"), space)
        finally:
            os.chdir(here)
            if old is None:
                del os.environ["STEER_PLOTFILE"]
            else:
                os.environ["STEER_PLOTFILE"] = old
        self.assertEqual(os.path.basename(space["run"].path), "plt00007")
        self.assertGreaterEqual(len(plt.get_fignums()), 5)

    def test_marimo_notebook_cells_run(self):
        """notebooks/steer_plot_marimo.py run as a script (every cell once); skipped without marimo."""
        try:
            import marimo  # noqa: F401
        except ImportError:
            self.skipTest("marimo is not installed")
        import subprocess
        book = os.path.join(os.path.dirname(os.path.abspath(__file__)), "notebooks", "steer_plot_marimo.py")
        env = dict(os.environ, STEER_PLOTFILE=os.path.join(self.dir, "run"), MPLBACKEND="Agg",
                   PYTHONDONTWRITEBYTECODE="1", STEER_PLOT_SELFTEST="1")     # a plot that fails stops the run
        done = subprocess.run([sys.executable, book], env=env, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        env["STEER_PLOTFILE"] = os.path.join(self.dir, "run", "chk00007")
        done = subprocess.run([sys.executable, book], env=env, capture_output=True, text=True)
        self.assertNotEqual(done.returncode, 0, "a plotfile that cannot be read must stop the self-test run")


if __name__ == "__main__":
    unittest.main()
