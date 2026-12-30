"""One HRRR forecast hour as fields a STEER case can use: the download, the winds, temperature and turbulence by height
above ground, the ground heat flux, the pressure-gradient force, and a checkpoint filled with them.

Everything is in the case's frame: UTM of the centre's zone minus the centre, x east, y north (m).
"""
import math
import os
import re
import sys
import warnings
import zipfile

import numpy as np

from . import geo
from .errors import CaseError

G, RD, CP, LV, KAPPA = 9.81, 287.04, 1004.6, 2.5e6, 0.2857
DH = 2.0                                   # spacing of the height table (m)
HRRR_CELL = 3000.0                         # HRRR's grid spacing (m)
CLOUD = 1.0e-5                             # cloud water that counts as cloud (kg/kg)


class LibraryMessages:
    """Sends what the GRIB library prints (thousands of equal lines) to a file; Python's own errors still show."""

    def __init__(self, path):
        self.path = path

    def __enter__(self):
        sys.stderr.flush()
        self.keep = os.dup(2)
        with open(self.path, "w") as f:
            os.dup2(f.fileno(), 2)

    def __exit__(self, *_):
        sys.stderr.flush()
        os.dup2(self.keep, 2)
        os.close(self.keep)


def fetch(cycle, lead, lat0, lon0, out, grib_dir):
    """Download the native-level and surface fields of one forecast hour and cut out 50 km around the centre."""
    warnings.filterwarnings("ignore")
    try:
        from herbie import Herbie
        import cfgrib  # noqa: F401 (herbie reads the files with it)
    except ImportError:
        raise CaseError("the HRRR download needs herbie-data and cfgrib (pip install herbie-data cfgrib; not in the Windows package); or give a "
                        "cut-out made earlier with --hrrr") from None
    half_km = 50.0
    res, cut = {}, None
    for product, search, prefix in (
            ("nat", r":(UGRD|VGRD|HGT|TMP|SPFH|PRES|VVEL|DZDT|TKE|CLMR|CLWMR):\d+ hybrid level", "nat_"),
            ("sfc", r":(SHTFL|LHTFL|FRICV|HPBL|SFCR):|:HGT:surface|:(TMP|SPFH):2 m|:(PRES|TMP):surface|:(UGRD|VGRD):10 m",
             "sfc_")):
        try:
            h = Herbie(cycle, model="hrrr", product=product, fxx=lead, save_dir=grib_dir, verbose=False)
            dss = h.xarray(search, remove_grib=False)
        except Exception as error:                     # not in the archive, no network, a damaged file
            raise CaseError(f"--valid, --lead: the HRRR download failed for cycle {cycle} UTC, forecast hour {lead}: "
                            f"{type(error).__name__}: {error}") from error
        for ds in dss if isinstance(dss, list) else [dss]:
            if cut is None:
                lat = ds.latitude.values
                lon = np.where(ds.longitude.values > 180, ds.longitude.values - 360, ds.longitude.values)
                d2 = (lat - lat0) ** 2 + ((lon - lon0) * math.cos(math.radians(lat0))) ** 2
                j, i = np.unravel_index(np.argmin(d2), d2.shape)
                n = int(math.ceil(half_km * 1000.0 / HRRR_CELL)) + 2
                if min(j - n, i - n) < 0 or j + n >= lat.shape[0] or i + n >= lat.shape[1]:
                    raise CaseError("--lat, --lon: the site is outside HRRR's grid, or less than 57 km from its edge")
                cut = (slice(j - n, j + n + 1), slice(i - n, i + n + 1))
                res["lat"], res["lon"] = lat[cut], lon[cut]
            for name in ds.data_vars:
                a = ds[name].values
                key = "sfc_tskin" if prefix + name == "sfc_t" else prefix + name     # the ground's temperature
                res[key] = a[(slice(None),) + cut] if a.ndim == 3 else a[cut]
    absent = [k for k in NEEDED + ["sfc_tskin"] if k not in res]
    if absent:                                 # the GRIB library named a field otherwise, or the file lacks it
        raise CaseError(f"the HRRR download for cycle {cycle} UTC, forecast hour {lead}, has no {', '.join(absent)}")
    np.savez_compressed(out + ".part.npz", **res)
    os.replace(out + ".part.npz", out)         # never half a file under the final name


NEEDED = ["lat", "lon"] + ["nat_" + v for v in ("u", "v", "w", "t", "pres", "q", "tke", "clwmr")] + \
         ["sfc_" + v for v in ("orog", "fsr", "fricv", "blh", "ishf", "slhtf", "sp", "t2m", "sh2", "u10", "v10")]


class Hrrr:
    """The cut-out as functions of x, y (UTM minus the centre, m) and height above ground.

    The levels' heights come from their pressures by the hydrostatic relation, not from HRRR's own height field: that
    one puts the first level about 2 m higher than the pressures do, and than HRRR's 10 m wind implies.
    Winds are turned from HRRR's grid to UTM. theta is virtual. w = -omega / (rho g). Below the first level (8 to 9 m)
    the wind follows a neutral log law with HRRR's z0, theta and k are constant, and w falls to zero.
    """

    def __init__(self, npz, lat0, lon0, top=9000.0):
        try:
            with np.load(npz) as cut_out:
                d = self.d = {name: cut_out[name] for name in cut_out.files}
        except (OSError, ValueError, zipfile.BadZipFile) as error:
            raise CaseError(f"{npz}: not a readable HRRR cut-out ({error})") from error
        missing = [k for k in NEEDED if k not in d]
        if missing:
            raise CaseError(f"{npz}: HRRR fields missing: {' '.join(missing)}")
        e0, n0, zone, south = geo.latlon_to_utm(lat0, lon0)
        nk = d["nat_u"].shape[0]
        lat, lon = d["lat"].ravel(), d["lon"].ravel()
        e, n = geo.latlon_to_utm(lat, lon, zone, south)[:2]
        self.x, self.y = e - e0, n - n0
        # HRRR grid -> earth (Lambert, true latitude 38.5, central longitude -97.5) -> UTM grid
        self._a = np.radians(math.sin(math.radians(38.5)) * (lon + 97.5))
        self._c = np.arctan(np.tan(np.radians(lon - ((zone - 1) * 6 - 180 + 3))) * np.sin(np.radians(lat)))
        f = lambda name: d[name].reshape(nk, -1)
        s = lambda name: d[name].ravel()
        p, T, q = f("nat_pres"), f("nat_t"), f("nat_q")
        u, v = self.turn(f("nat_u"), f("nat_v"))
        w = -f("nat_w") * RD * T * (1 + 0.61 * q) / (p * G)
        theta = T * (1e5 / p) ** KAPPA * (1 + 0.61 * q)
        lnp, tv = np.log(p), T * (1 + 0.61 * q)
        h = np.empty(p.shape)
        h[0] = RD * tv[0] / G * (np.log(s("sfc_sp")) - lnp[0])
        h[1:] = h[0] + np.cumsum(RD * 0.5 * (tv[1:] + tv[:-1]) / G * (lnp[:-1] - lnp[1:]), axis=0)
        self.h, self.ground = h, s("sfc_orog")
        self.z0 = z0 = np.maximum(s("sfc_fsr"), 1.0e-4)      # HRRR gives 0 over water
        self.zi, self.cloud = s("sfc_blh"), f("nat_clwmr")
        self.near = (np.abs(self.x) < 14000) & (np.abs(self.y) < 14000)
        self.hg = np.arange(0.0, max(9000.0, top + 100.0) + DH, DH)
        self.tab, self._interp = {}, {}
        for name, a in (("u", u), ("v", v), ("w", w), ("theta", theta), ("tke", np.maximum(f("nat_tke"), 1e-4))):
            self.add(name, a)
            for c in range(h.shape[1]):
                below = self.hg < h[0, c]
                if name in ("u", "v"):
                    zz = np.maximum(self.hg[below], z0[c] * 1.0001)
                    self.tab[name][c, below] = a[0, c] * np.log(zz / z0[c]) / math.log(h[0, c] / z0[c])
                elif name == "w":
                    self.tab[name][c, below] = a[0, c] * self.hg[below] / h[0, c]

    def turn(self, gx, gy):
        e = gx * np.cos(self._a) + gy * np.sin(self._a)
        n = -gx * np.sin(self._a) + gy * np.cos(self._a)
        return e * np.cos(self._c) - n * np.sin(self._c), e * np.sin(self._c) + n * np.cos(self._c)

    def add(self, name, a):
        self.tab[name] = np.array([np.interp(self.hg, self.h[:, c], a[:, c]) for c in range(a.shape[1])])

    def horizontal(self, name, x2, y2):
        from scipy.interpolate import LinearNDInterpolator
        if name not in self._interp:
            self._interp[name] = LinearNDInterpolator(np.column_stack([self.x, self.y]), self.tab[name])
        g = self._interp[name](np.column_stack([x2.ravel(), y2.ravel()]))
        if np.isnan(g).any():
            raise CaseError("the mesh reaches outside the HRRR cut-out")
        return g.reshape(x2.shape + (self.hg.size,))

    def at(self, name, x2, y2, h3):
        """name at points x2, y2 [ny, nx] and heights above ground h3 [nz, ny, nx]."""
        g = self.horizontal(name, x2, y2)
        s = np.clip(h3 / DH, 0.0, self.hg.size - 1.000001)
        i0 = s.astype(int)
        t = s - i0
        jj, ii = np.meshgrid(np.arange(x2.shape[0]), np.arange(x2.shape[1]), indexing="ij")
        return (1 - t) * g[jj[None], ii[None], i0] + t * g[jj[None], ii[None], i0 + 1]

    def mean_theta(self, half, zero, levels):
        """The mean virtual potential temperature within half (m) of the centre at the altitudes zero + levels (m).

        Columns whose ground is higher are left out; below the lowest ground its surface value goes on."""
        m = np.flatnonzero((np.abs(self.x) <= half) & (np.abs(self.y) <= half))
        lowest = self.ground[m].min()
        out = []
        for level in levels:
            z = max(zero + level, lowest)
            out.append(float(np.mean([np.interp(z - self.ground[c], self.hg, self.tab["theta"][c])
                                      for c in m if self.ground[c] <= z])))
        return out

    def heat_flux(self):
        """The flux of virtual potential temperature at the ground (K m/s, upward > 0) from HRRR's two heat fluxes."""
        s = lambda name: self.d["sfc_" + name].ravel()
        T2, q2, ps = s("t2m"), s("sh2"), s("sp")
        rho = ps / (RD * T2 * (1 + 0.61 * q2))
        thv2 = T2 * (1e5 / (ps * np.exp(-G * 2 / (RD * T2)))) ** KAPPA * (1 + 0.61 * q2)
        return s("ishf") / (rho * CP) * (1e5 / ps) ** KAPPA * (1 + 0.61 * q2) + 0.61 * thv2 * s("slhtf") / (rho * LV)

    def ground_theta(self):
        """The ground's virtual potential temperature (K) from HRRR's ground temperature and surface pressure, with the
        2 m humidity. None for a cut-out made before the download kept the ground temperature."""
        if "sfc_tskin" not in self.d:
            return None
        s = lambda name: self.d["sfc_" + name].ravel()
        return s("tskin") * (1e5 / s("sp")) ** KAPPA * (1 + 0.61 * s("sh2"))

    def pressure_force(self):
        """-(1/rho) grad p at constant altitude, added to the tables as pgx and pgy.

        Where a neighbour's ground is higher, its ln p is continued downward with its lowest layer's scale height."""
        d = self.d
        p, T, q = d["nat_pres"], d["nat_t"], d["nat_q"]
        gh = (self.h + self.ground).reshape(p.shape)
        nk, nj, ni = p.shape
        lnp, rho, dx = np.log(p), p / (RD * T * (1 + 0.61 * q)), HRRR_CELL

        def p_at(j, i, z):
            g, l = gh[:, j, i], lnp[:, j, i]
            v = np.interp(z, g, l)
            lo = z < g[0]
            v[lo] = l[0] + (l[1] - l[0]) / (g[1] - g[0]) * (z[lo] - g[0])
            return np.exp(v)

        fi, fj = np.zeros(p.shape), np.zeros(p.shape)
        for j in range(nj):
            for i in range(ni):
                z = gh[:, j, i]
                ia, ib, ja, jb = max(i - 1, 0), min(i + 1, ni - 1), max(j - 1, 0), min(j + 1, nj - 1)
                fi[:, j, i] = -(p_at(j, ib, z) - p_at(j, ia, z)) / ((ib - ia) * dx) / rho[:, j, i]
                fj[:, j, i] = -(p_at(jb, i, z) - p_at(ja, i, z)) / ((jb - ja) * dx) / rho[:, j, i]
        fx, fy = self.turn(fi.reshape(nk, -1), fj.reshape(nk, -1))
        self.add("pgx", fx)
        self.add("pgy", fy)


def fabs(folder, name, mode="r"):
    """(lo, hi, array [ncomp, nz, ny, nx]) of every box of a MultiFab, ghosts included, one after the other (each open
    array holds a file descriptor); mode r+ writes through."""
    level = os.path.join(folder, "Level_0")
    with open(os.path.join(level, name + "_H")) as f:
        boxes = re.findall(r"FabOnDisk:\s+(\S+)\s+(\d+)", f.read())
    for fname, off in boxes:
        path = os.path.join(level, fname)
        with open(path, "rb") as f:
            f.seek(int(off))
            line = f.readline().decode()
            start = f.tell()
        m = re.search(r"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \((\d),(\d),(\d)\)\)\s+(\d+)", line)
        real = "<f8" if "(8 7 6 5 4 3 2 1)" in line else "<f4" if "(4 3 2 1)" in line else None
        if not m or real is None:
            raise CaseError(f"{path}: not a little-endian field of 4 or 8 byte reals: {line!r}")
        g = [int(v) for v in m.groups()]
        lo, hi = np.array(g[0:3]), np.array(g[3:6])
        n = hi - lo + 1
        yield lo, hi, np.memmap(path, dtype=real, mode=mode, offset=start, shape=(g[9], n[2], n[1], n[0]))


def plotfile(path):
    """Fields {name: [nz, ny, nx]} of a one-level plotfile."""
    with open(os.path.join(path, "Header")) as f:
        H = f.read().split("\n")
    nv = int(H[1])
    boxes = list(fabs(path, "Cell"))
    nx, ny, nz = np.array([b[1] for b in boxes]).max(0) + 1
    C = np.empty((nv, nz, ny, nx))
    for lo, hi, a in boxes:
        C[:, lo[2]:hi[2] + 1, lo[1]:hi[1] + 1, lo[0]:hi[0] + 1] = a
    return dict(zip(H[2:2 + nv], C))


def fill_parent(case, info):
    """Overwrite u, v, w, theta and tke of p0's checkpoint with HRRR's, at each point's own height above ground."""
    chk = os.path.join(case, "p0", "chk00000")
    hd = {}
    with open(os.path.join(chk, "Header")) as f:
        lines = f.read().split("\n")
    for s in map(str.split, lines):
        if s and s[0] in ("n_cell", "prob_lo", "prob_hi"):
            hd[s[0]] = [int(v) if s[0] == "n_cell" else float.fromhex(v) for v in s[1:4]]
    nx, ny, nz = hd["n_cell"]
    zn = np.full((nz + 1, ny + 1, nx + 1), np.nan)
    for lo, hi, b in fabs(chk, "z_phys_nd"):
        i0, j0, k0 = np.maximum(lo, 0)
        i1, j1, k1 = np.minimum(hi, [nx, ny, nz])
        zn[k0:k1 + 1, j0:j1 + 1, i0:i1 + 1] = \
            b[0, k0 - lo[2]:k1 - lo[2] + 1, j0 - lo[1]:j1 - lo[1] + 1, i0 - lo[0]:i1 - lo[0] + 1]
    if np.isnan(zn).any():
        raise CaseError(f"{chk}: heights missing")
    xn = np.linspace(hd["prob_lo"][0], hd["prob_hi"][0], nx + 1)
    yn = np.linspace(hd["prob_lo"][1], hd["prob_hi"][1], ny + 1)
    xc, yc = 0.5 * (xn[1:] + xn[:-1]), 0.5 * (yn[1:] + yn[:-1])

    def mid(b, *axes):
        for ax in axes:
            b = 0.5 * (np.take(b, range(1, b.shape[ax]), ax) + np.take(b, range(b.shape[ax] - 1), ax))
        return b

    agl = zn - zn[:1]
    hr = Hrrr(os.path.join(case, "hrrr.npz"), info["lat"], info["lon"], info["top"])
    for name, xs, ys, h3 in (("u", xn, yc, mid(agl, 0, 1)), ("v", xc, yn, mid(agl, 0, 2)),
                             ("w", xc, yc, mid(agl, 1, 2)),
                             ("theta", xc, yc, mid(agl, 0, 1, 2)), ("tke", xc, yc, mid(agl, 0, 1, 2))):
        g = hr.at(name, *np.meshgrid(xs, ys), h3)
        for lo, hi, b in fabs(chk, name, "r+"):
            i0, j0, k0 = np.maximum(lo, 0)
            i1, j1, k1 = np.minimum(hi, np.array(g.shape[::-1]) - 1)
            b[0, k0 - lo[2]:k1 - lo[2] + 1, j0 - lo[1]:j1 - lo[1] + 1, i0 - lo[0]:i1 - lo[0] + 1] = \
                g[k0:k1 + 1, j0:j1 + 1, i0:i1 + 1]
            b.flush()
