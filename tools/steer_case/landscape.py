"""The ground's roughness, its displacement height and the forest canopy from a landscape file
(``surface.landscape``): the LANDFIRE bands of a FARSITE .lcp file, or of a GeoTIFF in the same band order.

Each point gets a vegetation height h, by the rules of WindNinja (ninja::computeSurfPropForCell and getFuelBedDepth,
src/ninja/ninja.cpp, firelab/windninja commit 3b87bdbc; a work of the US government, in the public domain), in this
order:

1. canopy cover of at least 5 % and a canopy height above 0: h is the canopy height;
2. an unburnable fuel model (urban, snow, agriculture, water, bare): h from UNBURNABLE;
3. a fuel model: h is its fuel bed depth, FUEL_DEPTH_FT;
4. a canopy height above 0 (thin cover, no fuel model): h is the canopy height;
5. no data, or a fuel model that is in no table: ``default_height``, or the case is refused;

and from it

    z0 = 0.1 h,    d = 0.75 h.

What differs from WindNinja: model 99 is bare ground, as Scott and Burgan (2005) define it (WindNinja has 90 for bare
ground and treats 99 as no fuel model: rule 4, then its rangeland value); rule 5 gives the rangeland value (h =
0.384615 m) only when ``default_height`` asks for it; a point without a canopy height is treeless (WindNinja takes 1.5 m
there in a GeoTIFF, and 15 m in an .lcp file without crown fuels, which is refused here); and the unit codes of the
canopy height in an .lcp file are 1 for metres and 2 for feet, as GDAL has them (WindNinja's reader has 0 and 1).

``trees = roughness`` is WindNinja's treatment. With ``trees = canopy`` the trees of rule 1 act through STEER's canopy
drag (canopy.type = map: their height, and the leaf area index ``canopy_lai`` times the cover), and the ground under
them takes rules 2, 3 and 5, so that they do not act twice.
"""
import os

import numpy as np

from . import lcp
from . import terrain as terrain_mod
from .errors import CaseError

KEY = "surface.landscape"
Z0_PER_HEIGHT, D_PER_HEIGHT = 0.1, 0.75
LEAST_COVER = 0.05
MAX_HEIGHT = 120.0                 # m; the tallest trees are about 116 m: more is another unit or another band
GEOTIFF_BANDS = (4, 5, 6)          # fuel model, canopy cover (percent), canopy height (m x 10)

# h (m) of the unburnable models: bare 90 and 99, urban 91, snow or ice 92, agriculture 93, water 98
UNBURNABLE = {90: 0.00230769, 91: 5.0, 92: 0.00076923, 93: 1.0, 98: 0.00153846, 99: 0.00230769}

# Fuel bed depth (ft): the 13 models of Anderson (1982) and the 40 of Scott and Burgan (2005)
FUEL_DEPTH_FT = {
    1: 1.0, 2: 1.0, 3: 2.5, 4: 6.0, 5: 2.0, 6: 2.5, 7: 2.5, 8: 0.2, 9: 0.2, 10: 1.0, 11: 1.0, 12: 2.3, 13: 3.0,
    101: 0.4, 102: 1.0, 103: 2.0, 104: 2.0, 105: 1.5, 106: 1.5, 107: 3.0, 108: 4.0, 109: 5.0,          # grass
    121: 0.9, 122: 1.5, 123: 1.8, 124: 2.1,                                                            # grass and shrub
    141: 1.0, 142: 1.0, 143: 2.4, 144: 3.0, 145: 6.0, 146: 2.0, 147: 6.0, 148: 3.0, 149: 4.4,          # shrub
    161: 0.6, 162: 1.0, 163: 1.3, 164: 0.5, 165: 1.0,                                                  # timber understory
    181: 0.2, 182: 0.2, 183: 0.3, 184: 0.4, 185: 0.6, 186: 0.3, 187: 0.4, 188: 0.3, 189: 0.6,          # timber litter
    201: 1.0, 202: 1.0, 203: 1.2, 204: 2.7,                                                            # slash
}


def height_table(changes=None):
    """{fuel model: h (m)}: the tables above, with the entries of ``fuel_heights`` in place or added."""
    table = {code: depth * lcp.FOOT for code, depth in FUEL_DEPTH_FT.items()}
    table.update(UNBURNABLE)
    if changes is None:
        return table
    if not isinstance(changes, dict) or not changes:
        raise CaseError("%s.fuel_heights: must be a mapping of fuel model number to vegetation height (m)" % KEY)
    for code, h in changes.items():
        if (isinstance(code, bool) or not isinstance(code, int) or code < 1 or isinstance(h, bool)
                or not isinstance(h, (int, float)) or not 0.0 < h <= MAX_HEIGHT):
            raise CaseError("%s.fuel_heights: '%s: %s' is not a fuel model number and a height above 0 and up to %g m"
                            % (KEY, code, h, MAX_HEIGHT))
        table[code] = float(h)
    return table


def ground_heights(fuel, canopy, table, default):
    """h of rules 2 to 5 and the mask of rule 5; ``canopy`` is rule 4's canopy height (NaN or 0: none)."""
    h = np.full(fuel.shape, np.nan)
    for code in np.unique(fuel[np.isfinite(fuel)]):
        if code in table:
            h[fuel == code] = table[code]
    thin = np.isnan(h) & (np.nan_to_num(canopy) > 0.0)
    h[thin] = canopy[thin]
    unknown = np.isnan(h)
    if np.any(unknown) and default is None:
        codes = sorted({int(c) for c in fuel[unknown & np.isfinite(fuel)]})
        no_data = int(np.sum(unknown & np.isnan(fuel)))
        what = []
        if codes:
            what.append("fuel models that are in no table (%s)" % ", ".join(map(str, codes)))
        if no_data:
            what.append("%d points without data" % no_data)
        raise CaseError("%s.file has %s in the domain; give %s.default_height%s"
                        % (KEY, " and ".join(what), KEY, ", or %s.fuel_heights for the models" % KEY if codes else ""))
    h[unknown] = default
    return h, unknown


class Vegetation:
    """At points of the case frame: h, z0 and d of the ground's roughness, and the canopy's height and leaf area
    index (None with trees = roughness)."""

    def __init__(self, x, y, h, canopy, lai, notes):
        self.x, self.y, self.h, self.canopy, self.lai = x, y, h, canopy, lai
        self.z0, self.d = Z0_PER_HEIGHT * h, D_PER_HEIGHT * h
        self.notes = notes

    def write(self, case_dir):
        """vegetation.xyz and the canopy's two maps; returns the names written. The builder writes roughness.xyz."""
        files = [("vegetation.xyz", "x y h d (m): height and displacement height of the vegetation in roughness.xyz",
                  [self.h, self.d])]
        if self.canopy is not None:
            files += [("canopy_height.xyz", "x y h (m): canopy height", [self.canopy]),
                      ("canopy_lai.xyz", "x y LAI: leaf area index", [self.lai])]
        for name, what, columns in files:
            with open(os.path.join(case_dir, name), "w", encoding="utf-8") as out:
                out.write("# %s; case frame, %d points\n" % (what, self.x.size))
                np.savetxt(out, np.column_stack([self.x, self.y] + columns),
                           fmt=["%.3f", "%.3f"] + ["%.6g"] * len(columns))
        return [name for name, _, _ in files]


def _read_geotiff(path, frame):
    """The Landscape of a GeoTIFF with LANDFIRE's bands, and whether it is in longitude and latitude."""
    key = KEY + ".file"
    if not os.path.isfile(path):
        raise CaseError("%s = %s: no such file" % (key, path))
    try:
        import rasterio
    except ImportError:
        raise CaseError("%s = %s: a landscape GeoTIFF needs rasterio (pip install rasterio; not in the Windows package); an .lcp file does not"
                        % (key, path)) from None
    try:
        with rasterio.open(path) as data:
            count, t, crs = data.count, data.transform, data.crs
            if count < max(GEOTIFF_BANDS):
                raise CaseError("%s = %s: %d band%s; it needs at least 6, in the order elevation, slope, aspect, fuel "
                                "model, canopy cover, canopy height" % (key, path, count, "" if count == 1 else "s"))
            if t.b != 0.0 or t.d != 0.0:
                raise CaseError("%s = %s: the raster is rotated; reproject it to a north-up grid" % (key, path))
            fuel, cover, height = (data.read(n) for n in GEOTIFF_BANDS)
            nodata = [data.nodatavals[n - 1] for n in GEOTIFF_BANDS]
    except CaseError:
        raise
    except Exception as err:                    # rasterio raises its own error types
        raise CaseError("%s = %s: cannot read the GeoTIFF (%s)" % (key, path, err)) from None
    if crs is not None and crs.is_projected and frame.lat_lon is not None:
        epsg = crs.to_epsg()
        base = 32700 if frame.south_hemisphere else 32600
        # WGS 84, or in the north NAD83 and NAD83(2011), within 2 m of it
        if epsg not in ((base + frame.zone,) if frame.south_hemisphere
                        else (base + frame.zone, 26900 + frame.zone, 6329 + frame.zone)):
            raise CaseError("%s = %s: its projection (%s) is not the case's, UTM zone %d (EPSG:%d); reproject the file, "
                            "or ask LANDFIRE for that projection"
                            % (key, path, "EPSG:%d" % epsg if epsg else "no EPSG code", frame.zone, base + frame.zone))
    ny, nx = fuel.shape
    x, y = t.c + t.a * (np.arange(nx) + 0.5), t.f + t.e * (np.arange(ny) + 0.5)
    order = np.s_[::-1 if t.e < 0.0 else 1, ::-1 if t.a < 0.0 else 1]
    x, y = x[order[1]], y[order[0]]
    geographic = crs.is_geographic if crs is not None else terrain_mod.Raster(x, y, fuel, path).is_geographic()
    return lcp.Landscape(x, y, {"fuel": (fuel[order], 1.0, nodata[0]), "cover": (cover[order], 0.01, nodata[1]),
                                "height": (height[order], 0.1, nodata[2])}, path), geographic


def _read(path, frame):
    key = KEY + ".file"
    ext = os.path.splitext(path)[1].lower()
    if ext == ".lcp":
        land, geographic = lcp.read(path, key), False
        if terrain_mod.Raster(land.x, land.y, np.empty((0, 0)), path).is_geographic():
            raise CaseError("%s = %s is in longitude and latitude; reproject it to the case's frame, or give a GeoTIFF"
                            % (key, path))
    elif ext in (".tif", ".tiff"):
        land, geographic = _read_geotiff(path, frame)
    else:
        raise CaseError("%s = %s: must be a landscape file (.lcp) or a GeoTIFF with its bands (.tif)" % (key, path))
    if "height" not in land.bands:
        raise CaseError("%s = %s: the file has no canopy height (no crown fuels)" % (key, path))
    return land, geographic


def _in_range(values, top, what, path):
    """Refuse a band whose values cannot be ``what``: a wrong unit or band order."""
    seen = values[np.isfinite(values)]
    if seen.size and (seen.min() < 0.0 or seen.max() > top):
        raise CaseError("%s.file = %s: %s from %g to %g; 0 to %g is possible (the bands are elevation, slope, aspect, "
                        "fuel model, canopy cover, canopy height)" % (KEY, path, what, seen.min(), seen.max(), top))


def _spread(height, treed, passes=3):
    """The trees' height carried ``passes`` points out from the forest, for the solver's interpolation: a treeless
    point beside the forest gets the mean height of its treed neighbours (its leaf area index stays 0)."""
    height, known = np.where(treed, height, 0.0), treed.copy()
    for _ in range(passes):
        h, n = np.pad(height, 1), np.pad(known.astype(float), 1)
        total, count = np.zeros(height.shape), np.zeros(height.shape)
        for dj in (0, 1, 2):
            for di in (0, 1, 2):
                part = np.s_[dj:dj + height.shape[0], di:di + height.shape[1]]
                total += h[part]
                count += n[part]
        new = ~known & (count > 0.0)
        height[new] = total[new] / count[new]
        known |= new
    return height


def prepare(path, options, frame, margin, point_spacing, first_centre):
    """The Vegetation of the domain: the rules at every point of the file, then their means over blocks of points.

    The file is thinned to about ``point_spacing`` as the terrain is, but fuels and trees change from one point to the
    next, so a block's points are averaged, not sampled: z0 by its logarithm, the leaf area index over all of them, the
    canopy height over those with trees. ``options``: the validated surface.landscape section. ``first_centre``: height
    of the first cell's centre (m) where the layers are thinnest, for the note on rough ground, or None for no note."""
    key = KEY + ".file"
    land, geographic = _read(path, frame)
    if geographic and frame.lat_lon is None:
        raise CaseError("%s = %s is in longitude and latitude: give domain.center_lat_lon, or reproject the file"
                        % (key, path))
    grid = terrain_mod.Raster(land.x, land.y, np.empty((0, 0)), path)
    ii, jj, native, stride = terrain_mod.raster_window(grid, frame, geographic, margin, key, point_spacing)
    gx, gy = np.meshgrid(land.x[ii], land.y[jj])
    cx, cy = frame.from_lat_lon(gy, gx) if geographic else frame.to_case(gx, gy)
    inside = ((cx >= frame.x_lo - margin) & (cx <= frame.x_hi + margin) &
              (cy >= frame.y_lo - margin) & (cy <= frame.y_hi + margin))
    cx, cy = cx[inside], cy[inside]
    terrain_mod.check_cover(cx, cy, frame, native, key, path)
    rows, columns = slice(jj[0], jj[-1] + 1), slice(ii[0], ii[-1] + 1)
    fuel, cover, height = (land.values(name, rows, columns)[inside] for name in ("fuel", "cover", "height"))
    _in_range(100.0 * cover, 100.0 + 1.0e-9, "canopy cover (%)", path)
    _in_range(height, MAX_HEIGHT, "canopy height (m)", path)

    trees = (np.nan_to_num(cover) >= LEAST_COVER - 1.0e-9) & (np.nan_to_num(height) > 0.0)
    no_canopy_data = int(np.sum(np.isnan(cover) | np.isnan(height)))
    as_canopy = options["trees"] == "canopy"
    if as_canopy and not np.any(trees):
        raise CaseError("%s.trees = canopy: no point of the domain has trees (canopy cover of at least %g %% and a "
                        "canopy height); use trees: roughness" % (KEY, 100.0 * LEAST_COVER))
    h = np.where(trees, height, 0.0)
    ground = np.ones(h.shape, dtype=bool) if as_canopy else ~trees
    h[ground], unknown = ground_heights(fuel[ground], np.where(trees, 0.0, height)[ground],
                                        height_table(options["fuel_heights"]), options["default_height"])

    shape = (jj.size - 1) // stride + 1, (ii.size - 1) // stride + 1
    block = (np.arange(jj.size)[:, None] // stride * shape[1] + np.arange(ii.size) // stride)[inside]
    count = np.bincount(block, minlength=shape[0] * shape[1])
    kept = count > 0

    def mean(values, number=count):
        return np.bincount(block, values, minlength=count.size) / np.maximum(number, 1)
    canopy = lai = None
    if as_canopy:
        treed = np.bincount(block, trees, minlength=count.size)
        canopy = _spread(mean(np.where(trees, height, 0.0), treed).reshape(shape), treed.reshape(shape) > 0).ravel()[kept]
        lai = mean(np.where(trees, options["canopy_lai"] * np.nan_to_num(cover), 0.0))[kept]
    out = Vegetation(mean(cx)[kept], mean(cy)[kept], np.exp(mean(np.log(h)))[kept], canopy, lai, [])

    name = os.path.basename(path)
    note = out.notes.append
    note("%s: %d points at about %.4g m%s, trees on %.3g %% of them (as %s); z0 %.4g .. %.4g m, displacement height "
         "%.4g .. %.4g m" % (name, cx.size, native, "" if stride == 1 else ", averaged to %d at about %.4g m"
                             % (out.x.size, native * stride), 100.0 * np.mean(trees),
                             "canopy drag" if as_canopy else "roughness", out.z0.min(), out.z0.max(), out.d.min(), out.d.max()))
    if as_canopy:
        note("%s: canopy height up to %.4g m, leaf area index up to %.3g" % (name, canopy.max(), lai.max()))
    if np.any(unknown):
        note("%s: %d points without data or with an unknown fuel model take %s.default_height"
             % (name, int(np.sum(unknown)), KEY))
    unused = sorted(set(options["fuel_heights"] or ()) - set(np.unique(fuel[np.isfinite(fuel)])))
    if unused:
        note("%s.fuel_heights: no point has the fuel model%s %s" % (KEY, "" if len(unused) == 1 else "s",
                                                                    ", ".join(map(str, unused))))
    if no_canopy_data:
        note("%s: %d points have no canopy cover or no canopy height and count as treeless" % (name, no_canopy_data))
    rough = 0 if first_centre is None else int(np.sum((np.e - 1.0) * out.z0 > first_centre))
    if rough:
        note("%s: at %d points 1.72 z0 is above the first cell's centre (%.4g m, over the highest ground), under the wall "
             "law's logarithmic range; %sa thicker mesh.first_layer avoids it"
             % (name, rough, first_centre, "" if as_canopy else "trees: canopy or "))
    return out
