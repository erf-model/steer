"""Fill the points of an elevation raster that have no data (``terrain.fill_voids``).

    fill(values, dx, dy, reach, window) -> (filled, number filled, farthest)

A point without data that is at most ``reach`` (m) from a point with data gets the elevation z of the surface that
passes through the data around it with no bump of its own: Laplace's equation d2z/dx2 + d2z/dy2 = 0 on the raster's
points, z the data's at the void's rim. A void in a slope of constant steepness is filled exactly, and every filled
value lies between the lowest and the highest elevation on its rim. A point farther than ``reach`` from the data
keeps no value. At the raster's edge, and beside a point left without a value, the normal gradient is zero.

The distance is the straight line to the nearest point with data, exact up to ``reach``. The equations are solved
by conjugate gradients on the void points alone, to a residual 1e-10 of the first one.
"""
import numpy as np

TOLERANCE = 1.0e-10


def distances(known, dx, dy, reach):
    """Distance (m) of every point of the raster ``known`` (True: data; rows along y) to the nearest data, inf when it
    is above ``reach``."""
    ny, nx = known.shape
    rows = np.arange(ny)[:, None]
    below = np.maximum.accumulate(np.where(known, rows, -np.inf), axis=0)
    above = np.minimum.accumulate(np.where(known, rows, np.inf)[::-1], axis=0)[::-1]
    along_y = (dy * np.minimum(rows - below, above - rows)) ** 2     # squared, to the data of the same column
    best = along_y.copy()
    for k in range(1, min(nx - 1, int(reach / dx * (1.0 + 1.0e-12))) + 1):
        step = (k * dx) ** 2
        if step >= best.max():                         # no point is nearer to data of a column farther away
            break
        best[:, k:] = np.minimum(best[:, k:], along_y[:, :-k] + step)
        best[:, :-k] = np.minimum(best[:, :-k], along_y[:, k:] + step)
    out = np.sqrt(best)
    out[out > reach * (1.0 + 1.0e-12)] = np.inf
    return out


def _connected(start, allowed):
    """The points of ``allowed`` joined to those of ``start`` through neighbours in x and y."""
    seen = start & allowed
    stop = np.where(allowed, 0, 1)
    runs = []                                          # each run of allowed points along an axis has a number
    for axis in (0, 1):
        number = np.cumsum(stop, axis=axis)
        n = int(number.max()) + 1
        lines = np.arange(allowed.shape[1])[None, :] if axis == 0 else np.arange(allowed.shape[0])[:, None]
        runs.append((lines * n + number, n * lines.size))
    while True:
        before = np.count_nonzero(seen)
        for number, most in runs:
            hit = np.zeros(most, dtype=bool)
            hit[number[seen]] = True
            seen = hit[number] & allowed
        if np.count_nonzero(seen) == before:
            return seen


def fill(values, dx, dy, reach, window=None):
    """``values`` (rows along y, NaN: no data) with the voids within ``reach`` filled, how many, and the largest
    distance of one from the data (m). ``window`` (first row, last row + 1, first column, last column + 1): fill the
    voids that have a point there, with the data around the whole of each, and count the window's points."""
    values = np.array(values, dtype=float)
    ny, nx = values.shape
    j0, j1, i0, i1 = window or (0, ny, 0, nx)
    if np.isfinite(values[j0:j1, i0:i1]).all():
        return values, 0, 0.0
    # a box around the window: a distance is right for the points ``reach`` inside its sides, so the voids must end there
    near_x, near_y = (int(min(reach / d, n)) + 2 for d, n in ((dx, nx), (dy, ny)))
    more_x, more_y = near_x, near_y
    while True:
        a0, a1, b0, b1 = max(j0 - more_y, 0), min(j1 + more_y, ny), max(i0 - more_x, 0), min(i1 + more_x, nx)
        z = values[a0:a1, b0:b1]                       # a view
        known = np.isfinite(z)
        if not known.any():
            far = np.full(z.shape, np.inf)
        else:
            far = distances(known, dx, dy, reach)
        inside = np.zeros(z.shape, dtype=bool)
        inside[j0 - a0:j1 - a0, i0 - b0:i1 - b0] = True
        void = _connected(inside, ~known & np.isfinite(far))
        open_ = ((a0 > 0 and void[:near_y].any()) or (a1 < ny and void[-near_y:].any()) or
                 (b0 > 0 and void[:, :near_x].any()) or (b1 < nx and void[:, -near_x:].any()))
        if not open_:
            break
        more_x, more_y = 2 * more_x, 2 * more_y
    if not void.any():
        return values, 0, 0.0
    _solve(z, known, void, dx, dy)
    void &= inside
    return values, int(void.sum()), float(far[void].max())


def _solve(z, known, void, dx, dy):
    """Laplace's equation on the points ``void`` of ``z``, in place."""
    jj, ii = np.nonzero(void)
    box = np.s_[max(jj.min() - 1, 0):jj.max() + 2, max(ii.min() - 1, 0):ii.max() + 2]
    z, known, void = z[box], known[box], void[box]
    wx, wy = 1.0, (dx / dy) ** 2                       # the equations times dx^2

    def around(a, weight):
        """Sum of weight times a over the four neighbours."""
        out = np.zeros_like(a)
        out[:, 1:] += weight[0] * a[:, :-1]
        out[:, :-1] += weight[0] * a[:, 1:]
        out[1:] += weight[1] * a[:-1]
        out[:-1] += weight[1] * a[1:]
        return out
    level = float(z[known].mean())
    diagonal = np.where(void, around((void | known).astype(float), (wx, wy)), 1.0)
    rhs = np.where(void, around(np.where(known, z - level, 0.0), (wx, wy)), 0.0)

    def apply(a):
        return np.where(void, diagonal * a - around(a, (wx, wy)), 0.0)
    x = np.zeros_like(z)
    r = rhs
    p = d = r / diagonal
    rho = float((r * d).sum())
    stop = TOLERANCE ** 2 * rho
    for _ in range(20 * int(void.sum()) + 100):        # far more than it takes; round-off may need a few extra
        if rho <= stop:
            break
        q = apply(p)
        alpha = rho / float((p * q).sum())
        x = x + alpha * p
        r = r - alpha * q
        d = r / diagonal
        rho, last = float((r * d).sum()), rho
        p = d + rho / last * p
    else:
        raise ArithmeticError("the fill did not converge")
    z[void] = x[void] + level
