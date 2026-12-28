#!/usr/bin/env python3
"""Reader of a PV table's moment table (Tests/Canonical_RANS/PV_Moment_Table writes one; docs/pv_arrays.rst).

    pv_moment_table.py show FILE                         the table and its bounds
    pv_moment_table.py at FILE ROW ANGLE UN2 [--rho R]   the loads of one table: ROW a row class of the file,
                                                         ANGLE in degrees, UN2 in m2/s2

The file holds, for one array (chord, pitch, axis height and table length on its ``geometry`` line), the
coefficients of a table's moment about its axis and of its force, over the table's angle and by row class:

    # comment
    geometry CHORD PITCH AXIS_HEIGHT TABLE_LENGTH        (m)
    excluded LO HI                                       (degrees; optional, repeatable)
    row NAME
    ANGLE C_M C_X C_Z [WIDTH UN2_RATIO]                  (one line per angle, ascending)

(numbers separated by white space or commas; a decimal point, not a decimal comma)

    M   = 1/2 rho UN2 CHORD^2 TABLE_LENGTH C_M           (N m, positive towards a larger angle)
    F_x = 1/2 rho UN2 CHORD   TABLE_LENGTH C_X           (N, along the horizontal normal of the rows)
    F_z = 1/2 rho UN2 CHORD   TABLE_LENGTH C_Z           (N, upwards)

WIDTH and UN2_RATIO are optional, on every line of the file or on none: the width (m) of the strip of cells the table
closed in the run, and the run's UN2 over the square of its inflow's speed at 10 m. The loads below do not use them;
tools/pv_torsion.py does.

ANGLE is positive when the table's low edge meets the wind. UN2 is the mean of |U| u_n over the slab the table
stands in (its low edge to its top edge, at least 0.1 chords up from the low edge; its own pitch; the un2 of the
solver's pv.table_wind_file), u_n the wind along the rows' normal: positive when the wind
meets the low edge of a table at a positive angle. A negative UN2 is the mirror image: the coefficients of -ANGLE
with M and F_x reversed.

Between two angles the coefficients are linear in the angle; at an angle of the file they are the file's values.
The slope dM/dANGLE is the slope of that line (at an angle of the file, the mean of the two lines that meet
there), at a fixed UN2: a table that turns also changes its slab and so its UN2. The reader does not know the array it is used for: compare the geometry line with it. Each row class has
its own range of angles. An angle outside that range, or strictly inside an ``excluded`` range (where no run stands behind a
line between its two ends), is refused: the error names the file and the angle. Standard library only.
"""
import argparse
import bisect
import math
import sys

sys.dont_write_bytecode = True

COLUMNS = ("cm", "cx", "cz")


class TableError(ValueError):
    """A moment table that cannot be read, or a point it does not hold."""


class MomentTable:
    def __init__(self, path, chord, pitch, axis_height, length, excluded, rows, runs=None):
        self.path = path
        self.chord, self.pitch, self.axis_height, self.length = chord, pitch, axis_height, length
        self.excluded = excluded          # [(lo, hi)] in degrees
        self.rows = rows                  # name -> [(angle, cm, cx, cz)], ascending in angle
        self.runs = runs or {}            # name -> [(width, un2_ratio)], as rows; empty without those columns
        self._angles = {name: [p[0] for p in r] for name, r in rows.items()}

    def bounds(self, row):
        """The smallest and largest angle of a row class (degrees)."""
        r = self._row(row)
        return r[0][0], r[-1][0]

    def _row(self, row):
        if row not in self.rows:
            raise TableError(f"{self.path}: no row class '{row}' (the file has {', '.join(self.rows)})")
        return self.rows[row]

    def _open(self, lo, hi):
        """Whether a line between two neighbouring angles of the file may be used."""
        return not any(a <= lo and hi <= b for a, b in self.excluded)

    def coefficients(self, row, angle):
        """C_M, C_X, C_Z and dC_M/dangle (per radian) of a row class at an angle (degrees)."""
        r = self._row(row)
        if not math.isfinite(angle):
            raise TableError(f"{self.path}: the angle must be finite (got {angle})")
        lo, hi = r[0][0], r[-1][0]
        if angle < lo or angle > hi:
            raise TableError(f"{self.path}: the angle {angle:g} degrees is outside the table's range for row class "
                             f"'{row}', {lo:g} to {hi:g} degrees")
        for a, b in self.excluded:
            if a < angle < b:
                raise TableError(f"{self.path}: the angle {angle:g} degrees is inside the excluded range "
                                 f"{a:g} to {b:g} degrees, where the table holds no run")
        angles = self._angles[row]
        i = bisect.bisect_left(angles, angle)

        def slope(m):          # of the line from point m to point m + 1, per radian; None where there is none
            if m < 0 or m + 1 >= len(r) or not self._open(angles[m], angles[m + 1]):
                return None
            return (r[m + 1][1] - r[m][1]) / math.radians(angles[m + 1] - angles[m])

        if angles[i] == angle:
            s = [x for x in (slope(i - 1), slope(i)) if x is not None]
            return r[i][1], r[i][2], r[i][3], sum(s) / len(s)
        a, b = r[i - 1], r[i]
        t = (angle - a[0]) / (b[0] - a[0])
        q = 1.0 - t
        return q * a[1] + t * b[1], q * a[2] + t * b[2], q * a[3] + t * b[3], slope(i - 1)

    def loads(self, row, angle, un2, rho=1.225):
        """Moment (N m), F_x, F_z (N) and dM/dangle (N m per radian) of one table."""
        if not math.isfinite(un2):
            raise TableError(f"{self.path}: UN2 must be finite (got {un2})")
        if not (math.isfinite(rho) and rho > 0):
            raise TableError(f"{self.path}: the air density must be finite and > 0 (got {rho})")
        mirror = un2 < 0
        try:
            cm, cx, cz, dcm = self.coefficients(row, -angle if mirror else angle)
        except TableError as e:
            if not mirror:
                raise
            raise TableError(f"{e} (the mirror image of the angle {angle:g} degrees, for a wind onto the back, "
                             f"UN2 < 0)") from None
        if mirror:
            cm, cx = -cm, -cx        # the slope of -C_M(-angle) is the slope at -angle
        q = 0.5 * rho * abs(un2) * self.chord * self.length
        return dict(moment=q * self.chord * cm, fx=q * cx, fz=q * cz, slope=q * self.chord * dcm)


def parse(text, path="<text>"):
    geometry, excluded, rows, runs, name = None, [], {}, {}, None
    columns = None                        # of the coefficients' lines: 4, or 6 with WIDTH and UN2_RATIO

    def numbers(tokens, count, where):
        if len(tokens) != count:
            raise TableError(f"{where}: expected {count} numbers, got {len(tokens)}")
        try:
            v = [float(t) for t in tokens]
        except ValueError:
            raise TableError(f"{where}: not a number in '{' '.join(tokens)}'") from None
        if not all(math.isfinite(x) for x in v):
            raise TableError(f"{where}: the numbers must be finite")
        return v

    for ln, line in enumerate(text.splitlines(), 1):
        t = line.split("#", 1)[0].replace(",", " ").split()
        if not t:
            continue
        where = f"{path}:{ln}"
        if t[0] == "geometry":
            if geometry is not None:
                raise TableError(f"{where}: a second geometry line")
            geometry = numbers(t[1:], 4, where)
            if not all(x > 0 for x in geometry):
                raise TableError(f"{where}: chord, pitch, axis height and table length must be > 0")
        elif t[0] == "excluded":
            lo, hi = numbers(t[1:], 2, where)
            if not lo < hi:
                raise TableError(f"{where}: an excluded range needs LO < HI")
            excluded.append((lo, hi))
        elif t[0] == "row":
            if len(t) != 2:
                raise TableError(f"{where}: expected 'row NAME'")
            name = t[1]
            if name in rows:
                raise TableError(f"{where}: a second row class '{name}'")
            rows[name], runs[name] = [], []
        else:
            if name is None:
                raise TableError(f"{where}: a line of coefficients before the first 'row NAME'")
            if columns is None:
                columns = 6 if len(t) == 6 else 4
            v = numbers(t, columns, where)
            if not -90 < v[0] < 90:
                raise TableError(f"{where}: the angle must be inside (-90, 90) degrees (got {v[0]:g})")
            if rows[name] and not v[0] > rows[name][-1][0]:
                raise TableError(f"{where}: the angles must ascend (got {v[0]:g} after {rows[name][-1][0]:g})")
            if columns == 6:
                if not (v[4] > 0 and v[5] > 0):
                    raise TableError(f"{where}: WIDTH and UN2_RATIO must be > 0 (got {v[4]:g} and {v[5]:g})")
                runs[name].append((v[4], v[5]))
            rows[name].append(tuple(v[:4]))
    if geometry is None:
        raise TableError(f"{path}: no geometry line")
    if not rows:
        raise TableError(f"{path}: no row class")
    for (a, b), (c, d) in ((x, y) for x in excluded for y in excluded if x is not y):
        if a < d and c < b or b == c:
            raise TableError(f"{path}: the excluded ranges {a:g} to {b:g} and {c:g} to {d:g} meet: write one range "
                             f"and leave out the angles inside it")
    for name, r in rows.items():
        if len(r) < 2:
            raise TableError(f"{path}: row class '{name}' needs at least two angles")
        angles = [p[0] for p in r]
        for lo, hi in excluded:
            # an excluded range is the gap between two neighbouring angles of every row class
            if lo not in angles or hi not in angles or angles.index(hi) != angles.index(lo) + 1:
                raise TableError(f"{path}: the excluded range {lo:g} to {hi:g} is not the gap between two "
                                 f"neighbouring angles of row class '{name}'")
            # ... and leaves each of its ends a line on the other side
            if lo == angles[0] or hi == angles[-1]:
                raise TableError(f"{path}: the excluded range {lo:g} to {hi:g} ends at the first or last angle of "
                                 f"row class '{name}', which then has no line: leave that angle and the range out")
    return MomentTable(path, *geometry, excluded, rows, runs if columns == 6 else None)


def load(path):
    try:
        with open(path, encoding="utf-8-sig") as f:
            text = f.read()
    except OSError as e:
        raise TableError(f"{path}: cannot be read ({e.strerror})") from None
    except UnicodeError:
        raise TableError(f"{path}: not a text file (UTF-8)") from None
    return parse(text, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    s = sub.add_parser("show")
    s.add_argument("file")
    s = sub.add_parser("at")
    s.add_argument("file")
    s.add_argument("row")
    s.add_argument("angle", type=float, help="degrees, positive when the low edge meets the wind")
    s.add_argument("un2", type=float, help="the slab's mean of |U| u_n (m2/s2)")
    s.add_argument("--rho", type=float, default=1.225, help="air density (kg/m3)")
    a = ap.parse_args()
    try:
        t = load(a.file)
        if a.mode == "show":
            print(f"chord {t.chord:g} m, pitch {t.pitch:g} m, axis height {t.axis_height:g} m, "
                  f"table length {t.length:g} m")
            for lo, hi in t.excluded:
                print(f"excluded: {lo:g} to {hi:g} degrees")
            for name, r in t.rows.items():
                lo, hi = t.bounds(name)
                print(f"row class {name}: {len(r)} angles, {lo:g} to {hi:g} degrees")
                print("   angle          C_M          C_X          C_Z   dC_M/dangle (1/rad)")
                for p in r:
                    print(f"  {p[0]:6g} {p[1]:12.5e} {p[2]:12.5e} {p[3]:12.5e} {t.coefficients(name, p[0])[3]:12.5e}")
            return 0
        v = t.loads(a.row, a.angle, a.un2, a.rho)
        print(f"moment {v['moment']:.9e} N m, F_x {v['fx']:.9e} N, F_z {v['fz']:.9e} N, "
              f"dM/dangle {v['slope']:.9e} N m/rad")
        return 0
    except TableError as e:
        sys.exit(f"pv_moment_table: {e}")


if __name__ == "__main__":
    sys.exit(main())
