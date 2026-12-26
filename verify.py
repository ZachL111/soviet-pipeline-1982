#!/usr/bin/env python3
"""Verifier for "Damaged Forest at the Site of the Soviet Gas Pipeline
Explosion of 10 March 1982".

Recomputes the following numbers of the paper from the files in data/:

  Section 2  the distance from Sverdlovsk and the shape of the place
  Section 3  the list of images, and the fit of 19 images to each other
  Section 4  the scar in the leaf images, from the raw counts
  Section 5  the same place in the snow images, from the raw counts
  Section 6  the counts of comparison places along the lines, from the table
             of all measured points
  Section 7  the size of the scar, the heat radius of the pipe and the
             burnt areas of three other bursts
  Section 8  works at the place, and how often NOAA-7 would miss a fire
  Section 9  the check of the mapped lines, the length of line judged, the
             large patches, the forest fire near Noyabrsk, the patches near
             Tobolsk
  Section 10 the energy of the gas

Numbers that are only read from tables are listed at the end of the output.

Usage:
    python3 -I -B verify.py

Python 3.9 or later with NumPy. Takes a few seconds.
"""
import csv
import math
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
SITE = (60.4216, 60.2628)               # centre, degrees north and east
SVERDLOVSK = (56.838, 60.605)
CELL, HALF = 60.0, 160                  # metres, cells from the centre to the edge of the common grid
BEFORE = "1981-07-30"
CLEAR = ("1982-08-05", "1982-09-01", "1983-06-16")
LATER = ("1984-08-06", "1985-06-22", "1985-08-09")
SNOW_BEFORE, SNOW_AFTER = ("1981-02-18", "1981-03-08"), ("1983-02-08", "1983-02-24", "1983-03-05", "1983-03-12")
OLDER = ("Igrim-Serov-Nizhny Tagil", "SRTO-Ural 2", "Punga-Nizhnyaya Tura 3")

passed, failed = [], []


def check(label, value, expected, tolerance=None):
    """Compares a recomputed value, or a tuple of values, with the paper."""
    if tolerance is None:
        good, shown = value == expected, value
    else:
        values, printed = np.atleast_1d(value).astype(float), np.atleast_1d(expected).astype(float)
        good = len(values) == len(printed) and all(abs(a - b) <= tolerance for a, b in zip(values, printed))
        digits = max(0, math.ceil(-math.log10(tolerance)))
        shown = " ".join(f"{a:.0f}" if a == round(a) else f"{a:.{digits}f}" for a in values)
    (passed if good else failed).append(label)
    note = "" if good else f", the paper has {expected}"
    print(f"  [{'PASS' if good else 'FAIL'}] {label}: {shown}{note}")


def table(name):
    with open(DATA / name, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def scatter(values):
    """1.48 times the median distance from the median."""
    v = np.asarray(values, float)
    return 1.4826 * float(np.nanmedian(abs(v - np.nanmedian(v))))


# ---------------------------------------------------------------------------
# Map projection: UTM on the WGS84 ellipsoid, series of Krueger
# ---------------------------------------------------------------------------

F = 1 / 298.257223563
N = F / (2 - F)
RADIUS = 6378137.0 / (1 + N) * (1 + N ** 2 / 4 + N ** 4 / 64)
ALPHA = (N / 2 - 2 * N ** 2 / 3 + 5 * N ** 3 / 16 + 41 * N ** 4 / 180, 13 * N ** 2 / 48 - 3 * N ** 3 / 5 + 557 * N ** 4 / 1440,
         61 * N ** 3 / 240 - 103 * N ** 4 / 140, 49561 * N ** 4 / 161280)
BETA = (N / 2 - 2 * N ** 2 / 3 + 37 * N ** 3 / 96 - N ** 4 / 360, N ** 2 / 48 + N ** 3 / 15 - 437 * N ** 4 / 1440,
        17 * N ** 3 / 480 - 37 * N ** 4 / 840, 4397 * N ** 4 / 161280)
E = math.sqrt(F * (2 - F))


def to_utm(latitude, longitude, zone):
    p, l = np.radians(latitude), np.radians(np.asarray(longitude) - (6 * zone - 183))
    t = np.sinh(np.arctanh(np.sin(p)) - E * np.arctanh(E * np.sin(p)))
    xi, eta = np.arctan2(t, np.cos(l)), np.arctanh(np.sin(l) / np.hypot(1, t))
    y = xi + sum(a * np.sin(2 * j * xi) * np.cosh(2 * j * eta) for j, a in enumerate(ALPHA, 1))
    x = eta + sum(a * np.cos(2 * j * xi) * np.sinh(2 * j * eta) for j, a in enumerate(ALPHA, 1))
    return 500000 + 0.9996 * RADIUS * x, 0.9996 * RADIUS * y


def from_utm(x, y, zone):
    xi, eta = np.asarray(y) / (0.9996 * RADIUS), (np.asarray(x) - 500000) / (0.9996 * RADIUS)
    a = xi - sum(b * np.sin(2 * j * xi) * np.cosh(2 * j * eta) for j, b in enumerate(BETA, 1))
    b = eta - sum(c * np.cos(2 * j * xi) * np.sinh(2 * j * eta) for j, c in enumerate(BETA, 1))
    target = np.sin(a) / np.hypot(np.sinh(b), np.cos(a))        # tangent of the conformal latitude
    t = target
    for _ in range(4):
        s = np.sinh(E * np.arctanh(E * t / np.hypot(1, t)))
        u = t * np.hypot(1, s) - s * np.hypot(1, t)
        t = t + (target - u) / np.hypot(1, u) * (1 + (1 - E ** 2) * t ** 2) / ((1 - E ** 2) * np.hypot(1, t))
    return np.degrees(np.arctan(t)), np.degrees(np.arctan2(np.sinh(b), np.cos(a))) + 6 * zone - 183


def kilometres(a, b):
    """Distance on a sphere."""
    p, q = np.radians(a), np.radians(b)
    h = math.sin((q[0] - p[0]) / 2) ** 2 + math.cos(p[0]) * math.cos(q[0]) * math.sin((q[1] - p[1]) / 2) ** 2
    return 2 * 6371.0 * math.asin(math.sqrt(h))


# ---------------------------------------------------------------------------
# Images on one grid
# ---------------------------------------------------------------------------

LIST = {r["date"]: r for r in table("pictures.csv") if r["use"] != "noyabrsk"}
COUNTS = np.load(DATA / "pictures.npz")
X0, Y0 = (float(v) for v in to_utm(*SITE, 41))
EAST, NORTH = np.meshgrid((np.arange(-HALF, HALF) + 0.5) * CELL, -(np.arange(-HALF, HALF) + 0.5) * CELL)
R = np.hypot(EAST, NORTH)


def bilinear(a, row, column):
    i, j = np.floor(row).astype(int), np.floor(column).astype(int)
    inside = (i >= 0) & (j >= 0) & (i < a.shape[0] - 1) & (j < a.shape[1] - 1)
    i, j = np.clip(i, 0, a.shape[0] - 2), np.clip(j, 0, a.shape[1] - 2)
    u, v = row - i, column - j
    out = (a[i, j] * (1 - u) * (1 - v) + a[i, j + 1] * (1 - u) * v + a[i + 1, j] * u * (1 - v) + a[i + 1, j + 1] * u * v)
    return np.where(inside, out, np.nan)


def reflectance(row, key, band):
    counts = COUNTS[f"{key}{row['date'].replace('-', '')}_{band}"].astype(float)
    return np.where(counts == 0, np.nan, counts * float(row[band + "_gain"]) + float(row[band + "_offset"]))


def on_grid(day, shift=(0.0, 0.0)):
    row = LIST[day]
    zone = int(row["epsg"]) - 32600
    x, y = X0 + EAST, Y0 + NORTH
    if zone != 41:
        x, y = to_utm(*from_utm(x, y, 41), zone)
    i = (float(row["y_upper_left"]) - y - shift[1]) / CELL - 0.5
    j = (x + shift[0] - float(row["x_upper_left"])) / CELL - 0.5
    return {b: bilinear(reflectance(row, "", b), i, j) for b in ("red", "nir")}


def smooth(a, sigma=6.0):
    n = int(4 * sigma + 0.5)
    k = np.exp(-0.5 * (np.arange(-n, n + 1) / sigma) ** 2)
    k /= k.sum()
    for _ in range(2):
        p = np.pad(a, ((n, n), (0, 0)), mode="symmetric")
        a = sum(w * p[i:i + a.shape[0]] for i, w in enumerate(k)).T
    return a


def fine(a):
    q = np.where(np.isfinite(a), a, np.nanmedian(a))
    q = np.clip(q, *np.percentile(q, [1, 99]))
    return q - smooth(q)


def offset(a, b, reach=4):
    """Shift of image b against a in cells (rows, columns), from the correlation of their fine structure."""
    p, q, u, v = fine(a), fine(b), np.isfinite(a), np.isfinite(b)
    n, k = p.shape[0], reach + 1
    c = np.full((2 * reach + 1,) * 2, -1.0)
    s = np.s_[k:n - k, k:n - k]
    for i in range(-reach, reach + 1):
        for j in range(-reach, reach + 1):
            t = np.s_[k + i:n - k + i, k + j:n - k + j]
            m = u[s] & v[t]
            x, y = p[s][m], q[t][m]
            x, y = x - x.mean(), y - y.mean()
            c[i + reach, j + reach] = (x @ y) / math.sqrt((x @ x) * (y @ y))
    i, j = np.unravel_index(c.argmax(), c.shape)

    def top(l, m, r):
        return 0.5 * (l - r) / (l - 2 * m + r)

    di = top(c[i - 1, j], c[i, j], c[i + 1, j]) if 0 < i < 2 * reach else 0.0
    dj = top(c[i, j - 1], c[i, j], c[i, j + 1]) if 0 < j < 2 * reach else 0.0
    return i - reach + di, j - reach + dj


_done = {}


def picture(day):
    """Red and near infrared of one image on the common grid, after the fit to the image named in the list."""
    if day not in _done:
        shift, other = (0.0, 0.0), LIST[day]["fitted_to"]
        g = on_grid(day)
        for _ in range(2 if other else 0):
            band = LIST[day]["band_of_the_fit"]
            i, j = offset(picture(other)[band], g[band])
            shift = (shift[0] + j * CELL, shift[1] - i * CELL)
            g = on_grid(day, shift)
        g["shift"], g["index"] = shift, (g["nir"] - g["red"]) / (g["nir"] + g["red"])
        _done[day] = g
    return _done[day]


# ---------------------------------------------------------------------------
# Lines and zones
# ---------------------------------------------------------------------------

def read_lines():
    out = {}
    for r in table("lines.csv"):
        out.setdefault(r["line"], []).append((float(r["latitude"]), float(r["longitude"])))
    return {k: np.stack(to_utm(*np.array(v).T, 41), 1) - (X0, Y0) for k, v in out.items()}


def from_line(points, x=EAST, y=NORTH):
    """Distance along a line, and distance from it, positive to the right of its direction."""
    best, along, side, length = np.full(x.shape, np.inf), np.zeros(x.shape), np.ones(x.shape), 0.0
    for a, b in zip(points[:-1], points[1:]):
        v = b - a
        l = math.hypot(*v)
        if l == 0:
            continue
        u = np.clip(((x - a[0]) * v[0] + (y - a[1]) * v[1]) / l ** 2, 0, 1)
        d = np.hypot(x - a[0] - u * v[0], y - a[1] - u * v[1])
        m = d < best
        best[m], along[m] = d[m], (length + u * l)[m]
        side[m] = np.sign((x - a[0]) * v[1] - (y - a[1]) * v[0])[m]
        length += l
    return along, best * side


LINES = read_lines()
PIPE = LINES["Urengoy-Petrovsk"]
PIPE = PIPE if PIPE[0, 1] < PIPE[-1, 1] else PIPE[::-1]         # from south to north: right is east
HERE = tuple(float(v[0, 0]) for v in from_line(PIPE, np.zeros((1, 1)), np.zeros((1, 1))))
S, T = from_line(PIPE)
S = S - HERE[0]
OLD = np.min([abs(from_line(LINES[k])[1]) for k in OLDER], 0)
ROAD = np.min([abs(from_line(LINES[k])[1]) for k in ("pit road 1", "pit road 2", "pit edge")], 0)
MAPPED = np.min([abs(from_line(v)[1]) for k, v in LINES.items() if not k.startswith("pit")], 0)
FOREST = picture(BEFORE)["index"] > 0.45
AROUND = (R > 600) & (R < 1500) & (abs(T) > 300) & (OLD > 200)
ZONES = [(abs(T) >= 90) & (abs(T) <= 300) & (abs(S) < 180) & side for side in (T < 0, T > 0)]
SNOW_ZONES = [(T <= -90) & (T >= -210) & (abs(S) < 180) & (ROAD > 70), (T >= 150) & (T <= 270) & (abs(S) < 180)]


def fall(day):
    return picture(BEFORE)["index"] - picture(day)["index"]


def two_sides(day, off_roads=False):
    """Median fall of the index and rise of red west and east of the pipe, less those of the forest."""
    f, red = fall(day), picture(day)["red"] - picture(BEFORE)["red"]
    w = FOREST & np.isfinite(f)
    f = f - np.median(f[w])
    red = red - np.median(red[w & (abs(T) > 600) & (abs(T) < 4000)])
    z = [q & w for q in ZONES]
    if off_roads:
        z[0] = z[0] & (ROAD > 80)
    return [float(np.median(f[q])) for q in z], [float(np.median(red[q])) for q in z], [int(q.sum()) for q in z]


def near_infrared(day):
    """Near infrared west and east of the pipe divided by that of the forest around."""
    n = picture(day)["nir"]
    ring = np.nanmedian(n[AROUND & FOREST])
    return [float(np.nanmedian(n[z & FOREST]) / ring) for z in ZONES]


def along_the_line(day, band="nir", east=(150, 330)):
    """Change of the near infrared (or of the index) in windows of 390 m along the line, west (90 to 300 m) and east (150 to 330 m)."""
    b, a = picture(BEFORE)[band], picture(day)[band]
    ok = np.isfinite(a) & np.isfinite(b)
    k, c = np.polyfit(b[ok & FOREST], a[ok & FOREST], 1) if band == "nir" else (1.0, 0.0)
    d, places = (a - c) / k - b, np.arange(-9000.0, 9001.0, 60.0)
    out = []
    for low, high in ((-300, -90), east):
        z = ok & (T >= low) & (T <= high)
        v = []
        for p in places:
            m = z & (abs(S - p) <= 195)
            v.append(d[m].mean() if m.sum() > 10 else np.nan)
        out.append(np.array(v) - np.nanmedian(v))
    return places, out[0], out[1]


def rings(day):
    f = fall(day)
    f = f - np.nanmedian(f[AROUND & FOREST])
    off = FOREST & (abs(T) > 90)
    return [float(np.nanmedian(f[off & (R >= i) & (R < i + 60)])) for i in range(60, 600, 60)]


def half_distance(values):
    x = np.arange(90, 600, 60)
    h = values[1] / 2
    i = next(k for k in range(1, len(values)) if values[k] < h)
    return x[i - 1] + (values[i - 1] - h) / (values[i - 1] - values[i]) * 60


def lattice(zones, inside):
    """The zones and the ring moved to places on a lattice of 600 m, 700 m or more from every mapped line; the site comes first."""
    index = [np.nonzero(z) for z in zones]
    n = 2 * HALF
    shifts = [(0, 0)] + [(i, j) for i in range(-n // 2, n // 2, 10) for j in range(-n // 2, n // 2, 10) if (i, j) != (0, 0) and MAPPED[n // 2 + i, n // 2 + j] >= 700]
    for i, j in shifts:
        moved = [(a + i, b + j) for a, b in index]
        if min(min(a.min(), b.min()) for a, b in moved) < 0 or max(max(a.max(), b.max()) for a, b in moved) >= n:
            continue
        if (i, j) == (0, 0) or inside(moved):
            yield (i, j) == (0, 0), moved


def leaf_lattice(day):
    f, dark = fall(day), picture(BEFORE)["nir"]
    good = np.isfinite(f) & FOREST
    rows = []
    for here, m in lattice(ZONES + [AROUND], lambda q: min(good[z].mean() for z in q) >= 0.8):
        v, d = [np.median(f[z][good[z]]) for z in m], [np.median(dark[z][good[z]]) for z in m]
        rows.append((v[0] - v[2], v[1] - v[2], max(d[0], d[1]) / d[2]))
    return np.array(rows)


def snow_ratio(day, zone):
    red = picture(day)["red"]
    return float(np.nanmean(red[zone]) / np.nanmedian(red[AROUND & FOREST]))


def snow_lattice(day):
    before, after = [np.log(picture(d)["red"]) for d in SNOW_BEFORE], np.log(picture(day)["red"])
    rows = []
    for here, m in lattice(SNOW_ZONES + [AROUND & FOREST], lambda q: min(FOREST[z].mean() for z in q) >= 0.8):
        v = [[np.nanmean(p[m[k]]) - np.nanmedian(p[m[2]]) for k in (0, 1)] for p in (*before, after)]
        rows.append([v[2][k] - (v[0][k] + v[1][k]) / 2 for k in (0, 1)])
    return np.array(rows)


def snow_along(day):
    """Places along the detour, in metres from the centre, where the red rose most from 1981 west and east of the pipe (windows of 300 m)."""
    rise = np.log(picture(day)["red"]) - np.mean([np.log(picture(d)["red"]) for d in SNOW_BEFORE], 0)
    places, out = np.arange(-1200, 2521, 60), []
    for low, high in ((-210, -90), (150, 270)):
        z = (T >= low) & (T <= high) & (OLD > 150) & (ROAD > 70)
        out.append(int(places[np.argmax([rise[z & (abs(S - p) <= 150)].mean() for p in places])]))
    return out


def connected(mask, start):
    """The cells of a mask that hang together with a starting cell (neighbours along rows and columns)."""
    out, todo = np.zeros(mask.shape, bool), [start]
    while todo:
        i, j = todo.pop()
        if 0 <= i < mask.shape[0] and 0 <= j < mask.shape[1] and mask[i, j] and not out[i, j]:
            out[i, j] = True
            todo += [(i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)]
    return out


def size(band):
    """The patch above half of the deepest fall, over what the strip shows elsewhere, mean of the three clear images: hectares of
    the connected cells west and east of the pipe, of all cells west and east, reach to the west and east and place of the centre in m."""
    rest, layers = (abs(S) > 600) & (abs(S) < 3000) & (OLD > 250), []
    for day in CLEAR:
        a, b = picture(day)[band], picture(BEFORE)[band]
        if band == "index":
            d = a - b
        else:
            ok = np.isfinite(a) & np.isfinite(b) & FOREST
            k, c = np.polyfit(b[ok], a[ok], 1)
            d = (a - c) / k - b
        out = d.copy()
        for t in range(-900, 900, 60):
            z = (T >= t) & (T < t + 60)
            out[z] -= np.nanmedian(d[z & rest])
        layers.append(out)
    m = np.pad(np.nan_to_num(np.mean(layers, 0)), 1, mode="symmetric")
    n = m.shape[0]
    m = sum(m[1 + i:n - 1 + i, 1 + j:n - 1 + j] for i in (-1, 0, 1) for j in (-1, 0, 1)) / 9
    zone = (abs(T) < 600) & (abs(S) < 700)
    deepest = np.where(zone, m, 0).min()
    start = np.unravel_index(np.where(zone, m, 0).argmin(), m.shape)
    q = connected(zone & (m < deepest / 2), start)
    w = np.where(q, -m, 0)
    every = zone & (m < deepest / 2)
    area = [float((k & side).sum() * 0.36) for k in (q, every) for side in (T < 0, T > 0)]
    return area, (-float(T[q].min()), float(T[q].max())), (float((w * EAST).sum() / w.sum()), float((w * NORTH).sum() / w.sum()))


# ---------------------------------------------------------------------------
# Counts along the lines
# ---------------------------------------------------------------------------

with np.load(DATA / "line_measures.npz") as z:
    LINE = {k: z[k] for k in z.files}
SETS = [str(s) for s in LINE["sets"]]
SITE_STEP = float(LINE["site_step"])            # the site in steps of 120 m along the northern line


def on_a_strip():
    """Pieces of 2 km in which the images show a strip within 150 m of the mapped line, for every set of images."""
    ok = (LINE["c_scatters_on_line"] >= 5) & (LINE["c_contrast_on_line"] >= 0.004)
    return {name: set(LINE["c_piece"][ok & (LINE["c_set"] == i)].tolist()) for i, name in enumerate(SETS)}


def two_sided_falls(first, reach):
    """Smallest two-sided fall and median change of red over two or more images, for every point of 120 m."""
    out = {}
    for i, name in enumerate(SETS):
        days = {}
        for k in np.flatnonzero((LINE["t_set"] == i) & (LINE["t_day"] % 10000 >= first)):
            days.setdefault(int(LINE["t_day"][k]), {})[int(LINE["t_step"][k])] = (float(LINE["t_fall"][k]), float(LINE["t_red"][k]))
        got = {}
        for u in days.values():
            for s in u:
                got.setdefault(s, []).append(max((u[q] for q in range(s - reach, s + reach + 1) if q in u), key=lambda v: v[0]))
        out[name] = {s: (min(v[0] for v in x), float(np.median([v[1] for v in x]))) for s, x in got.items() if len(x) >= 2}
    return out


def count_falls(first=620, reach=0, limit=None, pieces=None, sets=None):
    """(value of the site, other places as good, kilometres measured, number expected in 4.3 km)"""
    points = {k: v for k, v in two_sided_falls(first, reach).items() if sets is None or k in sets}
    near = [v[0] for s, v in points["north_82"].items() if abs(s - SITE_STEP) * 120 < 700 and v[1] <= 0.02]
    value, n, length = max(near), 0, 0.0
    limit = value if limit is None else limit
    for name, u in points.items():
        if pieces is not None:
            u = {s: v for s, v in u.items() if int(s * 0.12 // 2) in pieces[name]}
        length += len(u) * 0.12
        good = [s for s, v in u.items() if v[0] >= limit - 1e-7 and v[1] <= 0.02 and not (name == "north_82" and abs(s - SITE_STEP) * 120 < 1500)]
        taken = []
        for s in sorted(good, key=lambda s: -u[s][0]):
            if all(abs(s - q) * 120 > 1000 for q in taken):
                taken.append(s)
        n += len(taken)
    return value, n, length, 4.3 * n / length


def count_discs(column, need, years=(0,), pieces=None, how=np.mean):
    """The same for the measures in half discs of 390 m; the mean over the images counts, or the smallest."""
    names, points = {(0, 0): "north_82", (0, 1): "south_82", (0, 2): "ukhta_82s", (1, 0): "north_84", (1, 1): "south_84"}, {}
    for y, r, s, v in zip(LINE["h_years"].tolist(), LINE["h_route"].tolist(), LINE["h_step"].tolist(), LINE[column].tolist()):
        if y in years and math.isfinite(v) and (pieces is None or int(s * 0.12 // 2) in pieces[names[(y, r)]]):
            points.setdefault((y, r, s), []).append(v)
    score = {k: float(how(v)) for k, v in points.items() if len(v) >= need}
    tops, taken = [], {}
    for k in sorted(score, key=lambda k: -score[k]):
        t = taken.setdefault(k[:2], [])
        if all(abs(k[2] - s) * 0.12 >= 0.8 for s in t):
            t.append(k[2])
            tops.append((score[k], k))
    mine = [q for q in tops if q[1][:2] == (0, 0) and abs(q[1][2] - SITE_STEP) * 0.12 <= 0.75]
    value = mine[0][0]
    n = sum(q[0] >= value for q in tops if q not in mine)
    return value, n, len(score) * 0.12, 4.3 * n / (len(score) * 0.12)


# ---------------------------------------------------------------------------

def place():
    print("\nSection 2. The place")
    check("distance from Sverdlovsk, km", kilometres(SITE, SVERDLOVSK), 399, 0.5)
    p = PIPE
    fine_p = np.concatenate([a + (b - a) * np.linspace(0, 1, max(2, int(math.hypot(*(b - a)) / 10)), endpoint=False)[:, None] for a, b in zip(p[:-1], p[1:])])
    along, _ = from_line(p, fine_p[:, 0], fine_p[:, 1])
    gap = np.min([abs(from_line(LINES[k], fine_p[:, 0], fine_p[:, 1])[1]) for k in OLDER], 0)
    s = (along - HERE[0]) / 1000
    apart = gap > 200
    near = apart & (abs(s) < 5)
    check("the new line runs more than 200 m from the older ones from, to (km from the centre)", (s[near].min(), s[near].max()), (-1.4, 2.7), 0.05)
    check("largest distance between them, km", gap[near].max() / 1000, 1.05, 0.005)
    check("the pipe passes east of the centre at, m", -HERE[1], 55, 0.5)
    q = table("partings.csv")
    km, wide = [int(r["km_from_sverdlovsk"]) for r in q], [float(r["widest_km"]) for r in q]
    check("places where the lines part, and those between 326 and 499 km from Sverdlovsk", (len(km), [k for k in km if 325 < k < 500]), (10, [400]))
    check("largest distance of the lines at these places, km, lowest and highest", (min(wide), max(wide)), (0.5, 1.6), 0.051)
    check("length of the partings at 325, 400 and 500 km, km", [float(r["length_km"]) for k in (325, 400, 500) for r in q if int(r["km_from_sverdlovsk"]) == k], (18.0, 4.0, 1.4), 0.01)


def pictures():
    print("\nSection 3. The images")
    c = table("catalogue.csv")
    use = [r["time_utc"][:10] for r in c if r["usable"] == "1"]
    check("images in the catalogue 1975 to 1985, usable ones", (len(c), len(use)), (142, 37))
    check("usable images between 30 July 1981 and 5 August 1982", sum("1981-07-30" < d < "1982-08-05" for d in use), 0)
    shifts = {d: picture(d)["shift"] for d in LIST}
    large = sorted(d for d, s in shifts.items() if max(abs(s[0]), abs(s[1])) > 45)
    check("images fitted, those with a shift of more than 45 m", (len(shifts), large), (19, ["1979-09-17", "1980-10-15"]))
    zone = (S > 500) & (S < 2400) & (OLD > 250)
    on, beside, days = zone & (abs(T) < 45), zone & (abs(T) > 240) & (abs(T) < 480), ("1980-10-15", "1981-02-18", BEFORE, "1982-08-05", "1982-09-01")
    mean = {d: (np.nanmean(picture(d)["red"][on]), np.nanmean(picture(d)["red"][beside])) for d in days}
    check("red on the strip of the new line divided by the land beside it, October 1980 to September 1982", [float(a / b) for a, b in mean.values()], (1.00, 1.16, 1.25, 1.71, 1.60), 0.0051)
    check("the same as a difference of reflectance, August and September 1982", [float(mean[d][0] - mean[d][1]) for d in days[3:]], (0.032, 0.035), 0.0006)


def leaf():
    print("\nSection 4. The scar in the leaf images")
    value = {d: two_sides(d) for d in CLEAR + LATER}
    paper = {"1982-08-05": (0.134, 0.128), "1982-09-01": (0.086, 0.090), "1983-06-16": (0.103, 0.107), "1984-08-06": (0.015, 0.081), "1985-06-22": (0.079, 0.149), "1985-08-09": (0.024, 0.074)}
    for d, v in value.items():
        check(f"{d} fall of the index west, east", v[0], paper[d], 0.0006)
    check("cells in the two zones", tuple(value[CLEAR[0]][2]), (20, 20))
    check("rise of red in reflectance, smallest and largest of the six values", (min(min(value[d][1]) for d in CLEAR), max(max(value[d][1]) for d in CLEAR)), (0.004, 0.012), 0.0006)
    check("fall west more than 80 m from the roads of the pit", [two_sides(d, True)[0][0] for d in CLEAR], (0.103, 0.067, 0.090), 0.0006)
    paper = {"1976-07-21": (0.86, 0.84), BEFORE: (0.84, 0.82), "1982-08-05": (0.71, 0.66), "1982-09-01": (0.75, 0.69), "1983-06-16": (0.77, 0.71),
             "1984-08-06": (0.91, 0.79), "1985-06-22": (0.84, 0.74), "1985-08-09": (0.89, 0.76)}
    nir = {d: near_infrared(d) for d in paper}
    for d in paper:
        check(f"{d} near infrared west, east, divided by the forest around", nir[d], paper[d], 0.0051)
    share = [(1 - nir[BEFORE][k]) / (1 - nir[d][k]) for d in CLEAR for k in (0, 1)]
    check("part of the darkness that was there on 30 July 1981, lowest and highest", (min(share), max(share)), (0.53, 0.72), 0.0051)
    lows = {d: along_the_line(d) for d in CLEAR}
    places = [float(p[np.nanargmin(v)]) for p, w, e in lows.values() for v in (w, e)]
    seen = [p[np.isfinite(w) & np.isfinite(e)] for p, w, e in lows.values()]
    check("stretch measured, km from the centre", (max(p.min() for p in seen) / 1000, min(p.max() for p in seen) / 1000), (-7.1, 9.0), 0.051)
    check("places of the largest loss of near infrared on this stretch, m from the centre", places, (60, 60, 60, 60, 60, 0), 0.5)
    other = [float(np.nanmin(np.where(abs(p) > 500, v, np.nan)) - np.nanmin(v)) for p, w, e in lows.values() for v in (w, e)]
    check("how much smaller the largest loss elsewhere is, west in three images, east in three images", other[::2] + other[1::2], (0.019, 0.015, 0.015, 0.011, 0.002, 0.003), 0.0006)
    depth = [abs(np.nanmin(v)) / scatter(v) for p, w, e in lows.values() for v in (w, e)]
    check("these losses in scatters, smallest and largest", (min(depth), max(depth)), (3.4, 4.6), 0.051)
    check("the losses in reflectance, smallest and largest", (min(abs(np.nanmin(v)) for p, w, e in lows.values() for v in (w, e)), max(abs(np.nanmin(v)) for p, w, e in lows.values() for v in (w, e))), (0.027, 0.038), 0.0006)
    p, w, e = along_the_line(CLEAR[2], east=(90, 300))
    check("16 June 1983 with 90 to 300 m in the east: place of the largest loss there, m, and how much larger it is than at the site", (float(p[np.nanargmin(e)]), float(np.nanmin(np.where(abs(p) <= 300, e, np.nan)) - np.nanmin(e))), (4800, 0.001), 0.0016)
    in_index = [along_the_line(d, "index") for d in CLEAR]
    check("the index on this stretch: places of the largest fall in the west, m", [float(p[np.nanargmin(w)]) for p, w, e in in_index], (60, 60, 60), 0.5)
    more = [float(np.nanmin(np.where(abs(p) <= 300, e, np.nan)) - np.nanmin(np.where(abs(p) > 500, e, np.nan))) for p, w, e in in_index]
    check("the index in the east: how much more it fell elsewhere, smallest and largest of the three images", (min(more), max(more)), (0.037, 0.104), 0.0011)
    spot = (T < -90) & (T > -300) & (S < -450) & (S > -750)
    n = {d: picture(d)["nir"] for d in LIST if d[5:7] in ("06", "07", "08", "09")}
    n = {d: float(np.nanmean(v[spot]) / np.nanmedian(v[AROUND & FOREST])) for d, v in n.items()}
    check("spot 0.6 km south of the centre, near infrared divided by the forest: 30 July 1981, lowest of the other summers", (n.pop(BEFORE), min(n.values())), (0.86, 0.98), 0.0051)
    red = {d: float(np.nanmedian(picture(d)["red"][AROUND & FOREST])) for d in CLEAR + LATER}
    check("red of the forest on 6 August 1984, and highest on the other days of Table 1 after 1981", (red.pop("1984-08-06"), max(red.values())), (0.107, 0.065), 0.0006)
    r = {d: rings(d) for d in CLEAR}
    check("fall at 120 to 180 m from the centre", [r[d][1] for d in CLEAR], (0.159, 0.119, 0.122), 0.0006)
    check("fall at 360 to 420 m from the centre", [r[d][5] for d in CLEAR], (0.009, -0.002, 0.018), 0.0006)
    check("distance at which half of it is left, m", [half_distance(r[d]) for d in CLEAR], (302, 294, 312), 0.6)
    for d, n, dark in zip(CLEAR, (317, 518, 518), (7, 11, 11)):
        v = leaf_lattice(d)
        site, other = v[0], v[1:]
        weak = np.minimum(other[:, 0], other[:, 1])
        check(f"{d} places in the forest around, with as large a fall on both sides", (len(other), int((weak >= min(site[:2])).sum())), (n, 0))
        check(f"{d} largest fall on both sides among them, against the site", (weak.max(), min(site[:2])), {"1982-08-05": (0.063, 0.123), "1982-09-01": (0.049, 0.093), "1983-06-16": (0.061, 0.099)}[d], 0.0006)
        z = other[:, 2] <= site[2] + 0.02
        check(f"{d} places as dark as the site before the event", int(z.sum()), dark)
    return {d: lows[d] for d in CLEAR}


def snow():
    print("\nSection 5. The snow images")
    paper = {"1981-02-18": (0.95, 0.81), "1981-03-08": (1.01, 0.87), "1983-02-08": (1.27, 0.96), "1983-02-24": (1.14, 0.95), "1983-03-05": (1.56, 0.89), "1983-03-12": (1.35, 0.93)}
    for d in paper:
        check(f"{d} red west, east, divided by the forest around", [snow_ratio(d, z) for z in SNOW_ZONES], paper[d], 0.0051)
    check("cells in the two zones", tuple(int(z.sum()) for z in SNOW_ZONES), (6, 11))
    for low, high, rise in ((90, 150, (1.52, 1.49)), (150, 210, (1.22, 1.14)), (210, 270, (1.07, 1.07)), (150, 270, (1.13, 1.10))):
        last = abs(T) <= high if high == 270 else abs(T) < high
        zones = [(abs(T) >= low) & last & (abs(S) < 180) & side for side in ((T < 0) & (ROAD > 70), T > 0)]
        check(f"rise of red at equal distances, {low} to {high} m, west, east", [np.mean([snow_ratio(d, z) for d in SNOW_AFTER]) / np.mean([snow_ratio(d, z) for d in SNOW_BEFORE]) for z in zones], rise, 0.0051)
    for d, west, east, both in zip(SNOW_AFTER, (23, 32, 2, 5), (53, 38, 118, 37), (11, 13, 1, 2)):
        v = snow_lattice(d)
        as_high = v[1:] >= v[0]
        check(f"{d} places, with as large a rise west, east, on both sides", (len(as_high), *(int(n) for n in as_high.sum(0)), int(as_high.all(1).sum())), (517, west, east, both))
    peaks = [snow_along(d) for d in SNOW_AFTER]
    check("largest rise along the detour in the four images, west, m from the centre", [p[0] for p in peaks], [-180, 0, -180, -180])
    check("the same, east", [p[1] for p in peaks], [-60, 0, -480, 0])


def comparison():
    print("\nSection 6. Comparison places along the lines")
    strip = on_a_strip()
    rows = (("two-sided fall, smallest of the images", count_falls(), (0.043, 23, 1439, 0.069)),
            ("the same, only where a strip is seen", count_falls(pieces=strip), (0.043, 10, 989, 0.043)),
            ("best two-sided fall within 240 m", count_falls(reach=2), (0.073, 4, 1439, 0.012)),
            ("the same, only where a strip is seen", count_falls(reach=2, pieces=strip), (0.073, 2, 989, 0.009)),
            ("two-sided fall, season from 15 June", count_falls(615), (0.086, 3, 1685, 0.008)),
            ("half discs, first measure", count_discs("h_first", 2), (0.049, 71, 1390, 0.220)),
            ("the same, with the later images", count_discs("h_first", 2, (0, 1)), (0.049, 166, 2637, 0.271)),
            ("the same, only where a strip is seen", count_discs("h_first", 2, (0,), strip), (0.049, 17, 850, 0.086)),
            ("half discs, near infrared alone", count_discs("h_near_infrared", 2), (0.043, 246, 1390, 0.761)),
            ("half discs, second measure", count_discs("h_second", 2), (2.382, 15, 1386, 0.047)),
            ("the same, with the later images", count_discs("h_second", 2, (0, 1)), (2.382, 30, 2629, 0.049)),
            ("the same, only where a strip is seen", count_discs("h_second", 2, (0,), strip), (2.382, 6, 846, 0.030)),
            ("the same, with the smallest image in place of the mean", count_discs("h_second", 2, how=np.min), (-0.098, 430, 1386, 1.334)))
    for name, v, p in rows:
        check(f"{name}: value of the site, places as good, km, expected in 4.3 km", (v[0], v[1], round(v[2]), v[3]), p, 0.0006)
    v = count_falls(sets=[k for k in SETS if "82" in k])
    check("two-sided fall with the images of 1982 and 1983 alone: places, km, expected in 4.3 km", (v[1], round(v[2]), v[3]), (11, 840, 0.056), 0.0006)
    more = [count_falls(615, 2)]
    for years in ((0,), (0, 1)):
        for column in ("h_first", "h_near_infrared", "h_second"):
            more.append(count_discs(column, 1, years))
            more += [count_discs(column, 2, years)] if years == (0, 1) and column == "h_near_infrared" else []
            more += [count_discs(column, 2, years, how=np.min)] if (years, column) != ((0,), "h_second") else []
        for column in ("h_first", "h_second"):
            more += [count_discs(column, n, years, strip) for n in ((1,) if years == (0,) else (1, 2))]
    more = sorted(v[3] for v in more)
    check("19 further variants (one image enough, smallest image, both pairs of years, strip seen): expected in 4.3 km", more,
          (0.008, 0.038, 0.045, 0.047, 0.063, 0.071, 0.131, 0.189, 0.194, 0.207, 0.238, 0.255, 0.281, 0.677, 0.735, 0.831, 1.389, 1.967, 2.005), 0.0006)
    v = count_falls(limit=0.086)
    check("the first count, with the site at 0.086 in two images chosen by eye: places, expected in 4.3 km", (v[1], v[3]), (1, 0.003), 0.0006)
    check("pieces of 2 km with a strip in sight, and within 150 m of the mapped line, north", tuple(int(v) for v in strips(0)), (684, 669))
    check("the same, south", tuple(int(v) for v in strips(1)), (182, 98))


def strips(i):
    m = LINE["c_set"] == i
    return (m & (LINE["c_scatters"] >= 5) & (LINE["c_contrast"] >= 0.004)).sum(), (m & (LINE["c_scatters_on_line"] >= 5) & (LINE["c_contrast_on_line"] >= 0.004)).sum()


def heat_radius(pounds, inches):
    """49 CFR 192.903, in metres."""
    return 0.69 * math.sqrt(pounds) * inches * 0.3048


def extent():
    print("\nSection 7. The size")
    a, reach, centre = size("index")
    b, _, _ = size("nir")
    check("area above half of the deepest value, index and near infrared, ha", (sum(a[:2]), sum(b[:2])), (19.1, 16.6), 0.051)
    check("index, west and east of the pipe, ha", a[:2], (14.0, 5.0), 0.051)
    check("near infrared, west of the pipe, and cells east of it that lie apart, ha", (b[0], b[1], b[3]), (16.6, 0.0, 5.8), 0.051)
    check("reach of the patch in the index to the west and to the east of the pipe, m", reach, (390, 170), 5)
    check("centre of the scar, degrees", from_utm(X0 + centre[0], Y0 + centre[1], 41), (60.4220, 60.2625), 0.00006)
    check("the centre lies west of the pipe by, m", -float(from_line(PIPE, np.array([[centre[0]]]), np.array([[centre[1]]]))[1][0, 0]), 85, 0.6)
    ends = [math.hypot(LINES[k][-1, 0] - centre[0], LINES[k][-1, 1] - centre[1]) for k in ("pit road 1", "pit road 2")]
    check("the two roads of the pit end at, m from the centre of the patch", ends, (50, 290), 1.6)
    circle = [math.sqrt(v * 1e4 / math.pi) for v in (19, 27)]
    check("circles of 19 and 27 ha, radius in m", circle, (246, 293), 0.6)
    r = heat_radius(75 * 14.696, 1420 / 25.4)
    check("heat radius of a pipe of 1420 mm at 75 atmospheres, m, and its circle in ha", (r, math.pi * r ** 2 / 1e4), (390, 48), 0.51)
    check("ratio of the radii", [c / r for c in circle], (0.63, 0.75), 0.0051)
    rows, paper = table("bursts.csv"), ((307, 164, 0.54), (239, 123, 0.51), (262, 250, 0.95))
    for q, p in zip(rows, paper):
        h, c = heat_radius(float(q["pressure_psi"]), float(q["diameter_in"])), math.sqrt(float(q["burnt_ha"]) * 1e4 / math.pi)
        check(f"{q['place']}: heat radius, circle of the burnt ground, ratio", (round(h), round(c), round(c / h, 2)), p, 0.0051)


def other_explanations():
    print("\nSection 8. Works at the place, and NOAA-7")
    d = {k: float(abs(from_line(v, np.zeros((1, 1)), np.zeros((1, 1)))[1][0, 0])) for k, v in LINES.items()}
    check("distance of the line to Novopskov from the centre, m", d["Urengoy-Novopskov"], 79, 0.6)
    check("three older lines, m", (min(d[k] for k in OLDER), max(d[k] for k in OLDER)), (724, 780), 0.6)
    check("two power lines, m along the pipe to the south", [-v for v in sorted(crossing(k) for k in LINES if k.startswith("power"))][::-1], (669, 714), 0.6)
    ends = [float(abs(from_line(PIPE, LINES[k][-1:, :1], LINES[k][-1:, 1:])[1][0, 0])) for k in ("pit road 1", "pit road 2")]
    check("the two roads of the pit end at, m from the pipe", ends, (35, 11), 0.6)
    edge = abs(from_line(PIPE, LINES["pit edge"][:, :1], LINES["pit edge"][:, 1:])[1])
    check("outlined edge of the pit, m west of the pipe", (float(edge.min()), float(edge.max())), (368, 597), 1.0)
    ground = np.hypot(EAST + 270, NORTH - 210) < 100
    red = {d: picture(d)["red"] for d in (BEFORE,) + CLEAR}
    check("red of the ground at the pit end of the northern road, divided by the forest", [float(np.nanmean(v[ground]) / np.nanmedian(v[AROUND & FOREST])) for v in red.values()], (1.04, 1.41, 1.26, 1.28), 0.0051)
    rows = table("noaa7_passes.csv")
    check("clear passes on 10 and 11 March 1982, highest night excess", (len(rows), max(float(r["highest_excess_within_15_km"]) for r in rows if r["time_utc"][11:13] in ("22", "23", "00", "01"))), (10, 0.009), 0.0001)
    start = np.arange(0, 24, 1 / 60)
    hour = [(int(r["time_utc"][8:10]) - 10) * 24 + int(r["time_utc"][11:13]) + int(r["time_utc"][14:16]) / 60 for r in rows]
    seen = [k for k in rows[0] if k.startswith("seen")]
    for length, low, high in ((1, 0.90, 0.94), (6, 0.55, 0.62), (12, 0.25, 0.33), (24, 0.03, 0.06)):
        missed = []
        for zone in (0.0, -5.0):                                # the day in Universal Time, or in local time five hours ahead
            for k in seen:
                q = np.ones(len(start))
                for r, h in zip(rows, hour):
                    q *= np.where((h >= start + zone) & (h <= start + zone + length), 1 - float(r[k]), 1.0)
                missed.append(q.mean())
        check(f"share of fires of {length} h on 10 March that no pass would see, lowest and highest", (min(missed), max(missed)), (low, high), 0.0055)


def crossing(name):
    """Place along the pipe, in metres north of the centre, where another line crosses it."""
    p = LINES[name]
    dense = np.concatenate([a + (b - a) * np.linspace(0, 1, 200)[:, None] for a, b in zip(p[:-1], p[1:])])
    along, side = from_line(PIPE, dense[:, 0], dense[:, 1])
    ok = abs(along - HERE[0]) < 3000
    return float((along - HERE[0])[ok][np.argmin(abs(side[ok]))])


def lasting(series):
    value = [(int(q.split(":")[0]), float(q.split(":")[1])) for q in series.split()]
    early, late = [v for d, v in value if d < 19820101], [v for d, v in value if d > 19830101]
    return bool(late) and np.median(late) <= -0.08 + 1e-9 and (not early or np.median(early) - np.median(late) >= 0.08 - 1e-9), value


def profile(route):
    """Mean red light across the mapped line: sections of 100 km whose highest value lies within 60 m of the line, and all sections."""
    with np.load(DATA / "profiles.npz") as z:
        off, km, m = z["offset_m"].astype(int), z[route + "_km"], z[route].astype(float)
    m = np.where(m == -999, np.nan, m) / 10                     # thousandths of reflectance
    hit = [abs(off[np.nanargmax(np.nanmean(m[q], 0))]) <= 60 for k in range(0, int(km.max()) + 100, 100) for q in [(km >= k) & (km < k + 100)] if q.sum() >= 6]
    mean = np.nanmean(m, 0)
    return sum(hit), len(hit), float(mean[abs(off) <= 60].max()), scatter(mean)


def near_tobolsk():
    """Patches of 4 ha or more within 2.2 km of the line and 100 km of the city."""
    pieces = table("tobolsk_coverage.csv")
    check("line within 100 km of Tobolsk, km, and the part that could be judged", (8 * len(pieces), 8 * sum(int(r["judged"]) for r in pieces)), (200, 144))
    rows, seen = {}, 0
    for r in table("tobolsk_places.csv"):
        rows.setdefault(r["search"], []).append(r)
    new, old, other = (rows[k] for k in ("1982 and 1983", "1982 and 1983 against 1975 and 1976", "comparison, 1984 and 1985"))
    last, dip = [], []
    for r in new:
        keep, value = lasting(r["index_against_surroundings"])
        early, middle = [v for d, v in value if d < 19820101], [v for d, v in value if d // 10000 == 1982]
        (last if keep else dip if early and middle and np.median(early) - np.median(middle) >= 0.08 - 1e-9 else []).append(r)
    dark = [r for r in old if np.median([v for d, v in lasting(r["index_against_surroundings"])[1] if d in (19820822, 19830701, 19830708)] or [0]) <= -0.08 + 1e-9]
    check("places with a patch, those that last, those darker in 1982 only", (len(new), len(last), len(dip)), (106, 23, 6))
    check("places against the images of 1975 and 1976, those darker after 1981", (len(old), len(dark)), (57, 21))
    eye = sum(bool(r["seen_by_eye"]) for r in last + dip + dark)
    check("both searches together: places, those ruled out by other images, those looked at by eye", (len(new) + len(old), len(new) + len(old) - eye, eye), (163, 113, 50))
    check("comparison of 1984 and 1985, those that last", (len(other), sum(bool(lasting(r["index_against_surroundings"])[0]) for r in other)), (28, 5))
    area = []
    for day in CLEAR:
        f = fall(day)
        ok = FOREST & np.isfinite(f)
        mask = ok & (f - np.median(f[ok]) >= 0.15)
        start = np.unravel_index(np.argmin(np.where(mask, R, np.inf)), R.shape)
        area.append(float(with_corners(mask, start).sum() * 0.36))
    check("patch of the site by the same rule, ha", area, (29.5, 14.8, 27.0), 0.06)


def whole_lines():
    print("\nSection 9. A very large scar along the lines")
    for route, p in (("north", (19, 19, 16.24, 0.18)), ("south", (13, 15, 3.59, 0.11))):
        check(f"{route}ern line: sections of 100 km brightest within 60 m of the mapped line, all sections, mean height there and scatter, thousandths", profile(route), p, 0.0101)
    rows = table("coverage.csv")
    km = {}
    for r in rows:
        zone = "south of 57.5" if float(r["latitude"]) < 57.5 else "north"
        km[r["route"], zone] = km.get((r["route"], zone), 0) + 8 * int(r["judged"])
    a, b = km["north", "north"], km["south", "north"]
    check("km judged north of 57.5 N on the northern and the southern line, and together", (a, b, a + b), (1048, 408, 1456))
    weak = km["north", "south of 57.5"] + km["south", "south of 57.5"]
    check("km judged weakly south of 57.5 N", weak, 280)
    check("km of the two lines, 1,836 and 1,748, that are not judged", 1836 + 1748 - a - b - weak, 1848)
    big = table("large_patches.csv")
    last, alone = [], 0
    for r in big:
        keep, value = lasting(r["index_against_surroundings"])
        after = int(r["picture_after"])
        if keep:
            last.append(r)
        else:
            alone += not any(v > -0.08 for d, v in value if d > after or (d != after and d // 10000 == after // 10000))
    check("places with a patch of 40 ha or more, those that do not last, lasting ones", (len(big), len(big) - len(last), len(last)), (239, 215, 24))
    check("places that do not last and have no image without the loss in the same summer or later", alone, 0)
    check("lasting places without a verdict by eye", sum(not r["seen_by_eye"] for r in last), 0)
    burnt = noyabrsk()
    check("forest fire near Noyabrsk, 26 July and 2 September 1982, 26 June 1983, ha", burnt, (289, 2360, 1985), 6)
    t = table("tobolsk_passes.csv")
    check("night passes over Tobolsk in April 1982, highest excess near the line", (len(t), max(float(r["highest_excess_near_the_line"]) for r in t)), (34, 0.062), 0.0001)
    times = [np.datetime64(r["time_utc"]) for r in t]
    k = int(np.argmax(np.diff(times)))
    check("the longest gap between them", (str(times[k]), str(times[k + 1])), ("1982-04-09T00:09", "1982-04-19T21:59"))
    near_tobolsk()
    looks = table("fire_looks.csv")
    check("nights of 1982 used for the search of fires", sum(int(r["nights_used"] or 0) for r in looks), 254)
    june = [float(r["clear_looks_per_cell_near_a_line"]) for r in looks if r["month"] == "198206" and r["clear_looks_per_cell_near_a_line"]]
    check("clear looks at a place near a line in June 1982, morning and afternoon", june, (12.0, 10.5), 0.01)
    hot = table("hot_cells.csv")
    check("warm places at night within 15 km of a line in 1982", sum(r["test"] == "night" for r in hot), 5)
    alone = [r for r in hot if "one day only" in r["remark"]]
    check("spots of July and August hot on one day only, km from the mapped line", sorted(int(r["distance_from_the_mapped_line_km"]) for r in alone), [6, 10])


def noyabrsk():
    """Burnt area at 63.53 N, 75.93 E in three images."""
    zone, half = 43, 150
    x0, y0 = to_utm(63.53, 75.93, zone)
    e, n = np.meshgrid((np.arange(-half, half) + 0.5) * CELL, -(np.arange(-half, half) + 0.5) * CELL)
    out, first = [], None
    for row in (r for r in table("pictures.csv") if r["use"] == "noyabrsk"):
        shift = (0.0, 0.0)
        for _ in range(3):
            i, j = (float(row["y_upper_left"]) - y0 - n - shift[1]) / CELL - 0.5, (x0 + e + shift[0] - float(row["x_upper_left"])) / CELL - 0.5
            nir, red = (bilinear(reflectance(row, "noyabrsk_", b), i, j) for b in ("nir", "red"))
            if first is None or shift != (0.0, 0.0):
                break
            a, b = offset(reference, nir)
            shift = (b * CELL, -a * CELL)
        index = (nir - red) / (nir + red)
        if first is None:
            reference = nir
            mask, start = close((nir < 0.135) & (index < 0.42)), np.unravel_index(np.argmin(np.hypot(e - 600, n)), e.shape)
            first = area = with_corners(mask, start)
        else:
            low = (np.nanmedian(nir[first]) + np.nanmedian(nir)) / 2, (np.nanmedian(index[first]) + np.nanmedian(index)) / 2
            mask = close((nir < low[0]) & (index < low[1])) | first
            area = with_corners(mask, start)
        out.append(float(area.sum() * 0.36))
    return out


def close(mask):
    """Closes gaps of one cell (3 by 3 cells)."""
    def grow(m):
        p = np.pad(m, 1)
        return np.any([p[1 + i:p.shape[0] - 1 + i, 1 + j:p.shape[1] - 1 + j] for i in (-1, 0, 1) for j in (-1, 0, 1)], 0)

    def shrink(m):
        p = np.pad(m, 1)
        return np.all([p[1 + i:p.shape[0] - 1 + i, 1 + j:p.shape[1] - 1 + j] for i in (-1, 0, 1) for j in (-1, 0, 1)], 0)

    return shrink(grow(mask))


def with_corners(mask, start):
    """Connected cells, neighbours over corners included."""
    out, todo = np.zeros(mask.shape, bool), [tuple(int(v) for v in start)]
    while todo:
        i, j = todo.pop()
        if 0 <= i < mask.shape[0] and 0 <= j < mask.shape[1] and mask[i, j] and not out[i, j]:
            out[i, j] = True
            todo += [(i + a, j + b) for a in (-1, 0, 1) for b in (-1, 0, 1) if a or b]
    return out


def energy():
    print("\nSection 10. The energy of the gas")
    bore, pressure = 1.42 - 2 * 0.0175, 75 * 101325.0           # inner diameter in m, pressure in Pa
    mass = math.pi / 4 * bore ** 2 * 1000 * pressure * 0.01604 / (0.85 * 8.314 * 278)   # kg of methane in 1 km at 278 K
    heat = mass * 50.0e6 / 1e12                                 # TJ, lower heat value 50 MJ/kg
    check("gas in 1 km of the pipe, t, and its heat, TJ", (mass / 1000, heat), (93, 4.7), 0.51)
    three = 3 * 4.184
    check("three kilotons of TNT, TJ, and the length of pipe with the same heat, km", (three, three / heat), (12.6, 2.7), 0.051)


def figure(lows):
    """The curves of Figure 2 are the means of the three clear images."""
    print("\nFigure 2")
    rows = table("figure_2.csv")
    with np.errstate(invalid="ignore"):
        west, east = (np.nansum(v, 0) / np.isfinite(v).sum(0) for v in ([lows[d][k] for d in CLEAR] for k in (1, 2)))
    a = np.array([[float(r["west"]), float(r["east"])] for r in rows])
    check("largest difference between the curves of the figure and the recomputed ones", float(np.nanmax(abs(a - np.stack([west, east], 1) * 1000))), 0.0, 0.11)


if __name__ == "__main__":
    print('Numbers of the paper "Damaged Forest at the Site of the Soviet Gas Pipeline Explosion of 10 March 1982"')
    place()
    pictures()
    curves = leaf()
    snow()
    comparison()
    extent()
    other_explanations()
    whole_lines()
    energy()
    if (DATA / "figure_2.csv").exists():
        figure(curves)
    print("""
Only read, not recomputed here
  the list of ten partings of the lines, the length of the two trunk lines
  and the gaps of the map (from the complete map, OpenStreetMap)
  the result of the rule that was fixed first (patches of 3 ha away from the
  strip)
  the comparison of the 142 images of the catalogue with the place
  the two-sided falls and the losses in half discs at the points along the
  lines, the search for a strip and the profiles across the lines (from
  about 6,000 cut-outs of images)
  the share of the ground that NOAA-7 saw in each pass
  the large patches, the patches near Tobolsk and what was seen in them by
  eye
  the hot cells, the fire looks and the passes over Tobolsk
  the burnt and heated areas of the three other bursts and that near Ufa
  the earthquake bulletin
  the view on 7 May and 30 June 1982 (checked in a separate session)
  the clouds in the images of 25 June and 2 July 1983, and the wrong sweep
  in that of 16 June 1983 (seen by eye)
  the catalogue of the European Space Agency""")
    print(f"\nALL {len(passed)} CHECKS PASSED" if not failed else f"\n{len(failed)} OF {len(passed) + len(failed)} CHECKS FAILED: " + "; ".join(failed))
    raise SystemExit(bool(failed))
