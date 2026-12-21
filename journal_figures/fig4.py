"""Render the ten-variable dbRDA models, site scores and partitioned contributions."""

import csv, math
from pathlib import Path
import numpy as np
import canvas as art
from canvas import read, xy, width, chem


def scores(n, dom, pool):
    return read(dom + "_" + pool + "_" + n + ".csv")


LABELS = {
    "ai": {
        "pH": (-0.446, 0.199),
        "Conductivity": (-0.132, 0.188),
        "CN": (0.196, -0.048),
        "NH4": (-0.236, 0.042),
        "NO3": (-0.155, -0.11),
        "Feo": (-0.01, -0.312),
        "moisture": (0.105, -0.486),
        "Alo": (0.298, -0.37),
        "Mno": (0.419, -0.158),
        "Sio": (0.328, -0.253),
    },
    "ae": {
        "pH": (-0.485, -0.235),
        "Conductivity": (-0.155, -0.2),
        "CN": (0.071, 0.205),
        "NH4": (-0.393, -0.073),
        "NO3": (-0.368, 0.071),
        "Feo": (-0.129, 0.369),
        "moisture": (-0.08, 0.513),
        "Alo": (0.189, 0.52),
        "Mno": (0.367, 0.322),
        "Sio": (0.342, 0.185),
    },
}


def adjust(key, arrows, pts, dims, X, Y, amul):
    # Optimise typography only. The fitted vector tips and site scores are immutable.
    left, top, right, bottom = dims
    fs = 7.57
    locs = {r["variable"]: np.array([X(xy(r)[0] * amul), Y(xy(r)[1] * amul)]) for r in arrows}
    mid = np.array([X(0), Y(0)])
    boxes = []
    segs = []
    cache = {}
    t = np.linspace(0.02, 1, 26)
    forbidden = np.vstack([mid + np.outer(t, k - mid) for k in locs.values()])
    # Small deterministic deviations around hand-set reading order and preferred leader directions.
    for k in sorted(locs, key=lambda z: np.linalg.norm(locs[z] - mid)):
        A = locs[k]
        p, q = LABELS[key][k]
        T = np.array([X(p), Y(q)])
        r = np.linalg.norm(A - mid)
        hw = width(chem(k, True), fs) * 0.5 + 0.9
        hh = fs * 0.56
        gx, gy = np.meshgrid(
            np.arange(max(left + hw + 1, T[0] - 44), min(T[0] + 45, right - hw - 1), 1.15),
            np.arange(max(top + hh + 1, T[1] - 43), min(T[1] + 44, bottom - hh - 1), 1.15),
        )
        g = np.column_stack((gx.ravel(), gy.ravel()))
        for a, b, hw0, hh0 in boxes:
            g = g[(abs(g[:, 0] - a) > hw + hw0 + 0.65) | (abs(g[:, 1] - b) > hh + hh0 + 0.4)]
        if segs:
            obs = np.vstack([forbidden, *segs])
        else:
            obs = forbidden

        def drop(g, obs, pad):
            for a, b in obs:
                g = g[(abs(g[:, 0] - a) > hw + pad) | (abs(g[:, 1] - b) > hh + pad)]
            return g

        g = drop(g, obs, 0.92)
        g = drop(g, pts, 3.0)
        assert len(g), (k, key)
        vec = g - A
        dist = np.linalg.norm(vec, axis=1)
        out = vec / (dist[:, None] + 1e-5)
        rr = 1 / np.max(abs(vec) / np.array([hw, hh]), axis=1)
        edge = vec * (1 - rr[:, None])
        cost = (
            np.linalg.norm(g - T, axis=1) * 0.9
            + (dist * (1 - rr)) * 0.38
            + (1 - out @ ((A - mid) / r)) * 4.0
        )
        path = A + t[None, :, None] * edge[:, None, :]
        # Keep leader lines legible and prevent crossing earlier text or pointers.
        for x, y, w0, h0 in boxes:
            j = (abs(path[:, :, 0] - x) < w0 + 0.6) & (abs(path[:, :, 1] - y) < h0 + 0.6)
            cost += 600 * j.any(axis=1)
        for pt in pts:
            if np.linalg.norm(pt - A) > 61:
                continue
            cost += 0.71 * np.maximum(
                (2.75) - np.min(np.sqrt(np.sum((path - pt) ** 2, axis=2)), axis=1), 0
            )
        for prev in list(locs.values()):
            if np.allclose(prev, A):
                continue
            c1 = prev - mid
            c2 = A - mid
            da = vec[:, 0] * c1[1] - vec[:, 1] * c1[0]
            db = c2[0] * c1[1] - c2[1] * c1[0]
            k1 = -db / np.where(abs(da) > 0.00001, da, 1e-5)
            k2 = (vec[:, 0] * c2[1] - vec[:, 1] * c2[0]) / np.where(abs(da) > 0.00001, da, 1e-5)
            cost += 44 * ((k1 > 0) & (k1 < 1 - rr) & (k2 > 0) & (k2 < 1))
        j = np.argmin(cost)
        u, v = g[j]
        cache[k] = (u, v)
        boxes.append((u, v, hw, hh))
        segs.append(path[j])
    return cache


# Canvas units are PDF points. Absolute positions keep the original scales.
TAG_X = 11.0
TOP_HEADER = 10.5
LOWER_DROP = 4.0
KEY_X, KEY_STEP = 100, 57
# The longer labels need their own leader lines, leaving all other labels fixed.
CONDUCTIVITY = {"iDNA": (139.5, 39.0), "eDNA": (355.0, 153.0)}


def stars(pool, model):
    with (art.R / "marginal.csv").open() as stream:
        terms = [
            r
            for r in csv.DictReader(stream)
            if (r["dom"], r["pool"], r["cmp"]) == ("archaea", pool, "existing")
        ]
    assert len(terms) == len({r["variable"] for r in terms}) == int(model["nvar"]) == 10
    assert all(
        r["n"] == model["n"] and r["np"] == model["nperm"] == "9999" and r["r"] == model["adj"]
        for r in terms
    )
    marked = {r["variable"]: float(r["bon"]) for r in terms if float(r["bon"]) < 0.05}
    assert all(
        math.isclose(float(r["bon"]), min(1, len(terms) * float(r["p"])), abs_tol=1e-8)
        for r in terms
    )
    return marked


def ordination(c, pool, index, offset, model):
    l, t, r, b = box = (37 + offset, 18, 217 + offset, 172)
    sites = scores("sites", "archaea", pool)
    arrows = scores("biplot", "archaea", pool)
    assert len(sites) == int(model["n"]) and len(arrows) == 10
    c.letter(TAG_X + offset, TOP_HEADER, "AB"[index], 11.1)
    c.txt(l, TOP_HEADER, pool, 8.65, "B", "l")
    summary = (
        art.parts("Adj. ")
        + art.sym("R", "² = %.3f, " % float(model["adj"]))
        + art.sym("p", " = %.4f" % float(model["p"]))
    )
    axes = ["dbRDA%d (%.1f%%)" % (i, 100 * float(model["axis" + str(i)])) for i in (1, 2)]
    mx, my, scale = [(-0.025, -0.08, 119), (-0.053, 0.233, 118)][index]
    xlim = [mx + q * (r - l) * 0.5 / scale for q in (-1, 1)]
    ylim = [my + q * (b - t) * 0.5 / scale for q in (-1, 1)]

    def ticks(lim):
        return [x * 0.3 for x in range(-3, 4) if lim[0] + 0.055 < x * 0.3 < lim[1] - 0.055]

    X, Y = art.frame(
        c,
        box,
        xlim,
        ylim,
        ticks(xlim),
        ticks(ylim),
        *axes,
        7.8,
        8.8,
        1,
        True,
        "494949",
        0.55,
        "E2E2E2",
        -0.85,
        -8.6,
    )
    c.txt(l + 5.0, t + 9.0, summary, 7.65, "R", "l", bg="FFFFFF")
    for row in sorted(sites, key=lambda s: -int(s["depth_order"])):
        x, y = art.xy(row)
        color = art.COLAR[row["site"].replace("NB", "NA")]
        alpha = 0.24 + 0.76 * (int(row["depth_order"]) - 1) / 4
        c.marker(
            X(x),
            Y(y),
            2.85,
            art.fade("FFFFFF", color, alpha),
            "o",
            art.fade("FFFFFF", color, alpha * 0.93),
            0.18,
        )
    for row in arrows:
        x, y = art.xy(row)
        c.arrow((X(0), Y(0)), (X(x * 0.98), Y(y * 0.98)), c="202326", lw=0.72, sz=3.15)
    pts = np.array([(X(art.xy(s)[0]), Y(art.xy(s)[1])) for s in sites])
    pos = adjust("a" + pool[0], arrows, pts, box, X, Y, 0.98)
    pos["Conductivity"] = CONDUCTIVITY[pool]
    for row in arrows:
        key = row["variable"]
        x, y = art.xy(row)
        a, z = X(x * 0.98), Y(y * 0.98)
        u, v = pos[key]
        label, size = art.chem(key, False), 7.57
        hw, hh = art.width(label, size) * 0.5 + 0.55, size * 0.52
        assert l < u - hw and u + hw < r and t < v - hh and v + hh < b
        if key == "Conductivity":
            assert all(abs(x - u) > hw + 3.0 or abs(y - v) > hh + 3.0 for x, y in pts)
        dist = math.hypot(u - a, v - z)
        rate = 1 / max(abs((u - a) / hw), abs((v - z) / hh), 0.01)
        if (1 - rate) * dist > 2.7:
            dx, dy = (u - a) / dist, (v - z) / dist
            end = np.array([u - rate * (u - a) - 0.4 * dx, v - rate * (v - z) - 0.4 * dy])
            if key == "Conductivity":
                if pool == "iDNA":
                    end[0] = u + 5.0  # Route the leader between the SG points.
                dx, dy = (end - [a, z]) / np.linalg.norm(end - [a, z])
                vec = end - [a, z]
                fraction = ((pts - [a, z]) @ vec / (vec @ vec)).clip(0, 1)
                assert np.linalg.norm(pts - [a, z] - np.outer(fraction, vec), axis=1).min() > 3.6
            c.line(a + dx * 0.8, z + dy * 0.8, *end, "5E6673", 0.37)
        c.txt(u, v, label, size, color="15253E", bg="FFFFFF")


def contributions(c, pool, index, offset, model):
    l, t, r, b = 37 + offset, 251 + LOWER_DROP, 217 + offset, 374 + LOWER_DROP
    data = [d for d in art.read("partition.csv") if d["dom"] == "archaea" and d["pool"] == pool]
    marked = stars(pool, model)
    assert len(data) == 10 and marked.keys() <= {d["variable"] for d in data}
    header = t - 7.5
    c.letter(TAG_X + offset, header, "CD"[index], 11.1)
    c.txt(l, header, pool, 8.65, "B", "l")
    w = (r - l) / len(data)

    def y(value):
        return b - value * (b - t) / 32.5

    for v in range(0, 31, 5):
        c.line(l, y(v), r, y(v), "DFDFDF", 0.38)
        c.txt(l - 4, y(v), str(v), 7.8, "R", "r")
        c.line(l - 2, y(v), l, y(v), "505050", 0.45)
    for j, d in enumerate(data):
        assert int(d["rank"]) == j + 1
        k, x, h = d["variable"], l + (j + 0.5) * w, y(float(d["share"]))
        c.rect(x - w * 0.38, h, w * 0.76, b - h, "A7A7A7", "4D4D4D", 0.35)
        c.line(x, b, x, b + 1.85, "555555", 0.5)
        c.txt(x, b + 3.4, art.chem(k, False), 8.05, anchor="r", rot=90)
        if k in marked:
            c.txt(x, h - 2.7, "*", 9.85, "B", color="B51529")
    c.rect(l, t, r - l, b - t, None, "535353", 0.52)
    c.txt(
        l - 22,
        (t + b) / 2,
        art.parts("Share of partitioned adj. ") + art.sym("R", "² (%)"),
        8.46,
        rot=90,
    )


def render(output, directory):
    art.R = Path(directory)
    c = art.Canvas(4, 451.276, 435.65)
    for i, pool in enumerate(("iDNA", "eDNA")):
        offset = 225 * i
        (model,) = [
            d for d in art.read("models.csv") if d["dom"] == "archaea" and d["pool"] == pool
        ]
        ordination(c, pool, i, offset, model)
        contributions(c, pool, i, offset, model)
        c.box("AB"[i], [1 + offset, 0, 224 + offset, 197])
        c.box("CD"[i], [1 + offset, 233 + LOWER_DROP, 224 + offset, 435])
    original = 89 - art.width("Depth", 8.35, "B")
    left = 37
    first_key = KEY_X + (left - original)
    c.txt(left, 206, "Site", 8.35, "B", "l")
    c.txt(left, 220, "Depth", 8.35, "B", "l")
    for j, (site, color) in enumerate(art.COLAR.items()):
        x = first_key + KEY_STEP * j
        c.marker(x, 206, 4.1, color)
        c.txt(x + 7, 206, site, 8.3, anchor="l")
    for j, depth in enumerate(art.DEPTH[:5]):
        x = first_key + KEY_STEP * j
        c.marker(
            x, 220, 3.8, art.fade("FFFFFF", "202020", 0.24 + 0.76 * j / 4), "o", "666666", 0.35
        )
        c.txt(x + 7, 220, depth + " cm", 8.1, anchor="l")

    assert sum(k[2] == "Conductivity" for k in c.emitted) == 4
    c.finish(output)
