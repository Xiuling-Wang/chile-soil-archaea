"""Point-based canvas for the ordinations and contribution charts."""

import math, csv
from pathlib import Path
import numpy as np
import pymupdf as fitz
from typography import files

R = Path(__file__).resolve().parent / "inputs"


def read(s):
    return list(
        csv.DictReader(
            (R / s).open(encoding="utf-8-sig"), delimiter="\t" if s.endswith("tsv") else ","
        )
    )


def col(h):
    if isinstance(h, (list, tuple, np.ndarray)):
        return tuple(float(v) for v in h)
    h = h.lstrip("#")
    return tuple(int(h[i : i + 2], 16) / 255 for i in (0, 2, 4))


def fade(a, b, f):
    f = min(max(f, 0), 1)
    return tuple((1 - f) * s + f * t for s, t in zip(col(a), col(b)))


fonts = {a: fitz.Font(fontfile=b) for a, b in files.items()}


def parts(t, font="R"):
    if isinstance(t, list):
        return t
    return [(str(t), font, 1, 0)]


def width(t, size, font="R"):
    return sum(fonts[f].text_length(s, fontsize=size * r) for s, f, r, dy in parts(t, font))


def chem(what, short=False, unit=False):
    labels = {
        "depth": "Depth",
        "moisture": "Moisture",
        "Conductivity": "Cond." if short else "Conductivity",
        "CN": "C:N",
    }
    if what in ("Feo", "Mno", "Alo", "Sio", "Fep", "Alp", "Mnp", "Fed", "Mnd"):
        t = [(what[:-1], "R", 1, 0), ({"o": "ox", "d": "d", "p": "p"}[what[-1]], "R", 0.72, 0.20)]
    elif what in ("NH4", "NO3"):
        t = [
            (what[:2], "R", 1, 0),
            (what[2], "R", 0.73, 0.20),
            (("+" if what == "NH4" else "−"), "R", 0.70, -0.44),
        ]
    elif what == "FeoFed":
        t = chem("Feo") + parts("/") + chem("Fed")
    else:
        t = parts(labels.get(what, what))
    return t


def sym(form, txt):
    return [(form, "I", 1, 0)] + parts(txt)


def xy(k):
    return float(k["dbRDA1"]), float(k["dbRDA2"])


def neg(t):
    return t.replace("-", "−")


COLAR = {"AZ": "F8766D", "SG": "7CAE00", "LC": "00BFC4", "NA": "C77CFF"}
DEPTH = [
    "0–5",
    "5–10",
    "10–20",
    "20–40",
    "40–60",
    "60–80",
    "80–100",
    "100–120",
    "120–140",
    "140–160",
    "160–180",
    "180–200",
]


class Canvas:
    def __init__(self, num, w, h, wp=451.276):
        self.name = "Figure_" + str(num)
        self.num = num
        self.w = w
        self.h = h
        self.wp = wp
        self.doc = fitz.open()
        self.p = self.doc.new_page(width=w, height=h)
        self.fonts = {}
        self.boxes = {}
        self.emitted = []
        self.clips = []
        self.srcs = []
        for a, b in files.items():
            self.p.insert_font(fontname="FX" + a, fontfile=b)

    def rect(self, x, y, w, h, fill=None, stroke=None, lw=0.4):
        assert w >= 0 and h >= 0
        self.p.draw_rect(
            (x, y, x + w, y + h),
            color=col(stroke) if stroke else None,
            fill=col(fill) if fill else None,
            width=lw,
        )

    def line(self, x1, y1, x2, y2, c="181818", lw=0.5):
        self.p.draw_line((x1, y1), (x2, y2), color=col(c), width=lw)

    def poly(self, pts, c="222222", lw=0.5, closed=False, fill=None, dash=None):
        self.p.draw_polyline(
            pts,
            color=col(c) if c else None,
            width=lw,
            closePath=closed,
            fill=col(fill) if fill else None,
            dashes=dash,
        )

    def marker(self, x, y, r, c, shape="o", outline=None, lw=0.38):
        oc = col(outline) if outline else None
        if shape == "o":
            self.p.draw_circle((x, y), r, fill=col(c), color=oc, width=lw)
        elif shape == "s":
            self.rect(x - r * 0.91, y - r * 0.91, 1.82 * r, 1.82 * r, c, outline, lw)
        else:
            self.poly(
                [(x, y - 1.25 * r), (x - 1.14 * r, y + 0.84 * r), (x + 1.14 * r, y + 0.84 * r)],
                outline,
                lw,
                True,
                c,
            )

    def arrow(self, a, b, c="191919", lw=0.65, sz=3.6, filled=True):
        dx = b[0] - a[0]
        dy = b[1] - a[1]
        l = math.hypot(dx, dy)
        if l < 0.1:
            return
        r = min(sz, l * 0.50) / l
        self.line(*a, b[0] - 0.07 * r * dx, b[1] - 0.07 * r * dy, c, lw)
        self.poly(
            [
                (b[0] - r * dx + 0.36 * r * dy, b[1] - r * dy - 0.36 * r * dx),
                b,
                (b[0] - r * dx - 0.36 * r * dy, b[1] - r * dy + 0.36 * r * dx),
            ],
            c,
            lw,
            filled,
            c if filled else None,
        )

    def txt(self, x, y, t, s=8, f="R", anchor="c", color="111111", rot=0, bg=None):
        w = width(t, s, f)
        shift = {"l": 0, "c": 0.5, "r": 1}[anchor]
        dx, dy = (1, 0) if rot == 0 else (0, -1)
        pos = -w * shift
        if bg:
            assert rot == 0
            self.rect(x + pos - 0.55, y - 0.55 * s, w + 1.1, 1.10 * s, bg)
        for st, ft, fac, disp in parts(t, f):
            xx = x + pos * dx - dy * (s * (0.345 + disp))
            yy = y + pos * dy + dx * (s * (0.345 + disp))
            self.p.insert_text(
                (xx, yy), st, fontsize=s * fac, fontname="FX" + ft, color=col(color), rotate=rot
            )
            pos += fonts[ft].text_length(st, fontsize=s * fac)
        self.emitted.append([x, y, "".join(i[0] for i in parts(t, f)), s, w, rot, anchor])
        return w

    def box(self, name, rect):
        self.boxes[str(name)] = rect

    def letter(self, x, y, l, s=11):
        self.txt(x, y, l, s, "B", "l", "000000")

    def finish(self, output):
        self.doc.subset_fonts()
        self.doc.save(output, deflate=True, garbage=4)
        self.doc.close()


def frame(
    canvas,
    box,
    xlim,
    ylim,
    xticks,
    yticks,
    tx,
    ty,
    ticksize=8,
    labelsize=9,
    dec=1,
    grid=False,
    border="191919",
    fat=0.64,
    gridcolor="DDDDDD",
    xshift=0,
    yshift=0,
):
    l, t, r, b = box
    X = lambda v: l + (v - xlim[0]) / (xlim[1] - xlim[0]) * (r - l)
    Y = lambda v: b - (v - ylim[0]) / (ylim[1] - ylim[0]) * (b - t)
    for vals, axis in ((xticks, "x"), (yticks, "y")):
        for v in vals:
            a = neg(f"{v:.{dec}f}")
            if axis == "x":
                if grid or abs(v) < 1e-7:
                    canvas.line(X(v), t, X(v), b, gridcolor, 0.4)
                canvas.line(X(v), b, X(v), b + 2.4, border, 0.55)
                canvas.txt(X(v), b + ticksize * 0.9, a, ticksize)
            else:
                if grid or abs(v) < 1e-7:
                    canvas.line(l, Y(v), r, Y(v), gridcolor, 0.4)
                canvas.line(l - 2.4, Y(v), l, Y(v), border, 0.55)
                canvas.txt(l - 4, Y(v), a, ticksize, "R", "r")
    canvas.rect(l, t, r - l, b - t, None, border, fat)
    canvas.txt((r + l) / 2, b + ticksize * 2.17 + xshift, tx, labelsize)
    canvas.txt(l - ticksize * 4.32 - yshift, (b + t) / 2, ty, labelsize, rot=90)
    return X, Y
