"""Shared text metrics and vector labels for the author figures."""

import os
from pathlib import Path
import pymupdf
import math


def find_fonts():
    """Use installed fonts only. Override the directory with FIGURE_FONTS."""
    roots = [
        Path(os.environ.get("FIGURE_FONTS", ".")),
        Path("/System/Library/Fonts/Supplemental"),
        Path("C:/Windows/Fonts"),
        Path("/usr/share/fonts/truetype/msttcorefonts"),
        Path("/usr/share/fonts/truetype/liberation2"),
    ]
    for directory in roots:
        for names in [
            ("Arial", "Arial Bold", "Arial Italic", "Arial Bold Italic"),
            ("arial", "arialbd", "ariali", "arialbi"),
            (
                "LiberationSans-Regular",
                "LiberationSans-Bold",
                "LiberationSans-Italic",
                "LiberationSans-BoldItalic",
            ),
        ]:
            files = [directory / (n + ".ttf") for n in names]
            if all(p.is_file() for p in files):
                print("Font family:", names[0])
                return dict(zip(["R", "B", "I", "BI"], map(str, files)))
    raise FileNotFoundError(
        "Set FIGURE_FONTS to a folder with Arial or Liberation Sans in four styles."
    )


files = find_fonts()
FONTFILES = {
    (False, False): files["R"],
    (True, False): files["B"],
    (False, True): files["I"],
    (True, True): files["BI"],
}
FONTS = {
    k: ("tn" if len(k) == 3 else "ar") + ("b" if k[-2] else "") + ("i" if k[-1] else "") + "x"
    for k in FONTFILES
}
_FONT = {k: pymupdf.Font(fontfile=v) for k, v in FONTFILES.items()}


def key(bold, italic, family="arial"):
    return ("t", bold, italic) if family == "times" else (bold, italic)


def text_length(t, bold, italic, size, family="arial"):
    return _FONT[key(bold, italic, family)].text_length(t, fontsize=size)


NOGFX = dict(
    images=pymupdf.PDF_REDACT_IMAGE_NONE,
    graphics=pymupdf.PDF_REDACT_LINE_ART_NONE,
    text=pymupdf.PDF_REDACT_TEXT_REMOVE,
)


def spans(page, rect=None):
    out = []
    for b in page.get_text("rawdict")["blocks"]:
        for line in b.get("lines", []):
            for s in line["spans"]:
                text = "".join(c["c"] for c in s["chars"])
                if not text.strip():
                    continue
                r = pymupdf.Rect(s["bbox"])
                if rect is not None and not pymupdf.Rect(rect).contains(r):
                    continue
                out.append(
                    dict(
                        text=text,
                        bbox=r,
                        origin=pymupdf.Point(s["origin"]),
                        size=s["size"],
                        font=s["font"],
                        color=s["color"],
                        dir=line["dir"],
                        chars=s["chars"],
                        bold="Bold" in s["font"],
                        italic="Oblique" in s["font"] or "Italic" in s["font"],
                    )
                )
    return out


def rgb(c):
    return ((c >> 16) & 255) / 255, ((c >> 8) & 255) / 255, (c & 255) / 255


def erase(page, sp):
    """Redact a span's glyphs only: a tiny box at each character centre (neighbours and graphics are untouched)."""
    for c in sp["chars"]:
        r = pymupdf.Rect(c["bbox"])
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        page.add_redact_annot(pymupdf.Rect(cx - 0.3, cy - 0.3, cx + 0.3, cy + 0.3), fill=False)


def measured(sp):
    """Advance of a span along its direction, from the glyph origins (PDFs written by Cairo place glyphs on a hinted grid,
    so their widths differ from the nominal font metrics by several per cent)."""
    ch = sp.get("chars") or []
    family = "times" if "Times" in sp.get("font", "") else "arial"
    nominal = text_length(sp["text"], sp["bold"], sp["italic"], sp["size"], family)
    if len(ch) < 2:
        return nominal, nominal
    dx, dy = sp["dir"]
    o0, o1 = ch[0]["origin"], ch[-1]["origin"]
    adv = (
        (o1[0] - o0[0]) * dx
        + (o1[1] - o0[1]) * dy
        + text_length(ch[-1]["c"], sp["bold"], sp["italic"], sp["size"], family)
    )
    return adv, nominal


def put(
    page,
    sp,
    text,
    size=None,
    bold=None,
    italic=None,
    align="left",
    color=None,
    dy=0,
    dx=0,
    runs=None,
    family=None,
    stretch=None,
):
    """Insert `text` with the span's anchor kept: align='left' keeps the start, 'right' the end, 'center' the middle
    (ends measured from the original glyph positions). `runs` = [(text, italic)] inserts mixed italic/roman text along the
    same baseline. `stretch`: None = nominal widths; "match" = the horizontal stretch of the original span (keeps the
    look of a replaced word in a Cairo PDF); a number = that factor."""
    size = size or sp["size"]
    bold = sp["bold"] if bold is None else bold
    italic = sp["italic"] if italic is None else italic
    color = rgb(sp["color"]) if color is None else color
    runs = runs or [(text, italic)]
    family = family or ("times" if "Times" in sp.get("font", "") else "arial")
    width_old, nominal_old = measured(sp)
    hs = (
        1.0
        if stretch is None
        else (width_old / nominal_old if stretch == "match" else float(stretch))
    )
    width_new = sum(text_length(t, bold, it, size, family) for t, it in runs) * hs
    dirx, diry = sp["dir"]
    o = sp["origin"]
    shift = {"left": 0, "right": width_old - width_new, "center": (width_old - width_new) / 2}[
        align
    ]
    x, y = o.x + dirx * shift + dx, o.y + diry * shift + dy
    angle = math.degrees(math.atan2(-diry, dirx))
    x_start, y_start = x, y
    for t, it in runs:
        fn, ff = FONTS[key(bold, it, family)], FONTFILES[key(bold, it, family)]
        if abs(angle) < 0.01 and abs(hs - 1) < 1e-6:
            page.insert_text((x, y), t, fontsize=size, fontname=fn, fontfile=ff, color=color)
        else:
            m = pymupdf.Matrix(hs, 0, 0, 1, 0, 0) * pymupdf.Matrix(angle)
            page.insert_text(
                (x, y),
                t,
                fontsize=size,
                fontname=fn,
                fontfile=ff,
                color=color,
                morph=(pymupdf.Point(x, y), m),
            )
        w = text_length(t, bold, it, size, family) * hs
        x, y = x + dirx * w, y + diry * w
    # approximate ink box of the inserted line (ascent .75, descent .25 of the size), rotated with the text
    nx, ny = diry, -dirx  # unit normal pointing "up" from the baseline
    pts = [
        (x_start + nx * size * 0.75, y_start + ny * size * 0.75),
        (x_start - nx * size * 0.25, y_start - ny * size * 0.25),
        (x + nx * size * 0.75, y + ny * size * 0.75),
        (x - nx * size * 0.25, y - ny * size * 0.25),
    ]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return pymupdf.Rect(min(xs), min(ys), max(xs), max(ys))


def apply(page):
    page.apply_redactions(**NOGFX)
