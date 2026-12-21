"""Plot Fig. 1B, assemble Fig. 2 and set the final supplementary axes and keys."""

import re, math, csv
from pathlib import Path
import pymupdf as mu
import typography as K

HERE = Path(__file__).resolve().parent
inputs = HERE / "inputs"
out = HERE / "output"


def read(name):
    with (out / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def plate(k):
    return mu.open(inputs / ("Fig" + k + "_source.pdf"))


def freeze(d, subset=False):
    if subset:
        d.subset_fonts()
    return mu.open(stream=d.tobytes(garbage=4, deflate=True), filetype="pdf")


def output(d, k):
    d.save(out / ("Fig" + k + ".pdf"), garbage=4, deflate=True)
    d.close()


def change(d, key, new, count=1):
    # Locate the matching text in the actual drawing, independent of object numbering.
    refs = {i for i, *_ in d[0].get_xobjects()} | set(d[0].get_contents())
    (ref,) = [i for i in refs if key in d.xref_stream(i)]
    s = d.xref_stream(ref)
    assert s.count(key) == count, (key, s.count(key))
    d.update_stream(ref, s.replace(key, new))


def replace_font(d, old, style):
    page = d[0]
    ref = page.insert_font(fontname="new" + style, fontfile=K.files[style], set_simple=True)
    d.xref_copy(ref, old)


def typeset(doc):
    page = doc[0]
    edits = []
    halo = []
    for s in K.spans(page):
        t = s["text"].strip()
        if s["dir"] != (1.0, 0.0):
            continue
        if re.match(r"^-\d", t):
            edits.append((s, "−" + t[1:], "center"))
        elif re.fullmatch(r"\d+-\d+( cm)?", t):
            edits.append((s, t.replace("-", "–", 1), "right"))
        elif re.search(r"\d-\d", t):
            edits.append((s, re.sub(r"(\d)-(\d)", r"\1–\2", t), "center"))
        elif t in ("baseline", "202 reads", "202 reads baseline"):
            halo.append(s)
    for s, _, _ in edits:
        K.erase(page, s)
    for s in halo:
        K.erase(page, s)
    K.apply(page)
    for s, t, align in edits:
        K.put(page, s, t, align=align, stretch="match")
    if halo:
        r = halo[0]["bbox"]
        for s in halo[1:]:
            r |= s["bbox"]
        page.draw_rect(
            mu.Rect(r.x0 - 1.2, r.y0 + 0.8, r.x1 + 1.2, r.y1 - 0.8), color=None, fill=(1, 1, 1)
        )
        for s in halo:
            K.put(page, s, s["text"].strip(), stretch="match")
    return mu.open(stream=doc.tobytes(), filetype="pdf")


def trim(d, height):
    p = d[0]
    p.set_cropbox(mu.Rect(0, p.rect.height - height, p.rect.width, p.rect.height))
    return freeze(d, True)


def fig2():
    # Only the upper composition panel is retained. Panel B is redrawn from the tree.
    a = plate("2A")
    tree = mu.open(out / "Fig2B_tree.pdf")
    doc = mu.open()
    pg = doc.new_page(width=a[0].rect.width, height=a[0].rect.height)
    top = mu.Rect(0, 0, 538, 225)
    pg.show_pdf_page(top, a, 0, clip=top)
    pg.show_pdf_page(tree[0].rect, tree, 0, keep_proportion=False)
    doc = freeze(doc)
    pg = doc[0]
    updates = []
    for s in K.spans(pg):
        key = s["text"].strip()
        if key == "Class" and s["origin"].y < 225:
            updates.append((s, "Taxonomic group"))
        if key == "Thermoplasmatota (class unassigned)":
            updates.append((s, "Thermoplasmatota (other members)"))
        if re.fullmatch("[0-9]+-[0-9]+", key) and s["origin"].y < 225:
            updates.append((s, key.replace("-", "–")))
    assert len(updates) == 7
    for s, t in updates:
        K.erase(pg, s)
    K.apply(pg)
    for s, t in updates:
        K.put(pg, s, t, align="left" if t.startswith("Thermo") else "right", stretch="match")
    doc = trim(doc, 676.3637084960938)
    change(doc, b"(e)-53.000005(s)]TJ", b"(e)]TJ")
    output(doc, "2")


def figS1(native=None):
    if native:
        layer = mu.open(native)
        doc = mu.open()
        page = doc.new_page(width=522, height=552.298828125)
        y = 32.0086669921875
        page.show_pdf_page(mu.Rect(0, y, 522, y + 522), layer, 0, keep_proportion=False)
        source = freeze(doc)
    else:
        source = plate("S1")
    doc = trim(typeset(source), 509.82000732421875)
    # Restore Nitrosocosmicus in the genus key and keep the next label at its anchor.
    change(
        doc,
        b"(o)56(co)56(sm)-42.000005(i)-27(cu)56(s)-2750.0003(C)",
        b"(o)56(so)56(co)56(sm)-42.000005(i)-27(cu)56(s)-1750.0003(C)",
    )
    output(doc, "S1")


def figS3():
    # The unchanged diversity panels omit the blank journal header in the supplement.
    d = plate("S3")
    pg = d[0]
    pg.set_cropbox(mu.Rect(0, 0, 538, 494.76))
    output(d, "S3")


sites = ["AZ", "SG", "LC", "NA"]
pools = ["iDNA", "eDNA"]
X0 = [250.012, 322.832, 395.652, 468.473]
pw = 62.738
depths = ["0-5", "5-10", "10-20", "20-40", "40-60"]
ys = [49.012, 80.297, 111.586, 142.871, 174.16]
number = r"[0-9.]+"


def stream(d, token):
    matches = [x for x, *_ in d[0].get_xobjects() if token in d.xref_stream(x)]
    (ref,) = set(matches)
    return ref, d.xref_stream(ref).decode("latin-1")


def f(x):
    return f"{x:.5f}".rstrip("0").rstrip(".")


def fig1():
    d = typeset(plate("1"))
    idx, a = stream(d, b"1.600468 w 265.676")
    start = a.index("250.012 30.238 62.738008")
    base, a = a[:start], a[start:]
    pts = sorted(read("points"), key=lambda r: sites.index(r["site"]))
    means = read("means")
    ticks = read("ticks")

    def pos(i, nx):
        return X0[i] + pw * float(nx)

    # The only per-marker PDF clipping windows were on the last NA point.
    for s in ["527 170 4.2109987 6", "526 170 5.2109987 6"]:
        assert a.count(s + " re W n ") == 1
        a = a.replace(s + " re W n ", "468.473 30.238 62.738 162.691 re W n ")
    # Move the five grid lines and ticks per facet with the corresponding ggplot scale.
    tx = [pos(i, k["nx"]) for i in range(4) for k in ticks]
    grid = re.compile(
        r"[\d.]+ 30.238 [\d.]+ 162.691 re W n (\.909804 \.909804 \.909804 RG/a0 gs\[\]0 d 1 j \.746885 w )([\d.]+) 192.93 m \2 30.238 l S"
    )
    it = iter(enumerate(tx))

    def vg(m):
        j, x = next(it)
        return (
            f"{X0[j // 5]} 30.238 {pw} 162.691 re W n "
            + m[1]
            + f"{f(x)} 192.93 m {f(x)} 30.238 l S"
        )

    a, n = grid.subn(vg, a)
    assert n == 20, n
    it = iter(tx)

    def tick(m):
        x = f(next(it))
        return f"{x} 27.5 m {x} 30.238 l S"

    a, n = re.subn(r"([\d.]+) 27.5 m \1 30.238 l S", tick, a)
    assert n == 20, n
    it = iter(range(4))

    def label(m):
        i = next(it)
        return " ".join(
            f"9.5 0 0 -9.5 {f(tx[5 * i + j] - (5 if j == 4 else 2.5))} 24.624024 Tm"
            + ("[(1)30.000004(6)]TJ" if j == 4 else f"[({j * j})]TJ")
            for j in range(5)
        )

    a, n = re.subn(r"9\.5 0 0 -9\.5 [\d.]+ 24\.624024 Tm\[\(0\).*?\]TJ", label, a)
    assert n == 4, n
    # Keep both original Bezier paths for each sample (fill and outline) centered on R's x.
    # No rescaling of point radii or random jitter. Never move either legend symbol.
    end = a.index("468.473 30.238 62.738", a.index("524.133 174.16"))
    head, a = a[:end], a[end:]
    path = re.compile(r"[\d.]+ [\d.]+ m (?:[\d.]+ ){6}c (?:[\d.]+ ){6}c (?=f\*|S)")
    it = iter([r for r in pts for j in range(2)])

    def circle(m):
        item = next(it)
        i = sites.index(item["site"])
        v = m[0].split()
        cx = (float(v[0]) + float(v[7])) / 2
        assert abs(cx - X0[i] - pw * (math.sqrt(float(item["arcpercent"])) + 0.04) / 4.12) < 0.006
        assert (
            abs(float(v[1]) - (192.93 - 162.692 * float(item["ny"]))) < 1.74
        )  # Retain the original +/-0.055 depth jitter.
        dx = pos(i, item["nx"]) - cx
        for a1 in (0, 3, 5, 7, 10, 12, 14):
            v[a1] = f(float(v[a1]) + dx)
        return " ".join(v) + " "

    head, n = path.subn(circle, head)
    assert n == 190, n
    it = iter(range(8))

    def line(m):
        b = next(it)
        site = b // 2
        records = means[5 * b : 5 * b + 5]
        assert [r["depths_cm_re"] for r in records] == depths
        assert all(r["site"] == sites[site] and r["dna_type"] == pools[b % 2] for r in records)
        return (
            " ".join(
                f(pos(site, row["nx"])) + " " + f(ys[j]) + (" m" if j == 0 else " l")
                for j, row in enumerate(records)
            )
            + " S"
        )

    head, n = re.subn(r"[\d.]+ 49.012 m (?:[\d.]+ [\d.]+ l ){4}S", line, head)
    assert n == 8, n
    d.update_stream(idx, (base + head + a).encode("latin-1"))
    change(d, b"(DNA pools)", b"(DNA pool)")
    (ref,) = {
        r for r, _, _, font, *_ in d[0].get_fonts(full=True) if "BitstreamVeraSans-Roman" in font
    }
    replace_font(d, ref, "R")
    d.subset_fonts()
    output(d, "1")


def figS2():
    d = trim(typeset(plate("S2")), 452.8856506347656)
    ref, s = stream(d, b"100 61.7 10 6.999996 re")
    # Original top legend row sits in its own Form XObject. Add neutral pool line keys there.
    tag = " ET .267 .467 .667 rg .302 .302 .302 RG 0 j .4 w 100 61.7"
    assert s.count(tag) == 1
    start = s.index(tag) + 3
    end = s.index(" EMC Q", start)
    a_title = s[s.index(".044 Tc -.044 Tw/TT1 1 Tf 7.8242 0 0 7.8242 44.6211") : start]
    a_title = a_title.replace("44.6211 62.9795", "300 308.9434")
    top = " q 0 g BT " + a_title + " Q "
    bottom = " "
    for j, (text, col) in enumerate([("iDNA", ".141 .455 .71"), ("eDNA", ".91 .537 .098")]):
        x = 354 + 58 * j
        dash = "[4 3]0 d" if j else "[]0 d"
        top += f"q .23 G 1.33 w {dash} {x} 311.5295 m {x + 18} 311.5295 l S Q q 0 g BT /TT0 1 Tf 7.4 0 0 7.4 {x + 22} 308.9434 Tm ({text})Tj ET Q "
        x = 105 + j * 58
        bottom += f"q {col} rg {col} RG []0 d 1.536 w {x - 8} 65.2 m {x + 8} 65.2 l S {x + 2.6} 65.2 m {x + 2.6} 61.735 {x - 2.6} 61.735 {x - 2.6} 65.2 c {x - 2.6} 68.665 {x + 2.6} 68.665 {x + 2.6} 65.2 c f Q q 0 g BT /TT0 1 Tf 7.4 0 0 7.4 {x + 12} 62.7002 Tm ({text})Tj ET Q "
    d.update_stream(ref, (s[:start] + top + bottom + s[end:]).encode("latin-1"))
    change(d, b"(e)Tj .51099988 0 TD (s)Tj", b"(e)Tj")
    change(d, b"(l)Tj 2.1700004 0 TD (s)Tj", b"(l)Tj", 2)
    output(d, "S2")
