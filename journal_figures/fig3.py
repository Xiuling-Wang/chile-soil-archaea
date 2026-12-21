"""Reposition AZ, then reset the statistics, panel gap and DNA-pool key."""

import pymupdf
import pymupdf as pdf
import typography as K


def prepare(SRC):
    doc = pymupdf.open(SRC)
    page = doc[0]
    dr = page.get_drawings()
    sps = K.spans(page)
    az = next(s for s in sps if s["text"].strip() == "AZ")
    cen = pymupdf.Point((az["bbox"].x0 + az["bbox"].x1) / 2, (az["bbox"].y0 + az["bbox"].y1) / 2)
    box = next(
        d
        for d in dr
        if d.get("fill") == (1.0, 1.0, 1.0) and d["rect"].contains(cen) and d["rect"].width < 30
    )
    cover = pymupdf.Rect(
        box["rect"].x0 - 0.3, box["rect"].y0 - 0.3, box["rect"].x1 + 0.3, box["rect"].y1 + 0.3
    )
    lost = [d for d in dr if cover.contains(d["rect"]) and d is not box]
    points = [
        d
        for d in dr
        if d.get("fill")
        and d["type"] == "fs"
        and 5 < d["rect"].width < 6
        and abs(d["rect"].width - d["rect"].height) < 2.5
    ]
    assert all(d in points for d in lost), (
        "something other than a point lies wholly under the AZ box"
    )
    # r italic
    rsp = next(s for s in sps if s["text"].strip().startswith("r = "))
    K.erase(page, rsp)
    K.apply(page)
    K.put(page, rsp, rsp["text"], runs=[("r", True), (rsp["text"].strip()[1:], False)])
    # remove the box (and the AZ text), then redraw the point(s) that the removal took with it
    page.add_redact_annot(cover, fill=False)
    page.apply_redactions(
        images=pymupdf.PDF_REDACT_IMAGE_NONE,
        graphics=pymupdf.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED,
        text=pymupdf.PDF_REDACT_TEXT_REMOVE,
    )
    for d in lost:
        r = d["rect"]
        page.draw_oval(r, color=d.get("color"), fill=d["fill"], width=d.get("width") or 0.5)
    # new position: nearest shift to the left whose box touches no point

    def clear(rect):
        return not any(
            rect.intersects(
                pymupdf.Rect(
                    p["rect"].x0 - 0.8, p["rect"].y0 - 0.8, p["rect"].x1 + 0.8, p["rect"].y1 + 0.8
                )
            )
            for p in points
        )

    dx = next(
        -k * 0.5
        for k in range(2, 80)
        if clear(
            pymupdf.Rect(
                box["rect"].x0 - k * 0.5, box["rect"].y0, box["rect"].x1 - k * 0.5, box["rect"].y1
            )
        )
    )
    new = pymupdf.Rect(box["rect"].x0 + dx, box["rect"].y0, box["rect"].x1 + dx, box["rect"].y1)
    page.draw_rect(
        new, color=box.get("color"), fill=(1, 1, 1), width=box.get("width") or 0.5, radius=0.22
    )
    K.put(page, az, "AZ", dx=dx)

    for old in [b"(l)Tj 1.2620014 0 TD (s)Tj", b"(l)Tj .24500007 0 TD (s)Tj"]:
        (ref,) = [
            k
            for k, name, parent, _ in page.get_xobjects()
            if name == "Fm1" and not parent and old in doc.xref_stream(k)
        ]
        doc.update_stream(ref, doc.xref_stream(ref).replace(old, b"(l)Tj"))
    return doc.tobytes(garbage=2, deflate=True)


FRAME = 42.954
DOTS = (100.0, 149.0)
RADIUS = 4.0
TEXT_GAP = 3.6
LABEL_SIZE = 8.6
TITLE_SIZE = 8.9
Y = 13.1432  # PDF coordinates measured from the lower edge.


def circle(x, color):
    # Four cubic arcs form a true round key with the original outline and fill.
    r = RADIUS
    k = 0.55228475 * r
    return (
        f"q 1 0 0 1 {x} {Y} cm .539 w .2 .2 .2 RG {color} rg "
        f"{r} 0 m {r} {k} {k} {r} 0 {r} c {-k} {r} {-r} {k} {-r} 0 c "
        f"{-r} {-k} {-k} {-r} 0 {-r} c {k} {-r} {r} {-k} {r} 0 c h B Q "
    )


def render(source, output):
    data_in = prepare(source)
    doc = pdf.open(stream=data_in, filetype="pdf")
    page = doc[0]
    (source,) = [k for k, name, parent, _ in page.get_xobjects() if name == "Fm1" and not parent]
    stream = doc.xref_stream(source)
    start = stream.index(b".009 Tc -.009 Tw 8.1992 0 0 8.1992 52.2119")
    end = stream.index(b"/TT2 1 Tf 9 0 0 9 171.7241", start)
    old = stream[start:end]
    assert all(k in old for k in [b"(DNA)Tj", b"/Fm230 Do", b"/Fm233 Do", b"(i)Tj", b"(e)Tj"])
    # Use the original embedded Helvetica fonts. Each key and its label
    # share one x anchor, independent of the space between DNA pools.
    new = (
        f"0 Tc 0 Tw /TT0 {TITLE_SIZE} Tf 1 0 0 1 {FRAME} {Y - 0.345 * TITLE_SIZE:.4f} Tm "
        "(DNA pool)Tj ET "
    )
    new += circle(DOTS[0], ".141 .455 .71") + circle(DOTS[1], ".91 .537 .098")
    new += f"BT /TT1 {LABEL_SIZE} Tf 0 Tc 0 Tw "
    for x, text in zip(DOTS, ("iDNA", "eDNA")):
        new += f"1 0 0 1 {x + RADIUS + TEXT_GAP} {Y - 0.345 * LABEL_SIZE:.4f} Tm ({text})Tj "
    # Close 20% of the distance between the two plot frames. The panel
    # strips, labels, lines and points all travel by the same translation.
    gap = 294.744 - 224.020
    shift = round(0.20 * gap, 4)
    a = b"4.7017 250.5186 Tm (A)Tj ET "
    b = b"258.4663 250.5635 Tm (B)Tj "
    assert stream.count(a) == stream.count(b) == 1 and stream[:start].endswith(b)
    before = stream[:start].replace(
        a, (f"17.454 250.5186 Tm (A)Tj ET q 1 0 0 1 -{shift} 0 cm ").encode()
    )
    before = before.replace(b, b"269.244 250.5186 Tm (B)Tj ET Q 0 g BT ")
    # The original italic p and r are stored in two different PDF streams.
    stats = stream[end:].replace(b"9 0 0 9 171.7241 212.961", b"10 0 0 10 173.7 215.661")
    assert stats != stream[end:]
    doc.update_stream(source, before + new.encode("ascii") + stats)
    (tag,) = [k for k in page.get_contents() if b"/arix 9 Tf" in doc.xref_stream(k)]
    corr = doc.xref_stream(tag)
    assert b"/arx 9 Tf 174.72118 225.957" in corr
    corr = corr.replace(b"/arix 9 Tf 171.7241 225.957", b"/arix 10 Tf 173.7 228.657")
    corr = corr.replace(b"/arx 9 Tf 174.72118 225.957", b"/arx 10 Tf 177.0301 228.657")
    doc.update_stream(tag, corr)
    page.set_mediabox(pdf.Rect(0, 0, page.rect.width - shift, page.rect.height))
    data = doc.tobytes(garbage=4, deflate=True)
    doc.close()
    with (
        pdf.open(stream=data_in, filetype="pdf") as before,
        pdf.open(stream=data, filetype="pdf") as after,
    ):
        a, b = before[0], after[0]
        assert abs(a.rect.width - b.rect.width - shift) < 0.002 and a.rect.height == b.rect.height
        assert a.get_text().split() == b.get_text().split()
        g, h = a.get_drawings(), b.get_drawings()
        assert len(g) == len(h)
        for i, j in zip(g, h):
            if i["rect"].y0 < 244:
                dx = shift if i["rect"].x0 > 240 else 0
                assert len(i["items"]) == len(j["items"])
                for old_path, new_path in zip(i["items"], j["items"]):
                    assert old_path[0] == new_path[0]
                    for u, v in zip(old_path[1:], new_path[1:]):
                        if isinstance(u, (pdf.Point, pdf.Rect, pdf.Quad)):
                            if isinstance(u, pdf.Quad):
                                u, v = ([x for point in q for x in point] for q in (u, v))
                            assert all(
                                abs(x - y - (dx if n % 2 == 0 else 0)) < 0.002
                                for n, (x, y) in enumerate(zip(u, v))
                            )
                        else:
                            assert u == v
            assert i["color"] == j["color"] and i["fill"] == j["fill"]
        frames = [j["rect"] for j in h if j["rect"].height > 180 and j["rect"].width > 80]
        assert abs(frames[1].x0 - frames[0].x1 - 0.8 * gap) < 0.002
        print("Panel gap in points:", frames[1].x0 - frames[0].x1)
        marks = [j["rect"] for j in h if j["rect"].y0 > 244]
        assert len(marks) == 2 and all(abs(k.width - 2 * RADIUS) < 0.01 for k in marks)
        print(
            "Verified all graphic paths above the key and all text. Key widths:",
            [k.width for k in marks],
        )
    output.write_bytes(data)
