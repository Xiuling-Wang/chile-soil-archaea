"""Rebuild the ASV matrix with the original area-scaled Cairo symbols."""

import csv, json, re
from pathlib import Path
import pymupdf as f
from typography import files


def order(root, out):
    with f.open(root / "release_2026-10-23/inputs/FigS6_rotated_header.pdf") as doc:
        ids = re.findall(r"ASV_\d+", doc[0].get_text())
    assert len(ids) == len(set(ids)) == 42
    (out / "S6_order.txt").write_text("\n".join(ids) + "\n")


def render(inputs, out):
    root = Path(__file__).resolve().parent.parent
    ids = (out / "S6_order.txt").read_text().splitlines()
    with (root / "data/file_A.txt").open() as source:
        annot = {
            r["asv_id"]: r for r in csv.DictReader(source, delimiter="\t") if r["asv_id"] in ids
        }
    rows = []
    for k in ids:
        r = annot[k]
        level = next(
            rank
            for rank in ("Genus", "Family", "Order", "Class")
            if r[rank] and not r[rank].endswith(("_fa", "_or"))
        )
        rows.append(dict(asv_id=k, taxon=r[level], Genus=r["Genus"] or "NA", Class=r["Class"]))
    data = list(
        csv.DictReader((root / "release_2026-10-23/inputs/S6_site_pool_values.csv").open())
    )
    # Read the marker shapes in their native device coordinates.
    if inputs is None:
        # The older public Cairo device rounded the symbols differently.
        with f.open(root / "release_2026-10-23/inputs/FigS6_rotated_header.pdf") as original:
            shapes = [
                v
                for v in original[0].get_drawings()
                if v["type"] == "fs" and v["fill"] and len(v["items"]) in [2, 4]
            ]
        # Align the two header heights using the first nonempty row.
        top = min((v["rect"].y0 + v["rect"].y1) / 2 for v in shapes)
        dy = top - 34.0617
    else:
        dy = 0
        shapes = json.loads((inputs / "S6_symbols.json").read_text())
        for symbol in shapes:
            symbol["type"] = "fs"
            symbol["items"] = [
                ("c", *(f.Point(pt) for pt in curve)) for curve in symbol.pop("curves")
            ]
            symbol["rect"] = f.Rect(symbol["rect"])
    assert len(rows) == 42 and len(data) == 336
    rowid = {r["asv_id"]: i for i, r in enumerate(rows)}
    sites = ["AZ", "SG", "LC", "NA"]
    pools = ["iDNA", "eDNA"]
    values = {
        (
            rowid[r["asv_id"]],
            sites.index(r["site_label"]) * 2 + pools.index(r["dna_type"]),
        ): float(r["mean_rel"])
        for r in data
    }
    expected = {
        (a["asv"], a["site"], a["pool"]): float(a["mean_rel"])
        for a in csv.DictReader((out / "bubbles.csv").open())
    }
    assert len(expected) == sum(v > 0 for v in values.values())
    for (i, j), v in values.items():
        assert abs(v - expected.get((ids[i], sites[j // 2], pools[j % 2]), 0)) < 1e-9
    oldx = [169.324 + 47.1993 * j for j in range(8)]
    oldy = [34.0617 + 7.6085 * i for i in range(42)]
    marks = {}
    for path in shapes:
        b = path["rect"]
        cx = (b.x0 + b.x1) / 2
        cy = (b.y0 + b.y1) / 2 - dy
        if (
            path["type"] != "fs"
            or not path["fill"]
            or len(path["items"]) not in [2, 4]
            or not 29 < cy < 351
        ):
            continue
        j = min(range(8), key=lambda k: abs(oldx[k] - cx))
        i = min(range(42), key=lambda k: abs(oldy[k] - cy))
        if abs(oldx[j] - cx) < 0.02 and abs(oldy[i] - cy) < 0.03:
            assert (i, j) not in marks
            marks[i, j] = path
    assert set(marks) == {k for k, v in values.items() if v > 0}, (
        len(marks),
        sum(v > 0 for v in values.values()),
    )
    # Check the observed marker order against the exact frozen abundance values.
    sorted_markers = sorted(marks, key=lambda k: values[k])
    widths = [marks[k]["rect"].width for k in sorted_markers]
    assert all(a <= b + 0.01 for a, b in zip(widths, widths[1:]))
    scale = 1.30
    pitch = 31.0
    rowpitch = 14.0
    left = 217.0
    top = 40.0
    width = left + 8 * pitch + 8
    bottom = top + 42 * rowpitch
    height = bottom + 66
    nd = f.open()
    np = nd.new_page(width=width, height=height)
    cols = [left + pitch * (j + 0.5) for j in range(8)]
    ys = [top + rowpitch * (i + 0.5) for i in range(42)]
    black = (0.149, 0.149, 0.149)
    gray = (0.898, 0.898, 0.898)
    sitecolors = {
        s: next(v["fill"] for (i, j), v in marks.items() if sites[j // 2] == s) for s in sites
    }

    def put(txt, x, y, size=9.3, font="helv", center=False, color=black):
        if center:
            x -= f.get_text_length(txt, fontname=font, fontsize=size) / 2
        np.insert_text((x, y), txt, fontname=font, fontsize=size, color=color)

    for j in range(8):
        np.draw_rect(
            f.Rect(left + j * pitch + 0.5, 24, left + (j + 1) * pitch - 0.5, 37),
            color=None,
            fill=gray,
        )
        put(pools[j % 2], cols[j], 34, 8.7, center=True)
    for j in range(4):
        np.draw_rect(
            f.Rect(left + 2 * j * pitch + 0.5, 7, left + (2 * j + 2) * pitch - 0.5, 21),
            color=None,
            fill=gray,
        )
        put(sites[j], (cols[2 * j] + cols[2 * j + 1]) / 2, 18, 10, "hebo", True)
    put(
        "ASV ID and taxon",
        left - 5 - f.get_text_length("ASV ID and taxon", fontname="hebo", fontsize=9.8),
        34,
        9.8,
        "hebo",
    )
    for i in range(43):
        np.draw_line(
            (left, top + i * rowpitch),
            (left + 8 * pitch, top + i * rowpitch),
            color=(0.91, 0.91, 0.91),
            width=0.3,
        )
    for j in range(8):
        np.draw_line((cols[j], top), (cols[j], bottom), color=(0.91, 0.91, 0.91), width=0.3)
    for j in range(1, 4):
        np.draw_line(
            (left + 2 * j * pitch, top),
            (left + 2 * j * pitch, bottom),
            color=(0.78, 0.78, 0.78),
            width=0.4,
        )
    np.draw_rect(f.Rect(left, top, left + 8 * pitch, bottom), color=(0.3, 0.3, 0.3), width=0.5)
    for i in range(1, 42):
        if rows[i]["Class"] != rows[i - 1]["Class"]:
            np.draw_line(
                (left, top + i * rowpitch),
                (left + 8 * pitch, top + i * rowpitch),
                color=(0.65, 0.65, 0.65),
                width=0.6,
            )
    # The public count table identifies control libraries with an NC field.
    controls = [k for k in annot[ids[0]] if "NC" in k.split("_")]
    assert controls
    stars = {k for k in ids if any(int(annot[k][c]) > 0 for c in controls)}
    for i, r in enumerate(rows):
        pieces = [
            (r["asv_id"] + "  ", "helv"),
            (r["taxon"], "heit" if r["Genus"] != "NA" else "helv"),
        ] + ([(" *", "helv")] if r["asv_id"] in stars else [])
        fs = 9.3
        length = sum(f.get_text_length(t, fontname=font, fontsize=fs) for t, font in pieces)
        x = left - 6 - length
        assert x >= 3, (r, x)
        for t, font in pieces:
            put(t, x, ys[i] + 3.2, fs, font)
            x += f.get_text_length(t, fontname=font, fontsize=fs)

    def draw_path(path, newcenter, factor):
        b = path["rect"]
        oldcenter = f.Point((b.x0 + b.x1) / 2, (b.y0 + b.y1) / 2)
        shape = np.new_shape()

        def move(pt):
            return f.Point(
                newcenter[0] + (pt.x - oldcenter.x) * factor,
                newcenter[1] + (pt.y - oldcenter.y) * factor,
            )

        for seg in path["items"]:
            assert seg[0] == "c", seg
            shape.draw_bezier(*(move(pt) for pt in seg[1:]))
        shape.finish(
            color=path["color"],
            fill=path["fill"],
            width=0.33165343,
            closePath=path["closePath"],
            fill_opacity=path.get("fill_opacity", 1),
            stroke_opacity=path.get("stroke_opacity", 1),
        )
        shape.commit()

    for (i, j), path in marks.items():
        draw_path(path, (cols[j], ys[i]), scale)
    # The existing four size-key markers undergo exactly the same scale change as the data markers.
    keys = []
    for path in shapes:
        b = path["rect"]
        cx = (b.x0 + b.x1) / 2
        cy = (b.y0 + b.y1) / 2 - dy
        if (
            path["fill"]
            and max(abs(v - 0.45098) for v in path["fill"]) < 0.002
            and abs(cx - 220.254) < 0.02
            and 370 < cy < 421
        ):
            keys.append(path)
    assert len(keys) == 4, len(keys)
    refs = list(csv.DictReader((out / "keys.csv").open()))
    assert [float(row["ref"]) for row in refs] == [0.05, 0.2, 0.5, 1.0]
    assert all(float(row["stroke"]) == 0.18 for row in refs)
    keys.sort(key=lambda a: a["rect"].y0)
    ly = bottom + 18
    put("Site", 10, ly, 9.5, "hebo")
    for j, s in enumerate(sites):
        x = 67 + j * 57
        y = ly - 3
        np.draw_circle((x, y), 3.6, color=(0.35, 0.35, 0.35), fill=sitecolors[s], width=0.45)
        put(s, x + 7, y + 3, 9)
    put("Mean relative abundance (%)", 10, ly + 29, 9.5, "hebo")
    for j, (path, label) in enumerate(zip(keys, ["0.05", "0.2", "0.5", "1.0"])):
        x = 240 + j * 57
        y = ly + 26
        draw_path(path, (x, y), scale)
        put(label, x + 13, y + 3, 9)
    # Guard physical marker separation (actual curve diameter comes from x bounds; 2-curve control bounds overestimate y).
    min_gap = min(
        ys[i2] - ys[i1] - (marks[i1, j]["rect"].width + marks[i2, j]["rect"].width) * scale / 2
        for j in range(8)
        for i1 in range(42)
        for i2 in range(i1 + 1, 42)
        if (i1, j) in marks and (i2, j) in marks
    )
    assert min_gap > 0.2, min_gap

    for ref, _, _, font, *_ in np.get_fonts():
        style = "B" if "Bold" in font else "I" if "Oblique" in font else "R"
        new = np.insert_font(fontname="new" + style, fontfile=files[style], set_simple=True)
        nd.xref_copy(new, ref)
    nd.subset_fonts()
    nd.save(out / "FigS6.pdf", garbage=4, deflate=True)
