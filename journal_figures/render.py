"""Build the journal figure set from the repository root, without refitting models."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path
import pymupdf as pdf
from PIL import Image
import fig3
import fig4
import figS6
import panels

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def validate_layers(OUT):
    """Compare the native R geometry with the fixed Cairo exports used for typesetting."""
    for fig, layer, n, dy in [("S1", "S1", 1030, 32.00866699), ("S2", "S2A", 106, 0)]:
        with panels.plate(fig) as original, pdf.open(OUT / f"native_{layer}.pdf") as native:
            a, b = original[0], native[0]
            geom = b.get_drawings()
            assert len(geom) == n, (layer, len(geom))
            assert a.get_text().split()[-len(b.get_text().split()) :] == b.get_text().split(), (
                layer
            )
            for i, (old, new) in enumerate(zip(a.get_drawings()[-n:], geom)):
                for key in ("type", "color", "fill", "fill_opacity", "dashes", "width"):
                    assert old[key] == new[key], (layer, i, key)
                offset = (0, dy, 0, dy)
                assert all(
                    abs(u - v - d) < 0.003 for u, v, d in zip(old["rect"], new["rect"], offset)
                ), (layer, i)
            print(f"{layer}: verified {n} path bounds and styles and the text")


def build(assets, out, check_layers, models):
    out.mkdir(exist_ok=True, parents=True)
    inputs = assets / "inputs" if assets else None

    def execute(script, *args):
        subprocess.run(
            ["Rscript", "--vanilla", str(HERE / script), *map(str, args)], cwd=ROOT, check=True
        )

    panels.out = out
    figS6.order(ROOT, out)
    execute("layers.R", ROOT, out)
    execute("trees.R", ROOT, out)
    if check_layers or not assets:
        execute("composition.R", out)
    figS6.render(inputs, out)
    if models or inputs:
        fig4.render(out / "Fig4.pdf", models or inputs)
    if assets:
        panels.inputs = inputs
        if check_layers:
            validate_layers(out)
        panels.fig1()
        panels.fig2()
        fig3.render(inputs / "Fig3_source.pdf", out / "Fig3.pdf")
        panels.figS1()
        panels.figS2()
        panels.figS3()
    else:
        panels.figS1(out / "native_S1.pdf")
        print("Rendered the public components. The complete author layout requires --assets.")
    print("Output directory:", out)


def compare(assets, OUT):
    """Compare the displayed RGB values, independent of PDF timestamps and compression."""
    mismatches = []
    for name, spec in json.loads((assets / "reference.json").read_text()).items():
        with pdf.open(OUT / f"{name}.pdf") as result:
            assert len(result) == 1
            page = result[0]
            clip = pdf.Rect(0, spec["top"], page.rect.width, page.rect.height)
            z = spec["scale"]
            pix = page.get_pixmap(matrix=pdf.Matrix(z, z), clip=clip, alpha=False)
            image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
            w, h = spec["size"]
            if name in ("FigS4", "FigS5"):
                # Word used fixed-height slots, with a one-row crop or two rows of white padding.
                assert abs(image.height - h) <= 2 and image.width == w
                slot = Image.new("RGB", (w, h), "white")
                slot.paste(image)
                image = slot
            same = (
                image.size == (w, h)
                and hashlib.sha256(image.tobytes()).hexdigest() == spec["rgb_sha256"]
            )
            print(name, image.size, "match" if same else "different render")
            if not same:
                mismatches.append(name)
    if mismatches:
        raise SystemExit("Check fonts, renderer versions and inputs for " + ", ".join(mismatches))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--layers",
        action="store_true",
        help="Also draw S1 and S2A from the count tables and check their geometry.",
    )
    parser.add_argument(
        "--check", action="store_true", help="Check rendered RGB against the author reference."
    )
    parser.add_argument("--assets", type=Path, help="Local author bundle, outside the repository")
    parser.add_argument("--models", type=Path, help="Directory of saved model inputs for Fig. 4")
    parser.add_argument(
        "--out", type=Path, required=True, help="Output folder outside the repository"
    )
    args = parser.parse_args()
    out = args.out.resolve()
    if out.is_relative_to(ROOT):
        parser.error("Select a separate output directory")
    if args.check and not args.assets:
        parser.error("--check requires local reference data via --assets")
    if args.assets:
        args.assets = args.assets.resolve()
        if not (args.assets / "inputs").is_dir():
            parser.error("Missing local author inputs")
        if out.is_relative_to(args.assets):
            parser.error("Keep outputs separate from author inputs")
    if args.models:
        args.models = args.models.resolve()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    build(args.assets, out, args.layers, args.models)
    if args.check:
        compare(args.assets, out)
