"""Audit the phase summaries on slides 21–23 of CronoConfMilanoBuffa.pdf."""

import argparse
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
DECK_HASH = "d642096fad49149e92a1c67df060e01111bac3fe61b3b7046566ab56a185076c"


def printed_ranks(rows):
    """Use competition ranking at the precision actually printed in the deck."""
    metrics = ["max_density_22", "kuiper_v_23", "resultant_r_23"]
    ranks = {}
    for metric in metrics:
        ordered = sorted((float(r[metric]) for r in rows if r[metric]), reverse=True)
        for row in rows:
            if row[metric]:
                ranks[row["group"], metric] = ordered.index(float(row[metric])) + 1
    print("Ranks among displayed rows (1 = largest, ties share a rank)")
    print("Group\tSlide 22 peak\tSlide 23 Kuiper V\tSlide 23 R")
    for row in rows:
        print(row["group"], *(ranks.get((row["group"], m), "—") for m in metrics), sep="\t")


def figure_peaks(pdf_path, rows):
    """Read bar heights from the two fixed-axis raster panels on slide 21."""
    if hashlib.sha256(pdf_path.read_bytes()).hexdigest() != DECK_HASH:
        raise SystemExit("The figure calibration requires the PDF edition specified in README.md.")
    import io
    import math
    import pymupdf
    from PIL import Image

    # Pixel coordinates in each original embedded image. x spans 0 to 2π.
    # The y coordinates correspond to the labeled zero and upper reference ticks.
    # Both panels have 36 equal-width bins. See README for the calibration details.
    calibration = [
        ("Malignant", 84, 565, 443, 80, 0.60),
        ("Luminal epithelial", 93, 571, 443, 96, 0.25),
    ]
    table = {row["group"]: row for row in rows}
    print("\nGroup\tSlide 21 digitized peak\tSlide 22 printed peak\tHistogram integral")
    with pymupdf.open(pdf_path) as document:
        page = document[20]
        images = sorted(page.get_image_info(xrefs=True), key=lambda info: info["bbox"][1])
        for info, (group, x0, x1, zero, tick, tick_value) in zip(images, calibration, strict=True):
            raw_image = document.extract_image(info["xref"])["image"]
            with Image.open(io.BytesIO(raw_image)) as embedded:
                pixels = embedded.convert("RGB").load()
            heights = []
            for index in range(36):
                x = int(x0 + (index + 0.5) * (x1 - x0) / 36)
                y = zero - 1
                while y >= 0:
                    red, _, blue = pixels[x, y]
                    if blue - red <= 40:
                        break
                    y -= 1
                heights.append((zero - 1 - y) * tick_value / (zero - tick))
            integral = sum(heights) * math.tau / 36
            if abs(integral - 1) > 0.01:
                raise ValueError(f"{group} digitization failed its unit-area check ({integral:.4f})")
            print(group, f"{max(heights):.3f}", table[group]["max_density_22"],
                  f"{integral:.4f}", sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path, help="Also digitize the slide 21 histograms (Python 3.10+, PyMuPDF and Pillow).")
    args = parser.parse_args()
    with (HERE / "displayed_phase_metrics.tsv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    printed_ranks(rows)
    if args.pdf:
        figure_peaks(args.pdf, rows)


if __name__ == "__main__":
    main()
