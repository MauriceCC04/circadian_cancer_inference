#!/usr/bin/env python3
"""Recover approximate slide-21 histogram bars from the supplied PDF raster.

This checks a printed graphical result, not a phase vector or biological run.
Dependencies: numpy, pandas, pymupdf (fitz). No OCR or external service is used.

Example:
    python digitize_slide21_histograms.py --pdf /path/to/deck.pdf --out output

The dimensions, crop and calibrations below are specific to page 21 of the
verified attached deck. A different PDF with different native image dimensions
fails rather than silently applying an incompatible calibration.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import fitz
import numpy as np
import pandas as pd

TAU = 2 * np.pi
CALIBRATION = (
    {"population": "malignant", "expected_width": 1790, "expected_height": 530,
     "bin_left_pixel": 84, "bin_right_pixel": 565, "baseline_y": 443,
     "calibration_y": 80, "calibration_density": .6,
     "slide22_max_density_printed": .58},
    {"population": "luminal_epithelial", "expected_width": 1789, "expected_height": 530,
     "bin_left_pixel": 93, "bin_right_pixel": 571, "baseline_y": 443,
     "calibration_y": 96, "calibration_density": .25,
     "slide22_max_density_printed": .23},
)


def digitize(pdf: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    doc = fitz.open(pdf)
    if len(doc) != 28:
        raise ValueError("The inspected presentation has 28 pages.")
    page = doc[20]
    images = sorted(page.get_images(full=True),
                    key=lambda item: page.get_image_rects(item[0])[0].y0)
    if len(images) != 2:
        raise ValueError("Slide 21 must contain exactly the two inspected native images.")
    rows, summaries = [], {}
    for spec, entry in zip(CALIBRATION, images):
        pix = fitz.Pixmap(doc, entry[0])
        if (pix.width, pix.height) != (spec["expected_width"], spec["expected_height"]):
            raise ValueError("Native dimensions differ; recalibrate from the printed axes.")
        if pix.n != 3:
            raise ValueError("Expected the inspected RGB native chart.")
        rgb = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3).astype(int)
        density = []
        for b in range(36):
            x = round(spec["bin_left_pixel"] + (b + .5) *
                      (spec["bin_right_pixel"] - spec["bin_left_pixel"]) / 36)
            # Dominant blue is RGB (142,186,217). A tolerance of four permits
            # compression/antialiasing while keeping white backgrounds out.
            err = np.abs(rgb[80:spec["baseline_y"], x] - [142, 186, 217]).max(axis=1)
            matching_y = np.flatnonzero(err <= 4)
            if not len(matching_y):
                raise ValueError(f"No histogram blue pixels in bin {b}.")
            # Legend patches can share the same blue. Retain the last vertical
            # component, which connects to the histogram baseline. Allow short
            # interruptions (at most four pixels) from overlaid grid lines.
            components = np.split(matching_y, np.flatnonzero(np.diff(matching_y) > 4) + 1)
            component = components[-1]
            if component[-1] + 80 < spec["baseline_y"] - 3:
                raise ValueError("Selected blue component does not connect to baseline.")
            top = int(component[0] + 80)
            v = ((spec["baseline_y"] - top) /
                 (spec["baseline_y"] - spec["calibration_y"]) * spec["calibration_density"])
            density.append(v)
            rows.append({"population": spec["population"], "bin_index0": b,
                         "start_radians": b * TAU / 36, "end_radians": (b + 1) * TAU / 36,
                         "density_per_radian_approx": round(v, 5), "top_pixel_y": top})
        integral = float(sum(density) * TAU / 36)
        if abs(integral - 1) > .02:
            raise ValueError("Raster-derived density fails the calibration integral check.")
        summaries[spec["population"]] = {
            **spec, "native_image_xref": entry[0], "n_bins_inferred": 36,
            "max_density_per_radian_approx": max(density),
            "density_integral_approx": integral,
            "two_pixel_density_allowance": (2 * spec["calibration_density"] /
                                            (spec["baseline_y"] - spec["calibration_y"])),
        }
    provenance = {
        "source_file": pdf.name, "source_sha256": hashlib.sha256(pdf.read_bytes()).hexdigest(),
        "pdf_page_number": 21, "pdf_page_count": len(doc),
        "evidence_kind": "graphical_digitization_of_supplied_slide_not_biological_execution",
        "bin_count_status": "36 equal-width bins inferred visually; not stated in methods",
        "pixel_coordinates": "native embedded image pixels, zero indexed",
        "blue_rgb": [142, 186, 217], "blue_max_channel_tolerance": 4,
        "reading_uncertainty": "Allow two native image pixels; original numeric bars are unavailable.",
        "populations": summaries,
    }
    pd.DataFrame(rows).to_csv(out / "slide21_histogram_digitization.tsv", sep="\t", index=False)
    (out / "slide21_digitization_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps({key: {k: v for k, v in value.items()
                            if k in {"max_density_per_radian_approx", "density_integral_approx"}}
                      for key, value in summaries.items()}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    digitize(args.pdf, args.out)
