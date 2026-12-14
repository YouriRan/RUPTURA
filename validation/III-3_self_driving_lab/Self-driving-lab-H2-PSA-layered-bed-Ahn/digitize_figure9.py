#!/usr/bin/env python3
"""Read the markers and model lines of Fig. 9 of Ahn et al. (2012) from the vector graphics of the article PDF.

Fig. 9: purity (filled circles, left axis) and recovery (open circles, right axis) of the two-bed PSA experiments on
the layered bed (activated carbon:zeolite 5A = 7:3) at 5 SLPM of coal gas, (a) against the P/F ratio at 6.5 bar and
(b) against the adsorption pressure at a P/F ratio of 0.2, with the lines of the model of the paper. The axes are
calibrated on the positions of their tick labels.

    python digitize_figure9.py    # writes reference_digitized/figure9.csv (purity and recovery as fractions)

Needs PyMuPDF.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parent
ARTICLE = ROOT / "ahn_2012_ces_68_413.pdf"
PAGE = 8  # zero-based: page 421 of the article
# Per panel: the vertical extent of its frame in PDF points, the x variable with the x of its three values, the
# adsorption pressure in Pa and the P/F ratio of its runs (None: the x variable), and two tick labels of each y axis
# as (value in percent, y of the centre of the label).
PANELS = {
    "a": {"frame": (74.0, 205.7), "variable": "purge_to_feed", "x": {106.4: 0.1, 167.6: 0.2, 228.9: 0.3},
          "pressure": 6.5e5, "purge": None, "purity": ((86.0, 197.3), (100.0, 74.4)),
          "recovery": ((50.0, 194.95), (100.0, 85.3))},
    "b": {"frame": (251.1, 382.9), "variable": "pressure", "x": {98.7: 5.0e5, 167.6: 6.5e5, 236.6: 8.0e5},
          "pressure": None, "purge": 0.2, "purity": ((93.0, 383.4), (100.0, 251.8)),
          "recovery": ((50.0, 383.1), (90.0, 266.1))},
}


def main():
    page = pymupdf.open(ARTICLE)[PAGE]
    drawings = [drawing for drawing in page.get_drawings() if drawing["rect"].x1 < 0.55 * page.rect.width]
    rows = []
    for panel, settings in PANELS.items():
        top, bottom = settings["frame"]
        scale = {name: lambda y, a=settings[name][0], b=settings[name][1]: (
            a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0])) / 100.0 for name in ("purity", "recovery")}
        values = {x: {} for x in settings["x"].values()}
        for drawing in drawings:
            box = drawing["rect"]
            centre = ((box.x0 + box.x1) / 2.0, (box.y0 + box.y1) / 2.0)
            kinds = "".join(item[0] for item in drawing["items"])
            near = [value for x, value in settings["x"].items() if abs(centre[0] - x) < 0.5]
            if not (top < centre[1] < bottom):
                continue
            if kinds == "cccc" and near:  # a marker: filled is purity, open (white) is recovery
                name = "recovery" if drawing["fill"] == (1.0, 1.0, 1.0) else "purity"
                values[near[0]][f"{name}_measured"] = scale[name](centre[1])
            elif kinds == "ll":  # a model line through the three x values; the upper one in the panel is the purity
                points = [drawing["items"][0][1], drawing["items"][0][2], drawing["items"][1][2]]
                name = "purity" if min(point.y for point in points) < top + 0.35 * (bottom - top) else "recovery"
                for point in points:
                    x = min(settings["x"], key=lambda position: abs(position - point.x))
                    values[settings["x"][x]][f"{name}_model"] = scale[name](point.y)
        for x, row in values.items():
            assert len(row) == 4, (panel, x, row)
            rows.append({"panel": panel, "pressure": settings["pressure"] or x,
                         "purge_to_feed": settings["purge"] or x, **row})
    target = ROOT / "reference_digitized" / "figure9.csv"
    target.parent.mkdir(exist_ok=True)
    fields = ["panel", "pressure", "purge_to_feed", "purity_measured", "recovery_measured", "purity_model",
              "recovery_model"]
    with target.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(f"({row['panel']}) {row['pressure'] / 1e5:.1f} bar, P/F {row['purge_to_feed']:.1f}: measured purity "
              f"{100 * row['purity_measured']:.2f} %, recovery {100 * row['recovery_measured']:.1f} %; model "
              f"{100 * row['purity_model']:.2f} %, {100 * row['recovery_model']:.1f} %")


if __name__ == "__main__":
    main()
