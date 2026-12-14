#!/usr/bin/env python3
"""Read the markers of Figs. 11A and 12A of Stadler et al. (2022) from the vector graphics of the article PDF.

Both panels show, for cycle 5 of chamber 1 of the pilot-plant simulation in single-stage operation, the time span of
the reactive adsorption (M2, triangles, left axis) and the sorbent loading at its end relative to the maximum loading
(circles, right axis): Fig. 11A against the CO2 fraction that ends M2, Fig. 12A against the adsorption-to-desorption
flow ratio. The circles are separate paths; the triangles of a panel are one path of three lines each. The axes frames
give the scales.

    python digitize_figures_11_12.py    # writes reference_digitized/figure11a.csv and figure12a.csv (time in s)

Needs PyMuPDF.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parent
ARTICLE = ROOT.parents[1] / "I-3.2.4_reactions_stadler" / "stadler" / "fceng-04-1000064.pdf"
PAGE = 12  # zero-based: page 13 of the article
# Per panel: the axes frame in PDF points (x0, x1, y of the bottom, y of the top), the limits of the x axis, of the
# time axis in s, and of the loading axis in percent, and the name of the x variable.
PANELS = {
    "figure11a": ((161.12, 278.03, 397.85, 320.44), (0.0, 0.25), (45.0, 75.0), (80.0, 95.0), "co2_limit"),
    "figure12a": ((163.90, 274.90, 603.76, 523.49), (0.0, 3.5), (0.0, 300.0), (75.0, 100.0), "flow_ratio"),
}


def main():
    page = pymupdf.open(ARTICLE)[PAGE]
    drawings = page.get_drawings()
    for name, (frame, x_limits, time_limits, loading_limits, variable) in PANELS.items():
        x0, x1, bottom, top = frame
        circles, triangles = [], []
        for drawing in drawings:
            box = drawing["rect"]
            if not (x0 < box.x0 and box.x1 < x1 and top < box.y0 and box.y1 < bottom):
                continue
            kinds = "".join(item[0] for item in drawing["items"])
            if kinds == "cccccccc" and abs(box.width - 3.3) < 0.2:
                circles.append(((box.x0 + box.x1) / 2.0, (box.y0 + box.y1) / 2.0))
            elif kinds == "l" * 18:
                corners = [item[1] for item in drawing["items"]]
                triangles = [(sum(point.x for point in corners[k:k + 3]) / 3.0,
                              sum(point.y for point in corners[k:k + 3]) / 3.0) for k in range(0, 18, 3)]
        # The legend holds one more circle, the one that lies at no x of a triangle.
        circles = [circle for circle in circles if min(abs(circle[0] - triangle[0]) for triangle in triangles) < 1.0]
        assert len(circles) == len(triangles) == 6, (name, circles, triangles)
        rows = []
        for circle, triangle in zip(sorted(circles), sorted(triangles)):
            rows.append({
                variable: round(x_limits[0] + (circle[0] - x0) / (x1 - x0) * (x_limits[1] - x_limits[0]), 3),
                "adsorption_time": time_limits[0] + (bottom - triangle[1]) / (bottom - top)
                * (time_limits[1] - time_limits[0]),
                "relative_loading": (loading_limits[0] + (bottom - circle[1]) / (bottom - top)
                                     * (loading_limits[1] - loading_limits[0])) / 100.0})
        target = ROOT / "reference_digitized" / f"{name}.csv"
        target.parent.mkdir(exist_ok=True)
        with target.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        for row in rows:
            print(f"{name}: {variable} {row[variable]:5.3f}  M2 {row['adsorption_time']:6.1f} s  "
                  f"loading {100 * row['relative_loading']:.1f} %")


if __name__ == "__main__":
    main()
