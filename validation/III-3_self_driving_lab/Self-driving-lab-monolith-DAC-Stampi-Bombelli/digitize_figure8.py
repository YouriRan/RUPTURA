#!/usr/bin/env python3
"""Read the markers of Fig. 8a of Stampi-Bombelli et al. (2024) from the vector graphics of the article PDF.

Fig. 8a: specific blower energy against productivity of the adsorption step at 400 ppm CO2, for the packed bed at
2 mmol/s and the monolith at 0.18, 1, 2, and 3 mmol/s, each with the adsorption stopped at t_50, t_70, t_80, and t_90.
The markers are filled paths; a series is recognized by its fill color, and its four markers run from t_50 (highest
productivity) to t_90. The axes frame gives the scale: 0 to 2e-5 mol/(kg s) and 0 to 2.5 MJ/mol.

    python digitize_figure8.py    # writes reference_digitized/figure8a_kpis.csv (productivity in mol/(kg s), energy in J/mol)

Needs PyMuPDF.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parent
ARTICLE = ROOT.parents[1] / "I-3.2.2_monoliths_stampi_bombelli" / "stampi-bombelli" / "ie4c01392.pdf"
PAGE = 11  # zero-based: page 11648 of the article
# Axes frame of panel (a) in PDF points, read from its border lines: (x of 0, x of 2e-5), (y of 0, y of 2.5 MJ/mol).
FRAME_X = (164.7, 289.3)
FRAME_Y = (666.4, 541.9)
LIMIT_X = 2.0e-5  # mol/(kg s)
LIMIT_Y = 2.5e6  # J/mol
# Fill color of the markers: (contactor, feed flow in mol/s, marker is a triangle).
SERIES = {
    (0.64, 0.08, 0.18): ("packed_bed", 2.0e-3, True),
    (0.27, 0.31, 0.52): ("monolith", 3.0e-3, False),
    (0.50, 0.54, 0.76): ("monolith", 2.0e-3, True),
    (0.67, 0.75, 0.80): ("monolith", 1.0e-3, False),
    (0.74, 0.80, 0.86): ("monolith", 0.18e-3, False),
}
STOPS = (0.5, 0.7, 0.8, 0.9)


def main():
    page = pymupdf.open(ARTICLE)[PAGE]
    markers = {key: set() for key in SERIES}
    for drawing in page.get_drawings():
        box = drawing["rect"]
        fill = drawing.get("fill")
        key = tuple(round(channel, 2) for channel in fill) if fill else None
        inside = FRAME_X[0] - 5.0 < box.x0 and box.x1 < FRAME_X[1] + 5.0 and FRAME_Y[1] - 5.0 < box.y0
        if key in SERIES and inside and 5.0 < box.width < 12.0:
            # A triangle of circumradius r has its centroid r / 4 below the centre of its box, and r = height / 1.5.
            shift = box.height / 6.0 if SERIES[key][2] else 0.0
            markers[key].add((round((box.x0 + box.x1) / 2.0, 2), round((box.y0 + box.y1) / 2.0 + shift, 2)))
    rows = []
    for key, (contactor, flow, _) in SERIES.items():
        points = sorted(markers[key], reverse=True)  # highest productivity first: t_50
        assert len(points) == len(STOPS), (contactor, flow, points)
        for stop, (x, y) in zip(STOPS, points):
            rows.append({"contactor": contactor, "feed_flow": flow, "stop_fraction": stop,
                         "productivity": (x - FRAME_X[0]) / (FRAME_X[1] - FRAME_X[0]) * LIMIT_X,
                         "blower_energy": (FRAME_Y[0] - y) / (FRAME_Y[0] - FRAME_Y[1]) * LIMIT_Y})
    target = ROOT / "reference_digitized" / "figure8a_kpis.csv"
    target.parent.mkdir(exist_ok=True)
    with target.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(f"{row['contactor']:10s} {1e3 * row['feed_flow']:5.2f} mmol/s  t_{100 * row['stop_fraction']:.0f}  "
              f"{1e6 * row['productivity']:6.2f} umol/(kg s)  {1e-6 * row['blower_energy']:.4f} MJ/mol")


if __name__ == "__main__":
    main()
