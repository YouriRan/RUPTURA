#!/usr/bin/env python3
"""Read the measured temperatures of Fig. 3 of Ahn et al. (2012) from the vector graphics of the article PDF.

Fig. 3: temperature at 10, 50, and 80 cm from the feed end during the breakthrough of coal gas in the layered bed
(activated carbon:zeolite 5A = 7:3) at 6.5 bar and 5 SLPM. The markers are circles (10 cm), triangles (50 cm), and
squares (80 cm); the axes are calibrated on the positions of their tick labels (0 and 2000 s, 20 and 90 degrees C).

    python digitize_figure3.py    # writes reference_digitized/figure3_temperatures.csv (time in s, temperature in K)

Needs PyMuPDF.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parent
ARTICLE = ROOT / "ahn_2012_ces_68_413.pdf"
PAGE = 4  # zero-based: page 417 of the article
TIME_AXIS = ((0.0, 341.7), (2000.0, 551.8))  # (s, x of the tick label)
TEMPERATURE_AXIS = ((20.0, 223.1), (90.0, 63.5))  # (degrees C, y of the tick label)
SERIES = {"cccc": 0.10, "lll": 0.50, "re": 0.80}  # path of a marker: position in m


def main():
    page = pymupdf.open(ARTICLE)[PAGE]
    rows = []
    for drawing in page.get_drawings():
        box = drawing["rect"]
        kinds = "".join(item[0] for item in drawing["items"])
        centre = ((box.x0 + box.x1) / 2.0, (box.y0 + box.y1) / 2.0)
        in_figure = box.x0 > 0.5 * page.rect.width and box.y1 < 0.36 * page.rect.height
        in_legend = centre[0] > 470.0 and centre[1] < 100.0
        if kinds in SERIES and in_figure and not in_legend and 1.5 < box.width < 6.0:
            time = TIME_AXIS[0][0] + (centre[0] - TIME_AXIS[0][1]) / (TIME_AXIS[1][1] - TIME_AXIS[0][1]) * (
                TIME_AXIS[1][0] - TIME_AXIS[0][0])
            celsius = TEMPERATURE_AXIS[0][0] + (centre[1] - TEMPERATURE_AXIS[0][1]) / (
                TEMPERATURE_AXIS[1][1] - TEMPERATURE_AXIS[0][1]) * (TEMPERATURE_AXIS[1][0] - TEMPERATURE_AXIS[0][0])
            rows.append({"position": SERIES[kinds], "time": round(time, 1), "temperature": round(celsius + 273.15, 2)})
    rows.sort(key=lambda row: (row["position"], row["time"]))
    target = ROOT / "reference_digitized" / "figure3_temperatures.csv"
    target.parent.mkdir(exist_ok=True)
    with target.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=["position", "time", "temperature"])
        writer.writeheader()
        writer.writerows(rows)
    for position in SERIES.values():
        series = [row for row in rows if row["position"] == position]
        peak = max(series, key=lambda row: row["temperature"])
        print(f"{position:.2f} m: {len(series)} markers, start {series[0]['temperature'] - 273.15:.1f} C, peak "
              f"{peak['temperature'] - 273.15:.1f} C at {peak['time']:.0f} s")


if __name__ == "__main__":
    main()
