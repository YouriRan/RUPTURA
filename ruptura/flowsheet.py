"""Drawing of the columns, buffers, valves, and compressors of a swing-adsorption input with `Columns`.

    python -m ruptura.flowsheet simulation.json [phase] > flowsheet.tex

draws every connection of the cycle; with a phase (its name, or its number from 1) the connections of that phase are
black with the direction of From to To, the others gray, and the ports of the phase are at the column ends. The
picture needs \\usepackage{tikz} only. Columns stand upright with the feed end (z = 0) at the bottom.
flowsheet_svg draws the same picture as SVG, for a notebook or a browser.
"""

from __future__ import annotations

import html
import json
import sys

from .webapp.config import canonicalize

WIDTH, HEIGHT, PITCH, LANE = 0.8, 3.0, 2.6, 0.7  # of a column, between columns, and between pipe runs, in cm

SYMBOLS = r"""  % Symbols: a valve, a check valve (filled towards its outlet), and a compressor, each with its outlet at +x.
  \tikzset{
    valve/.pic={\draw[fill=white] (-0.16,-0.1) -- (0.16,0.1) -- (0.16,-0.1) -- (-0.16,0.1) -- cycle;},
    check valve/.pic={\draw[fill=white] (-0.16,-0.1) -- (0,0) -- (-0.16,0.1) -- cycle;
                      \draw[fill] (0.16,-0.1) -- (0,0) -- (0.16,0.1) -- cycle;},
    compressor/.pic={\draw[fill=white] (0,0) circle (0.18); \draw (-0.09,-0.156) -- (0.18,0) -- (-0.09,0.156);}}
"""


def _text(value):
    """A name as LaTeX text."""
    return "".join("\\" + character if character in "_%&#$" else character for character in str(value))


def _shapes(data, phase):
    """What the picture holds, in cm: ("column", x, name), ("buffer", x, y, name), ("pipe", points, symbol, towards +x,
    (x, y) of the symbol, name, "active", "gray", or ""), and ("port", x, y, direction, label, both ways)."""
    data = canonicalize(data)
    columns = list(data["Columns"])
    buffers = list(data.get("Buffers", {}))
    phases = data["SwingAdsorptionPhases"]
    if isinstance(phase, str):
        phase = [item.get("Name", "").lower() for item in phases].index(phase.lower()) + 1
    shown = phases[phase - 1] if phase else {}

    # Every connection of the cycle once, by its ends and its name; those of the shown phase keep their direction. An
    # end is (column or buffer index, "FeedEnd", "ProductEnd", or "Buffer").
    connections = {}
    for item in phases:
        for connection in item.get("Connections", []):
            ends = []
            for name in (connection["From"], connection["To"]):
                owner, _, end = name.partition(".")
                kind = {"feedend": "FeedEnd", "productend": "ProductEnd", "": "Buffer"}[end.lower()]
                names = buffers if kind == "Buffer" else columns
                ends.append(([other.lower() for other in names].index(owner.lower()), kind))
            ends = tuple(ends)
            key = (frozenset(ends), connection.get("Name", ""))
            if key not in connections or item is shown:
                connections[key] = {**connection, "ends": ends, "active": item is shown}

    # Pipe runs: those that touch only product ends and buffers lie above the columns, those of feed ends below, and a
    # connection from a feed end to anything above takes a run on both sides and a riser to the right of the columns.
    above = [value for value in connections.values() if any(end[1] != "FeedEnd" for end in value["ends"])]
    above.sort(key=lambda value: any(end[1] == "Buffer" for end in value["ends"]))  # the runs to buffers on top
    below = [value for value in connections.values() if any(end[1] == "FeedEnd" for end in value["ends"])]
    gap = 1.3 if phase else 0.6  # between a column end and the first run: room for the port of a shown phase
    buffer_y = HEIGHT + gap + LANE * len(above) + 0.5
    right = PITCH * max(len(columns) - 1, len(buffers) - 0.5) + 1.2
    position = lambda end: (PITCH * end[0], {"FeedEnd": 0.0, "ProductEnd": HEIGHT}[end[1]]) if end[1] != "Buffer" else (
        PITCH * (end[0] + 0.5), buffer_y)

    shapes = [("column", PITCH * index, name) for index, name in enumerate(columns)]
    shapes += [("buffer", *position((index, "Buffer")), name) for index, name in enumerate(buffers)]

    risers = 0
    for value in connections.values():
        (x0, y0), (x1, y1) = position(value["ends"][0]), position(value["ends"][1])
        kinds = [end[1] for end in value["ends"]]
        high = HEIGHT + gap + LANE * above.index(value) if value in above else None
        low = -gap - LANE * below.index(value) if value in below else None
        run = low if high is None else high  # the run that carries the symbol
        if high is not None and low is not None:
            riser = right + LANE * risers
            risers += 1
            turn = lambda kind: low if kind == "FeedEnd" else high
            path = [(x0, y0), (x0, turn(kinds[0])), (riser, turn(kinds[0])), (riser, turn(kinds[1])),
                    (x1, turn(kinds[1])), (x1, y1)]
            run, start, end = turn(kinds[0]), x0, riser
        else:
            path, start, end = [(x0, y0), (x0, run), (x1, run), (x1, y1)], x0, x1
        symbol = ("compressor" if value.get("FlowModel", "").lower() == "compressor"
                  else "check valve" if value.get("CheckValve") else "valve")
        shapes.append(("pipe", path, symbol, end >= start, ((start + end) / 2, run), value.get("Name", ""),
                       "active" if value["active"] else "gray" if phase else ""))

    # The ports of the shown phase: its own FeedEnd and ProductEnd, or those of its Columns entry for a column.
    for index, name in enumerate(columns if phase else []):
        own = next((value for key, value in shown.get("Columns", {}).items() if key.lower() == name.lower()), {})
        for key, y, direction in (("FeedEnd", 0.0, -1), ("ProductEnd", HEIGHT, 1)):
            port = own.get(key, shown.get(key))
            if port is None or port.get("Mode", "").lower() == "closed":
                continue
            # A pressure port passes gas either way; a velocity port carries its velocity or molar flux inwards.
            x, pressure = PITCH * index, port["Mode"].lower() == "pressure"
            label = (f"{port['Pressure'] / 1e5:g} bar" if pressure else f"{port['Velocity']:g} m/s"
                     if "Velocity" in port else f"{port['MolarFlux']:g} mol/(m$^2$ s)")
            shapes.append(("port", x, y, direction, label, pressure))
    return shapes


def flowsheet_tikz(data, phase=None):
    """The tikzpicture of the input data (a dict as read from simulation.json); see the module description."""
    lines = [r"\begin{tikzpicture}[line cap=round, line join=round, font=\small]", SYMBOLS.rstrip("\n")]
    for kind, *shape in _shapes(data, phase):
        if kind == "column":
            x, name = shape
            lines.append(rf"  \draw[thick] ({x - WIDTH / 2:.2f},0) rectangle ({x + WIDTH / 2:.2f},{HEIGHT:.2f});"
                         rf" \node at ({x:.2f},{HEIGHT / 2:.2f}) {{{_text(name)}}};")
        elif kind == "buffer":
            x, y, name = shape
            lines.append(rf"  \node[draw, thick, rounded corners=0.2cm, minimum width=1.2cm, minimum height=0.8cm,"
                         rf" anchor=south] at ({x:.2f},{y:.2f}) {{{_text(name)}}};")
        elif kind == "pipe":
            path, symbol, forward, (x, y), name, state = shape
            style = "[gray!60]" if state == "gray" else ""
            points = " -- ".join(f"({px:.2f},{py:.2f})" for px, py in path)
            lines.append(rf"  \draw{'[->]' if state == 'active' else style} {points};")
            lines.append(rf"  \pic{style}[xscale={1 if forward else -1}] at ({x:.2f},{y:.2f})"
                         rf" {{{symbol}}}; \node{style}[above=0.08cm] at ({x:.2f},{y:.2f})"
                         rf" {{\footnotesize {_text(name)}}};")
        else:
            x, y, direction, label, pressure = shape
            tip = "<->" if pressure else "<-"
            lines.append(rf"  \draw[{tip}, thick] ({x:.2f},{y:.2f}) -- ({x:.2f},{y + 0.45 * direction:.2f})"
                         rf" node[{'above' if direction > 0 else 'below'}] {{\footnotesize {label}}};")
    lines.append(r"\end{tikzpicture}")
    return "\n".join(lines) + "\n"


def flowsheet_svg(data, phase=None, scale=40.0):
    """The same picture as an SVG document, with scale pixels per cm."""
    shapes = _shapes(data, phase)
    pipes = [point for shape in shapes if shape[0] == "pipe" for point in shape[1]]
    xs = [0.0] + [point[0] for point in pipes] + [shape[1] for shape in shapes if shape[0] in ("column", "buffer")]
    ys = [0.0, HEIGHT] + [point[1] for point in pipes] + [shape[2] + 0.8 for shape in shapes if shape[0] == "buffer"]
    left, top = min(xs) - 1.2, max(ys) + 1.2  # room for the columns, the ports, and their labels
    points = lambda path: " ".join(f"{(x - left) * scale:.1f},{(top - y) * scale:.1f}" for x, y in path)
    text = lambda x, y, label, size: (f'<text x="{(x - left) * scale:.1f}" y="{(top - y) * scale:.1f}" stroke="none"'
                                      f' font-size="{size}" text-anchor="middle">{html.escape(str(label))}</text>')
    box = lambda x, y, width, height, corner: (
        f'<rect x="{(x - left) * scale:.1f}" y="{(top - y) * scale:.1f}" width="{width * scale:.1f}"'
        f' height="{height * scale:.1f}" rx="{corner * scale:.1f}" fill="none" stroke-width="2"/>')
    parts = []
    for kind, *shape in shapes:
        if kind == "column":
            x, name = shape
            parts.append(box(x - WIDTH / 2, HEIGHT, WIDTH, HEIGHT, 0.0) + text(x, HEIGHT / 2 - 0.12, name, 14))
        elif kind == "buffer":
            x, y, name = shape
            wide = max(1.2, 0.24 * len(str(name)) + 0.3)  # as the node of the TikZ picture grows with its name
            parts.append(box(x - wide / 2, y + 0.8, wide, 0.8, 0.2) + text(x, y + 0.28, name, 14))
        elif kind == "pipe":
            path, symbol, forward, (x, y), name, state = shape
            sign = 1 if forward else -1
            around = lambda corners: points((x + sign * dx, y + dy) for dx, dy in corners)
            tip = ' marker-end="url(#tip)"' if state == "active" else ""
            body = f'<polyline points="{points(path)}" fill="none"{tip}/>'
            if symbol == "compressor":
                body += (f'<circle cx="{(x - left) * scale:.1f}" cy="{(top - y) * scale:.1f}" r="{0.18 * scale:.1f}"'
                         f' fill="white"/><polyline points="{around(((-0.09, -0.156), (0.18, 0.0), (-0.09, 0.156)))}"'
                         f' fill="none"/>')
            elif symbol == "check valve":
                body += (f'<polygon points="{around(((-0.16, -0.1), (0.0, 0.0), (-0.16, 0.1)))}" fill="white"/>'
                         f'<polygon points="{around(((0.16, -0.1), (0.0, 0.0), (0.16, 0.1)))}" fill="currentColor"/>')
            else:
                bow = around(((-0.16, -0.1), (0.16, 0.1), (0.16, -0.1), (-0.16, 0.1)))
                body += f'<polygon points="{bow}" fill="white"/>'
            color = "#999999" if state == "gray" else "black"
            parts.append(f'<g color="{color}" stroke="{color}" fill="{color}">{body}'
                         f'{text(x, y + 0.22, name, 11)}</g>')
        else:
            x, y, direction, label, pressure = shape
            # The tip at the column end points into the column; a pressure port passes gas either way.
            both = ' marker-start="url(#tip)"' if pressure else ""
            parts.append(f'<polyline points="{points(((x, y + 0.45 * direction), (x, y)))}" fill="none"'
                         f' stroke-width="2" marker-end="url(#tip)"{both}/>'
                         + text(x, y + (0.6 if direction > 0 else -0.85), label, 11))
    width, height = (max(xs) + 1.2 - left) * scale, (top - min(ys) + 1.2) * scale
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" stroke="black"'
            f' fill="black" stroke-width="1.2" font-family="sans-serif"><defs><marker id="tip" viewBox="0 0 10 10"'
            f' refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            f'<path d="M0,0 L10,5 L0,10 z" fill="context-stroke" stroke="none"/></marker></defs>'
            + "".join(parts) + "</svg>\n")


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as file:
        argument = sys.argv[2] if len(sys.argv) > 2 else None
        sys.stdout.write(flowsheet_tikz(json.load(file), int(argument) if argument and argument.isdigit() else argument))
