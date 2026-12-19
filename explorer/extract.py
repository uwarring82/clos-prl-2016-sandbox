#!/usr/bin/env python3
"""Extract only the plotted ED lines for N=1..3 from Clos et al. Fig. 2(a).

See FIGURE.md. Run with Python 3.12 and PyMuPDF 1.26.6. Does not fetch the PDF.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import pymupdf

DIGEST = "0dd7df622db29577dfcc9575e295ad694bf357c0a8fb9a81bd69ef74afb23e51"
# Zero-based drawing indices on the third page. Frame ticks are at frame-2 and frame-1.
PANELS = ((1, 364, 177), (925, 1304, 189), (1893, 2274, 188))
RIGHT = 13.0


def require(ok, label):
    if not ok:
        raise ValueError(f"Unexpected figure structure or calibration: {label}")


def split(controls, s=0.5):
    """de Casteljau subdivision of a cubic into its left and right cubics."""
    def mix(a, b):
        return tuple(x + s * (y - x) for x, y in zip(a, b))

    a, b, c, d = controls
    e, f, g = (mix(p, q) for p, q in zip(controls, controls[1:]))
    h, k = mix(e, f), mix(f, g)
    q = mix(h, k)
    return (a, e, h, q), (q, k, g, d)


def left_of_frame(controls):
    """Clip the last monotone cubic exactly up to floating-point resolution."""
    lo, hi = 0.0, 1.0
    for _ in range(52):
        mid = (lo + hi) / 2
        left, _ = split(controls, mid)
        if left[-1][0] < RIGHT:
            lo = mid
        else:
            hi = mid
    return left


def chord_bound(controls):
    """Control-point envelope of the vertical residual from the endpoint chord."""
    (x0, z0), a, b, (x1, z1) = controls
    return max(abs(z - z0 - (z1 - z0) * (x - x0) / (x1 - x0)) for x, z in (a, b))


def panel(drawings, curve, frame, inside):
    stroke = drawings[curve]
    segments = stroke["items"]
    require(stroke["type"] == "s" and stroke["color"] == (1, 0, 0), "red stroke")
    require(len(segments) == 200 and all(s[0] == "c" for s in segments), "cubics")
    require(drawings[frame]["items"][0][0] == "qu", "panel frame")
    x0, top, x13, bottom = drawings[frame]["rect"]

    def xy(p):
        return RIGHT * (p.x - x0) / (x13 - x0), 1 - 2 * (p.y - top) / (bottom - top)

    ticks = drawings[frame - 2]["items"][slice(None, None, 2)]
    require(len(ticks) == 7, "time ticks")
    dx = max(abs(xy(tick[1])[0] - 2 * i) for i, tick in enumerate(ticks))
    dz = max(abs(xy(tick[1])[1]) for tick in drawings[frame - 1]["items"])
    require(dx < 0.00007 and dz < 0.00004, "ticks against frame")
    knots = [xy(segments[0][1])] + [xy(seg[-1]) for seg in segments]
    require(knots[0] == (0, 1) and sum(x <= RIGHT for x, _ in knots) == inside, "knots")
    require(all(abs(x - i * knots[-1][0] / 200) < 0.00006
                for i, (x, _) in enumerate(knots)), "time grid")

    points = [knots[0]]
    bound = 0.0
    for seg in segments:
        cubic = tuple(xy(p) for p in seg[1:])
        if cubic[0][0] >= RIGHT:
            break
        require(cubic[0] == points[-1], "continuous path")
        require(all(p[0] <= q[0] for p, q in zip(cubic, cubic[1:])), "time order")
        pieces = [cubic]
        for _ in range(3):  # eight equal parametric subdivisions per source cubic
            pieces = [part for piece in pieces for part in split(piece)]
        for piece in pieces:
            if piece[0][0] >= RIGHT:
                break
            if piece[-1][0] > RIGHT:
                piece = left_of_frame(piece)
            bound = max(bound, chord_bound(piece))
            points.append(piece[-1])

    require(bound < 0.00104, "chord error")
    points = [[round(x, 7), round(z, 7)] for x, z in points]
    require(points[-1][0] == RIGHT and all(abs(z) <= 1 for _, z in points), "spin range")
    require(all(p[0] < q[0] for p, q in zip(points, points[1:])), "rounded times")
    require(all(abs(q[1] - p[1]) <= 5.4 * (q[0] - p[0])
                for p, q in zip(points, points[1:])), "rounded slope")
    print(f"curve={curve} knots={inside} samples={len(points)} "
          f"tick_dx={dx:.3g} zero_dz={dz:.3g} chord_bound={bound:.6g}")
    return points


def extract(path):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == DIGEST, "PDF SHA-256")
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        drawings = doc[2].get_drawings()
    require(len(drawings) == 4809, "drawing count")
    return {str(n): panel(drawings, *args) for n, args in enumerate(PANELS, 1)}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("figure.json"))
    args = parser.parse_args()
    curves = extract(args.pdf)
    args.out.write_text(json.dumps(curves, separators=(",", ":"), allow_nan=False) + "\n",
                        encoding="utf-8")
