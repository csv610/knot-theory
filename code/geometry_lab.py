"""Sample torus knots and inspect a generic projection of a polygonal curve.

The numerical routine assumes an embedded, closed polygonal input and is not
a certified embedding/isotopy or generic-projection checker. It detects common
near-degeneracies and refuses ambiguous crossing calculations.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, asdict
import json
from math import cos, sin, tau, gcd, isfinite, hypot
from typing import Iterable

Point = tuple[float, float, float]


@dataclass(frozen=True)
class Crossing:
    first_edge: int
    second_edge: int
    first_fraction: float
    second_fraction: float
    x: float
    y: float
    over_edge: int
    sign: int


def torus_curve(p: int, q: int, *, samples: int = 200,
                major: float = 2.0, minor: float = 0.6) -> list[Point]:
    """Sample the torus parametrization; closure from last point to first."""
    if type(p) is not int or type(q) is not int or p < 1 or q == 0 or gcd(p, abs(q)) != 1:
        raise ValueError("p positive, q nonzero, and gcd(p,|q|)=1 required")
    if type(samples) is not int or samples < 8:
        raise ValueError("at least eight samples required")
    if not all(isfinite(x) for x in (major, minor)) or not major > minor > 0:
        raise ValueError("radii must satisfy major > minor > 0")
    out = []
    for k in range(samples):
        theta = tau * k / samples
        r = major + minor*cos(q*theta)
        out.append((r*cos(p*theta), r*sin(p*theta), minor*sin(q*theta)))
    return out


def rotate(points: Iterable[Point], ax: float, ay: float) -> list[Point]:
    """Rotate around x then y; angles in radians."""
    cx, sx, cy, sy = cos(ax), sin(ax), cos(ay), sin(ay)
    out = []
    for x, y, z in points:
        u, v, w = x, cx*y - sx*z, sx*y + cx*z
        out.append((cy*u + sy*w, v, -sy*u + cy*w))
    return out


def cross2(a: tuple[float, float], b: tuple[float, float]) -> float:
    return a[0]*b[1] - a[1]*b[0]


def projected_crossings(points: Iterable[Point], *, tolerance: float = 1e-9
                        ) -> list[Crossing]:
    """Inspect regular xy-projection crossings between nonadjacent edges.

    Each edge is oriented along the given cyclic order of vertices.
    Over/under is determined by z at the intersection. Coordinate-scaled
    tolerances reject near endpoint, collinear, triple, and equal-height cases.
    """
    points = [tuple(float(x) for x in p) for p in points]
    if len(points) < 3 or any(len(p) != 3 or not all(isfinite(x) for x in p) for p in points):
        raise ValueError("need at least three finite 3D vertices")
    if not isfinite(tolerance) or not 0 < tolerance < 0.01:
        raise ValueError("tolerance must lie in (0,0.01)")
    n = len(points)
    scale = max(1.0, *(abs(x) for p in points for x in p))
    eps = tolerance * scale
    segments = [(points[i], points[(i+1) % n]) for i in range(n)]
    for a, b in segments:
        if hypot(b[0]-a[0], b[1]-a[1]) <= eps:
            raise ValueError("nearly collapsed projected edge; choose a different projection")
    out = []
    for i, (a, b) in enumerate(segments):
        v = (b[0]-a[0], b[1]-a[1])
        for j in range(i+1, n):
            if j == i+1 or (i == 0 and j == n-1):
                continue  # shared polygon vertex
            c, d = segments[j]
            w = (d[0]-c[0], d[1]-c[1])
            delta = (c[0]-a[0], c[1]-a[1])
            denom = cross2(v, w)
            if abs(denom) <= tolerance*hypot(*v)*hypot(*w):
                if abs(cross2(delta, v)) <= eps*hypot(*v):
                    axis = 0 if abs(v[0]) >= abs(v[1]) else 1
                    ends = sorted(((c[axis]-a[axis])/v[axis],
                                   (d[axis]-a[axis])/v[axis]))
                    if ends[1] >= -tolerance and ends[0] <= 1+tolerance:
                        raise ValueError("overlapping projected edges; choose a different projection")
                continue  # near parallel, no detected overlap
            s, t = cross2(delta, w)/denom, cross2(delta, v)/denom
            if not (-tolerance <= s <= 1+tolerance and -tolerance <= t <= 1+tolerance):
                continue
            if not (tolerance < s < 1-tolerance and tolerance < t < 1-tolerance):
                raise ValueError("near projected endpoint crossing; choose a different projection")
            x, y = a[0]+s*v[0], a[1]+s*v[1]
            zi = a[2]+s*(b[2]-a[2])
            zj = c[2]+t*(d[2]-c[2])
            if abs(zi-zj) <= eps:
                raise ValueError("ambiguous spatial crossing height")
            if any(hypot(x-old.x, y-old.y) <= eps for old in out):
                raise ValueError("near triple crossing; choose a different projection")
            over = i if zi > zj else j
            oriented_det = -denom if over == i else denom
            out.append(Crossing(i, j, s, t, x, y, over,
                                1 if oriented_det > 0 else -1))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int)
    parser.add_argument("q", type=int)
    parser.add_argument("--samples", type=int, default=200)
    parser.add_argument("--ax", type=float, default=0.61)
    parser.add_argument("--ay", type=float, default=0.37)
    parser.add_argument("--csv", help="optional output path for rotated vertices")
    args = parser.parse_args()
    try:
        if args.samples > 2000:
            raise ValueError("quadratic projection routine limited to 2000 sampled vertices")
        points = rotate(torus_curve(args.p, args.q, samples=args.samples), args.ax, args.ay)
        crossings = projected_crossings(points)
        if args.csv:
            with open(args.csv, "x", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(("x", "y", "z"))
                writer.writerows(points)
        print(json.dumps({"p": args.p, "q": args.q, "samples": args.samples,
                          "diagram_crossings": len(crossings),
                          "diagram_writhe": sum(c.sign for c in crossings),
                          "crossings": [asdict(c) for c in crossings],
                          "limitation": "Numerical projection of sampled polygon; not certified knot isotopy or minimal crossing number."},
                         indent=2))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
