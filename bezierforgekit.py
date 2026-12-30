"""BezierForgeKit - zero-dependency Bezier curve toolkit.

Supports arbitrary-degree Bezier curves in 2D (points are ``(x, y)`` pairs):
evaluation via Bernstein polynomials and de Casteljau's algorithm,
splitting / subdivision, degree elevation, derivatives, curvature,
arc-length approximation, bounding boxes, SVG path generation and a CLI.

Only the Python standard library is used.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from typing import Iterable, List, Sequence, Tuple

__version__ = "1.0.0"
__all__ = [
    "Point", "bernstein_basis", "evaluate", "de_casteljau",
    "de_casteljau_levels", "derivative_points", "derivative",
    "tangent", "normal", "curvature", "split", "subdivide",
    "elevate_degree", "sample", "arc_length", "t_at_length",
    "point_at_length", "control_bbox", "tight_bbox", "svg_path",
    "svg_document", "parse_points", "format_point", "main",
]

Point = Tuple[float, float]


# --------------------------------------------------------------------------
# validation helpers
# --------------------------------------------------------------------------

def _validate_points(points: Sequence[Sequence[float]]) -> List[Point]:
    pts: List[Point] = []
    for p in points:
        try:
            x, y = p
        except (TypeError, ValueError) as exc:
            raise ValueError(f"point must be an (x, y) pair, got {p!r}") from exc
        x, y = float(x), float(y)
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f"point coordinates must be finite, got {p!r}")
        pts.append((x, y))
    if not pts:
        raise ValueError("at least one control point is required")
    return pts


def _validate_t(t: float) -> float:
    t = float(t)
    if not math.isfinite(t):
        raise ValueError("t must be finite")
    return t


def _lerp(a: Point, b: Point, t: float) -> Point:
    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)


# --------------------------------------------------------------------------
# evaluation
# --------------------------------------------------------------------------

def bernstein_basis(n: int, i: int, t: float) -> float:
    """Bernstein basis polynomial B_{i,n}(t) = C(n,i) t^i (1-t)^(n-i)."""
    if n < 0 or not 0 <= i <= n:
        raise ValueError("require 0 <= i <= n")
    t = _validate_t(t)
    return math.comb(n, i) * (t ** i) * ((1.0 - t) ** (n - i))


def evaluate(points: Sequence[Sequence[float]], t: float) -> Point:
    """Evaluate the curve at ``t`` using Bernstein polynomials."""
    pts = _validate_points(points)
    t = _validate_t(t)
    n = len(pts) - 1
    x = y = 0.0
    for i, (px, py) in enumerate(pts):
        b = bernstein_basis(n, i, t)
        x += b * px
        y += b * py
    return (x, y)


def de_casteljau_levels(points: Sequence[Sequence[float]],
                        t: float) -> List[List[Point]]:
    """All intermediate rows of de Casteljau's algorithm (first row = input)."""
    pts = _validate_points(points)
    t = _validate_t(t)
    levels = [list(pts)]
    current = list(pts)
    while len(current) > 1:
        current = [_lerp(current[i], current[i + 1], t)
                   for i in range(len(current) - 1)]
        levels.append(current)
    return levels


def de_casteljau(points: Sequence[Sequence[float]], t: float) -> Point:
    """Evaluate the curve at ``t`` using de Casteljau's algorithm."""
    return de_casteljau_levels(points, t)[-1][0]


# --------------------------------------------------------------------------
# derivatives, tangent, curvature
# --------------------------------------------------------------------------

def derivative_points(points: Sequence[Sequence[float]]) -> List[Point]:
    """Control points of the derivative curve (degree drops by one)."""
    pts = _validate_points(points)
    n = len(pts) - 1
    if n == 0:
        return [(0.0, 0.0)]
    return [(n * (pts[i + 1][0] - pts[i][0]),
             n * (pts[i + 1][1] - pts[i][1])) for i in range(n)]


def derivative(points: Sequence[Sequence[float]], t: float,
               order: int = 1) -> Point:
    """``order``-th derivative of the curve at ``t`` (order >= 0)."""
    if order < 0:
        raise ValueError("order must be >= 0")
    pts = _validate_points(points)
    for _ in range(order):
        pts = derivative_points(pts)
    return evaluate(pts, t)


def tangent(points: Sequence[Sequence[float]], t: float) -> Point:
    """Unit tangent vector at ``t``; raises if the derivative is zero."""
    dx, dy = derivative(points, t)
    norm = math.hypot(dx, dy)
    if norm == 0.0:
        raise ValueError("tangent is undefined where derivative is zero")
    return (dx / norm, dy / norm)


def normal(points: Sequence[Sequence[float]], t: float) -> Point:
    """Unit normal (tangent rotated +90 degrees) at ``t``."""
    tx, ty = tangent(points, t)
    return (-ty, tx)


def curvature(points: Sequence[Sequence[float]], t: float) -> float:
    """Signed curvature at ``t`` for a planar curve."""
    x1, y1 = derivative(points, t, 1)
    x2, y2 = derivative(points, t, 2)
    speed2 = x1 * x1 + y1 * y1
    if speed2 == 0.0:
        raise ValueError("curvature is undefined where derivative is zero")
    return (x1 * y2 - y1 * x2) / (speed2 ** 1.5)


# --------------------------------------------------------------------------
# splitting / subdivision / degree elevation
# --------------------------------------------------------------------------

def split(points: Sequence[Sequence[float]],
          t: float) -> Tuple[List[Point], List[Point]]:
    """Split the curve at ``t`` (0 < t < 1) into left and right sub-curves."""
    t = _validate_t(t)
    if not 0.0 < t < 1.0:
        raise ValueError("split parameter t must lie strictly between 0 and 1")
    levels = de_casteljau_levels(points, t)
    left = [row[0] for row in levels]
    right = [row[-1] for row in reversed(levels)]
    return left, right


def subdivide(points: Sequence[Sequence[float]],
              depth: int = 1) -> List[List[Point]]:
    """Recursively split at midpoints ``depth`` times (2**depth curves)."""
    if depth < 0:
        raise ValueError("depth must be >= 0")
    curves = [_validate_points(points)]
    for _ in range(depth):
        nxt: List[List[Point]] = []
        for curve in curves:
            if len(curve) == 1:
                nxt.extend([curve, curve])
            else:
                nxt.extend(split(curve, 0.5))
        curves = nxt
    return curves


def elevate_degree(points: Sequence[Sequence[float]],
                   times: int = 1) -> List[Point]:
    """Degree-elevate the curve ``times`` times without changing its shape."""
    if times < 0:
        raise ValueError("times must be >= 0")
    pts = _validate_points(points)
    for _ in range(times):
        n = len(pts) - 1
        elevated = [pts[0]]
        for i in range(1, n + 1):
            a = i / (n + 1)
            elevated.append((a * pts[i - 1][0] + (1 - a) * pts[i][0],
                             a * pts[i - 1][1] + (1 - a) * pts[i][1]))
        elevated.append(pts[-1])
        pts = elevated
    return pts


# --------------------------------------------------------------------------
# sampling and arc length
# --------------------------------------------------------------------------

def sample(points: Sequence[Sequence[float]], count: int) -> List[Point]:
    """``count`` evenly spaced points (in t), endpoints included."""
    if count < 2:
        raise ValueError("count must be >= 2")
    pts = _validate_points(points)
    return [evaluate(pts, i / (count - 1)) for i in range(count)]


def _speed(points: List[Point], t: float) -> float:
    dx, dy = derivative(points, t)
    return math.hypot(dx, dy)


def _adaptive_simpson(f, a: float, b: float, eps: float,
                      max_depth: int = 20) -> float:
    c = 0.5 * (a + b)
    fa, fb, fc = f(a), f(b), f(c)
    whole = (b - a) / 6.0 * (fa + 4 * fc + fb)

    def recurse(a, b, eps, whole, fa, fb, fc, depth):
        c = 0.5 * (a + b)
        left_mid, right_mid = 0.5 * (a + c), 0.5 * (c + b)
        flm, frm = f(left_mid), f(right_mid)
        left = (c - a) / 6.0 * (fa + 4 * flm + fc)
        right = (b - c) / 6.0 * (fc + 4 * frm + fb)
        delta = left + right - whole
        if depth <= 0 or abs(delta) <= 15 * eps:
            return left + right + delta / 15.0
        return (recurse(a, c, eps / 2, left, fa, fc, flm, depth - 1)
                + recurse(c, b, eps / 2, right, fc, fb, frm, depth - 1))

    return recurse(a, b, eps, whole, fa, fb, fc, max_depth)


def arc_length(points: Sequence[Sequence[float]], t0: float = 0.0,
               t1: float = 1.0, tolerance: float = 1e-9) -> float:
    """Arc length between parameters ``t0`` and ``t1`` (adaptive Simpson)."""
    pts = _validate_points(points)
    t0, t1 = _validate_t(t0), _validate_t(t1)
    if t1 < t0:
        raise ValueError("require t0 <= t1")
    if t0 == t1 or len(pts) == 1:
        return 0.0
    return _adaptive_simpson(lambda t: _speed(pts, t), t0, t1, tolerance)


def t_at_length(points: Sequence[Sequence[float]], length: float,
                tolerance: float = 1e-7) -> float:
    """Parameter t whose arc length from t=0 equals ``length`` (bisection)."""
    pts = _validate_points(points)
    total = arc_length(pts)
    if length < 0 or length > total + 1e-9:
        raise ValueError(f"length must lie in [0, {total}]")
    if total == 0.0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if arc_length(pts, 0.0, mid) < length:
            lo = mid
        else:
            hi = mid
        if hi - lo < tolerance:
            break
    return 0.5 * (lo + hi)


def point_at_length(points: Sequence[Sequence[float]],
                    length: float) -> Point:
    """Point at the given arc length from the start of the curve."""
    return evaluate(points, t_at_length(points, length))


# --------------------------------------------------------------------------
# bounding boxes
# --------------------------------------------------------------------------

def control_bbox(points: Sequence[Sequence[float]]
                 ) -> Tuple[float, float, float, float]:
    """Bounding box of the control polygon: (min_x, min_y, max_x, max_y)."""
    pts = _validate_points(points)
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    return (min(xs), min(ys), max(xs), max(ys))


def _extrema_ts(values: List[float]) -> List[float]:
    """t in (0,1) where the 1-D Bezier component attains an extremum.

    The derivative is itself a Bezier curve; its sign changes are located
    by a fine scan plus bisection, which is robust for practical degrees.
    """
    n = len(values) - 1
    if n == 0:
        return []
    deriv = [n * (values[i + 1] - values[i]) for i in range(n)]

    def d(t: float) -> float:
        m = len(deriv) - 1
        return sum(bernstein_basis(m, i, t) * v for i, v in enumerate(deriv))

    roots: List[float] = []
    steps = 200
    prev_t, prev_v = 0.0, d(0.0)
    for k in range(1, steps + 1):
        t = k / steps
        v = d(t)
        if v == 0.0 and 0.0 < t < 1.0:
            roots.append(t)
        elif prev_v != 0.0 and (prev_v < 0) != (v < 0):
            lo, hi, flo = prev_t, t, prev_v
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                fm = d(mid)
                if (flo < 0) == (fm < 0):
                    lo, flo = mid, fm
                else:
                    hi = mid
            roots.append(0.5 * (lo + hi))
        prev_t, prev_v = t, v
    return roots


def tight_bbox(points: Sequence[Sequence[float]]
               ) -> Tuple[float, float, float, float]:
    """Tight axis-aligned bounding box of the curve itself."""
    pts = _validate_points(points)
    ts = [0.0, 1.0]
    ts += _extrema_ts([p[0] for p in pts])
    ts += _extrema_ts([p[1] for p in pts])
    curve_pts = [evaluate(pts, t) for t in ts]
    xs = [p[0] for p in curve_pts]
    ys = [p[1] for p in curve_pts]
    return (min(xs), min(ys), max(xs), max(ys))


# --------------------------------------------------------------------------
# SVG output and parsing
# --------------------------------------------------------------------------

def _fmt(value: float, precision: int) -> str:
    text = f"{value:.{precision}f}"
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return "0" if text in ("-0", "") else text


def svg_path(points: Sequence[Sequence[float]], precision: int = 3,
             sample_count: int = 33) -> str:
    """SVG path data: L for degree 1, Q for 2, C for 3, polyline above."""
    pts = _validate_points(points)
    if precision < 0:
        raise ValueError("precision must be >= 0")
    f = lambda p: f"{_fmt(p[0], precision)},{_fmt(p[1], precision)}"
    degree = len(pts) - 1
    if degree == 0:
        return f"M{f(pts[0])}"
    if degree == 1:
        return f"M{f(pts[0])} L{f(pts[1])}"
    if degree == 2:
        return f"M{f(pts[0])} Q{f(pts[1])} {f(pts[2])}"
    if degree == 3:
        return f"M{f(pts[0])} C{f(pts[1])} {f(pts[2])} {f(pts[3])}"
    sampled = sample(pts, sample_count)
    return "M" + " L".join(f(p) for p in sampled)


def svg_document(points: Sequence[Sequence[float]], width: int = 400,
                 height: int = 400, stroke: str = "#2563eb",
                 stroke_width: float = 2.0, show_control: bool = False) -> str:
    """A standalone SVG document drawing the curve (auto-fitted viewBox)."""
    pts = _validate_points(points)
    min_x, min_y, max_x, max_y = control_bbox(pts)
    pad = max(max_x - min_x, max_y - min_y, 1.0) * 0.1
    view = (f"{_fmt(min_x - pad, 3)} {_fmt(min_y - pad, 3)} "
            f"{_fmt(max_x - min_x + 2 * pad, 3)} "
            f"{_fmt(max_y - min_y + 2 * pad, 3)}")
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="{view}">',
        f'<path d="{svg_path(pts)}" fill="none" stroke="{stroke}" '
        f'stroke-width="{stroke_width}" vector-effect="non-scaling-stroke"/>',
    ]
    if show_control:
        poly = " ".join(f"{_fmt(p[0], 3)},{_fmt(p[1], 3)}" for p in pts)
        parts.append(f'<polyline points="{poly}" fill="none" '
                     f'stroke="#9ca3af" stroke-dasharray="4 3"/>')
        for p in pts:
            parts.append(f'<circle cx="{_fmt(p[0], 3)}" cy="{_fmt(p[1], 3)}" '
                         f'r="3" fill="#ef4444"/>')
    parts.append("</svg>")
    return "\n".join(parts)


def parse_points(text: str) -> List[Point]:
    """Parse ``"0,0 10,20 30,0"`` (or semicolon separated) into points."""
    cleaned = text.replace(";", " ").strip()
    if not cleaned:
        raise ValueError("no points given")
    pts = []
    for chunk in cleaned.split():
        pieces = chunk.split(",")
        if len(pieces) != 2:
            raise ValueError(f"expected 'x,y' pair, got {chunk!r}")
        pts.append((float(pieces[0]), float(pieces[1])))
    return _validate_points(pts)


def format_point(point: Sequence[float], precision: int = 6) -> str:
    x, y = point
    return f"{x:.{precision}f},{y:.{precision}f}"


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def _add_points_arg(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("points",
                        help='control points, e.g. "0,0 10,20 30,0"')


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="bezierforgekit",
        description="Bezier curve toolkit (arbitrary degree).")
    parser.add_argument("--version", action="version",
                        version=f"BezierForgeKit {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("eval", help="evaluate at t (de Casteljau)")
    _add_points_arg(p)
    p.add_argument("t", type=float)

    p = sub.add_parser("sample", help="sample N points along the curve")
    _add_points_arg(p)
    p.add_argument("-n", "--count", type=int, default=11)

    p = sub.add_parser("length", help="approximate arc length")
    _add_points_arg(p)

    p = sub.add_parser("svg", help="print SVG path data (or full document)")
    _add_points_arg(p)
    p.add_argument("--document", action="store_true")
    p.add_argument("--control", action="store_true",
                   help="show control polygon (with --document)")

    p = sub.add_parser("split", help="split at t, print both halves as JSON")
    _add_points_arg(p)
    p.add_argument("t", type=float)

    p = sub.add_parser("elevate", help="degree-elevate, print points as JSON")
    _add_points_arg(p)
    p.add_argument("--times", type=int, default=1)

    p = sub.add_parser("bbox", help="print tight bounding box as JSON")
    _add_points_arg(p)

    p = sub.add_parser("derivative", help="derivative / tangent / curvature")
    _add_points_arg(p)
    p.add_argument("t", type=float)
    p.add_argument("--order", type=int, default=1)

    args = parser.parse_args(list(argv) if argv is not None else None)
    try:
        pts = parse_points(args.points)
        if args.command == "eval":
            print(format_point(de_casteljau(pts, args.t)))
        elif args.command == "sample":
            for point in sample(pts, args.count):
                print(format_point(point))
        elif args.command == "length":
            print(f"{arc_length(pts):.6f}")
        elif args.command == "svg":
            print(svg_document(pts, show_control=args.control)
                  if args.document else svg_path(pts))
        elif args.command == "split":
            left, right = split(pts, args.t)
            print(json.dumps({"left": left, "right": right}))
        elif args.command == "elevate":
            print(json.dumps(elevate_degree(pts, args.times)))
        elif args.command == "bbox":
            print(json.dumps(tight_bbox(pts)))
        elif args.command == "derivative":
            result = {"derivative": derivative(pts, args.t, args.order)}
            if args.order == 1:
                result["tangent"] = tangent(pts, args.t)
                result["curvature"] = curvature(pts, args.t)
            print(json.dumps(result))
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
