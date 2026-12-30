# BezierForgeKit

A zero-dependency Python toolkit for Bezier curves of arbitrary degree in 2D: evaluation, de Casteljau's algorithm, splitting/subdivision, degree elevation, derivatives and curvature, arc-length approximation, tight bounding boxes, SVG path generation, and a CLI. Standard library only.

> Note: the original name BezierKit was already taken, so the variant name BezierForgeKit is used.

## Features

- **Evaluation**: `evaluate` (Bernstein polynomials) and `de_casteljau` (de Casteljau's algorithm, with intermediate rows via `de_casteljau_levels`)
- **Splitting & elevation**: `split` at any t, recursive midpoint `subdivide`, shape-preserving `elevate_degree`
- **Differential geometry**: `derivative` (any order), unit `tangent` and `normal`, signed `curvature`
- **Arc length**: `arc_length` via adaptive Simpson integration, `t_at_length` / `point_at_length` for arc-length parametrisation
- **Bounding boxes**: `control_bbox` (control polygon) and `tight_bbox` (the curve itself)
- **SVG**: `svg_path` (L for degree 1, Q for 2, C for 3, sampled polyline above), `svg_document` for a standalone SVG with optional control polygon
- **Sampling & parsing**: `sample` evenly in t, `parse_points` for `"0,0 10,20 30,0"` style input

## Quick start

```python
import bezierforgekit as bf

cubic = [(0, 0), (0, 10), (10, 10), (10, 0)]
print(bf.evaluate(cubic, 0.5))        # (5.0, 7.5)
print(bf.arc_length(cubic))           # about 20.0
print(bf.svg_path(cubic))             # M0,0 C0,10 10,10 10,0
left, right = bf.split(cubic, 0.5)    # two cubic sub-curves
print(bf.tight_bbox(cubic))           # (0.0, 0.0, 10.0, 7.5)
```

## CLI

```bash
python3 -m bezierforgekit eval "0,0 5,10 10,0" 0.5
python3 -m bezierforgekit sample "0,0 0,10 10,10 10,0" -n 11
python3 -m bezierforgekit length "0,0 0,10 10,10 10,0"
python3 -m bezierforgekit svg "0,0 0,10 10,10 10,0" --document --control
python3 -m bezierforgekit split "0,0 5,10 10,0" 0.5
python3 -m bezierforgekit elevate "0,0 5,10 10,0" --times 2
python3 -m bezierforgekit bbox "0,0 5,10 10,0"
python3 -m bezierforgekit derivative "0,0 5,10 10,0" 0.5
```

## Tests

```bash
python3 -m unittest discover -s tests -v
```

43 unit tests covering evaluation, derivatives/curvature, shape-preserving split/elevation, arc length, bounding boxes, SVG output and the CLI.

## License

MIT, see [LICENSE](LICENSE).
