import json
import math
import os
import subprocess
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import bezierforgekit as bf

LINE = [(0.0, 0.0), (10.0, 0.0)]
QUAD = [(0.0, 0.0), (5.0, 10.0), (10.0, 0.0)]
CUBIC = [(0.0, 0.0), (0.0, 10.0), (10.0, 10.0), (10.0, 0.0)]


class TestEvaluation(unittest.TestCase):
    def test_endpoints(self):
        self.assertEqual(bf.evaluate(CUBIC, 0), (0.0, 0.0))
        self.assertEqual(bf.evaluate(CUBIC, 1), (10.0, 0.0))

    def test_line_midpoint(self):
        self.assertEqual(bf.evaluate(LINE, 0.5), (5.0, 0.0))

    def test_quad_midpoint(self):
        x, y = bf.evaluate(QUAD, 0.5)
        self.assertAlmostEqual(x, 5.0)
        self.assertAlmostEqual(y, 5.0)

    def test_cubic_midpoint(self):
        x, y = bf.evaluate(CUBIC, 0.5)
        self.assertAlmostEqual(x, 5.0)
        self.assertAlmostEqual(y, 7.5)

    def test_de_casteljau_matches_bernstein(self):
        pts = [(0, 0), (1, 5), (4, -2), (7, 3), (9, 0)]
        for t in (0.0, 0.13, 0.5, 0.87, 1.0):
            a, b = bf.evaluate(pts, t), bf.de_casteljau(pts, t)
            self.assertAlmostEqual(a[0], b[0], places=9)
            self.assertAlmostEqual(a[1], b[1], places=9)

    def test_levels_shape(self):
        levels = bf.de_casteljau_levels(CUBIC, 0.25)
        self.assertEqual([len(r) for r in levels], [4, 3, 2, 1])

    def test_single_point(self):
        self.assertEqual(bf.evaluate([(3, 4)], 0.7), (3.0, 4.0))

    def test_bernstein_partition_of_unity(self):
        total = sum(bf.bernstein_basis(5, i, 0.3) for i in range(6))
        self.assertAlmostEqual(total, 1.0)

    def test_bernstein_invalid(self):
        with self.assertRaises(ValueError):
            bf.bernstein_basis(3, 4, 0.5)

    def test_empty_points_rejected(self):
        with self.assertRaises(ValueError):
            bf.evaluate([], 0.5)

    def test_nonfinite_rejected(self):
        with self.assertRaises(ValueError):
            bf.evaluate([(0, 0), (math.inf, 1)], 0.5)


class TestDerivative(unittest.TestCase):
    def test_line_derivative(self):
        self.assertEqual(bf.derivative(LINE, 0.3), (10.0, 0.0))

    def test_quad_derivative_at_start(self):
        self.assertEqual(bf.derivative(QUAD, 0), (10.0, 20.0))

    def test_second_derivative_quad_constant(self):
        for t in (0.0, 0.5, 1.0):
            dx, dy = bf.derivative(QUAD, t, order=2)
            self.assertAlmostEqual(dx, 0.0)
            self.assertAlmostEqual(dy, -40.0)

    def test_derivative_order_zero_is_point(self):
        self.assertEqual(bf.derivative(CUBIC, 0.5, order=0),
                         bf.evaluate(CUBIC, 0.5))

    def test_tangent_unit(self):
        tx, ty = bf.tangent(CUBIC, 0.5)
        self.assertAlmostEqual(math.hypot(tx, ty), 1.0)
        self.assertAlmostEqual(tx, 1.0)  # horizontal at the top
        self.assertAlmostEqual(ty, 0.0)

    def test_normal_perpendicular(self):
        tx, ty = bf.tangent(QUAD, 0.25)
        nx, ny = bf.normal(QUAD, 0.25)
        self.assertAlmostEqual(tx * nx + ty * ny, 0.0)

    def test_curvature_line_zero(self):
        self.assertAlmostEqual(bf.curvature(LINE, 0.5), 0.0)

    def test_curvature_quad_top(self):
        # At t=0.5 derivative=(10,0), second=(0,-40) -> k=-400/1000
        self.assertAlmostEqual(bf.curvature(QUAD, 0.5), -0.4)


class TestSplitElevate(unittest.TestCase):
    def test_split_join_point(self):
        left, right = bf.split(CUBIC, 0.4)
        self.assertEqual(left[-1], right[0])
        join = bf.evaluate(CUBIC, 0.4)
        self.assertAlmostEqual(left[-1][0], join[0])
        self.assertAlmostEqual(left[-1][1], join[1])

    def test_split_preserves_shape(self):
        left, right = bf.split(CUBIC, 0.3)
        for s in (0.0, 0.5, 1.0):
            a = bf.evaluate(left, s)
            b = bf.evaluate(CUBIC, 0.3 * s)
            self.assertAlmostEqual(a[0], b[0], places=9)
            self.assertAlmostEqual(a[1], b[1], places=9)
            c = bf.evaluate(right, s)
            d = bf.evaluate(CUBIC, 0.3 + 0.7 * s)
            self.assertAlmostEqual(c[0], d[0], places=9)
            self.assertAlmostEqual(c[1], d[1], places=9)

    def test_split_invalid_t(self):
        for t in (0.0, 1.0, -0.1, 1.5):
            with self.assertRaises(ValueError):
                bf.split(CUBIC, t)

    def test_subdivide_count_and_endpoints(self):
        curves = bf.subdivide(CUBIC, depth=3)
        self.assertEqual(len(curves), 8)
        self.assertEqual(curves[0][0], (0.0, 0.0))
        self.assertEqual(curves[-1][-1], (10.0, 0.0))
        for a, b in zip(curves, curves[1:]):
            self.assertEqual(a[-1], b[0])

    def test_elevate_preserves_shape(self):
        elevated = bf.elevate_degree(QUAD, times=2)
        self.assertEqual(len(elevated), 5)
        for t in (0.0, 0.2, 0.5, 0.9, 1.0):
            a, b = bf.evaluate(QUAD, t), bf.evaluate(elevated, t)
            self.assertAlmostEqual(a[0], b[0], places=9)
            self.assertAlmostEqual(a[1], b[1], places=9)

    def test_elevate_endpoints_unchanged(self):
        elevated = bf.elevate_degree(CUBIC)
        self.assertEqual(elevated[0], CUBIC[0])
        self.assertEqual(elevated[-1], CUBIC[-1])


class TestLengthAndSample(unittest.TestCase):
    def test_sample_count_and_endpoints(self):
        pts = bf.sample(CUBIC, 11)
        self.assertEqual(len(pts), 11)
        self.assertEqual(pts[0], (0.0, 0.0))
        self.assertEqual(pts[-1], (10.0, 0.0))

    def test_sample_invalid(self):
        with self.assertRaises(ValueError):
            bf.sample(CUBIC, 1)

    def test_line_length(self):
        self.assertAlmostEqual(bf.arc_length(LINE), 10.0, places=6)
        self.assertAlmostEqual(
            bf.arc_length([(0, 0), (3, 4)]), 5.0, places=6)

    def test_curve_longer_than_chord_shorter_than_polygon(self):
        length = bf.arc_length(CUBIC)
        self.assertGreater(length, 10.0)
        self.assertLess(length, 30.0)

    def test_partial_length_adds_up(self):
        total = bf.arc_length(CUBIC)
        parts = bf.arc_length(CUBIC, 0, 0.4) + bf.arc_length(CUBIC, 0.4, 1)
        self.assertAlmostEqual(total, parts, places=5)

    def test_point_at_length_line(self):
        x, y = bf.point_at_length(LINE, 2.5)
        self.assertAlmostEqual(x, 2.5, places=5)
        self.assertAlmostEqual(y, 0.0, places=5)

    def test_t_at_length_out_of_range(self):
        with self.assertRaises(ValueError):
            bf.t_at_length(LINE, 11.0)


class TestBBoxSvgParse(unittest.TestCase):
    def test_control_bbox(self):
        self.assertEqual(bf.control_bbox(CUBIC), (0.0, 0.0, 10.0, 10.0))

    def test_tight_bbox_quad(self):
        min_x, min_y, max_x, max_y = bf.tight_bbox(QUAD)
        self.assertAlmostEqual(min_x, 0.0)
        self.assertAlmostEqual(max_x, 10.0)
        self.assertAlmostEqual(min_y, 0.0)
        self.assertAlmostEqual(max_y, 5.0)  # curve tops at y=5, not 10

    def test_tight_bbox_cubic(self):
        self.assertAlmostEqual(bf.tight_bbox(CUBIC)[3], 7.5, places=4)

    def test_svg_path_degrees(self):
        self.assertEqual(bf.svg_path(LINE), "M0,0 L10,0")
        self.assertEqual(bf.svg_path(QUAD), "M0,0 Q5,10 10,0")
        self.assertEqual(bf.svg_path(CUBIC), "M0,0 C0,10 10,10 10,0")

    def test_svg_path_high_degree_polyline(self):
        pts = [(i, i % 2) for i in range(6)]
        path = bf.svg_path(pts, sample_count=9)
        self.assertTrue(path.startswith("M0,0"))
        self.assertEqual(path.count("L"), 8)

    def test_svg_document(self):
        doc = bf.svg_document(CUBIC, show_control=True)
        self.assertIn("<svg", doc)
        self.assertIn("<path", doc)
        self.assertIn("<polyline", doc)

    def test_parse_points(self):
        self.assertEqual(bf.parse_points("0,0 1.5,2; 3,4"),
                         [(0.0, 0.0), (1.5, 2.0), (3.0, 4.0)])
        with self.assertRaises(ValueError):
            bf.parse_points("0,0 nope")


class TestCli(unittest.TestCase):
    def run_cli(self, *args):
        root = os.path.join(os.path.dirname(__file__), "..")
        return subprocess.run(
            [sys.executable, "-m", "bezierforgekit", *args],
            cwd=root, capture_output=True, text=True)

    def test_cli_eval(self):
        result = self.run_cli("eval", "0,0 5,10 10,0", "0.5")
        self.assertEqual(result.returncode, 0)
        self.assertEqual(result.stdout.strip(), "5.000000,5.000000")

    def test_cli_length_and_svg(self):
        self.assertEqual(
            self.run_cli("length", "0,0 10,0").stdout.strip(), "10.000000")
        self.assertEqual(
            self.run_cli("svg", "0,0 0,10 10,10 10,0").stdout.strip(),
            "M0,0 C0,10 10,10 10,0")

    def test_cli_split_json(self):
        result = self.run_cli("split", "0,0 5,10 10,0", "0.5")
        data = json.loads(result.stdout)
        self.assertEqual(data["left"][-1], data["right"][0])

    def test_cli_bad_input_exit_code(self):
        result = self.run_cli("eval", "junk", "0.5")
        self.assertEqual(result.returncode, 2)


if __name__ == "__main__":
    unittest.main()
