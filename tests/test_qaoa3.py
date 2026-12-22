import math
import unittest

from qaoa3.core import (
    WARM_ANGLES,
    append_layer,
    cut_values,
    delete_layer_subset_values,
    edge_expectations,
    expected_cut_fraction,
    girth,
    is_cubic_connected,
    maxcut,
    named_graphs,
    optimize_qaoa,
    p1_edge_formula,
    p1_triangle_free_optimum,
    probabilities,
    random_cubic,
    split_angles,
    triangle_counts,
)


class TestGraphs(unittest.TestCase):
    def test_named_graphs_are_cubic_connected(self):
        for name, (n, edges) in named_graphs().items():
            self.assertTrue(is_cubic_connected(n, edges), name)
            self.assertEqual(len(edges), 3 * n // 2, name)

    def test_girth_and_maxcut_oracles(self):
        g = named_graphs()
        self.assertEqual(girth(*g["prism6"]), 3)
        self.assertEqual(girth(*g["cube8"]), 4)
        self.assertEqual(girth(*g["petersen10"]), 5)
        self.assertEqual(girth(*g["heawood14"]), 6)
        self.assertEqual(maxcut(*g["K3,3"]), 9)
        self.assertEqual(maxcut(*g["prism6"]), 7)
        self.assertEqual(maxcut(*g["petersen10"]), 12)
        self.assertEqual(maxcut(*g["heawood14"]), 21)

    def test_random_cubic_deterministic_and_valid(self):
        for n in (6, 8, 10, 14):
            e1 = random_cubic(n, seed=42)
            e2 = random_cubic(n, seed=42)
            self.assertEqual(e1, e2)
            self.assertTrue(is_cubic_connected(n, e1))


class TestStatevector(unittest.TestCase):
    def test_probabilities_normalised(self):
        n, edges = named_graphs()["petersen10"]
        probs = probabilities(n, edges, [0.4, 0.9], [0.5, 0.3])
        self.assertAlmostEqual(sum(probs), 1.0, places=12)

    def test_edge_expectations_average_to_fraction(self):
        n, edges = named_graphs()["wagner8"]
        gammas, betas = [0.4, 0.9, 1.1], [0.5, 0.3, 0.2]
        ee = edge_expectations(n, edges, gammas, betas)
        f = expected_cut_fraction(n, edges, gammas, betas)
        self.assertAlmostEqual(sum(ee) / len(ee), f, places=12)

    def test_zero_angles_give_half(self):
        n, edges = named_graphs()["cube8"]
        f = expected_cut_fraction(n, edges, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0])
        self.assertAlmostEqual(f, 0.5, places=12)

    def test_angle_symmetries(self):
        n, edges = named_graphs()["petersen10"]
        gammas, betas = [0.4, 0.9], [0.5, 0.3]
        f = expected_cut_fraction(n, edges, gammas, betas)
        f_flip = expected_cut_fraction(
            n, edges, [-g for g in gammas], [-b for b in betas])
        self.assertAlmostEqual(f, f_flip, places=12)
        f_period = expected_cut_fraction(
            n, edges, [g + 2 * math.pi for g in gammas],
            [b + math.pi for b in betas])
        self.assertAlmostEqual(f, f_period, places=10)


class TestP1Formula(unittest.TestCase):
    def test_formula_matches_statevector_all_triangle_counts(self):
        for name in ("K3,3", "prism6", "petersen10", "gp6,2"):
            n, edges = named_graphs()[name]
            vals = cut_values(n, edges)
            tc = triangle_counts(n, edges)
            for gamma, beta in [(0.6, 0.39), (0.3, 0.2), (1.0, 0.5)]:
                ee = edge_expectations(n, edges, [gamma], [beta], vals)
                for val, t in zip(ee, tc):
                    self.assertAlmostEqual(
                        val, p1_edge_formula(gamma, beta, t), places=12)

    def test_triangle_free_optimum_closed_form(self):
        value, gamma, beta = p1_triangle_free_optimum()
        self.assertAlmostEqual(value, 0.5 + 1.0 / (3.0 * math.sqrt(3.0)))
        for name in ("K3,3", "cube8", "petersen10"):
            n, edges = named_graphs()[name]
            f = expected_cut_fraction(n, edges, [gamma], [beta])
            self.assertAlmostEqual(f, value, places=12, msg=name)

    def test_triangles_penalise_p1(self):
        # Same angles: an edge in a triangle scores strictly less.
        gamma, beta = 0.6154797086703875, math.pi / 8
        self.assertLess(p1_edge_formula(gamma, beta, 1),
                        p1_edge_formula(gamma, beta, 0))
        self.assertLess(p1_edge_formula(gamma, beta, 2),
                        p1_edge_formula(gamma, beta, 1))


class TestOptimisation(unittest.TestCase):
    def test_petersen_depths_increase(self):
        n, edges = named_graphs()["petersen10"]
        vals = cut_values(n, edges)
        f1, _ = optimize_qaoa(n, edges, 1, starts=2, vals=vals)
        f2, _ = optimize_qaoa(n, edges, 2, starts=2, vals=vals)
        f3, _ = optimize_qaoa(n, edges, 3, starts=2, vals=vals)
        self.assertAlmostEqual(f1, 0.6924500897, places=6)
        self.assertGreater(f2, 0.735)
        self.assertGreater(f3, f2 + 0.03)
        self.assertGreater(f3, 0.775)

    def test_append_layer_never_worse_and_below_full(self):
        n, edges = named_graphs()["cube8"]
        vals = cut_values(n, edges)
        f2, x2 = optimize_qaoa(n, edges, 2, starts=3, vals=vals)
        fa, xa = append_layer(n, edges, x2, vals=vals)
        f3, _ = optimize_qaoa(n, edges, 3, starts=3, vals=vals)
        self.assertGreaterEqual(fa, f2 - 1e-9)
        # Appending to the p=2 optimum captures only a small part of the
        # full third-layer gain on the cube.
        self.assertLess(fa - f2, 0.35 * (f3 - f2))

    def test_delete_layer_subset_ladder(self):
        n, edges = named_graphs()["petersen10"]
        vals = cut_values(n, edges)
        f3, x3 = optimize_qaoa(n, edges, 3, starts=2, vals=vals)
        ladder = delete_layer_subset_values(n, edges, x3, vals=vals)
        values = [ladder[k][0] for k in range(5)]
        for a, b in zip(values, values[1:]):
            self.assertLessEqual(a, b + 1e-9)
        # Truncation alone already keeps most of the p=2 optimum, and
        # changing a single angle (the last mixer angle) recovers more.
        self.assertGreater(values[0], 0.72)
        self.assertEqual(ladder[1][1], (3,))
        self.assertGreater(values[4], 0.735)

    def test_warm_angles_transfer(self):
        # Petersen-optimal p=3 angles applied unchanged elsewhere still
        # beat the p=1 triangle-free optimum on triangle-free graphs.
        gammas, betas = split_angles(WARM_ANGLES[3], 3)
        for name in ("K3,3", "cube8", "wagner8", "heawood14"):
            n, edges = named_graphs()[name]
            f = expected_cut_fraction(n, edges, gammas, betas)
            self.assertGreater(f, 0.70, name)


if __name__ == "__main__":
    unittest.main()
