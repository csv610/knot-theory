import itertools
import math
import random
import unittest
from fractions import Fraction

from knotlab import (add, bracket, coloring_count, components, jones,
                     delta_power, monomial_shift)
from fox import (arc_coloring_count, determinant, fox_system,
                 knot_determinant, rank_mod_prime, transfer_coloring_count)
from braid_tools import (Step, canonical_genus, exponent_sum, inverse,
                         simplify, torus_braid, verify_certificate)
from polynomial_lab import (conway_from_alexander, exact_divide, homfly_conway,
                            homfly_figure_eight, homfly_jones_a, homfly_two,
                            state_histogram, torus_alexander)
from geometry_lab import projected_crossings, rotate, torus_curve
from experiments import experiment


class FoxTests(unittest.TestCase):
    def test_known_matrices(self):
        self.assertEqual(fox_system(1, []).arc_count, 1)
        system = fox_system(2, [1]*3)
        self.assertEqual(system.arc_count, 3)
        self.assertEqual(len(system.matrix), 3)
        self.assertTrue(all(sum(row) == 0 for row in system.matrix))
        self.assertEqual(knot_determinant(1, []), 1)
        self.assertEqual(knot_determinant(2, [1]), 1)
        self.assertEqual(knot_determinant(2, [1]*3), 3)
        self.assertEqual(knot_determinant(3, [1, -2]*2), 5)
        self.assertEqual(knot_determinant(2, [1]*5), 5)

    def test_rank(self):
        self.assertEqual(rank_mod_prime([[2, -1, -1], [-1, 2, -1]], 3), 1)
        self.assertEqual(rank_mod_prime([[2, -1, -1], [-1, 2, -1]], 5), 2)
        self.assertEqual(rank_mod_prime([], 3, ncols=5), 0)
        with self.assertRaises(ValueError):
            rank_mod_prime([[2]], 6)
        with self.assertRaises(ValueError):
            rank_mod_prime([[1, 2], [3]], 3)

    def test_independent_methods(self):
        for n, word in [(1, []), (2, []), (2, [1]*3), (2, [-1]*3),
                        (3, [1, -2]*2), (3, [1, -2]*3), (3, [1, 2, -2])]:
            for p in (2, 3, 5, 7):
                with self.subTest(n=n, word=word, p=p):
                    self.assertEqual(arc_coloring_count(n, word, p),
                                     transfer_coloring_count(n, word, p))
                    self.assertEqual(transfer_coloring_count(n, word, p),
                                     coloring_count(n, word, p))

    def test_exhaustive_small_braids(self):
        for word in itertools.product((1, -1, 2, -2), repeat=4):
            self.assertEqual(arc_coloring_count(3, word, 3),
                             transfer_coloring_count(3, word, 3))
            if components(3, word) == 1:
                d = knot_determinant(3, word)
                self.assertEqual(d % 2, 1)
                self.assertEqual(d % 3 == 0, arc_coloring_count(3, word, 3) > 3)

    def test_bareiss(self):
        self.assertEqual(determinant([]), 1)
        self.assertEqual(determinant([[0, 2], [3, 4]]), -6)
        self.assertEqual(determinant([[1, 2], [2, 4]]), 0)
        self.assertEqual(determinant([[2, -1], [-1, 2]]), 3)
        rng = random.Random(314159)
        for n in range(1, 5):
            for _ in range(20):
                m = [[rng.randrange(-4, 5) for _ in range(n)] for _ in range(n)]
                expected = 0
                for perm in itertools.permutations(range(n)):
                    inv = sum(perm[i] > perm[j] for i in range(n) for j in range(i+1, n))
                    expected += (-1)**inv * math.prod(m[i][perm[i]] for i in range(n))
                self.assertEqual(determinant(m), expected)

    def test_link_error(self):
        with self.assertRaises(ValueError):
            knot_determinant(2, [1, 1])


class BraidTests(unittest.TestCase):
    def test_certificates(self):
        word = (1, 3, -1, 3, -3)
        result, steps = simplify(4, word)
        self.assertEqual(result, (3,))
        self.assertTrue(verify_certificate(4, word, steps, result))
        self.assertFalse(verify_certificate(4, word, [Step("cancel", 0, word, (3,))], (3,)))
        self.assertEqual(jones(4, word), jones(4, result))
        self.assertEqual(exponent_sum(4, word), exponent_sum(4, result))

    def test_inverse(self):
        word = (1, -2, 1, 2)
        self.assertEqual(inverse(3, word), (-2, -1, 2, -1))
        result, steps = simplify(3, word + inverse(3, word))
        self.assertEqual(result, ())
        self.assertTrue(verify_certificate(3, word + inverse(3, word), steps, result))

    def test_torus_and_genus(self):
        self.assertEqual(torus_braid(3, 4), (3, (1, 2)*4))
        self.assertEqual(torus_braid(3, -2), (3, (-2, -1)*2))
        self.assertEqual(canonical_genus(3, (1, 2)*4), 3)
        self.assertEqual(canonical_genus(2, [1]*3+[1, -1]), 2)
        self.assertEqual(canonical_genus(3, [1]*3+[2]), 1)
        self.assertEqual(components(*torus_braid(4, 6)), 2)
        with self.assertRaises(ValueError):
            canonical_genus(2, [1, 1])


class PolynomialTests(unittest.TestCase):
    def test_histogram(self):
        word = (1, -2)*2
        rows = state_histogram(3, word)
        self.assertEqual(rows, {(-4, 3): 1, (-2, 2): 4, (0, 1): 5,
                                (0, 3): 1, (2, 2): 4, (4, 3): 1})
        out = {}
        for (e, loops), count in rows.items():
            out = add(out, monomial_shift(delta_power(loops - 1), e, count))
        self.assertEqual(out, bracket(3, word))
        self.assertEqual(sum(rows.values()), 16)
        self.assertEqual(state_histogram(3, []), {(0, 3): 1})

    def test_torus_alexander(self):
        self.assertEqual(torus_alexander(2, 3), {-1: 1, 0: -1, 1: 1})
        self.assertEqual(torus_alexander(2, 5), {-2: 1, -1: -1, 0: 1, 1: -1, 2: 1})
        self.assertEqual(torus_alexander(1, 99), {0: 1})
        for p, q in [(3, 4), (3, 5), (4, 7)]:
            result = torus_alexander(p, q)
            self.assertEqual(result, torus_alexander(q, p))
            self.assertEqual(sum(result.values()), 1)
            self.assertEqual(max(result)-min(result), (p-1)*(q-1))
        with self.assertRaises(ValueError):
            torus_alexander(2, 4)
        with self.assertRaises(ArithmeticError):
            exact_divide({2: 1, 0: 1}, {1: 1, 0: 1})

    def test_conway(self):
        self.assertEqual(conway_from_alexander(torus_alexander(2, 5)), {0: 1, 2: 3, 4: 1})
        self.assertEqual(conway_from_alexander({-1: -1, 0: 3, 1: -1}), {0: 1, 2: -1})

    def test_independent_homfly_specializations(self):
        for m in (-9, -7, -5, -3, -1, 1, 3, 5, 7, 9):
            poly = homfly_two(m)
            n, word = torus_braid(2, m)
            self.assertEqual(homfly_jones_a(poly), jones(n, word))
            self.assertEqual(homfly_conway(poly),
                             conway_from_alexander(torus_alexander(2, abs(m))))
        self.assertEqual(homfly_two(0), {(1, -1): 1, (-1, -1): -1})
        self.assertEqual(homfly_two(2), {(-1, 1): 1, (-1, -1): 1, (-3, -1): -1})
        with self.assertRaises(ValueError):
            homfly_jones_a(homfly_two(2))

    def test_figure_eight(self):
        poly = homfly_figure_eight()
        self.assertEqual(homfly_jones_a(poly), jones(3, [1, -2]*2))
        self.assertEqual(homfly_conway(poly), {0: 1, 2: -1})


class GeometryExperimentTests(unittest.TestCase):
    def test_projection(self):
        square = [(0,0,0), (1,0,0), (1,1,0), (0,1,0)]
        self.assertEqual(projected_crossings(square), [])
        bow = [(0,0,0), (1,1,0), (0,1,1), (1,0,1)]
        crossing, = projected_crossings(bow)
        self.assertEqual(crossing.over_edge, 2)
        self.assertEqual(crossing.sign, -1)
        with self.assertRaises(ValueError):
            projected_crossings([(x, y, 0) for x, y, z in bow])

    def test_torus_sampling(self):
        points = torus_curve(2, 3, samples=200)
        self.assertEqual(len(points), 200)
        self.assertNotEqual(points[0], points[-1])
        crossings = projected_crossings(rotate(points, 0.61, 0.37))
        self.assertGreaterEqual(len(crossings), 3)
        with self.assertRaises(ValueError):
            torus_curve(2, 4)

    def test_experiment(self):
        results = experiment(3, 4)
        self.assertEqual(results["words_examined"], 256)
        self.assertEqual(results["knot_words"], 160)
        self.assertEqual(results["distinct_jones_polynomials"], 4)
        self.assertEqual(results["color_bins_split_by_jones"], 1)
        self.assertEqual(sum(b["word_count"] for b in results["bins"]), 160)
        with self.assertRaises(ValueError):
            experiment(4, 8, max_words=50)


if __name__ == "__main__":
    unittest.main()
