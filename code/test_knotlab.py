import unittest

from knotlab import alexander, bracket, coloring_count, components, jones, linking_matrix


class LabTests(unittest.TestCase):
    def test_unlinks(self):
        self.assertEqual(bracket(1, []), {0: 1})
        self.assertEqual(bracket(2, []), {-2: -1, 2: -1})
        self.assertEqual(bracket(3, []), {-4: 1, 0: 2, 4: 1})

    def test_unknot_curl(self):
        self.assertEqual(jones(2, [1]), {0: 1})
        self.assertEqual(jones(2, [-1]), {0: 1})

    def test_trefoil(self):
        self.assertEqual(bracket(2, [1] * 3), {5: -1, -3: -1, -7: 1})
        self.assertEqual(jones(2, [1] * 3), {-4: 1, -12: 1, -16: -1})

    def test_figure_eight(self):
        self.assertEqual(jones(3, [1, -2, 1, -2]),
                         {-8: 1, -4: -1, 0: 1, 4: -1, 8: 1})

    def test_hopf(self):
        self.assertEqual(jones(2, [1, 1]), {-2: -1, -10: -1})
        self.assertEqual(linking_matrix(2, [1, 1]), [[0, 1], [1, 0]])
        self.assertEqual(linking_matrix(2, [-1, -1]), [[0, -1], [-1, 0]])

    def test_borromean(self):
        self.assertEqual(components(3, [1, -2] * 3), 3)
        self.assertEqual(linking_matrix(3, [1, -2] * 3), [[0] * 3 for _ in range(3)])

    def test_torus_components(self):
        self.assertEqual(components(4, [1, 2, 3] * 6), 2)
        self.assertEqual(components(3, [1, 2] * 6), 3)

    def test_cancellation(self):
        self.assertEqual(jones(3, [1, 2, -2, -1]), jones(3, []))

    def test_braid_relation(self):
        self.assertEqual(jones(3, [1, 2, 1, -2]), jones(3, [2, 1, 2, -2]))

    def test_commutation(self):
        self.assertEqual(jones(4, [1, 3, 2]), jones(4, [3, 1, 2]))

    def test_conjugation(self):
        self.assertEqual(jones(3, [2, 1, 1, 1, -2]), jones(3, [1] * 3))

    def test_markov_stabilization(self):
        self.assertEqual(jones(3, [1, 1, 1, 2]), jones(2, [1] * 3))
        self.assertEqual(jones(3, [1, 1, 1, -2]), jones(2, [1] * 3))
        self.assertEqual(coloring_count(3, [1, 1, 1, 2], 3), 9)

    def test_mirror(self):
        source = jones(2, [1] * 3)
        self.assertEqual(jones(2, [-1] * 3), {-k: v for k, v in source.items()})

    def test_color_counts(self):
        self.assertEqual(coloring_count(1, [], 3), 3)
        self.assertEqual(coloring_count(2, [1] * 3, 3), 9)
        self.assertEqual(coloring_count(2, [1] * 3, 5), 5)
        self.assertEqual(coloring_count(2, [1] * 3, 6), 18)
        self.assertEqual(coloring_count(3, [1, -2, 1, -2], 5), 25)

    def test_alexander(self):
        self.assertEqual(alexander([]), {0: 1})
        self.assertEqual(alexander([[1, 0], [-1, 1]]), {-1: 1, 0: -1, 1: 1})
        self.assertEqual(alexander([[1, 0], [-1, -1]]), {-1: -1, 0: 3, 1: -1})

    def test_validation(self):
        with self.assertRaises(ValueError):
            jones(2, [2])
        with self.assertRaises(ValueError):
            coloring_count(1, [], 1)
        with self.assertRaises(ValueError):
            bracket(2, [1] * 21)


if __name__ == "__main__":
    unittest.main()
