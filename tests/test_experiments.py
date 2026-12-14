from itertools import product
import unittest
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from experiments import connected, oscillator, walk_statistics, crossing_curve
from explore import explorer


class Checks(unittest.TestCase):
    def test_orders(self):
        for method, p in (("Euler", 1), ("Verlet", 2), ("RK4", 4)):

            def error(n):
                return np.linalg.norm(
                    oscillator(method, 1 / n, n)[-1] - [np.cos(1), -np.sin(1)]
                )

            self.assertAlmostEqual(np.log2(error(25) / error(50)), p, delta=0.035)

    def test_euler(self):
        x, v = oscillator("Euler", 0.1, 50)[-1]
        self.assertAlmostEqual(x * x + v * v, 1.01**50)

    def test_displacement(self):
        stats = walk_statistics(90, 8192)
        self.assertEqual(stats[1, 1], 1)
        _, msd, se = stats[-1]
        self.assertLess(abs(msd - 90), 5 * se)

    def test_no_diagonal(self):
        self.assertFalse(connected(np.eye(3))[-1].any())

    def test_exhaustive(self):
        count = sum(
            connected(np.array(s).reshape(2, 2))[-1].any()
            for s in product((0, 1), repeat=4)
        )
        self.assertEqual(count, 7)

    def test_monotonicity(self):
        hits = crossing_curve(10, 30, [0, 0.2, 0.4, 0.6, 0.8, 1])
        self.assertTrue((np.diff(hits) >= 0).all())
        self.assertEqual((hits[0], hits[-1]), (0, 30))

    def test_controls(self):
        fig, controls = explorer()
        for item, setting in zip(controls, [26, 80, 1.0]):
            item.set_val(setting)
        self.assertEqual(fig.axes[2].get_title(), "Crossing")
        plt.close(fig)
