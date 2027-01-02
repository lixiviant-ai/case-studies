"""Controls for the interval and inversion paths, including branches not observed in GSE107011."""
import unittest
from fractions import Fraction as F

import numpy as np
from boundary import box
from study import changed, fit, interval


class TestStudy(unittest.TestCase):
    def test_known_three_type_mixture(self):
        # First two rows identify CD8 and NK weights. Last marker is free in CD8.
        train = np.array([[[100, 0, 0], [0, 0, 100], [400, 5, 45]]], dtype=float)
        y = np.array([20, 10, 68.0])
        # y = 0.2*300 + 0.7*5 + 0.1*45
        state, lo, hi = interval(train, y, 0.0)
        self.assertEqual(state, "ok")
        self.assertAlmostEqual(lo, 300)
        self.assertAlmostEqual(hi, 300)
        s, x, z = interval(train, y, 0.10)
        self.assertEqual(s, "ok")
        self.assertLess(x, lo)
        self.assertGreater(z, hi)

    def test_two_type_range(self):
        train = np.array([[[100, 0], [400, 4]], [[100, 0], [450, 8]]], dtype=float)
        status, lo, hi = interval(train, np.array([20, 64.0]), 0.0)
        self.assertEqual(status, "ok")
        self.assertAlmostEqual(lo, 288.0)
        self.assertAlmostEqual(hi, 304.0)

    def test_undefined_and_empty(self):
        train = np.array([[[100, 0], [400, 8]]], dtype=float)
        for y, s in [
            ([0, 8], "zero_possible"),
            ([0, 1], "target_incompatible"),
            ([110, 100], "panel_incompatible"),
        ]:
            self.assertEqual(interval(train, np.array(y, dtype=float), 0.0)[0], s)

    def test_simplex(self):
        ref = np.array([[10.0, 0, 0], [0, 9.0, 0], [0, 0, 8.0]])
        truth = np.array([0.1, 0.7, 0.2])
        for method in ("simplex", "nnls"):
            weights, err = fit(ref, ref @ truth, method)
            np.testing.assert_allclose(weights, truth, atol=1e-9)
            self.assertLess(err, 1e-9)

    def test_reserve(self):
        x = np.array([100.0, 200.0, 300.0, 999400.0])
        for m in (0.75, 1.0, 1.25):
            v = changed(x, 0, [1, 2], m)
            np.testing.assert_allclose(v[:3], [100 * m, 200, 300])
            self.assertAlmostEqual(v.sum(), 1e6)

    def test_uncertainty(self):
        r = box((F(7), F(9)), (F(12), F(20)), (F(".1"), F(".2")), (F(".2"), F(".3")), (F(0), F(5)))
        self.assertEqual(r["state"], "unresolved")
        for i in range(11):
            z = F(i, 10)
            x = F(7) + 2 * z
            y = F(12) + 8 * z
            p = F(".1") + z / 10
            q = F(".3") - z / 10
            b = z * 5
            m = (b + (y - b) / q) / (b + (x - b) / p)
            self.assertTrue(r["lo"][0] <= m <= r["hi"][0])


if __name__ == "__main__":
    unittest.main()
