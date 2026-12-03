import unittest

import numpy as np

from plot_enriched_coefficients import outside_fraction, outside_fraction_adjoint


class OutsideFractionTests(unittest.TestCase):
    def test_orthogonal_family_subspaces(self):
        gv = np.diag([4.0, 1.0])
        ga = np.diag([9.0])
        cross = np.zeros((2, 1))
        z = np.array([1.0, 2.0, 3.0])
        # Forward family is rank two; eta_f measures the adjoint component.
        self.assertAlmostEqual(outside_fraction(z, gv, ga, cross), 9.0 / np.sqrt(4.0 + 4.0 + 81.0))
        # eta_a measures the forward component relative to the adjoint family.
        self.assertAlmostEqual(outside_fraction_adjoint(z, gv, ga, cross), np.sqrt(8.0 / 89.0))


if __name__ == "__main__":
    unittest.main()
