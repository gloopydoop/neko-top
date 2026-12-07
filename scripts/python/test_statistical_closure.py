#!/usr/bin/env python3
"""Small dependency-light regression tests for the closure sign/conventions."""

import numpy as np

from statistical_closure import fit_boussinesq_nut, fit_scalar_gammat, reynolds_stress


def test_raw_to_centered():
    mean = np.array([[2.0], [-1.0], [0.5]])
    raw = np.zeros((6, 1))
    raw[:3, 0] = mean[:, 0] ** 2
    raw[3, 0] = mean[0, 0] * mean[1, 0]
    raw[4, 0] = mean[0, 0] * mean[2, 0]
    raw[5, 0] = mean[1, 0] * mean[2, 0]
    assert np.allclose(reynolds_stress(raw, mean), 0.0)


def test_manufactured_positive_nut():
    a = np.zeros((3, 3, 1))
    a[0, 1, 0] = 1.0
    a[1, 0, 0] = 1.0
    a[1, 2, 0] = -0.5
    a[2, 1, 0] = -0.5
    nut0 = 0.37
    r = -nut0 * a
    fitted, diagnostics = fit_boussinesq_nut(r, a, regularisation=1.0e-12, clip_negative=False)
    assert np.allclose(fitted, nut0, rtol=1.0e-10, atol=1.0e-12)
    assert diagnostics["mean_fit_relative_residual"] < 1.0e-10


def test_off_diagonal_frobenius_terms_are_counted_twice():
    # Construct a symmetric, nonzero-trace-free A with several off-diagonals.
    # The full Frobenius contraction counts both ij and ji terms, as required.
    a = np.array([
        [[0.8], [0.7], [-0.2]],
        [[0.7], [-0.3], [0.4]],
        [[-0.2], [0.4], [-0.5]],
    ])
    nut0 = 0.19
    reynolds = -nut0 * a
    fitted, diagnostics = fit_boussinesq_nut(
        reynolds, a, regularisation=1.0e-14, clip_negative=False
    )
    np.testing.assert_allclose(fitted, [nut0], rtol=2e-13, atol=1e-14)
    assert diagnostics["mean_fit_relative_residual"] < 1.0e-12


def test_backscatter_cap_and_zero_strain_are_finite():
    a = np.zeros((3, 3, 3))
    a[0, 0] = 1.0
    # The second point is backscatter; third has zero strain and stress.
    stress = np.zeros_like(a)
    stress[0, 0, 0] = -2.0
    stress[0, 0, 1] = 3.0
    fitted, diagnostics = fit_boussinesq_nut(
        stress, a, regularisation=1.0e-8, maximum=0.5, clip_negative=True
    )
    assert np.all(np.isfinite(fitted))
    np.testing.assert_allclose(fitted, [0.5, 0.0, 0.0], atol=1e-14)
    assert diagnostics["negative_fraction_raw"] > 0.0
    assert diagnostics["clipped_fraction"] > 0.0


def test_manufactured_positive_gammat():
    gradient = np.array([[2.0], [-1.0], [0.5]])
    gamma0 = 0.23
    flux = -gamma0 * gradient
    fitted, diagnostics = fit_scalar_gammat(
        flux, gradient, regularisation=1.0e-12, clip_negative=False
    )
    assert np.allclose(fitted, gamma0, rtol=1.0e-10, atol=1.0e-12)
    assert np.isclose(diagnostics["max_gammat"], gamma0)


def test_scalar_backscatter_cap_and_zero_gradient_are_finite():
    gradient = np.array([[1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    flux = np.array([[-2.0, 3.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    fitted, diagnostics = fit_scalar_gammat(
        flux, gradient, regularisation=1.0e-8, maximum=0.4, clip_negative=True
    )
    assert np.all(np.isfinite(fitted))
    np.testing.assert_allclose(fitted, [0.4, 0.0, 0.0], atol=1e-14)
    assert diagnostics["negative_fraction_raw"] > 0.0
    assert diagnostics["clipped_fraction"] > 0.0


if __name__ == "__main__":
    test_raw_to_centered()
    test_manufactured_positive_nut()
    test_off_diagonal_frobenius_terms_are_counted_twice()
    test_backscatter_cap_and_zero_strain_are_finite()
    test_manufactured_positive_gammat()
    test_scalar_backscatter_cap_and_zero_gradient_are_finite()
    print("statistical closure tests passed")
