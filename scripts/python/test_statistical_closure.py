#!/usr/bin/env python3
"""Small dependency-light regression tests for the closure sign/conventions."""

import numpy as np

from statistical_closure import (
    coefficient_only_diagnostics,
    fit_boussinesq_nut,
    fit_scalar_gammat,
    reynolds_stress,
)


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


def test_quadrature_diagnostics_are_reducible_and_weighted():
    # Distinct point weights make an accidental nodal mean visible.  Include
    # off-diagonal stress so the reported production uses the full tensor.
    a = np.zeros((3, 3, 2))
    a[0, 0] = [1.0, 2.0]
    a[0, 1] = a[1, 0] = [0.5, -0.25]
    deviatoric = a.copy()
    deviatoric[0, 0] -= 1.0
    deviatoric[1, 1] -= 1.0
    deviatoric[2, 2] -= 1.0
    stress = -0.2 * deviatoric
    weights = np.array([1.0, 3.0])
    fitted, diagnostic = fit_boussinesq_nut(
        stress, a, regularisation=1e-14, clip_negative=False,
        weights=weights, strain_convention="deviatoric",
    )
    np.testing.assert_allclose(fitted, [0.2, 0.2], rtol=1e-12)
    assert diagnostic["weight_sum"] == 4.0
    assert diagnostic["weighted_valid_fraction"] == 1.0
    assert np.isclose(diagnostic["weighted_mean_coefficient"], 0.2)
    assert diagnostic["energy_production_weighted_sum"] > 0.0
    assert diagnostic["residual_squared_weighted_sum"] >= 0.0
    assert diagnostic["target_squared_weighted_sum"] > 0.0


def test_prescribed_coefficient_diagnostics_use_quadrature_weights():
    # Unequal SEM masses distinguish the correct weighted mean from a nodal
    # average, including for the algebraic turbulent Schmidt closure.
    coefficient = np.array([0.2, 0.8])
    diagnostic = coefficient_only_diagnostics(
        coefficient, weights=np.array([1.0, 3.0]),
        maximum_key="local_max_gammat",
    )
    assert diagnostic["weight_sum"] == 4.0
    assert np.isclose(diagnostic["weighted_mean_coefficient"], 0.65)
    assert diagnostic["local_max_gammat"] == 0.8
    assert diagnostic["weighted_valid_fraction"] == 1.0
    assert diagnostic["fit_residual_available"] is False
    assert np.isnan(diagnostic["mean_fit_relative_residual"])


def test_energy_production_matches_minus_reynolds_stress_gradient_contraction():
    # `gradient_sum` is grad(U)+grad(U)^T. For symmetric stress its Frobenius
    # product is twice R:grad(U); the diagnostic must include that factor 1/2.
    gradient = np.zeros((3, 3, 1))
    gradient[0, 1, 0] = gradient[1, 0, 0] = 2.0
    reynolds = np.zeros_like(gradient)
    reynolds[0, 1, 0] = reynolds[1, 0, 0] = 3.0
    _, diagnostic = fit_boussinesq_nut(
        reynolds, gradient, regularisation=1e-12, clip_negative=False,
        weights=np.ones(1),
    )
    # Manufactured grad(U) has only grad_u(0,1)=2; therefore
    # -R:grad(U) = -(R01*2 + R10*0) = -6.
    np.testing.assert_allclose(
        diagnostic["weighted_mean_energy_production"], -6.0,
        rtol=0.0, atol=1e-13,
    )


def test_closure_rejects_nonfinite_inputs_and_invalid_quadrature_weights():
    stress = np.zeros((3, 3, 2))
    gradient = np.zeros_like(stress)
    with np.testing.assert_raises_regex(ValueError, "must be finite"):
        fit_boussinesq_nut(stress + np.nan, gradient)
    with np.testing.assert_raises_regex(ValueError, "quadrature weights"):
        fit_boussinesq_nut(stress, gradient, weights=[1.0, -1.0])
    with np.testing.assert_raises_regex(ValueError, "regularisation"):
        fit_scalar_gammat(np.zeros((3, 2)), np.zeros((3, 2)), regularisation=0.0)


def test_shared_node_fit_assembles_numerator_and_denominator_before_division():
    # The assembler emulates one shared node with two element/rank copies.
    # Their separate raw ratios differ, but the assembled ratio is common.
    gradient = np.zeros((3, 3, 2))
    gradient[0, 0] = [1.0, 2.0]
    stress = np.zeros_like(gradient)
    stress[0, 0] = [-1.0, -8.0]
    calls = []

    def assemble(values):
        calls.append(np.array(values, copy=True))
        total = np.sum(values, axis=-1, keepdims=True)
        return np.broadcast_to(total, values.shape).copy()

    fitted, diagnostic = fit_boussinesq_nut(
        stress, gradient, regularisation=1e-12, clip_negative=False,
        assemble_shared=assemble,
    )
    self_expected = (2.0 / 3.0) * (1.0 + 16.0) / (1.0 + 4.0)
    np.testing.assert_allclose(fitted, [self_expected, self_expected], rtol=1e-14)
    assert len(calls) == 3
    assert diagnostic["valid_fraction"] == 1.0


def test_shared_node_fit_uses_sem_weights_before_assembly():
    gradient = np.zeros((3, 3, 2))
    gradient[0, 0] = [1.0, 2.0]
    stress = np.zeros_like(gradient)
    stress[0, 0] = [-1.0, -8.0]
    weights = np.array([1.0, 3.0])

    def assemble(values):
        total = np.sum(values, axis=-1, keepdims=True)
        return np.broadcast_to(total, values.shape).copy()

    fitted, _ = fit_boussinesq_nut(
        stress, gradient, regularisation=1e-12, clip_negative=False,
        weights=weights, assemble_shared=assemble,
    )
    # Deviatoric stress is 2/3 of the diagonal stress component.  The shared
    # coefficient is the ratio of weighted sums, not the mean of local fits.
    expected = ((2.0 / 3.0) * (1.0 * 1.0 + 3.0 * 16.0)) / (1.0 * 1.0 + 3.0 * 4.0)
    np.testing.assert_allclose(fitted, [expected, expected], rtol=1e-14)


if __name__ == "__main__":
    test_raw_to_centered()
    test_manufactured_positive_nut()
    test_off_diagonal_frobenius_terms_are_counted_twice()
    test_backscatter_cap_and_zero_strain_are_finite()
    test_manufactured_positive_gammat()
    test_scalar_backscatter_cap_and_zero_gradient_are_finite()
    test_quadrature_diagnostics_are_reducible_and_weighted()
    test_energy_production_matches_minus_reynolds_stress_gradient_contraction()
    test_closure_rejects_nonfinite_inputs_and_invalid_quadrature_weights()
    test_shared_node_fit_assembles_numerator_and_denominator_before_division()
    test_shared_node_fit_uses_sem_weights_before_assembly()
    print("statistical closure tests passed")
