#!/usr/bin/env python3
"""Manufactured tests for the explicit deviatoric Boussinesq fit."""

import numpy as np
import pytest

from statistical_closure import fit_boussinesq_nut


def _manufactured_fields():
    # Two locations with nonzero divergence and off-diagonal shear.  The
    # Reynolds anisotropy follows the specified A_d convention exactly.
    a = np.zeros((3, 3, 2))
    a[:, :, 0] = [[1.1, 0.7, -0.2], [0.7, -0.3, 0.4], [-0.2, 0.4, 0.8]]
    a[:, :, 1] = [[-0.1, -0.6, 0.3], [-0.6, 0.9, 0.2], [0.3, 0.2, 0.5]]
    trace = a[0, 0] + a[1, 1] + a[2, 2]
    ad = a.copy()
    for i in range(3):
        ad[i, i] -= trace / 3.0
    nut = np.array([0.24, 0.61])
    isotropic = np.array([0.8, 1.3])
    reynolds = -nut[None, None, :] * ad
    for i in range(3):
        reynolds[i, i] += isotropic
    return reynolds, a, ad, nut


def test_deviatoric_fit_recovers_spatial_viscosity_with_nonzero_divergence():
    reynolds, a, _, expected = _manufactured_fields()
    fitted, diagnostic = fit_boussinesq_nut(
        reynolds, a, regularisation=1.0e-12, strain_convention="deviatoric"
    )
    np.testing.assert_allclose(fitted, expected, rtol=2e-12, atol=1e-13)
    assert diagnostic["mean_fit_relative_residual"] < 1e-12
    # Explicitly exercise the legacy choice: trace(A) contaminates its norm
    # when the mean is weakly divergence-free.
    legacy, _ = fit_boussinesq_nut(reynolds, a, regularisation=1.0e-12)
    assert np.max(np.abs(legacy - expected)) > 1e-3


def test_deviatoric_fit_handles_zero_strain_and_caps():
    reynolds = np.zeros((3, 3, 2))
    gradient = np.zeros_like(reynolds)
    fitted, diagnostic = fit_boussinesq_nut(
        reynolds, gradient, regularisation=1e-8, maximum=0.0,
        strain_convention="deviatoric",
    )
    np.testing.assert_array_equal(fitted, np.zeros(2))
    assert diagnostic["valid_fraction"] == 0.0
    assert np.all(np.isfinite(fitted))

    reynolds, gradient, _, _ = _manufactured_fields()
    capped, diagnostic = fit_boussinesq_nut(
        reynolds, gradient, regularisation=1e-12, maximum=0.3,
        strain_convention="deviatoric",
    )
    np.testing.assert_allclose(capped, [0.24, 0.3], atol=1e-12)
    assert diagnostic["clipped_fraction"] == 0.5


@pytest.mark.parametrize(
    "kwargs",
    [
        {"regularisation": 0.0, "strain_convention": "deviatoric"},
        {"regularisation": np.nan, "strain_convention": "deviatoric"},
        {"maximum": -1.0, "strain_convention": "deviatoric"},
        {"maximum": np.inf, "strain_convention": "deviatoric"},
        {"strain_convention": "unknown"},
    ],
)
def test_rejects_invalid_fit_configuration(kwargs):
    reynolds, gradient, _, _ = _manufactured_fields()
    with pytest.raises(ValueError):
        fit_boussinesq_nut(reynolds, gradient, **kwargs)

