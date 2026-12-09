"""Linear, ordinary-POD spatial truncation closure fitting utilities.

This module fits only projected spatial residual samples supplied by the
native Neko operator path. It does not construct temporal derivatives or
replace Galerkin operators.
"""

from __future__ import annotations

import numpy as np


def temporal_quadrature_weights(times: np.ndarray) -> np.ndarray:
    """Return normalized trapezoidal weights for strictly increasing times."""

    times = np.asarray(times, dtype=np.float64)
    if times.ndim != 1 or times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("times must be a nonempty finite vector")
    if times.size == 1:
        return np.ones(1, dtype=np.float64)
    delta = np.diff(times)
    if np.any(delta <= 0.0):
        raise ValueError("times must be strictly increasing")
    weights = np.empty_like(times)
    weights[0] = 0.5 * delta[0]
    weights[-1] = 0.5 * delta[-1]
    if times.size > 2:
        weights[1:-1] = 0.5 * (delta[:-1] + delta[1:])
    weights /= np.sum(weights)
    return weights


def fit_linear_spatial_closure(
    times: np.ndarray,
    coefficients: np.ndarray,
    targets: np.ndarray,
    *,
    relative_cutoff: float | None = None,
    diffusion_matrix: np.ndarray | None = None,
) -> tuple[np.ndarray, dict[str, object]]:
    """Fit ``target ~= A @ x`` with temporally weighted truncated SVD.

    ``coefficients`` and ``targets`` have shape ``(n_samples, rank)``. The
    caller supplies targets computed from the same spatially projected Neko
    operators used by the ROM. Zero-residual samples therefore produce a
    zero closure without any regularization or intercept.
    """

    time = np.asarray(times, dtype=np.float64)
    x = np.asarray(coefficients, dtype=np.float64)
    c = np.asarray(targets, dtype=np.float64)
    if x.ndim != 2 or c.shape != x.shape or x.shape[0] != time.size:
        raise ValueError("coefficients/targets must have matching (time, rank) shape")
    if x.shape[0] == 0 or x.shape[1] == 0:
        raise ValueError("closure fit requires samples and at least one mode")
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(c)):
        raise ValueError("closure fit samples must be finite")
    if relative_cutoff is None:
        relative_cutoff = np.finfo(np.float64).eps * max(x.shape)
    if not np.isfinite(relative_cutoff) or relative_cutoff <= 0.0:
        raise ValueError("relative_cutoff must be finite and positive")

    weights = temporal_quadrature_weights(time)
    sqrt_weights = np.sqrt(weights)
    x_weighted = sqrt_weights[:, None] * x
    c_weighted = sqrt_weights[:, None] * c
    u, singular_values, vt = np.linalg.svd(x_weighted, full_matrices=False)
    sigma_max = float(singular_values[0]) if singular_values.size else 0.0
    cutoff = float(relative_cutoff * sigma_max)
    retained = singular_values > cutoff
    rank = int(np.count_nonzero(retained))
    if rank:
        # Solve X A^T = C using the retained right singular subspace.
        a_transpose = vt[retained, :].T @ (
            (u[:, retained].T @ c_weighted) / singular_values[retained, None]
        )
        operator = a_transpose.T
        condition = float(singular_values[0] / singular_values[rank - 1])
    else:
        operator = np.zeros((x.shape[1], x.shape[1]), dtype=np.float64)
        condition = float("inf")

    predicted = x @ operator.T
    residual = c - predicted
    weighted_residual_norm = float(np.linalg.norm(sqrt_weights[:, None] * residual))
    weighted_target_norm = float(np.linalg.norm(c_weighted))
    relative_residual = (
        weighted_residual_norm / weighted_target_norm
        if weighted_target_norm > 0.0
        else weighted_residual_norm
    )
    symmetric = 0.5 * (operator + operator.T)
    antisymmetric = 0.5 * (operator - operator.T)
    energy_actual = np.einsum("ti,ti->t", x, c)
    energy_predicted = np.einsum("ti,ti->t", x, predicted)

    diagnostics: dict[str, object] = {
        "sample_count": int(x.shape[0]),
        "coefficient_rank": int(x.shape[1]),
        "singular_values": singular_values,
        "relative_cutoff": float(relative_cutoff),
        "absolute_cutoff": cutoff,
        "retained_svd_rank": rank,
        "condition_number_retained": condition,
        "weighted_residual_norm": weighted_residual_norm,
        "weighted_target_norm": weighted_target_norm,
        "relative_residual": float(relative_residual),
        "symmetric_eigenvalues": np.linalg.eigvalsh(symmetric),
        "symmetric_frobenius_norm": float(np.linalg.norm(symmetric, ord="fro")),
        "antisymmetric_frobenius_norm": float(np.linalg.norm(antisymmetric, ord="fro")),
        "energy_transfer_actual_weighted_mean": float(weights @ energy_actual),
        "energy_transfer_predicted_weighted_mean": float(weights @ energy_predicted),
        "energy_transfer_actual_samples": energy_actual,
        "energy_transfer_predicted_samples": energy_predicted,
    }
    if diffusion_matrix is not None:
        diffusion = np.asarray(diffusion_matrix, dtype=np.float64)
        if diffusion.shape != operator.shape or not np.all(np.isfinite(diffusion)):
            raise ValueError("diffusion_matrix must be finite and match closure shape")
        diffusion_symmetric = 0.5 * (diffusion + diffusion.T)
        norm_product = (
            np.linalg.norm(symmetric, ord="fro")
            * np.linalg.norm(diffusion_symmetric, ord="fro")
        )
        diagnostics["diffusion_similarity_cosine"] = float(
            np.sum(symmetric * diffusion_symmetric) / norm_product
            if norm_product > 0.0 else 0.0
        )
        diffusion_norm2 = float(np.sum(diffusion_symmetric * diffusion_symmetric))
        diagnostics["diffusion_similarity_scale"] = float(
            np.sum(symmetric * diffusion_symmetric) / diffusion_norm2
            if diffusion_norm2 > 0.0 else 0.0
        )
    return operator, diagnostics
