"""Window-statistics closure algebra used by the statistical POD pipeline.

The routines in this module are deliberately independent of pySEMTools.  They
operate on local field arrays, which makes the sign, tensor convention and
regularisation testable without starting an MPI/Neko run.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np


def _validate_field_weights(weights: np.ndarray | None, shape: tuple[int, ...]) -> np.ndarray:
    """Return finite non-negative point weights broadcast over the field shape."""
    if weights is None:
        return np.ones(shape, dtype=np.float64)
    value = np.asarray(weights, dtype=np.float64)
    if not np.all(np.isfinite(value)) or np.any(value < 0.0):
        raise ValueError("quadrature weights must be finite and non-negative")
    try:
        return np.broadcast_to(value, shape)
    except ValueError as exc:
        raise ValueError("quadrature weights must broadcast to the field shape") from exc


def _weighted_fit_statistics(
    *, weights: np.ndarray, valid: np.ndarray, negative: np.ndarray,
    clipped: np.ndarray, coefficient: np.ndarray, residual_squared: np.ndarray,
    target_squared: np.ndarray, energy_production: np.ndarray,
    maximum_key: str,
) -> dict[str, float]:
    """Return locally reducible sums plus convenient one-rank summaries.

    Sum-valued entries can be MPI-summed; ``max_*`` entries use MPI.MAX.
    Weights should be the local SEM quadrature mass (including element
    multiplicity exactly once), so averaging the per-rank summaries is wrong.
    """
    total_weight = float(np.sum(weights, dtype=np.float64))
    valid_weight = float(np.sum(weights * valid, dtype=np.float64))
    negative_weight = float(np.sum(weights * negative, dtype=np.float64))
    clipped_weight = float(np.sum(weights * clipped, dtype=np.float64))
    coefficient_sum = float(np.sum(weights * coefficient, dtype=np.float64))
    residual_sum = float(np.sum(weights * residual_squared, dtype=np.float64))
    target_sum = float(np.sum(weights * target_squared, dtype=np.float64))
    production_sum = float(np.sum(weights * energy_production, dtype=np.float64))
    denominator = max(total_weight, np.finfo(np.float64).tiny)
    residual_norm = np.sqrt(residual_sum / max(target_sum, np.finfo(np.float64).tiny))
    return {
        "weight_sum": total_weight,
        "valid_weight_sum": valid_weight,
        "negative_weight_sum": negative_weight,
        "clipped_weight_sum": clipped_weight,
        "coefficient_weighted_sum": coefficient_sum,
        "residual_squared_weighted_sum": residual_sum,
        "target_squared_weighted_sum": target_sum,
        "energy_production_weighted_sum": production_sum,
        "weighted_valid_fraction": valid_weight / denominator,
        "weighted_negative_fraction_raw": negative_weight / denominator,
        "weighted_clipped_fraction": clipped_weight / denominator,
        "weighted_mean_coefficient": coefficient_sum / denominator,
        "weighted_global_norm_residual": float(residual_norm),
        "weighted_mean_energy_production": production_sum / denominator,
        maximum_key: float(np.max(coefficient)) if coefficient.size else 0.0,
        maximum_key.replace("max_", "min_"): (
            float(np.min(coefficient)) if coefficient.size else 0.0
        ),
    }


def coefficient_only_diagnostics(
    coefficient: np.ndarray,
    weights: np.ndarray | None = None,
    *,
    maximum_key: str = "local_max_coefficient",
) -> dict[str, float]:
    """Build reducible weighted statistics for a prescribed coefficient field.

    This covers algebraic closures such as the turbulent Schmidt relation,
    where a coefficient is derived from another fitted field and has no
    independent least-squares residual to report.
    """
    value = np.asarray(coefficient, dtype=np.float64)
    if not np.all(np.isfinite(value)):
        raise ValueError("coefficient field must be finite")
    point_weights = _validate_field_weights(weights, value.shape)
    zeros = np.zeros(value.shape, dtype=np.float64)
    diagnostics = _weighted_fit_statistics(
        weights=point_weights,
        valid=np.ones(value.shape, dtype=bool),
        negative=zeros.astype(bool),
        clipped=zeros.astype(bool),
        coefficient=value,
        residual_squared=zeros,
        target_squared=zeros,
        energy_production=zeros,
        maximum_key=maximum_key,
    )
    # This coefficient was prescribed algebraically; no independent scalar
    # flux fit was evaluated, so a zero residual would claim more than we know.
    diagnostics["fit_residual_available"] = False
    diagnostics["weighted_global_norm_residual"] = float("nan")
    diagnostics["mean_fit_relative_residual"] = float("nan")
    return diagnostics


def reduce_fit_diagnostics(comm, diagnostics: dict[str, float]) -> dict[str, float]:
    """MPI-reduce the sufficient statistics returned by either fit routine.

    The input/output coefficients remain rank-local.  The returned summaries
    describe the global quadrature measure and are suitable for rank-zero CSV
    output.  A serial communicator works without any special casing.
    """
    from mpi4py import MPI

    result = dict(diagnostics)
    sum_keys = (
        "weight_sum", "valid_weight_sum", "negative_weight_sum",
        "clipped_weight_sum", "coefficient_weighted_sum",
        "residual_squared_weighted_sum", "target_squared_weighted_sum",
        "energy_production_weighted_sum",
    )
    totals = {
        key: float(comm.allreduce(float(diagnostics[key]), op=MPI.SUM))
        for key in sum_keys
    }
    total_weight = max(totals["weight_sum"], np.finfo(np.float64).tiny)
    target_squared = max(
        totals["target_squared_weighted_sum"], np.finfo(np.float64).tiny
    )
    result.update(totals)
    result.update({
        "weighted_valid_fraction": totals["valid_weight_sum"] / total_weight,
        "weighted_negative_fraction_raw": totals["negative_weight_sum"] / total_weight,
        "weighted_clipped_fraction": totals["clipped_weight_sum"] / total_weight,
        "weighted_mean_coefficient": totals["coefficient_weighted_sum"] / total_weight,
        "weighted_global_norm_residual": float(np.sqrt(
            totals["residual_squared_weighted_sum"] / target_squared
        )),
        "weighted_mean_energy_production": (
            totals["energy_production_weighted_sum"] / total_weight
        ),
    })
    if diagnostics.get("fit_residual_available", True) is False:
        result["weighted_global_norm_residual"] = float("nan")
    # Keep the long-standing summary keys globally meaningful for existing
    # CSV consumers while exposing the explicitly named weighted values too.
    result["valid_fraction"] = result["weighted_valid_fraction"]
    result["negative_fraction_raw"] = result["weighted_negative_fraction_raw"]
    result["clipped_fraction"] = result["weighted_clipped_fraction"]
    result["mean_fit_relative_residual"] = result["weighted_global_norm_residual"]
    for key in ("local_max_nut", "local_max_gammat"):
        if key in diagnostics:
            result[key] = float(comm.allreduce(float(diagnostics[key]), op=MPI.MAX))
    for key in ("local_min_nut", "local_min_gammat"):
        if key in diagnostics:
            result[key] = float(comm.allreduce(float(diagnostics[key]), op=MPI.MIN))
    if "local_max_nut" in result:
        result["max_nut"] = result["local_max_nut"]
    if "local_max_gammat" in result:
        result["max_gammat"] = result["local_max_gammat"]
    if "local_min_nut" in result:
        result["min_nut"] = result["local_min_nut"]
    if "local_min_gammat" in result:
        result["min_gammat"] = result["local_min_gammat"]
    return result


def reynolds_stress(raw_moments: np.ndarray, mean_velocity: np.ndarray) -> np.ndarray:
    """Return centered Reynolds stresses from raw second moments.

    Components are ordered ``uu,vv,ww,uv,uw,vw`` and the returned tensor has
    shape ``(3, 3, ...)``.
    """
    raw = np.asarray(raw_moments)
    mean = np.asarray(mean_velocity)
    if raw.shape[0] != 6 or mean.shape[0] != 3:
        raise ValueError("expected six raw moments and three mean velocities")
    out = np.zeros((3, 3) + raw.shape[1:], dtype=np.result_type(raw, mean))
    out[0, 0] = raw[0] - mean[0] * mean[0]
    out[1, 1] = raw[1] - mean[1] * mean[1]
    out[2, 2] = raw[2] - mean[2] * mean[2]
    out[0, 1] = out[1, 0] = raw[3] - mean[0] * mean[1]
    out[0, 2] = out[2, 0] = raw[4] - mean[0] * mean[2]
    out[1, 2] = out[2, 1] = raw[5] - mean[1] * mean[2]
    return out


def fit_boussinesq_nut(
    reynolds: np.ndarray,
    gradient_sum: np.ndarray,
    regularisation: float = 1.0e-12,
    maximum: float | None = None,
    clip_negative: bool = True,
    strain_convention: str = "full",
    weights: np.ndarray | None = None,
    assemble_shared: Callable[[np.ndarray], np.ndarray] | None = None,
) -> tuple[np.ndarray, dict[str, float]]:
    """Fit kinematic eddy viscosity using ``-R_d = nut * A``.

    ``gradient_sum`` is the full symmetric gradient A, with shape ``(3,3,...)``.
    ``strain_convention="full"`` preserves the historical fit against A.
    ``strain_convention="deviatoric"`` fits against
    ``A_d = A - tr(A) I/3``, as required when the mean is only weakly
    divergence-free.  The returned diagnostics are fractions over the final
    array.
    """
    r = np.asarray(reynolds)
    a = np.asarray(gradient_sum)
    if r.shape[0:2] != (3, 3) or a.shape != r.shape:
        raise ValueError("reynolds and gradient_sum must both have shape (3,3,...)")
    if strain_convention not in ("full", "deviatoric"):
        raise ValueError("strain_convention must be 'full' or 'deviatoric'")
    if not np.all(np.isfinite(r)) or not np.all(np.isfinite(a)):
        raise ValueError("reynolds stress and gradient must be finite")
    if not np.isfinite(regularisation) or regularisation <= 0.0:
        raise ValueError("regularisation must be finite and positive")
    if maximum is not None and (not np.isfinite(maximum) or maximum < 0.0):
        raise ValueError("maximum eddy viscosity must be finite and non-negative")
    # Keep historical full-gradient behaviour unchanged. The new, explicitly
    # selected deviatoric fit validates its ridge and cap inputs up front.
    k = 0.5 * (r[0, 0] + r[1, 1] + r[2, 2])
    rd = r.copy()
    rd[0, 0] -= 2.0 * k / 3.0
    rd[1, 1] -= 2.0 * k / 3.0
    rd[2, 2] -= 2.0 * k / 3.0
    fit_gradient = a
    if strain_convention == "deviatoric":
        fit_gradient = np.array(a, copy=True)
        trace = a[0, 0] + a[1, 1] + a[2, 2]
        fit_gradient[0, 0] -= trace / 3.0
        fit_gradient[1, 1] -= trace / 3.0
        fit_gradient[2, 2] -= trace / 3.0
    # Sum all nine entries: both off-diagonal entries contribute to the
    # Frobenius product, so symmetric shear terms receive the correct factor.
    aa = np.sum(fit_gradient * fit_gradient, axis=(0, 1))
    numerator = np.sum(rd * fit_gradient, axis=(0, 1))
    denominator = aa + regularisation * regularisation
    if assemble_shared is not None:
        # Assemble the quadrature-weighted element contributions before
        # dividing.  This gives shared GLL nodes one SEM-weighted fit rather
        # than averaging independently computed element coefficients.
        point_weights = _validate_field_weights(weights, aa.shape)
        assembled_numerator = np.asarray(assemble_shared(numerator * point_weights))
        assembled_aa = np.asarray(assemble_shared(aa * point_weights))
        assembled_weights = np.asarray(assemble_shared(point_weights))
        if (assembled_numerator.shape != aa.shape or assembled_aa.shape != aa.shape
                or assembled_weights.shape != aa.shape):
            raise ValueError("shared-node assembler changed the field shape")
        numerator = assembled_numerator
        denominator = assembled_aa + regularisation * regularisation * assembled_weights
        valid = assembled_aa > regularisation * regularisation * assembled_weights
    else:
        valid = aa > regularisation * regularisation
    nut = -numerator / denominator
    raw_nut = nut.copy()
    negative = raw_nut < 0.0
    clipped = np.zeros_like(negative, dtype=bool)
    if clip_negative:
        nut = np.maximum(nut, 0.0)
        clipped |= raw_nut < 0.0
    if maximum is not None:
        if maximum < 0.0:
            raise ValueError("maximum eddy viscosity must be non-negative")
        clipped |= nut > maximum
        nut = np.minimum(nut, maximum)
    residual_squared = np.sum((rd + nut * fit_gradient) ** 2, axis=(0, 1))
    target_squared = np.sum(rd * rd, axis=(0, 1))
    denom = np.maximum(target_squared, regularisation**2)
    residual = np.sqrt(residual_squared / denom)
    # -R:grad(U) is the resolved kinetic-energy production by the exact
    # Reynolds stress, independent of which tensor was used for fitting.
    production = -0.5 * np.sum(r * a, axis=(0, 1))
    point_weights = _validate_field_weights(weights, nut.shape)
    diagnostics = {
        "valid_fraction": float(np.mean(valid)),
        "negative_fraction_raw": float(np.mean(negative)),
        "clipped_fraction": float(np.mean(clipped)),
        "mean_fit_relative_residual": float(np.mean(residual)),
        "max_nut": float(np.max(nut)) if nut.size else 0.0,
    }
    diagnostics.update(_weighted_fit_statistics(
        weights=point_weights, valid=valid, negative=negative, clipped=clipped,
        coefficient=nut, residual_squared=residual_squared,
        target_squared=target_squared, energy_production=production,
        maximum_key="local_max_nut",
    ))
    return nut, diagnostics


def fit_scalar_gammat(
    flux: np.ndarray,
    scalar_gradient: np.ndarray,
    regularisation: float = 1.0e-12,
    maximum: float | None = None,
    clip_negative: bool = True,
    weights: np.ndarray | None = None,
    assemble_shared: Callable[[np.ndarray], np.ndarray] | None = None,
) -> tuple[np.ndarray, dict[str, float]]:
    """Fit turbulent scalar diffusivity from ``q = -Gamma_T grad(Phi)``."""
    q = np.asarray(flux)
    grad = np.asarray(scalar_gradient)
    if q.shape[0] != 3 or grad.shape != q.shape:
        raise ValueError("flux and scalar_gradient must have shape (3,...)")
    if not np.all(np.isfinite(q)) or not np.all(np.isfinite(grad)):
        raise ValueError("scalar flux and gradient must be finite")
    if not np.isfinite(regularisation) or regularisation <= 0.0:
        raise ValueError("regularisation must be finite and positive")
    if maximum is not None and (not np.isfinite(maximum) or maximum < 0.0):
        raise ValueError("maximum scalar diffusivity must be finite and non-negative")
    gg = np.sum(grad * grad, axis=0)
    numerator = np.sum(q * grad, axis=0)
    denominator = gg + regularisation**2
    if assemble_shared is not None:
        point_weights = _validate_field_weights(weights, gg.shape)
        assembled_numerator = np.asarray(assemble_shared(numerator * point_weights))
        assembled_gg = np.asarray(assemble_shared(gg * point_weights))
        assembled_weights = np.asarray(assemble_shared(point_weights))
        if (assembled_numerator.shape != gg.shape or assembled_gg.shape != gg.shape
                or assembled_weights.shape != gg.shape):
            raise ValueError("shared-node assembler changed the field shape")
        numerator = assembled_numerator
        denominator = assembled_gg + regularisation**2 * assembled_weights
        valid = assembled_gg > regularisation**2 * assembled_weights
    else:
        valid = gg > regularisation**2
    gamma = -numerator / denominator
    raw_gamma = gamma.copy()
    negative = raw_gamma < 0.0
    clipped = np.zeros_like(negative, dtype=bool)
    if clip_negative:
        gamma = np.maximum(gamma, 0.0)
        clipped |= raw_gamma < 0.0
    if maximum is not None:
        clipped |= gamma > maximum
        gamma = np.minimum(gamma, maximum)
    residual_squared = np.sum((q + gamma[None, ...] * grad) ** 2, axis=0)
    target_squared = np.sum(q * q, axis=0)
    point_weights = _validate_field_weights(weights, gamma.shape)
    diagnostics = {
        "negative_fraction_raw": float(np.mean(negative)),
        "valid_fraction": float(np.mean(valid)),
        "clipped_fraction": float(np.mean(clipped)),
        "mean_fit_relative_residual": float(
            np.mean(np.abs(q + gamma[None, ...] * grad)) /
            max(float(np.mean(np.abs(q))), regularisation)
        ),
        "max_gammat": float(np.max(gamma)) if gamma.size else 0.0,
    }
    diagnostics.update(_weighted_fit_statistics(
        weights=point_weights, valid=valid,
        negative=negative, clipped=clipped, coefficient=gamma,
        residual_squared=residual_squared, target_squared=target_squared,
        energy_production=np.zeros_like(gamma), maximum_key="local_max_gammat",
    ))
    return gamma, diagnostics
