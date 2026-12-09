"""Pure NumPy decoding for fixed-window Neko statistics records."""

import numpy as np


def piecewise_linear_nodal_means(
    window_means: np.ndarray,
    alpha_weighted_means: np.ndarray,
    mean_alpha: np.ndarray | list[float] | float,
    total_weights: np.ndarray | list[float] | float | None = None,
    *,
    initial_value: np.ndarray | None = None,
    final_value: np.ndarray | None = None,
) -> np.ndarray:
    """Build mass-lumped temporal hat-function means from window moments.

    The leading axis of ``window_means`` identifies windows. Remaining axes
    are arbitrary spatial/field dimensions. ``alpha_weighted_means[k]`` is
    the quadrature-weighted mean of ``alpha*z`` on window k, while
    ``mean_alpha[k]`` and ``total_weights[k]`` are the corresponding scalar
    temporal moments. Interior knot values combine the right contribution of
    the preceding interval and left contribution of the following interval,
    each divided by its actual accumulated hat weight.

    The first and last nodes use the only adjacent interval's contribution by
    default. Explicit endpoint values can be supplied, for example to
    preserve a prescribed initial condition.
    """
    means = np.asarray(window_means, dtype=np.float64)
    alpha_means = np.asarray(alpha_weighted_means, dtype=np.float64)
    if means.ndim < 1 or means.shape[0] == 0:
        raise ValueError("window_means must contain at least one window")
    if alpha_means.shape != means.shape:
        raise ValueError("alpha_weighted_means must have the same shape as window_means")
    n_windows = means.shape[0]
    alpha_bar = np.broadcast_to(np.asarray(mean_alpha, dtype=np.float64), (n_windows,))
    weights = np.ones(n_windows, dtype=np.float64) if total_weights is None else \
        np.broadcast_to(np.asarray(total_weights, dtype=np.float64), (n_windows,))
    if not np.all(np.isfinite(means)) or not np.all(np.isfinite(alpha_means)):
        raise ValueError("window moments must be finite")
    if not np.all(np.isfinite(alpha_bar)) or not np.all(np.isfinite(weights)):
        raise ValueError("temporal scalar moments must be finite")
    if np.any(weights <= 0.0) or np.any(alpha_bar < 0.0) or np.any(alpha_bar > 1.0):
        raise ValueError("temporal weights must be positive and mean_alpha in [0, 1]")

    # Integrated right/left hat contributions for each interval.
    right_weight = weights * alpha_bar
    left_weight = weights * (1.0 - alpha_bar)
    trailing = (1,) * (means.ndim - 1)
    rw = right_weight.reshape((n_windows,) + trailing)
    lw = left_weight.reshape((n_windows,) + trailing)
    tw = weights.reshape((n_windows,) + trailing)
    right_sum = tw * alpha_means
    left_sum = tw * (means - alpha_means)

    knots = np.empty((n_windows + 1,) + means.shape[1:], dtype=np.float64)
    if initial_value is None:
        if left_weight[0] <= 0.0:
            raise ValueError("first temporal node has zero accumulated hat weight")
        knots[0] = left_sum[0] / lw[0]
    if final_value is None:
        if right_weight[-1] <= 0.0:
            raise ValueError("final temporal node has zero accumulated hat weight")
        knots[-1] = right_sum[-1] / rw[-1]
    if n_windows > 1:
        denom = right_weight[:-1] + left_weight[1:]
        if np.any(denom <= 0.0):
            raise ValueError("interior temporal nodes have zero accumulated hat weight")
        d = denom.reshape((n_windows - 1,) + trailing)
        knots[1:-1] = (right_sum[:-1] + left_sum[1:]) / d

    if initial_value is not None:
        initial = np.asarray(initial_value, dtype=np.float64)
        if initial.shape != means.shape[1:] or not np.all(np.isfinite(initial)):
            raise ValueError("initial_value must be finite and match one field shape")
        knots[0] = initial
    if final_value is not None:
        final = np.asarray(final_value, dtype=np.float64)
        if final.shape != means.shape[1:] or not np.all(np.isfinite(final)):
            raise ValueError("final_value must be finite and match one field shape")
        knots[-1] = final
    return knots


def piecewise_linear_residual_covariance(
    mean: np.ndarray,
    covariance: np.ndarray,
    alpha_cross_covariance: np.ndarray,
    mean_alpha: float,
    variance_alpha: float,
    left_knot: np.ndarray,
    right_knot: np.ndarray,
) -> np.ndarray:
    """Return the covariance about the chosen linear-in-alpha mean.

    Inputs use a leading component axis: mean/cross covariance have shape
    ``(n_fields, ...)`` and covariance ``(n_fields, n_fields, ...)``. This
    evaluates the centered-moment identity without forming raw second moments.
    """
    m = np.asarray(mean, dtype=np.float64)
    c = np.asarray(alpha_cross_covariance, dtype=np.float64)
    C = np.asarray(covariance, dtype=np.float64)
    z0 = np.asarray(left_knot, dtype=np.float64)
    z1 = np.asarray(right_knot, dtype=np.float64)
    if m.ndim < 1 or c.shape != m.shape or z0.shape != m.shape or z1.shape != m.shape:
        raise ValueError("mean, cross covariance, and knots must have matching shapes")
    expected = (m.shape[0], m.shape[0]) + m.shape[1:]
    if C.shape != expected:
        raise ValueError(f"covariance must have shape {expected}")
    scalars = np.asarray([mean_alpha, variance_alpha], dtype=np.float64)
    if not np.all(np.isfinite(scalars)) or variance_alpha < 0.0:
        raise ValueError("alpha moments must be finite with nonnegative variance")
    if not all(np.all(np.isfinite(x)) for x in (m, c, C, z0, z1)):
        raise ValueError("field moments and knots must be finite")

    delta = z1 - z0
    zbar = z0 + mean_alpha * delta
    offset = m - zbar
    out = C.copy()
    out -= np.einsum("i...,j...->ij...", c, delta)
    out -= np.einsum("i...,j...->ij...", delta, c)
    out += variance_alpha * np.einsum("i...,j...->ij...", delta, delta)
    out += np.einsum("i...,j...->ij...", offset, offset)
    # Preserve exact symmetry against roundoff in upstream central moments.
    return 0.5 * (out + np.swapaxes(out, 0, 1))


def build_window_metadata(
    *,
    window_index: int,
    sample_times: list[float] | np.ndarray,
    window_start: float,
    window_end: float,
    time_origin: float,
    window_duration: float,
    outer_design_id: str | int,
    sample_convention: str = "right_endpoint",
) -> dict:
    """Build validated physical and relative metadata for one DNS window.

    ``sample_times`` are physical times of the exact snapshots accumulated by
    the Fortran Welford callback. Version 1 accepts its fixed-dt right-end
    convention only, with the first sample one step after ``window_start``.
    """
    start = float(window_start)
    end = float(window_end)
    origin = float(time_origin)
    duration = float(window_duration)
    times = np.asarray(sample_times, dtype=np.float64)
    if isinstance(window_index, (bool, np.bool_)) or not isinstance(
        window_index, (int, np.integer)
    ):
        raise ValueError("window_index must be an integer")
    if window_index < 0:
        raise ValueError("window_index must be non-negative")
    if sample_convention != "right_endpoint":
        raise ValueError("sample_convention must be 'right_endpoint'")
    if not np.all(np.isfinite([start, end, origin, duration])):
        raise ValueError("window times and duration must be finite")
    if duration <= 0.0 or end <= start:
        raise ValueError("window duration and endpoints must define a positive interval")
    if times.ndim != 1 or times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("sample_times must be a non-empty finite one-dimensional list")
    if np.any(np.diff(times) <= 0.0):
        raise ValueError("sample_times must be strictly increasing")
    sample_dt = duration / times.size
    time_scale = max(1.0, abs(start), abs(end), abs(duration))
    endpoint_ulp = max(
        float(np.spacing(abs(start))),
        float(np.spacing(abs(end))),
    )
    # Keep physical-time float64 resolution at least 1000 times finer than a
    # DNS sample. Otherwise distinct endpoints can round to indistinguishable
    # or materially shifted times even when the subtraction appears integral.
    if endpoint_ulp > 1.0e-3 * sample_dt:
        raise ValueError(
            "physical-time float64 resolution is too coarse relative to the DNS sample interval"
        )
    # Account for representing endpoints at a large physical start time while
    # keeping the accepted error far below one DNS sample interval.
    time_tolerance = min(
        64.0 * np.finfo(np.float64).eps * time_scale,
        1.0e-6 * sample_dt,
    )
    if abs((end - start) - duration) > time_tolerance:
        raise ValueError("effective window interval does not match window_duration")
    expected = start + sample_dt * np.arange(1, times.size + 1, dtype=np.float64)
    if not np.allclose(times, expected, rtol=0.0, atol=time_tolerance):
        raise ValueError(
            "sample_times must use fixed-dt right endpoints spanning the full window"
        )
    if isinstance(outer_design_id, (bool, np.bool_)) or not isinstance(
        outer_design_id, (str, int, np.integer)
    ) or str(outer_design_id) == "":
        raise ValueError("outer_design_id must be a non-empty string or integer")

    center = start + 0.5 * (end - start)
    normalized_design_id = (
        int(outer_design_id)
        if isinstance(outer_design_id, np.integer)
        else outer_design_id
    )
    return {
        "window_index": int(window_index),
        "sample_count": int(times.size),
        "window_start": start,
        "window_end": end,
        "window_center": center,
        "window_duration": duration,
        "effective_duration": end - start,
        "physical_start_time": start,
        "physical_end_time": end,
        "physical_center_time": center,
        "relative_start_time": start - origin,
        "relative_end_time": end - origin,
        "relative_center_time": center - origin,
        "time_origin": origin,
        "sample_times": times.tolist(),
        "sample_convention": sample_convention,
        "outer_design_id": normalized_design_id,
    }


def require_filtered_comparison_centres(centres: list[float] | np.ndarray) -> np.ndarray:
    """Require at least two valid filter centres for trajectory comparison.

    A lone window is useful for POD/closure diagnostics, but cannot support a
    centre-to-centre filtered-reference trajectory comparison.
    """
    values = np.asarray(centres, dtype=np.float64)
    if values.ndim != 1 or not np.all(np.isfinite(values)):
        raise ValueError("filtered comparison centres must be a finite 1D sequence")
    if values.size < 2:
        raise ValueError(
            "filtered reference trajectory comparison requires at least two window centres"
        )
    if np.any(np.diff(values) <= 0.0):
        raise ValueError("filtered comparison centres must be strictly increasing")
    return values


def unpack_window_statistics(
    statistics: list[np.ndarray], include_scalar: bool
) -> tuple[list[np.ndarray], np.ndarray, np.ndarray | None,
           np.ndarray | None, np.ndarray]:
    """Decode means and central moments from the Neko stream record.

    Wire order: means, (uu,vv,ww,uv,uw,vw), scalar fluxes (if enabled), then
    scalar variance (if enabled). The production accumulator emits population
    central moments from its centered online recurrence.
    """
    n_base = 4 if include_scalar else 3
    expected = n_base + 6 + (4 if include_scalar else 0)
    if len(statistics) != expected:
        raise ValueError(
            f"expected {expected} window-statistics fields, got {len(statistics)}"
        )
    means = statistics[:n_base]
    raw_reynolds = statistics[n_base:n_base + 6]
    reynolds = np.zeros((3, 3) + means[0].shape, dtype=means[0].dtype)
    reynolds[0, 0], reynolds[1, 1], reynolds[2, 2] = raw_reynolds[:3]
    reynolds[0, 1] = reynolds[1, 0] = raw_reynolds[3]
    reynolds[0, 2] = reynolds[2, 0] = raw_reynolds[4]
    reynolds[1, 2] = reynolds[2, 1] = raw_reynolds[5]
    if include_scalar:
        scalar_flux = np.asarray(statistics[n_base + 6:n_base + 9])
        scalar_variance = statistics[n_base + 9]
    else:
        scalar_flux = None
        scalar_variance = None
    tke = 0.5 * (reynolds[0, 0] + reynolds[1, 1] + reynolds[2, 2])
    return means, reynolds, scalar_flux, scalar_variance, tke
