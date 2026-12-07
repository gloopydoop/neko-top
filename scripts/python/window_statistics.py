"""Pure NumPy decoding for fixed-window Neko statistics records."""

import numpy as np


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
