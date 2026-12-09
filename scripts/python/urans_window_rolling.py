"""One-window rolling support for piecewise-linear URANS mean snapshots."""

import numpy as np

try:
    from window_statistics import piecewise_linear_nodal_means
except ModuleNotFoundError:  # imported as scripts.python.* from the repo root
    from .window_statistics import piecewise_linear_nodal_means


class PiecewiseWindowRoller:
    """Keep one statistics window while completing adjacent temporal knots."""

    def __init__(self, initial_value: np.ndarray, initial_time: float = 0.0):
        value = np.asarray(initial_value, dtype=np.float64)
        if value.ndim < 1 or not np.all(np.isfinite(value)):
            raise ValueError("initial_value must be a finite field stack")
        if not np.isfinite(initial_time):
            raise ValueError("initial_time must be finite")
        self.initial_value = value.copy()
        self.initial_time = float(initial_time)
        self.pending: dict | None = None
        self.initial_emitted = False

    def initial_snapshot(self) -> tuple[np.ndarray, float]:
        if self.initial_emitted:
            raise RuntimeError("initial temporal knot was already emitted")
        self.initial_emitted = True
        return self.initial_value.copy(), self.initial_time

    def push(self, record: dict) -> dict | None:
        if not self.initial_emitted:
            raise RuntimeError("initial temporal knot must be emitted before windows")
        required = (
            "mean", "alpha_cross", "mean_alpha", "variance_alpha", "weight",
            "start_time", "end_time",
        )
        if any(name not in record for name in required):
            raise ValueError("piecewise window record is missing temporal fields")
        current = dict(record)
        mean = np.asarray(current["mean"], dtype=np.float64)
        cross = np.asarray(current["alpha_cross"], dtype=np.float64)
        mean_alpha = float(current["mean_alpha"])
        variance_alpha = float(current["variance_alpha"])
        weight = float(current["weight"])
        if not np.all(np.isfinite([current["start_time"], current["end_time"]])) or \
                float(current["end_time"]) <= float(current["start_time"]):
            raise ValueError("window timestamps must define a finite positive interval")
        if mean.shape != self.initial_value.shape or cross.shape != mean.shape:
            raise ValueError("window fields must match the initial field stack")
        if (not np.all(np.isfinite(mean)) or not np.all(np.isfinite(cross)) or
                not np.isfinite(mean_alpha) or not 0.0 < mean_alpha <= 1.0 or
                not np.isfinite(variance_alpha) or variance_alpha < 0.0 or
                not np.isfinite(weight) or weight <= 0.0):
            raise ValueError("piecewise window moments or weights are invalid")
        if self.pending is None:
            time_scale = max(1.0, abs(self.initial_time), abs(float(current["start_time"])))
            time_tol = 64.0 * np.finfo(np.float64).eps * time_scale
            if abs(float(current["start_time"]) - self.initial_time) > time_tol:
                raise ValueError("first statistics window must start at the initial knot")
        else:
            previous_end = float(self.pending["end_time"])
            time_scale = max(1.0, abs(previous_end), abs(float(current["start_time"])))
            time_tol = 64.0 * np.finfo(np.float64).eps * time_scale
            if abs(float(current["start_time"]) - previous_end) > time_tol:
                raise ValueError("statistics windows must be contiguous in time")
        current["alpha_weighted_mean"] = mean_alpha * mean + cross
        if self.pending is None:
            current["left_knot"] = self.initial_value.copy()
            self.pending = current
            return None

        previous = self.pending
        knots = piecewise_linear_nodal_means(
            np.stack((previous["mean"], mean)),
            np.stack((previous["alpha_weighted_mean"],
                      current["alpha_weighted_mean"])),
            [previous["mean_alpha"], mean_alpha],
            [previous["weight"], weight],
            initial_value=previous["left_knot"],
        )
        shared = knots[1]
        current["left_knot"] = shared
        self.pending = current
        return {
            "knot": shared,
            "time": float(current["start_time"]),
            "completed": (previous, previous["left_knot"], shared),
        }

    def finish(self) -> dict | None:
        if self.pending is None:
            return None
        last = self.pending
        alpha_mean = float(last["mean_alpha"])
        if alpha_mean <= 0.0:
            raise ValueError("final temporal node has zero accumulated hat weight")
        final = last["alpha_weighted_mean"] / alpha_mean
        self.pending = None
        return {
            "knot": final,
            "time": float(last["end_time"]),
            "completed": (last, last["left_knot"], final),
        }
