#!/usr/bin/env python3
"""Independent NumPy oracle for the manufactured time-varying ROM diagnostic."""

from __future__ import annotations

import subprocess
import sys

import numpy as np


N = 5
DT = 0.07
DT_ALT = 0.11
CHI = 0.23
START = 0.31
MASS = np.array([[1.4, 0.15], [0.15, 1.1]])
LINEAR = np.array([[0.08, 0.03], [-0.04, 0.06]])
IMPLICIT_0 = np.array([[-0.24, 0.015], [0.025, -0.18]])
IMPLICIT_DIRECTION = np.array([[-0.07, -0.01], [0.02, 0.04]])
CONSTANT_0 = np.array([0.18, -0.13])
CONSTANT_DIRECTION = np.array([0.09, -0.06])
QUADRATIC = np.array(
    [
        [[0.010, 0.004], [0.004, -0.006]],
        [[-0.005, 0.003], [0.003, 0.008]],
    ]
)
KNOT_TIMES = np.array([0.42, 0.52, 0.60])
KNOT_K = np.array(
    [
        [[0.45, 0.04], [0.04, 0.25]],
        [[0.50, 0.06], [0.06, 0.32]],
        [[0.55, 0.03], [0.03, 0.34]],
    ]
)
KNOT_LIFT = np.array([[0.12, -0.07], [0.04, 0.09], [-0.05, 0.08]])
INITIAL = np.array([0.17, -0.11])
Q0 = np.array([[0.9, 0.12], [0.12, 0.65]])


def closure_at(time_rel: float) -> tuple[np.ndarray, np.ndarray]:
    if time_rel <= KNOT_TIMES[0]:
        return KNOT_K[0], KNOT_LIFT[0]
    if time_rel >= KNOT_TIMES[-1]:
        return KNOT_K[-1], KNOT_LIFT[-1]
    upper = int(np.searchsorted(KNOT_TIMES, time_rel, side="left"))
    lower = upper - 1
    alpha = (time_rel - KNOT_TIMES[lower]) / (KNOT_TIMES[upper] - KNOT_TIMES[lower])
    return (
        (1 - alpha) * KNOT_K[lower] + alpha * KNOT_K[upper],
        (1 - alpha) * KNOT_LIFT[lower] + alpha * KNOT_LIFT[upper],
    )


def objective_matrix(index: int) -> np.ndarray:
    return (1 + 0.08 * (index - 1)) * Q0


def explicit_rhs(state: np.ndarray, parameter: float) -> np.ndarray:
    return (
        CONSTANT_0
        + parameter * CONSTANT_DIRECTION
        + LINEAR @ state
        + np.array([state @ q @ state for q in QUADRATIC])
    )


def residual_jacobian(state: np.ndarray) -> np.ndarray:
    jacobian = LINEAR.copy()
    for row in range(2):
        jacobian[row] += (QUADRATIC[row] + QUADRATIC[row].T) @ state
    return jacobian


def forward(
    parameter: float, dt: float = DT, initial: np.ndarray = INITIAL
) -> np.ndarray:
    states = np.empty((N + 1, 2))
    states[0] = initial
    implicit = IMPLICIT_0 + parameter * IMPLICIT_DIRECTION
    for step in range(1, N + 1):
        closure, lift = closure_at(START + step * dt)
        operator = MASS - dt * implicit + dt * closure
        rhs = MASS @ states[step - 1] + dt * (
            explicit_rhs(states[step - 1], parameter) - lift
        )
        states[step] = np.linalg.solve(operator, rhs)
    return states


def objective(states: np.ndarray) -> float:
    total = sum(
        0.5 * DT * states[k] @ objective_matrix(k + 1) @ states[k]
        for k in range(N)
    )
    return float(total + 0.5 * DT * states[N] @ objective_matrix(N + 1) @ states[N])


def adjoint(states: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    p = DT * objective_matrix(N + 1) @ states[N]
    lambdas = np.empty((N, 2))
    history = np.empty((N + 1, 2))
    history[N] = p
    predicted = 0.0
    implicit = IMPLICIT_0 + CHI * IMPLICIT_DIRECTION
    for step in range(N, 0, -1):
        closure, _ = closure_at(START + step * DT)
        operator = MASS - DT * implicit + DT * closure
        lam = np.linalg.solve(operator.T, p)
        lambdas[step - 1] = lam
        predicted += DT * lam @ (IMPLICIT_DIRECTION @ states[step] + CONSTANT_DIRECTION)
        p = (
            MASS.T @ lam
            + DT * residual_jacobian(states[step - 1]).T @ lam
            + DT * objective_matrix(step) @ states[step - 1]
        )
        history[step - 1] = p
    return lambdas, history, float(predicted)


def parse_fortran_output(
    output: str,
) -> tuple[dict[str, float], np.ndarray, np.ndarray, np.ndarray]:
    scalars: dict[str, float] = {}
    states = np.empty((N + 1, 2))
    lambdas = np.empty((N, 2))
    adjoints = np.empty((N + 1, 2))
    alternate_states = np.empty((N + 1, 2))
    for line in output.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] in {"OBJECTIVE", "PREDICTED_GRADIENT"}:
            scalars[fields[0]] = float(fields[1])
        elif fields[0] == "STATE":
            states[int(fields[1]) - 1] = [float(fields[2]), float(fields[3])]
        elif fields[0] == "LAMBDA":
            lambdas[int(fields[1]) - 1] = [float(fields[2]), float(fields[3])]
        elif fields[0] == "ADJOINT":
            adjoints[int(fields[1]) - 1] = [float(fields[2]), float(fields[3])]
        elif fields[0] == "ALT_STATE":
            alternate_states[int(fields[1]) - 1] = [float(fields[2]), float(fields[3])]
        elif fields[0] == "FD_CHECK":
            scalars["FD"], scalars["FD_PREDICTED"], scalars["FD_ERROR"] = map(float, fields[1:])
        elif fields[0] == "STATE_DOT_CHECK":
            scalars["STATE_FD"], scalars["STATE_PAIRING"], scalars["STATE_PAIRING_ERROR"] = map(
                float, fields[1:]
            )
        elif fields[0] == "ZERO_CLOSURE_MAX_ERROR":
            scalars[fields[0]] = float(fields[1])
    return scalars, states, lambdas, adjoints, alternate_states


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {sys.argv[0]} <ROM diagnostic executable>")
    result = subprocess.run([sys.argv[1]], check=True, text=True, capture_output=True)
    (scalars, fortran_states, fortran_lambdas, fortran_adjoints,
     fortran_alternate_states) = parse_fortran_output(result.stdout)
    np.testing.assert_array_equal(closure_at(KNOT_TIMES[1])[0], KNOT_K[1])
    np.testing.assert_array_equal(closure_at(KNOT_TIMES[1])[1], KNOT_LIFT[1])
    np.testing.assert_array_equal(closure_at(KNOT_TIMES[0] - 1e-4)[0], KNOT_K[0])
    np.testing.assert_array_equal(closure_at(KNOT_TIMES[-1] + 1e-4)[1], KNOT_LIFT[-1])
    expected_states = forward(CHI)
    expected_alternate_states = forward(CHI, DT_ALT)
    expected_lambdas, expected_adjoints, predicted = adjoint(expected_states)
    expected_objective = objective(expected_states)
    fd_h = 2.0e-5
    fd = (objective(forward(CHI + fd_h)) - objective(forward(CHI - fd_h))) / (2 * fd_h)

    np.testing.assert_allclose(fortran_states, expected_states, rtol=2e-12, atol=2e-14)
    np.testing.assert_allclose(fortran_lambdas, expected_lambdas, rtol=2e-12, atol=2e-14)
    np.testing.assert_allclose(fortran_adjoints, expected_adjoints, rtol=2e-12, atol=2e-14)
    np.testing.assert_allclose(
        fortran_alternate_states, expected_alternate_states, rtol=2e-12, atol=2e-14
    )
    np.testing.assert_allclose(scalars["OBJECTIVE"], expected_objective, rtol=2e-12, atol=2e-14)
    np.testing.assert_allclose(scalars["PREDICTED_GRADIENT"], predicted, rtol=2e-11, atol=2e-14)
    np.testing.assert_allclose(scalars["FD"], fd, rtol=2e-8, atol=2e-13)
    if scalars["FD_ERROR"] > 2e-8:
        raise AssertionError(f"Fortran relative gradient error is too large: {scalars['FD_ERROR']}")
    direction = np.array([0.37, -0.29])
    state_fd = (
        objective(forward(CHI, initial=INITIAL + 1e-6 * direction))
        - objective(forward(CHI, initial=INITIAL - 1e-6 * direction))
    ) / 2e-6
    state_pairing = expected_adjoints[0] @ direction
    np.testing.assert_allclose(scalars["STATE_FD"], state_fd, rtol=2e-8, atol=2e-13)
    np.testing.assert_allclose(scalars["STATE_PAIRING"], state_pairing, rtol=2e-11, atol=2e-14)
    if scalars["STATE_PAIRING_ERROR"] > 2e-8:
        raise AssertionError("Fortran full-map transpose dot-product test failed")
    if scalars.get("ZERO_CLOSURE_MAX_ERROR", 1.0) > 2e-14:
        raise AssertionError("zero-closure legacy equivalence check failed")

    # Check the transpose dot-product identity at every actual time-varying H_s.
    x = np.array([0.37, -0.29])
    y = np.array([-0.18, 0.41])
    for step in range(1, N + 1):
        closure, _ = closure_at(START + step * DT)
        operator = MASS - DT * (IMPLICIT_0 + CHI * IMPLICIT_DIRECTION) + DT * closure
        lhs = np.linalg.solve(operator, x) @ y
        rhs = x @ np.linalg.solve(operator.T, y)
        np.testing.assert_allclose(lhs, rhs, rtol=2e-14, atol=2e-15)

    # Check the independent Taylor remainder has a second-order range.
    remainders = []
    base = objective(expected_states)
    for h in (2e-3, 1e-3, 5e-4, 2.5e-4):
        remainders.append(abs(objective(forward(CHI + h)) - base - h * predicted))
    ratios = np.array(remainders[:-1]) / np.array(remainders[1:])
    if np.any((ratios < 3.5) | (ratios > 4.5)):
        raise AssertionError(f"Taylor remainder ratios are not second order: {ratios}")
    print(
        "Independent NumPy BDF1 closure oracle passed: "
        f"state_max_abs={np.max(np.abs(fortran_states-expected_states)):.3e}, "
        f"lambda_max_abs={np.max(np.abs(fortran_lambdas-expected_lambdas)):.3e}, "
        f"adjoint_max_abs={np.max(np.abs(fortran_adjoints-expected_adjoints)):.3e}, "
        f"directional_gradient={predicted:.16e}, fd={fd:.16e}, "
        f"relative_gradient_error={abs(fd-predicted)/abs(fd):.3e}, "
        f"state_dot_relative_error={scalars['STATE_PAIRING_ERROR']:.3e}, "
        f"Taylor_ratios={ratios}"
    )


if __name__ == "__main__":
    main()
