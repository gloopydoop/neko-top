#!/usr/bin/env python3

import os
from typing import Optional

import numpy as np
from mpi4py import MPI


# Control protocol:
# - mode describes the coarse solver stage, while phase describes the
#   synchronization point inside that stage.
# - MODE_IDLE + PHASE_INIT is a one-off startup tick used to prove that the
#   control channel is alive. The Python driver may ignore it.
# - MODE_FORWARD + PHASE_FWD_INITIAL marks the post-initialization, pre-step
#   state and is followed by its fields when piecewise-linear means are active.
# - MODE_FORWARD + PHASE_FWD_RUNNING means Neko is in the forward solve and is
#   currently streaming snapshots to Python.
# - MODE_FORWARD + PHASE_FWD_DONE means the forward window is complete. Neko is
#   now blocked at the forward-to-adjoint boundary while Python finalizes the
#   POD basis, writes outputs, and prepares the adjoint data.
# - MODE_ADJOINT + PHASE_ADJ_RUNNING is Python's reply that POD modes and time
#   coefficients are ready, so Neko may enter adjoint restore/reconstruction.
# - MODE_ADJOINT + PHASE_ADJ_DONE means the adjoint window is complete and the
#   Python side should discard the old POD state and wait for a new forward
#   window.
# - MODE_STOP is a terminal shutdown message. The current implementation pairs
#   it with PHASE_ADJ_DONE as a placeholder phase, but the phase is not
#   semantically important once MODE_STOP is seen.
MODE_IDLE = 0
MODE_FORWARD = 1
MODE_ADJOINT = 2
MODE_STOP = 9

PHASE_INIT = 0
PHASE_FWD_INITIAL = 12
PHASE_FWD_RUNNING = 10
PHASE_FWD_DONE = 11
PHASE_ADJ_RUNNING = 20
PHASE_ADJ_DONE = 21
PHASE_ADJ_SNAPSHOT = 22

CTRL_TAG_STATE_INT = 4101
CTRL_TAG_STATE_REAL = 4102
CTRL_TAG_CMD = 4103
CTRL_TAG_BASIS_HEADER = 4104
CTRL_TAG_URANS_HEADER = 4105
CTRL_TAG_URANS_TIMES = 4106
CTRL_TAG_URANS_ACK = 4107


def get_comm_color() -> Optional[int]:
    value = os.getenv("NEKO_COMM_ID")
    if value is None:
        return None
    try:
        return int(value)
    except ValueError as exc:
        raise ValueError("Invalid NEKO_COMM_ID") from exc


def get_peer_root() -> int:
    value = os.getenv("NEKO_CTRL_PEER_ROOT")
    if value is None:
        raise ValueError("NEKO_CTRL_PEER_ROOT must be set for POD control.")
    try:
        peer_root = int(value)
    except ValueError as exc:
        raise ValueError("Invalid NEKO_CTRL_PEER_ROOT") from exc
    if peer_root < 0:
        raise ValueError("NEKO_CTRL_PEER_ROOT must be non-negative.")
    return peer_root


def make_local_comm(world: MPI.Comm) -> MPI.Comm:
    comm_color = get_comm_color()
    if comm_color is None:
        return world.Dup()
    return world.Split(comm_color, world.Get_rank())


class CtrlClient:
    def __init__(
        self,
        world: MPI.Comm,
        peer_root: int,
        debug: bool,
    ):
        self.debug = debug
        self.world = world
        self.peer_root = peer_root

    def read_state(
        self,
    ) -> tuple[Optional[int], Optional[int], Optional[int], Optional[float]]:
        state_i = np.zeros(3, dtype=np.int32)
        state_t = np.zeros(1, dtype=np.float64)

        self.world.Recv(
            [state_i, MPI.INT],
            source=self.peer_root,
            tag=CTRL_TAG_STATE_INT,
        )
        self.world.Recv(
            [state_t, MPI.DOUBLE],
            source=self.peer_root,
            tag=CTRL_TAG_STATE_REAL,
        )

        result = (
            int(state_i[0]),
            int(state_i[1]),
            int(state_i[2]),
            float(state_t[0]),
        )
        if self.debug:
            print(
                "recv_state mode="
                f"{result[0]} phase={result[1]} "
                f"step={result[2]} t={result[3]}",
                flush=True,
            )
        return result

    def send_cmd(self, mode_cmd: int, phase_cmd: int) -> None:
        if self.debug:
            print(
                f"send_cmd mode={mode_cmd} phase={phase_cmd}",
                flush=True,
            )
        cmd = np.asarray([mode_cmd, phase_cmd], dtype=np.int32)
        self.world.Send(
            [cmd, MPI.INT],
            dest=self.peer_root,
            tag=CTRL_TAG_CMD,
        )

    def send_basis_header(self, n_modes: int, n_fields: int) -> None:
        """Tell Neko how many ADIOS2 basis steps follow this header."""
        header = np.asarray([n_modes, n_fields], dtype=np.int32)
        if self.debug:
            print(
                f"send_basis_header modes={n_modes} fields={n_fields}",
                flush=True,
            )
        self.world.Send(
            [header, MPI.INT],
            dest=self.peer_root,
            tag=CTRL_TAG_BASIS_HEADER,
        )

    def send_urans_header(self, header: np.ndarray) -> None:
        """Send the versioned direct-knot closure header to Neko."""
        values = np.asarray(header, dtype=np.int32)
        if values.shape != (13,):
            raise ValueError("URANS closure header must contain 13 int32 values")
        self.world.Send(
            [values, MPI.INT], dest=self.peer_root, tag=CTRL_TAG_URANS_HEADER
        )

    def receive_urans_ack(self, expected_stage: int) -> int:
        """Receive and validate a Neko header/times acknowledgement."""
        ack = np.zeros(2, dtype=np.int32)
        self.world.Recv(
            [ack, MPI.INT], source=self.peer_root, tag=CTRL_TAG_URANS_ACK
        )
        if int(ack[0]) != int(expected_stage):
            raise RuntimeError(
                f"URANS closure ACK stage {int(ack[0])} != {expected_stage}"
            )
        return int(ack[1])

    def send_urans_times(self, times: np.ndarray) -> None:
        """Send relative knot centres as MPI REAL8 after header ACK success."""
        values = np.ascontiguousarray(times, dtype=np.float64)
        if values.ndim != 1 or values.size < 1:
            raise ValueError("URANS closure times must be a nonempty vector")
        self.world.Send(
            [values, MPI.DOUBLE], dest=self.peer_root, tag=CTRL_TAG_URANS_TIMES
        )

    def close(self) -> None:
        return
