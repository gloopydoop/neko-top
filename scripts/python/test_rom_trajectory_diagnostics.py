#!/usr/bin/env python3
"""Manufactured contracts for compact POD-to-ROM trajectory projection."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from mpi4py import MPI

from pod_state_recover_tools import (
    adjoint_elapsed_to_forward_time,
    export_rom_trajectory_diagnostics,
    project_pod_coefficients_from_gram,
    trajectory_dynamical_error,
)
from rom_config_tools import resolve_rom_config


class TrajectoryProjectionTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(20261215)
        self.metric = np.diag([1.0, 2.0, 0.7, 3.0])
        self.rom_basis = rng.normal(size=(4, 3))
        self.pod_basis = rng.normal(size=(4, 2))
        self.coefficients = rng.normal(size=(7, 2))
        self.gram = self.rom_basis.T @ self.metric @ self.rom_basis
        self.overlap = self.rom_basis.T @ self.metric @ self.pod_basis
        self.pod_gram = self.pod_basis.T @ self.metric @ self.pod_basis

    def test_projection_and_representation_error_match_direct_fields(self):
        lift_delta = np.array([0.3, -0.1, 0.2, 0.4])
        offset = self.rom_basis.T @ self.metric @ lift_delta
        pod_offset = self.pod_basis.T @ self.metric @ lift_delta
        lift_norm2 = float(lift_delta @ self.metric @ lift_delta)
        coordinates, representation = project_pod_coefficients_from_gram(
            self.gram, self.overlap, self.pod_gram, self.coefficients,
            rom_lift_offset=offset, pod_lift_overlap=pod_offset,
            lift_difference_norm2=lift_norm2,
        )
        for index, coeff in enumerate(self.coefficients):
            state = self.pod_basis @ coeff + lift_delta
            direct = np.linalg.solve(self.gram,
                                     self.rom_basis.T @ self.metric @ state)
            residual = state - self.rom_basis @ direct
            self.assertTrue(np.allclose(coordinates[index], direct, rtol=2e-13, atol=2e-13))
            self.assertTrue(np.allclose(
                self.rom_basis.T @ self.metric @ residual, 0.0,
                rtol=0.0, atol=2e-13,
            ))
            self.assertAlmostEqual(
                representation[index],
                float(np.sqrt(residual @ self.metric @ residual)),
                places=12,
            )

    def test_representation_and_dynamical_errors_decompose_total_error(self):
        projected, representation = project_pod_coefficients_from_gram(
            self.gram, self.overlap, self.pod_gram, self.coefficients
        )
        integrated = np.random.default_rng(42).normal(size=projected.shape)
        delta_coordinates = projected - integrated
        dynamical2 = np.einsum(
            "ti,ij,tj->t", delta_coordinates, self.gram, delta_coordinates
        )
        total2 = np.empty(projected.shape[0])
        for index, coeff in enumerate(self.coefficients):
            field_delta = self.pod_basis @ coeff - self.rom_basis @ integrated[index]
            total2[index] = field_delta @ self.metric @ field_delta
        self.assertTrue(np.allclose(
            total2, representation**2 + dynamical2, rtol=2e-13, atol=2e-13
        ))

    def test_pod_sign_permutation_and_rotation_do_not_change_projection(self):
        baseline, baseline_error = project_pod_coefficients_from_gram(
            self.gram, self.overlap, self.pod_gram, self.coefficients
        )
        transform = np.array([[0.0, -1.0], [1.0, 0.0]])
        changed_modes = self.pod_basis @ transform
        changed_coeff = self.coefficients @ transform
        changed_overlap = self.rom_basis.T @ self.metric @ changed_modes
        changed_gram = changed_modes.T @ self.metric @ changed_modes
        projected, error = project_pod_coefficients_from_gram(
            self.gram, changed_overlap, changed_gram, changed_coeff
        )
        self.assertTrue(np.allclose(projected, baseline, rtol=2e-13, atol=2e-13))
        self.assertTrue(np.allclose(error, baseline_error, rtol=2e-13, atol=2e-13))

    def test_composed_truncated_projection_is_not_the_exact_overlap(self):
        recycled = np.array([[1.0], [0.0], [0.0]])
        active = np.array([[1.0], [1.0], [0.0]])
        original = np.array([[0.0], [1.0], [0.0]])
        exact = active.T @ original
        composed = (active.T @ recycled) @ np.linalg.solve(
            recycled.T @ recycled, recycled.T @ original
        )
        self.assertEqual(float(exact[0, 0]), 1.0)
        self.assertEqual(float(composed[0, 0]), 0.0)

    def test_adjoint_clock_maps_to_forward_time_without_reordering_values(self):
        elapsed = np.array([0.0, 0.25, 0.75, 1.0])
        forward = adjoint_elapsed_to_forward_time(elapsed, 1.0)
        self.assertTrue(np.allclose(forward, [1.0, 0.75, 0.25, 0.0]))
        values = np.array([10.0, 20.0, 30.0, 40.0])
        order = np.argsort(forward)
        self.assertTrue(np.array_equal(values[order], [40.0, 30.0, 20.0, 10.0]))

    def test_dynamical_error_uses_the_physical_gram(self):
        times = np.array([0.0, 0.5, 1.0])
        reference = np.array([[1.0, -0.5], [0.2, 0.7], [-0.3, 0.8]])
        integrated_times = np.array([0.0, 1.0])
        integrated = np.array([[0.0, 0.0], [0.0, 0.0]])
        error = trajectory_dynamical_error(
            times, reference, integrated_times, integrated, self.gram[:2, :2]
        )
        expected = np.sqrt(np.einsum(
            "ti,ij,tj->t", reference, self.gram[:2, :2], reference
        ))
        self.assertTrue(np.allclose(error, expected))


class TrajectoryConfigTests(unittest.TestCase):
    def test_adjoint_forward_state_rank_is_validated(self):
        resolved = resolve_rom_config({
            "adjoint": {"forward_state_modes": 3},
        })
        self.assertEqual(resolved["sections"]["adjoint"]["forward_state_modes"], 3)
        for invalid in (True, -1, 1.5):
            with self.subTest(invalid=invalid), self.assertRaisesRegex(
                ValueError, "adjoint.forward_state_modes"
            ):
                resolve_rom_config({"adjoint": {"forward_state_modes": invalid}})

    def test_diagnostics_require_existing_active_basis_export(self):
        with self.assertRaisesRegex(ValueError, "reduced_system.enabled"):
            resolve_rom_config({
                "output": {"trajectory_diagnostics": {"enabled": True}}
            })
        resolved = resolve_rom_config({
            "output": {
                "reduced_system": {"enabled": True},
                "trajectory_diagnostics": {"enabled": True},
            }
        })
        self.assertTrue(resolved["trajectory_diagnostics_enabled"])


class TrajectoryExportTests(unittest.TestCase):
    def test_exact_rank_local_export_and_adjoint_mapping(self):
        with tempfile.TemporaryDirectory() as temporary:
            outer = Path(temporary)
            system = outer / "reduced_system"
            system.mkdir()
            system_metadata = {
                "projection_shard_schema": "neko_element_local_gll_v1",
                "projection_shards": {
                    "nx": 1, "ny": 1, "nz": 1, "n_fields": 3,
                    "field_order": ["u", "v", "w"], "neko_shard_count": 1,
                },
                "trial_basis_rank": 1, "test_basis_rank": 1,
                "active_trial_mass_rank": 1, "active_test_mass_rank": 1,
                "basis_forward": "forward", "basis_adjoint": "adjoint",
                "basis_transform": "none", "basis_value_revision": 4,
                "scalar_metric_weight": 1.0,
            }
            (system / "metadata.json").write_text(json.dumps(system_metadata))
            with (system / "family_indices.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["family", "family_index", "dictionary_index"])
                writer.writerow(["forward", 1, 1])
                writer.writerow(["adjoint", 1, 2])
            with (system / "elements_rank000000.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["local_element_index", "global_element_id"])
                writer.writerow([1, 1])
            basis = np.zeros((1, 1, 1, 1, 3, 1), dtype=np.float64)
            basis[0, 0, 0, 0, 0, 0] = 1.0
            for kind in ("trial", "test"):
                basis.ravel(order="F").tofile(
                    system / f"{kind}_basis_rank000000.bin"
                )
            np.ones((1, 1, 1, 1)).ravel(order="F").tofile(
                system / "weights_rank000000.bin"
            )
            rom_metadata = {
                "trajectory_diagnostics_enabled": True,
                "fom_reference_runtime": 2.0,
                "adjoint_reference_scale": 0.5,
                "adjoint_output_space": "trial",
                "adjoint_snapshot_normalization_restored": True,
                "outer_iteration": 3,
            }
            (outer / "rom_metadata.json").write_text(json.dumps(rom_metadata))
            for family in ("forward", "adjoint"):
                modes = np.zeros((3, 1), dtype=np.float64)
                modes[0, 0] = 1.0
                np.savez(
                    outer / f"{family}_pod_reference_rank000.npz",
                    modes=modes, mode_count=np.asarray(1), n_fields=np.asarray(3),
                    python_rank=np.asarray(0), python_mpi_ranks=np.asarray(1),
                    python_local_spatial_rows=np.asarray(1),
                )
                with (outer / f"{family}_pod_coefficients.csv").open("w") as handle:
                    handle.write("time,c1\n0,1\n2,2\n")
                with (outer / f"{family}_coefficients_inner_000.csv").open("w") as handle:
                    handle.write("step,time,c1\n0,0,0\n1,2,0\n")

            result = export_rom_trajectory_diagnostics(str(outer), MPI.COMM_SELF)
            self.assertEqual(result["status"], "available")
            forward = np.genfromtxt(
                outer / "forward_pod_in_rom_basis.csv", delimiter=",", skip_header=1
            )
            adjoint = np.genfromtxt(
                outer / "adjoint_pod_in_rom_basis.csv", delimiter=",", skip_header=1
            )
            self.assertTrue(np.allclose(forward[:, 2], [1.0, 2.0]))
            self.assertTrue(np.allclose(adjoint[:, 1], [0.0, 2.0]))
            self.assertTrue(np.allclose(adjoint[:, 2], [1.0, 0.5]))
            exported = json.loads(
                (outer / "trajectory_diagnostics_metadata.json").read_text()
            )
            self.assertEqual(exported["active_basis_revision"], 4)
            self.assertEqual(exported["reference_status"]["adjoint"], "exact")


if __name__ == "__main__":
    unittest.main()
