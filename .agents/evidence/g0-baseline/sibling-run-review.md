# Read-only review of the 9 Dec 2026 sibling ROM run

## Recommendation

**PASS as a qualified, frozen historical CUDA artifact for this exact E:E
configuration; UNVERIFIED as an exact-source or CPU G0 reference.** No known
committed source change from `c9915d2708a704e3a48430923a6e7566508737c7` to the
requested `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` changes numerical behavior
for this run's settings. However, the artifact says `c9915d...-dirty`, and the
uncommitted source tree at run time cannot be reconstructed from that label.
Keep it as supplemental frozen output, not proof of exact source reproducibility
or as a CPU-vs-CPU regression oracle. No sibling files were changed and the
15,000-step run was not repeated.

## Artifact, case, and completion

Artifact (read-only):

`/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top-pod-restack/examples/rom_campaign/production_20261209-171402_Ju6NHV/01_r4_none_i1_p1_f0`

- `campaign_status.txt`: `PASS`; `ROM_closure.log` reports Neko 1.99.9, one
  Neko MPI rank, double precision, CUDA on GeForce RTX 3060, 1,029 elements.
  `launcher.log` records 7 Python recovery ranks and one Neko rank. The run
  finished with the four configured optimization outer iterations.
- Case: SHA-256
  `34660d16972d1ba98f8f8363a7594398f3454d0843fdad8bfc90998c6887d055`.
  It is E:E (`enriched`,`enriched`), forward/adjoin family ranks 4+4, active
  rank 8, `basis_transform=none`, no basis differentiation, BDF1, solenoidal
  Galerkin pressure treatment, scalar coupled with metric weight 1, GL
  convection (`case.numerics.dealias=true`, 9 GL points per direction),
  `dt=0.001`, `[0,15]`, 15,000 steps, history outer count 1. Memory and spatial
  closures are disabled. `state_recovery.forward_stream.clip_scalar` is
  absent. The objective/design configuration includes scalar mixing,
  viscous dissipation, Brinkman dissipation, PDE filter and RAMP mapping.
- Basis metadata `outer_003/basis_metadata.json` records
  `source_revision=c9915d2708a704e3a48430923a6e7566508737c7-dirty`, E:E,
  no transform, rank 4 per family, and one included history iteration.
- Metadata reports 889,056 local GLL field rows per full basis (field-major
  `[u,v,w,scalar]`), GLL order 6 and float64. Each of the 7 Python history
  shards contains `modes (127008,4)` float64, 31,752 local spatial rows,
  4 fields, rank 4, scalar metric 1. Forward reference shards each have
  `(127008,4)` modes and 188 times spanning 0–14.96; adjoint shards have the
  same mode shape and 187 times spanning 0.08–14.96. Values checked in the
  inspected rank-000 shards are finite.
- Reduced-system exports are present, including reference trajectory, `H`,
  `Q`, trial/test basis, and forward/adjoint coefficient histories. The
  exported active trial and test basis binary hashes are identical, as
  expected for this E:E case.
- The run is not an independent full-order validation of every ROM candidate:
  `validate_full_order=false`; `rom_validation.csv` has
  `validation_checked=F` on all four rows. It is useful for exact-config
  output/reference comparisons, but its `PASS` campaign flag does not certify
  ROM-vs-FOM accuracy or derivative correctness.

## Exact source-difference assessment

Command inspected: `git diff c9915d2708a704e3a48430923a6e7566508737c7
ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. There are 25 changed paths:
21 newly added example/driver/data paths and four existing production source
files. The added example and driver files are outside this run's selected
`ROM_closure.case` execution path. The relevant existing source changes are:

| File/change | Effect for this case |
|---|---|
| `rom_config.f90`: add `memory_closure_use_history`, default true; relax tau validation only for no-history fits | `memory_closure.enabled=false`; closure validation/fitting path is not entered. No effect. |
| `rom_problem.f90`: propagate `use_history`, conditionally add the memory state, fit different feature columns, and write closure metadata | Memory closure is disabled. Neither state nor fit/export path is used. New spatial/memory fit logs are also unreachable. No effect. |
| `rom_lift.f90`: optional `clip_scalar` branch clips physical scalar snapshot before subtracting lift | Case omits `state_recovery.forward_stream.clip_scalar`; recovery reads it with default false. The false branch keeps the previous scalar lift subtraction and stream path. No effect. |
| `POD_state_recover.f90`: read optional `clip_scalar` and pass it to the lift; log if true | Parsed value is false by default; the new log is skipped. No effect. |

Thus all *known committed changes* in the interval are inactive or
presentation-only for the exact run configuration. This conclusion depends on
the run not having had an additional unrecorded working-tree change to one of
these paths. Its `-dirty` revision stamp does not include a patch hash, so that
last condition is not provable from the retained outputs. The case itself and
current diff do not resolve that provenance gap.

## Linked Neko and backend provenance

- Sibling `external/neko` Git revision: `445b58032f946ff39eb0aea00192ff8e89da17b7`,
  Neko 1.99.9. Its `neko.pc` says `precision=dp`, `backend=CUDA`.
- Sibling Neko source tree has the same one-line dirty C binding change in
  `src/io/data_streamer.F90` (`timeout` passed by value) as the current CPU
  checkout. Source mtime is 2026-12-09 13:14; its CUDA `libneko.a` mtime is
  13:33; the run executable mtime is 17:14. The times are consistent with the
  library having been built after the source edit and before the run, but no
  build manifest binds the executable to an archive hash.
- CUDA library SHA-256: `9914aa0041c2f161a97a0e73e3fe8ec9c28a134c4954002cf77fcdf26cc0944`.
  Run executable SHA-256: `fd6cca63789275bd468b921c55ad459bf4c0079995f1a1793364cea0f38058d8`.
  The current CPU checkout links a different CPU archive, so this is not a
  same-backend result. In the present environment `ldd` cannot resolve
  `libcudart.so.12` / `libcusolver.so.11`; the retained run log records that the
  CUDA execution succeeded on 9 Dec, but it cannot be rerun here.

## Frozen file hashes

| Artifact | SHA-256 |
|---|---|
| `ROM_closure.log` | `2b899641526feaf339be2946b9909c9faecea18b90683992bd38fb6a52966a30` |
| `optimization_data.csv` | `adeb753839f3931afbf853dea18c03e454fd0706b43dc25014ee339540720d9a` |
| `rom_validation.csv` | `06dfd955acec738a18ff65b7e4fe72074894cf421749f61ef36c038f2ace76b9` |
| `outer_003/basis_metadata.json` | `fdd3b35ecf2ca2a54268c590ef2532fd753de716b84d0e1b212b52b723e5fb71` |
| `outer_003/rom_metadata.json` | `e7591bc2b87f004be6b7d0af0a4d6a6a3f61a294aa1764c19b7ad27702075091` |
| `outer_003/reduced_system/metadata.json` | `3a27eab8dfe413a25382462279111a3761eb38cfac53b33c14c650248b45e162` |
| `outer_003/reduced_system/reference/metadata.json` | `0202f8ded7fffb321a7a11fb1f20cf54278d7e7d505ade9d8cbf3537f5b7a21d` |
| `outer_003/reduced_system/reference_trajectory.csv` | `58605ef3ba7f67538df00d6bb1307808834edb988763ed392f4b219fc69bccb6` |
| `outer_003/reduced_system/trial_basis.bin` / `test_basis.bin` | `c973372e6e70fd0f69ce5ddb73949d6d48fb9495988476ed4a80317f5930ca0c` |
| `outer_003/reduced_system/H.csv` | `0501a6bfe01f2241271f696dde90fa51ff5383b226e6d015dacae0b5f0d48d23` |
| `outer_003/reduced_system/Q.csv` | `0a88a6ef1a408660b3d13116d3d00f86111399031a9d0b748cad33d840a674a9` |
| `outer_003/forward_pod_reference_rank000.npz` | `a374cb73a32b60d5db2601ce759deb7d670aa0c0d0f1bab48a57087f30b3bde2` |
| `outer_003/adjoint_pod_reference_rank000.npz` | `f7feae56be8b1d8fe623cac6c04aa2fa12f33fd8bcc470f6a04fca70b7e02a0c` |
| `outer_003/forward_coefficients_inner_001.csv` | `34493dca8c7f02a404b4b63c0e6aa876df1396fc4997d0b08f70511a71c67345` |
| `outer_003/adjoint_coefficients_inner_001.csv` | `f921d345d4dd2f826d2d8c1c3184cd4b43628dcec4bdfcca1ee62874bfce5ab9` |
| `outer_003/objective_diagnostics_inner_001.csv` | `f4a826d339a098c12da0e39d3a975ad4cd8ada75ac83db9dbbe536da85d22f6b` |

## Gate use

This supplements the CPU `rom_model_smoke` baseline with a richer E:E
CUDA artifact, spatial basis shards, a long trajectory, objective rows, and
reduced operator exports. It can anchor artifact-schema/replay and same-backend
comparisons after separately confirming the run-time source provenance. Do not
use it to claim CPU equivalence, GPU validation of a refactored build, exact
source reproducibility, or ROM/full-order validation. Keep G0 UNVERIFIED until
the dirty source provenance is narrowed or a clean-source run is generated;
GPU coverage also remains unverified for the current candidate.
