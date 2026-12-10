# G0 baseline evidence

Status: **UNVERIFIED as a complete G0 gate**. The clean isolated CPU build and
the available dense ROM smoke reference pass. A streamed-ROM case reference,
two-rank test, and GPU/HIP coverage are unavailable in this checkout. The root
agent still owns the live Neko API inventory and G0 review.

## Frozen source and linked dependency

- Neko-TOP source: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` on
  `ROM_REFACTOR_LUNA`, captured before source changes. The only working-tree
  additions are the user's task/spec files and this evidence directory.
- Linked Neko commit: `445b58032f946ff39eb0aea00192ff8e89da17b7`, version
  `1.99.9`, package precision `dp`, backend `CPU`.
- `external/neko` has pre-existing user changes: a one-line edit in
  `src/io/data_streamer.F90` changes the C binding argument `timeout` to
  `integer(kind=C_INT), value`; untracked `build.log` and `install.log` are
  present. They were not changed.
- Linked archive: `external/neko/lib/libneko.a`, SHA-256
  `115ec44e38d7cb8f119c78bf78554a38dbcd6563de35b317c25ea97acdb40f5f`, mtime
  `2026-12-10 11:08:51 +0100`, after the edited source's `10:50` mtime. The
  archive therefore includes the current user-modified build state; the source
  patch remains part of the baseline and must be preserved.
- Neko package file: `external/neko/neko.pc`; its prefix resolves to this
  checkout's `external/neko`, `libdir=.../external/neko/lib`, and include dirs
  `.../external/neko/include{,/neko}`. Exact query:
  `PKG_CONFIG_PATH="$PWD/external/neko/lib/pkgconfig" pkg-config --cflags --libs neko`.
- Runtime-linked dependencies were resolved (no `not found` entries) for the
  smoke executable. They include Open MPI 5.0.7, ADIOS2 2.11, JSON-Fortran
  9.3.1, parallel HDF5 1.14.5, ParMETIS, BLAS and LAPACK.
- Toolchain: GNU Fortran 14.2.0, CMake 3.29.6, Open MPI wrapper path in the
  existing CMake cache `/scratch/nobis/opt/openmpi-5.0.9/bin/mpifort`; one-rank
  CPU execution. `external/neko` and the existing `build/` were not modified.

## Build and frozen reference

Build path: `/tmp/neko-top-g0-baseline` (fresh, isolated).

Configure command:

```sh
cmake -S . -B /tmp/neko-top-g0-baseline \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF \
  -DNEKO_DIR="$PWD/external/neko" \
  -DJSON_FORTRAN_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top-pod-restack/external/json-fortran \
  -DADIOS2_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top/external/adios2 \
  -DHDF5_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/neko-top/external/hdf5
```

Configure exited 0 and found Neko 1.99.9, JSON-Fortran 9.3.1, ADIOS2, MPI and
OpenMP. It found system serial HDF5 1.14.5 and disabled the Neko-TOP HDF5
feature, although `neko.pc` advertises the pre-existing parallel HDF5 prefix.
This target does not exercise HDF5 output. Keep this environment discrepancy
visible when selecting the full integration build configuration.

Build command:

```sh
cmake --build /tmp/neko-top-g0-baseline --target rom_model_smoke -j4
```

Exit 0. This compiled the full `neko-top` static library and `rom_model_smoke`.
Executable SHA-256: `37977288d5f7ec142617f665f402479f28ce0e46de6acaab6f7852ab6dc082e9`.

Run command (run twice):

```sh
/tmp/neko-top-g0-baseline/tests/rom_model_smoke
```

Both runs exited 0 and emitted byte-identical output. Frozen stdout is in
`rom-model-smoke-run1.log`; SHA-256 for both run logs is
`0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d`.
Observed checks:

| Check | Baseline error | Existing assertion |
|---|---:|---:|
| BDF1 initial-state adjoint | `2.79803264e-12` | `2.0e-7` |
| BDF1 design adjoint | `1.23873134e-12` | `3.0e-7` |
| Time-varying enriched BDF1 adjoint | `0` | diagnostic internal check |

These are deterministic single-toolchain smoke references, not broad ROM
operator tolerances. Preserve exact stdout for purely mechanical dense-model
moves. Numerical replacement tolerances must be established separately from
each affected layer's baseline repeatability and precision.

## Configuration compatibility inventory

Parser authority: `sources/rom/rom_config.f90`, especially
`rom_config_init` and `rom_config_derive_formulation` (lines 107–430).
Independent user-facing summary: `examples/ROM_low_Re_mini/readme.md`.

| `basis.forward`, `basis.adjoint` | Internal formulation | Default sensitivity | Status |
|---|---|---|---|
| `forward`, `forward` (F:F) | `forward_galerkin` | `exact_galerkin` | Supported |
| `forward`, `adjoint` (F:A) | `separate_pod` | `projected_adjoint` | Supported |
| `forward`, `enriched` (F:E) | `forward_enriched_adjoint` | `projected_adjoint` | Supported |
| `enriched`, `enriched` (E:E) | `enriched_galerkin` | `exact_galerkin` | Supported |
| Any other pair | — | — | Rejected by parser |

`optimization.solver.rom` requires explicit `basis.forward` and
`basis.adjoint`; legacy `formulation` / sensitivity and top-level ROM
selection are rejected. `basis_transform` accepts `none`, `algebraic`,
`projected`, and `vector_potential`; `projected` is FF only. Production
configuration uses BDF1 and solenoidal Galerkin pressure treatment.

Compatibility restrictions visible in the parser/specification and requiring
negative coverage are:

- Memory closure: ordinary streamed POD recovery, only FF/EE square Galerkin,
  fixed basis, history=1, exact BDF1 adjoint, compatible rank, no competing
  spatial/URANS/eddy closure or diagnostic-audit mode.
- Spatial POD closure: fixed square FF/EE, ordinary POD recovery, BDF1,
  history=1, exact Galerkin sensitivity, no basis derivative/transform,
  molecular eddy closure or competing closures; retains directional FD guard.
- URANS closure: `urans_pod`, only FF/EE, fixed/no transformed basis, direct
  representation, history=1, no nonzero legacy eddy ratio. `reference`
  objective statistics is rejected; `mean_only` is supported.
- Projected transform is FF only. URANS closure is incompatible with any
  transform. Projected-adjoint paths remain guarded/skipped for memory,
  spatial and URANS closure.

This is a parser-derived summary, not exhaustive case execution. Convert the
full supported/unsupported cross product into tests as P0/P1 proceeds; do not
infer new legal combinations.

## Test and fixture inventory

- `tests/rom_model_smoke.f90` is the available self-contained ROM dense-model
  test and is now built/run above.
- `tests/rom_rugby_ball/` contains explicit projection, continuity, lift,
  operator, objective, adjoint, closure, mapping and assembly diagnostic
  programs. They are `EXCLUDE_FROM_ALL` probes and most require prepared case
  data or streamed modes; they are not registered automatically when
  `BUILD_TESTING=OFF`.
- `examples/ROM_low_Re_mini/ROM_low_Re_mini.case` is present, and the README
  identifies the four supported basis-pair example variants. The checkout has
  no streamed `.fld` basis snapshots in this example or in
  `tests/rom_rugby_ball`, so a production ROM optimization/trajectory output
  cannot be reproduced without preparing recovery artifacts.
- The existing configured `build/` tree has `BUILD_TESTING=OFF`, no executable
  test artifacts, and references prior sibling dependency installations. It
  was left untouched. The test script is `tests/test.sh`; it invokes CTest
  unit/regression labels and the sensitivity/MMA drivers.
- There is no GPU runtime/compiler visible in this CPU setup. HIP/LUMI and
  CUDA are unverified. No cluster/HPC job was submitted.

## Gate disposition

The isolated dense ROM smoke reference is **PASS** on CPU. Full G0 remains
**UNVERIFIED** pending prepared streamed ROM basis/reference artifacts and a
representative spatial case-level run. Keep GPU/HIP/CUDA and spatial
multi-rank coverage explicitly unverified.

## Root-reviewed native API evidence and expanded baseline

The root checked the linked source contracts in `native-api-inventory.md`:
`vlsc*` is rank-local, `glsc*` wrappers are global, and native batched device
`device_glsc3_many` performs a global reduction unless Neko was built with
device MPI. The existing ROM CPU path accumulates local products in `xp` then
reduces packed buffers once; the device fallback uses globally reducing
contractions. Native `opgrad`, `conv1`, scalar convection, strain, advection
classes, and `ax_t` signatures/contracts were reviewed from the exact linked
source. No numerical replacement has been made.

An isolated configure with the project's documented HDF5 variable resolved
the available parallel installation:

```sh
cmake -S . -B /tmp/neko-top-g0-parallel-hdf5 \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF \
  -DNEKO_DIR="$PWD/external/neko" \
  -DJSON_FORTRAN_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top-pod-restack/external/json-fortran \
  -DADIOS2_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top/external/adios2 \
  -DHDF5_ROOT=/scratch/nobis/POSTDOC/NEKO_TOP/neko-top/external/hdf5
cmake --build /tmp/neko-top-g0-parallel-hdf5 --target rom_model_smoke -j4
```

Configure and build exited 0; CMake detected parallel HDF5 2.0.0. Two CPU
runs had byte-identical logs (SHA-256
`0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d`), identical
to the original isolated build's log. Executable SHA-256:
`9c61038c6b704aea599730f739bbd5a14881cbf4002ac7ce1bc022bfd9c24d19`.

The same build passed on two MPI ranks with `OMP_NUM_THREADS=1`; Open MPI
printed non-fatal interface-pairing warnings in this container, but both
ranks printed all three dense adjoint checks as PASS and the executable
returned exit 0. Full output is in
`expanded/rom-model-smoke-mpi2.log`.

Additional baseline diagnostics were built and run on CPU, all exit 0:

| Target | Observed result |
|---|---|
| `ROM_rugby_ball_objective_diagnostic` | Objective algebra passed; value `1.2869E-02`, FD `1.2014E-01`. |
| `ROM_rugby_ball_objective_weight_diagnostic` | Zero-weight raw values and signed total reported. |
| `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic` | Relative error `1.9272e-12`. |
| `ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` | Physical trajectory `5.5511e-17`, objective `8.6736e-19`, exact sensitivity `1.0842e-19`, maximum coordinate FD `5.2254e-13`. |
| `ROM_rugby_ball_scalar_transport_diagnostic` | Assembly relative error `6.9389e-18`. |

Two additional baseline failures are recorded without repair:

- `cmake --build /tmp/neko-top-g0-baseline --target ROM_rugby_ball_timevarying_closure_bdf1_diagnostic -j4`
  exits 2 because `tests/rom_rugby_ball/timevarying_closure_bdf1_diagnostic.f90`
  imports `rom_build_deviatoric_strains`, which is not public or defined in
  `rom_assembly` on this SHA. This predates the refactor and blocks that
  independent diagnostic target. The dense smoke's time-varying check passes.
- `python3 tests/rom_rugby_ball/formulation_configuration_diagnostic.py`
  exits 1 because it references absent sibling case
  `examples/ROM_low_Re_mini_forward_enriched_adjoint/ROM_low_Re_mini_forward_enriched_adjoint.case`.
  The working tree includes only the F:F mini case, not the other three
  example directories listed by its README.

Exact logs and exit statuses are retained under `expanded/`.

## Search for prior case-level ROM artifacts

The root searched `/scratch/nobis/POSTDOC/NEKO_TOP` read-only. A sibling
checkout contains substantial historical output under
`MYFORK/neko-top-pod-restack/results/NO_CHANGE/ROM_low_Re_mini`, but it is not
accepted as the frozen baseline for this source SHA. Its
`rom_output/outer_000/basis_metadata.json` records
`source_revision=0abcb62123834958b0e0c98571a10d7ec6206794-dirty`; the
`rom_problem.f90` at that commit hashes to
`e8466e79c243dca0762bd5c5f04c6b39dd703bf7d1310fa9a5f9946be326fb92`, versus
`3cb7f59ff7da7923d0cdf32f45c92810684416eb814c13b3d3f893c17288a435` in the
current baseline. Its archived case also differs (time 13.0 / dt 0.004,
dealias false, user velocity BC) from the current case (time 15.0 / dt 0.005,
dealias true, expression velocity BC). The metadata references forward and
adjoint POD mode directories, but those directories are absent from this
output. The sibling checkout's present tracked ROM sources match the current
source, but that does not establish which version produced this older output.
It is therefore not used as a current-source reference or replay input, and
no sibling files were changed.

## Corrected sibling campaign review (qualified supplemental reference)

Following the user's path correction, `.agents/evidence/g0-baseline/sibling-run-review.md`
records an independent bounded review of
`/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top-pod-restack/examples/rom_campaign/production_20261209-171402_Ju6NHV/01_r4_none_i1_p1_f0`.
That artifact is useful for its E:E rank-4+4 CUDA output/schema and reduced
system. Its recorded `c9915d…-dirty` provenance means it is not an exact-source
or CPU baseline; G0 remains UNVERIFIED. The known committed ROM differences
from this baseline are inactive or logging-only for its case configuration.

The requested source ownership/lifecycle map is in
`ownership-inventory.md`, pinned to pre-P1A SHA
`1ffb84bd26b156a53bf34775ce3db09ecc9684de`. It lists all 263
`rom_problem_t` components, public bindings, optimizer/diagnostic access,
allocation and invalidation notes, plus `rom_model`, `rom_assembly`, basis
handoff and closure owners. It is source-based; runtime allocation profiling
is not available.

Existing reduced-system replay diagnostic:

```sh
python3 scripts/python/rom_reduced_system_diagnostics.py \
  /scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top-pod-restack/examples/rom_campaign/production_20261209-171402_Ju6NHV/01_r4_none_i1_p1_f0/rom_output/outer_003/reduced_system \
  --method bdf1 --output-dir /tmp/rom-c991-outer003-diagnostic
```

Exit 0. The 15,000-step BDF1 replay matches its exported integrated ROM
reference trajectory with maximum absolute coefficient error
`2.3531177006930193e-13` and relative L2 error `9.219325388435832e-14`.
Diagnostic summary:
`/tmp/rom-c991-outer003-diagnostic/rom_reduced_system_summary.json`.
The companion `rom_archive_comparison.py` also parsed the archive (exit 0);
it reports no declared projected-FOM coordinate stream, so no FOM-vs-ROM
agreement is inferred. This is a self-consistency/replay check, not an
independent scientific validation.
