# Verified Neko reuse inventory

## Linked dependency

The build resolves `external/neko`, commit
`445b58032f946ff39eb0aea00192ff8e89da17b7`, version 1.99.9, precision `dp`,
backend CPU. This dependency checkout contains a protected local change in
`src/io/data_streamer.F90` and untracked `build.log` / `install.log`; the
library archive was built after the source edit. Do not edit or reset it.

The root's G0 source/API inventory is
[available with the baseline evidence](../../.agents/evidence/g0-baseline/native-api-inventory.md).
The records below describe verified contracts and candidates, not completed
replacements.

## Verified contracts

- `vector_math::vector_glsc2` and `vector_glsc3` dispatch to CPU global math or
  device `device_glsc2` / `device_glsc3` (`external/neko/src/math/vector_math.f90:730-768`).
- Host `math::vlsc2` and `vlsc3` are rank-local OpenMP reductions in `rp`
  (`external/neko/src/math/math.f90:906-935`).
- Device `device_vlsc3` is local, while `device_glsc3` uses `xp` and an MPI
  all-reduce unless Neko was built with device MPI. The batched
  `device_glsc3_many` has the same global reduction contract for its result
  array (`external/neko/src/math/bcknd/device/device_math.F90:1331-1439`).
- Neko's `projection_t` (`external/neko/src/common/projection.f90`) owns
  host/device basis storage and projection workspace and consumes the native
  batched device contraction. ROM's batched kernel uses a non-owning device
  pointer table retained for the spatial-assembly operation and released
  before its basis vectors; it does not allocate the table per contraction.
- `operators::opgrad` is backend-dispatched weak `wgradm1`, not an unweighted
  physical gradient (`external/neko/src/math/operators.f90:308-344`).
- `operators::conv1` is a backend-dispatched SEM convection action with
  field-shaped convected and convecting velocity arguments; it is not a
  reduced bilinear-pair action (`.../operators.f90:432-473`).
- `operators::convect_scalar` takes explicit GLL and GL spaces, coefficients,
  and interpolator; its source documents scatter and inverse-mass behavior
  (`.../operators.f90:492-521`).
- Native `adv_no_dealias_t` and `adv_dealias_t` implement runtime advection
  alternatives. The latter owns its GL coefficients, GLL/GL spaces,
  interpolator, and work buffers (`external/neko/src/fluid/bcknd/advection/`).
- `operators::strain_rate_r4` forms diagonal velocity derivatives and
  half-summed off-diagonal components; its implicit device branch is
  deprecated for `strain_rate_d` (`external/neko/src/math/operators.f90:716-829`).
- `ax_t` is an abstract matrix-vector contract with `compute`, `compute_vector`
  and `free` (`external/neko/src/math/ax.f90:34+`). ROM's
  `rom_projection_ax_t extends(ax_t)` is the existing native integration point.

## ROM behavior to preserve pending equivalence tests

In `sources/rom/operators/rom_assembly.f90:183-300`, the CPU path accumulates local
products in `xp` then reduces a packed result buffer once. Device scalar
fallbacks call global vector contractions, and the many-mode path calls
Neko's globally reducing batch kernel; those results must not be reduced a
second time. The existing code also tracks host and device communication
counters separately (`:302-384`).

The ROM projection operator and basis handoff already use Neko's abstract
`ax_t`, KSP/PC, coefficient, gather-scatter, BC, and scratch-registry
machinery. Keep those mathematical and lifecycle contracts. `rom_overintegration_t`
already owns Neko's `adv_dealias_t`, GL coefficients, and interpolation
objects; share only caches whose storage and weights are demonstrably
identical.

## Accepted reuse in the integrated refactor

- Reduced dense BDF1 factorization and forward/transpose/multiple-RHS solves
  use Neko's shared `lapack_interfaces` GETRF/GETRS generics. This replaces
  local handwritten pivot/factor/solve loops while retaining the legacy pivot
  cutoff, invalidation and singular handling. Evidence and the linked CPU ABI
  limits are recorded in [validation](refactor_validation.md) (P7A).
- Operation-scoped ROM assembly address tables feed Neko's existing
  `device_glsc3_many` collective kernel for stable device vector families.
  Pointer tables are non-owning and freed before vector storage; CPU local
  arithmetic and reduction semantics remain unchanged (P7B).
- Larger CPU `dp` convection projections use linked Neko
  `mxm_wrapper`, which dispatches through the configured BLAS/LibXSMM backend.
  Bounded panels preserve the existing mode-pair order and packed communicator
  reduction. The original contractions remain for small rank, device and
  unsupported precision paths (P7C).
- Host packed reduction helpers retain their `rp` staging and `xp` conversion
  buffers in the ROM assembly owner. They preserve the single existing global
  reduction; the native device-global path remains separate to avoid a second
  MPI reduction. One- and two-rank CPU assembly comparisons pass at roundoff
  scale; no performance claim is made.
- Reduced optimizer constraints delegate to Neko-TOP's initialized native
  `problem_t` constraint list and raw sensitivity getters, while ROM retains
  its state-to-design mapping. Objective definitions use the same configured
  physical windows and weights documented in the validation ledger (P6B).

Native SEM convection/strain calls were evaluated and retained as candidates,
not substituted: their field actions, GLL/GL weighting, boundary/gather-scatter
semantics, or derivative ownership do not establish equivalence to the ROM's
weighted projected tensors. Their use requires a separate discrete
equivalence case. CPU baseline and replacement evidence is in
[refactor validation](refactor_validation.md); GPU/HIP, non-`dp` and full
case-level coverage remain explicitly unverified.
