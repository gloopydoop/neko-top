# Resume pointer

Active task: complete the Neko-TOP ROM refactor while preserving its scientific
contract. Read the [canonical phase/gate ledger](../docs/rom/refactor_progress.md),
[detailed validation record](../docs/rom/refactor_validation.md),
[work package catalogue](PACKAGES.md), and current decisions before resuming.

Branch: `ROM_REFACTOR_LUNA`. Latest committed source: `4c32420` (canonical ROM
CASE schema and closure campaign, ROM-only legacy rejection, indexed closure
diagnostics, and compatibility documentation); URANS, memory, spatial,
objective, constraint and output-policy ownership boundaries are integrated.
Eddy-viscosity state queries are validated and recorded. Frozen baseline:
`ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Preserve untracked user
instructions, archives, and closure CSVs.

G0–G1 are PASS for the exercised CPU scope. G2, G4–G6, G7 and G8 remain partial
or unverified as detailed in the canonical ledger. Recent CPU evidence includes
operator equivalence, nonorthogonal F:A coordinate sensitivity, adaptive scalar
smoke, closure owner diagnostics and the integrated CPU build. Accelerator
hardware is unavailable; no GPU claim is made.

Fixed assembly and adaptive sensitivity are now reviewed as coordinators; basis,
operator, lift, closure, objective and projection work has explicit owners.
Continue with open CPU integration and closure-fit comparisons when a safe fixture
is available. The existing 2+2 CPU MPMD job remains in
`/tmp/neko-top-current-mini-e2e`; do not launch a competing production case.

Adaptive sensitivity's reduced BDF1 and objective pullback moments now reuse
same-rank storage in its cotangent workspace (`bf665e2`). Repeated moment
preparation, nonorthogonal BDF1/objective equivalence, objective definitions,
and adaptive sensitivity smoke pass on CPU; Terra review passes. The live MPMD
run remains historical-executable evidence only.

At the same integrated source, the CPU `neko-top`, `ROM_low_Re_mini`, and full
diagnostics aggregate rebuild. Current-source memory, spatial, URANS closure-owner
diagnostics and the time-varying BDF1 closure oracle also pass; metrics and exact
commands are in `docs/rom/refactor_validation.md`. The active 2+2 URANS run in
`/tmp/neko-top-current-mini-e2e/` uses a historical executable and remains in
progress, so a fresh integrated comparison is still required.

The CASE redesign now uses solver-based ROM activation, basis-owned nested
settings, a list of active closure objects, shared ROM POD/URANS stream
configuration and strict Python schema validation. Six ROM examples and the
ordinary non-ROM POD/URANS parser paths pass focused diagnostics. The current
incremental build and basis/memory/spatial/URANS owner checks pass. The existing
historical-executable 2+2 MPMD run is still active; no competing production
case has been started. Final-source MPMD comparison remains UNVERIFIED. See
`docs/rom/configuration.md` and the latest entry in
`docs/rom/refactor_validation.md`.

A clean final-source CPU rebuild now passes for `neko-top`, `ROM_low_Re_mini`,
the full diagnostics aggregate, and closure/objective owner diagnostics.
Rebuilt lifecycle, nonorthogonal dictionary, reduced BDF1 adjoint,
time-varying closure, objective definition, and memory/spatial/URANS owner
checks pass. Exact commands and errors are recorded in
`docs/rom/refactor_validation.md`. The active production MPMD comparison remains
open.

URANS recovery controls are now organized into `averaging` and
`turbulent_transport` objects for ROM CASEs (`315fcc6`). The ordinary flat
non-ROM interface remains covered. The clean CPU build and focused parser and
URANS owner checks pass. The existing historical-source production MPMD run
continues and is not final-source comparison evidence.

Removed another stale public CASE-generation path in `ROM_closure`: the
campaign script now emits the canonical closure list, nested basis history and
current output/validation groups. The template no longer repeats recovered
rank as a separate reconstruction rank, and its README now describes the
actual POD/memory example. Dry-run generation for none, fixed eddy viscosity,
and memory cases plus the schema and POD/URANS parser diagnostics pass. The
full 16-case generated campaign also resolves through the shared ROM resolver.
The existing MPMD process is still active; at last check its historical
executable had reached step 2092 (69.73%). No final-source run is started while
that job owns the CPU/streaming resources.

Tightened the final CASE cleanup: obsolete-field messages now point to the
canonical `basis.transformation` hierarchy, and strict obsolete rank/history
rejection is limited to ROM-MMA so ordinary POD recovery remains outside ROM
validation. Schema/parser diagnostics pass, including rejection of removed
ROM fields and non-ROM flat compatibility. The long-running historical MPMD
job has finished its 3,000-step forward pass and entered its 3,000-step
adjoint pass. Keep the final-source canonical E:E and F:E comparisons queued
until the stream is released.

Final CASE polish now documents the closure-specific recovery, basis, history
and transformation limits, including that ROM `urans_pod` requires the active
URANS closure. The closure-list validator now reports exact indexed paths for
invalid typed parameters and incompatible basis pairs, covered by the schema
diagnostic. The prepared
canonical F:E case uses ordinary POD with no closure: the available frozen F:E
fixture paired URANS-POD with its URANS closure disabled, which the canonical
interface rejects, so that comparison cannot be scientifically identical.

Removed redundant `tau=1` and `differentiate=false` settings from fixed
transformation objects in the remaining ROM examples. The resolver rejects
these irrelevant settings for `type: none`, while preserving adaptive defaults.
Updated both prepared canonical E:E/F:E cases to omit fixed transformation
settings. Schema and ordinary non-ROM parser diagnostics pass.
