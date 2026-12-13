# Resume pointer

Active task: finish the Neko-TOP ROM refactor after P8 while preserving the
scientific contract. Read the [canonical phase/gate ledger](../docs/rom/refactor_progress.md),
[detailed validation record](../docs/rom/refactor_validation.md), and
[accepted decisions](DECISIONS.md) before resuming.

Branch: `ROM_REFACTOR_LUNA`. Latest source commit: `87723ca`; latest integrated
test/ledger commits: `f5897bb` and `dc82d8b`. Frozen baseline:
`ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Tracked working tree is clean.
Untracked user instructions, archives and closure CSVs are preserved.

G0–G1 are PASS for the exercised CPU scope. G2, G4–G6, G7 and G8 remain
PARTIAL or UNVERIFIED as detailed in the canonical ledger. Latest focused CPU
checks include one-rank operator equivalence, nonorthogonal F:A coordinate
sensitivity, adaptive scalar smoke, closure owner diagnostics and the integrated
CPU build. Accelerator hardware is unavailable; no GPU claim is made.

First continue independent CPU architecture work on basis role semantics and
objective/constraint simplification, then use the canonical ledger to advance
open integrated gates. Production closure fits and constrained streamed
comparisons remain unverified. An older 2+1+1 CPU MPMD run is active in
`/tmp/neko-top-current-mini-e2e`; do not launch a competing production case.
