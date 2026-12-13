# Resume pointer

Active task: complete the Neko-TOP ROM refactor while preserving its scientific
contract. Read the [canonical phase/gate ledger](../docs/rom/refactor_progress.md),
[detailed validation record](../docs/rom/refactor_validation.md),
[work package catalogue](PACKAGES.md), and current decisions before resuming.

Branch: `ROM_REFACTOR_LUNA`. Latest integrated source: `70e7235`; URANS, memory, spatial, objective, constraint and
output-policy ownership boundaries are integrated. Eddy-viscosity state queries
are validated and recorded. Frozen baseline:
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
