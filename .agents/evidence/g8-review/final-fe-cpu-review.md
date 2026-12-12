# Final F:E CPU MPMD comparison review

Date: 2026-12-12  
Candidate source checkout: `216254b`  
Scope: read-only review of the final-SHA F:E run against frozen CPU baseline
`ca42fea`; no production files changed.

## Verdict

Accept as integrated F:E CPU engineering-equivalence evidence. This does not
pass scientific validation or close G8.

## Independently checked evidence

- Candidate CASE and mesh hashes match the frozen baseline and prior F:E
  candidate exactly. The run uses `prepare.env`, 2 Python + 2 Neko ranks, and
  reports `Vf/Va/VE = 8/1/9`.
- The fresh Release build succeeds. The Neko log records normal completion
  and both control peers finalize. The launcher exit code was not retained.
- Baseline and candidate inventories match across 95 output artifacts
  (excluding CASE, mesh, launcher script and logs). Validation flags are all
  true; validation and gradient diagnostics differ by no more than about
  `1.1e-14`.
- The checkpoint has matching structure and attributes; maximum dataset
  difference is `5.55e-16`. Forward basis relative L2 differences are at
  most `1.49e-12`; reduced tensor Q differs by `2.14e-13`.

Both runs retain forward and adjoint admissibility warnings. Objective and
gradient validation errors remain approximately `3.874e-3` and `1.682e-2`.
Report these results as engineering equivalence only. No blocking comparison
flaw was found.

Artifacts: `/tmp/neko-top-p8-g8-fe-integrated/`,
`/tmp/neko-top-p8-g8-fe-integrated-comparison.txt`, and
`/tmp/neko-top-p8-g8-integrated-build.log`.
