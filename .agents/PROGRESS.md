# Refactor progress

State: ACTIVE. Branch `ROM_REFACTOR_LUNA`; integrated source before P7A: `5e24fb5`. Frozen baseline: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Code and test outputs stay in the CPU checkout and `/tmp`; the disliked sibling checkout was not modified.

## Gate status

- G0/G1: PASS for the available representative CPU scope.
- G2: PARTIAL. The F:F validation failure, F:A/F:E admissibility warnings, projection-transpose and cotangent discrepancies reproduce on baseline and remain unresolved scientific issues. Explicit cache invalidation stays conservative.
- G3: PASS within exercised CPU E:E scope.
- G4/G5: PARTIAL/UNVERIFIED; see validation record for precise coverage. GPU/HIP remains untested.
- P6/G6: integrated closure/objective/constraint ownership work received an independent review with no blocking defect. G6 remains PARTIAL because production closure fits and constrained optimizer equivalence are unverified. URANS knot-alias fix and actual `project`-path diagnostic pass with zero time/operator/lift errors.
- P7A: LAPACK GETRF/GETRS replacement is implemented in the working tree. Dense pivot/transpose/multiple-RHS, singularity, cache invalidation, time-varying BDF1/adjoint checks pass. The fresh 2+2-rank CPU run completed normally and retained the validation decision; numeric differences are at roundoff scale. Independent review passed for linked CPU `dp`. P7A/G7 performance coverage is limited to end-to-end timings; no speedup is claimed.
- P7B/P7C and P8/G8 remain open. No GPU/HIP claims.

## Next actions

Record P7A evidence and integrate the reviewed slice. Then implement the next coherent native contraction/allocation component in P7B, verify CPU semantics, and keep G2/G4/G5/G6 limitations visible. Full gate details and numerical evidence are in `docs/rom/refactor_validation.md`; architecture decisions are in `.agents/DECISIONS.md`.
