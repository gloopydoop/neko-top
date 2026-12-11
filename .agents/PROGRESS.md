# Refactor progress

State: ACTIVE. Branch `ROM_REFACTOR_LUNA`; integrated source before P7C: `50a9426`. Frozen baseline: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Code and test outputs stay in the CPU checkout and `/tmp`; the disliked sibling checkout was not modified.

## Gate status

- G0/G1: PASS for the available representative CPU scope.
- G2: PARTIAL. The F:F validation failure, F:A/F:E admissibility warnings, projection-transpose and cotangent discrepancies reproduce on baseline and remain unresolved scientific issues. Explicit cache invalidation stays conservative.
- G3: PASS within exercised CPU E:E scope.
- G4/G5: PARTIAL/UNVERIFIED; see validation record for precise coverage. GPU/HIP remains untested.
- P6/G6: integrated closure/objective/constraint ownership work received an independent review with no blocking defect. G6 remains PARTIAL because production closure fits and constrained optimizer equivalence are unverified. URANS knot-alias fix and actual `project`-path diagnostic pass with zero time/operator/lift errors.
- P7A: LAPACK GETRF/GETRS replacement is committed at `c545d8a`. Dense pivot/transpose/multiple-RHS, singularity, cache invalidation, time-varying BDF1/adjoint checks pass. The fresh 2+2-rank CPU run completed normally and retained the validation decision; numeric differences are at roundoff scale. Independent review passed for linked CPU `dp`. No speedup is claimed.
- P7B: operation-scoped private device address tables reuse Neko's batch contraction kernel; CPU arithmetic remains on the existing local contraction. Release build passes. Scalar diffusion/cross transport manufactured checks pass at `1.73e-18`/`3.47e-18`; URANS assembly/BDF1 diagnostics pass on 1 and 2 ranks (`2.78e-17` assembly error). Earlier 1/2-rank operator assembly regression covers the initial callsite set. GPU/HIP and accelerator timing are unverified; latest case-based rerun did not reach projection/assembly due mesh-key parsing failure.
- P7C: accepted for focused CPU `dp` equivalence/performance scope after independent review. Larger CPU convection tensors dispatch to bounded panels through linked Neko `mxm_wrapper`; small rank/device/other precision keep prior contractions. At mini-case local size `n=203401`, `r=e=16`, the production path matches the local reference at relative `8.76e-15`; observed 1-rank speed ratio is about `5.1x` in the focused diagnostic. Independent 1/2-rank checks pass. Distinct test/trial dimensions, actual case integration, full G7 and GPU/HIP remain unverified. P8/G8 remain open.

## Next actions

Continue P8 integration and final validation while keeping G2/G4/G5/G6/G7 limitations visible. Full gate details and numerical evidence are in `docs/rom/refactor_validation.md`; architecture decisions are in `.agents/DECISIONS.md`.
