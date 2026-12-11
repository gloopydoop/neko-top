# Refactor progress

State: ACTIVE. Branch `ROM_REFACTOR_LUNA`; integrated source at P7C: `1eb90e2`. Frozen baseline: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. P8 integration changes are in progress. Code and test outputs stay in the CPU checkout and `/tmp`; the disliked sibling checkout was not modified.

## Gate status

- G0/G1: PASS for the available representative CPU scope.
- G2: PARTIAL. The F:F validation failure, F:A/F:E admissibility warnings, projection-transpose and cotangent discrepancies reproduce on baseline and remain unresolved scientific issues. Explicit cache invalidation stays conservative.
- G3: PASS within exercised CPU E:E scope.
- G4/G5: PARTIAL/UNVERIFIED; see validation record for precise coverage. GPU/HIP remains untested.
- P6/G6: integrated closure/objective/constraint ownership work received an independent review with no blocking defect. G6 remains PARTIAL because production closure fits and constrained optimizer equivalence are unverified. URANS knot-alias fix and actual `project`-path diagnostic pass with zero time/operator/lift errors.
- P7A: LAPACK GETRF/GETRS replacement is committed at `c545d8a`. Dense pivot/transpose/multiple-RHS, singularity, cache invalidation, time-varying BDF1/adjoint checks pass. The fresh 2+2-rank CPU run completed normally and retained the validation decision; numeric differences are at roundoff scale. Independent review passed for linked CPU `dp`. No speedup is claimed.
- P7B: operation-scoped private device address tables reuse Neko's batch contraction kernel; CPU arithmetic remains on the existing local contraction. Release build passes. Scalar diffusion/cross transport manufactured checks pass at `1.73e-18`/`3.47e-18`; URANS assembly/BDF1 diagnostics pass on 1 and 2 ranks (`2.78e-17` assembly error). Earlier 1/2-rank operator assembly regression covers the initial callsite set. GPU/HIP and accelerator timing are unverified; latest case-based rerun did not reach projection/assembly due mesh-key parsing failure.
- P7C: accepted for focused CPU `dp` equivalence/performance scope after independent review. Larger CPU convection tensors dispatch to bounded panels through linked Neko `mxm_wrapper`; small rank/device/other precision keep prior contractions. At mini-case local size `n=203401`, `r=e=16`, the production path matches the local reference at relative `8.76e-15`; observed 1-rank speed ratio is about `5.1x` in the focused diagnostic. Independent 1/2-rank checks pass. Distinct test/trial dimensions, actual case integration, full G7 and GPU/HIP remain unverified. P8/G8 remain open.
- P8: architecture/reuse docs are aligned to integrated components. Integrated CPU build of `neko-top`, `ROM_low_Re_mini` and the complete diagnostics target passes; the diagnostic target now uses isolated Fortran module directories, fixing the parallel `user.mod` race. Eight focused CPU diagnostics and URANS BDF1 at 1/2 ranks pass. A stale vector-potential diagnostic interface was updated to access transform-owned state; independent review found no blocking P8 issue. Final MPMD launch could not start because the available Python 3.11 ADIOS2 binding requires missing `libssl-7f59e8e2.so.1.1.1k` (the local ADIOS2 tree supplies Python 3.10 bindings). CASE-driven runs and GPU/HIP remain outstanding; G8 is unverified.

## Next actions

Complete P8 integrated comparison/review where feasible, then retain G8 as partial if any required configuration remains unverified. Full gate details and numerical evidence are in `docs/rom/refactor_validation.md`; architecture decisions are in `.agents/DECISIONS.md`.
