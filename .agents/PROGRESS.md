# Refactor progress

State: ACTIVE. Branch `ROM_REFACTOR_LUNA`; latest integrated evidence commit: `2216c4a` (P8 integration at `801f33b`, P7C production at `1eb90e2`). Frozen baseline: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. The rectangular Petrov test extension is independently reviewed and passes. Code and test outputs stay in the CPU checkout and `/tmp`; the disliked sibling checkout was not modified.

## Gate status

- G0/G1: PASS for the available representative CPU scope.
- G2: PARTIAL. The F:F validation failure, F:A/F:E admissibility warnings, projection-transpose and cotangent discrepancies reproduce on baseline and remain unresolved scientific issues. Explicit cache invalidation stays conservative.
- G3: PASS within exercised CPU E:E scope.
- G4/G5: PARTIAL/UNVERIFIED; see validation record for precise coverage. GPU/HIP remains untested.
- P6/G6: integrated closure/objective/constraint ownership work received an independent review with no blocking defect. G6 remains PARTIAL because production closure fits and constrained optimizer equivalence are unverified. URANS knot-alias fix and actual `project`-path diagnostic pass with zero time/operator/lift errors.
- P7A: LAPACK GETRF/GETRS replacement is committed at `c545d8a`. Dense pivot/transpose/multiple-RHS, singularity, cache invalidation, time-varying BDF1/adjoint checks pass. The fresh 2+2-rank CPU run completed normally and retained the validation decision; numeric differences are at roundoff scale. Independent review passed for linked CPU `dp`. No speedup is claimed.
- P7B: operation-scoped private device address tables reuse Neko's batch contraction kernel; CPU arithmetic remains on the existing local contraction. Release build passes. Scalar diffusion/cross transport manufactured checks pass at `1.73e-18`/`3.47e-18`; URANS assembly/BDF1 diagnostics pass on 1 and 2 ranks (`2.78e-17` assembly error). Earlier 1/2-rank operator assembly regression covers the initial callsite set. GPU/HIP and accelerator timing are unverified; latest case-based rerun did not reach projection/assembly due mesh-key parsing failure.
- P7C: accepted for focused CPU `dp` equivalence/performance scope after independent review. Larger CPU convection tensors dispatch to bounded panels through linked Neko `mxm_wrapper`; small rank/device/other precision keep prior contractions. At `n=203401`, `r=e=16`, relative error is `8.76e-15`, with an about `5.0x` one-rank focused speed ratio. A rectangular `e=17,r=16` Petrov check now passes at relative `1.94e-15` on 1 and 2 ranks. A real case entering this large-rank path, full G7 and GPU/HIP remain unverified; no broader performance claim.
- P8: architecture/reuse docs are aligned to integrated components. Integrated CPU build of `neko-top`, `ROM_low_Re_mini` and all diagnostics passes; isolated module dirs fix the parallel `user.mod` race. Eight focused CPU diagnostics and URANS BDF1 at 1/2 ranks pass. Independent integration review found no blocker. The 2+2 MPMD mini-case completes normally on matching OpenMPI 5.0.9 / ADIOS2 2.11. Against frozen G1, 104 non-input/non-log path inventories match and numeric differences remain at roundoff scale; validation passes. No speedup is claimed. CASE-driven alternate configurations and GPU/HIP remain unverified; G8 remains partial.

## Next actions

P8 integrated CPU comparison and review are complete. Remaining G8 work is alternate CASE-driven configuration coverage and unavailable GPU/HIP/HPC coverage; preserve G2/G6/G7 limitations without changing baseline science. Full gate details and numerical evidence are in `docs/rom/refactor_validation.md`; architecture decisions are in `.agents/DECISIONS.md`.
