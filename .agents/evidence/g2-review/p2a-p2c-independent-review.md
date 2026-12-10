# Independent P2A–P2C / G2 review

- Reviewed production source: `adba3b9`
- Reviewer: Luna High, read-only
- Outcome: **G2 UNVERIFIED; no candidate regression identified in reviewed slices**

## Slice findings

- **P2A basis storage:** PASS for the owner slice. `rom_basis_t` owns the current storage, role-specific working arrays and provenance. This does not imply full G2 coverage.
- **P2B projection:** PASS for the refactor slice; the transpose diagnostic is a known baseline FAIL. On frozen baseline `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` and candidate `587c751`, transpose relative error is `3.2554e-2` against `1e-6`, with matching solve metrics, idempotence `8.2463e-13`, zero BC residual and weak continuity `2.6268e-12`. The pairing diagnostic passes byte-identically on both. This is not a candidate regression and is not a passed transpose gate.
- **P2C lift staging:** PASS for the ownership slice. GLL staging belongs to `rom_lift_t`; GL data remains in `rom_overintegration_t`. CPU build/smoke and mini differential match apart from timing/container differences.
- **P2C revision key:** PASS for the implementation slice; lifecycle UNVERIFIED. The projected-convection cache compares ordered active-basis value/storage revisions while retaining its eligibility and rank/shape checks. The fixed/adaptive materialization marks are present and the exact `adba3b9` mini differential passed. No direct same-live-problem same-rank changed-basis refresh test exists.

## Open G2 evidence

- Direct same-rank changed-value refresh and selection-reordering checks.
- Candidate A→B→A and repeated initialization/free lifecycle checks.
- Memory high-water and device-allocation lifetime evidence.
- Broader legal basis/configuration matrix and GPU/HIP execution.
- The projection-transpose property remains a known baseline failure; resolving it would require a separately authorized scientific decision if the contract is indeed required.

The `ROM_low_Re_mini` evidence exercises the available E:E CPU case with scalar transport and `convection_dealias: true`; it does not establish all basis pairs, transforms, closures or backends. Reviewer did not rerun tests and made no source changes.
