# Resume pointer

State: ACTIVE. Current integrated source: `54618b1` on `ROM_REFACTOR_LUNA`; frozen baseline source: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Test runs/builds are isolated under `/tmp`; the older sibling `neko-top-pod-restack` checkout remains unmodified.

## Status

- P1A/P1B/P1C and P2A/P2B/P2C implementation slices are integrated. P1 acceptance and the exercised CPU G1 scope passed.
- G2 is **partially verified, not a complete scientific pass**. The reviewed implementation slices show no candidate regression in exercised configurations. E:E CPU baseline comparison passes. F:F validation failure and F:A/F:E admissibility warnings reproduce on baseline; preserve them as known baseline scientific issues. Projection-transpose and cotangent discrepancies also reproduce on baseline and remain unresolved.
- The projected-cache revision key is implemented. Its mismatch predicate and broader lifecycle coverage are unverified; explicit invalidation remains in place. GPU/HIP and broad configuration coverage are unverified.
- P3A–P3B / G3 are integrated and pass within the representative CPU E:E/URANS case: stable outputs, reduced-system export and logical checkpoint match the G1 reference. The first differential exposed and corrected Q sign ordering; see `docs/rom/refactor_validation.md`. The reference's direct-POD warnings remain unresolved baseline scientific issues.
- G2 remains partially verified, not a scientific pass. Keep conservative explicit cache invalidations.
- P4A is integrated and focused CPU ownership/BDF1 tests pass. P4B adjoint recursions are currently extracted in the working tree; focused tests pass and the 2+2-rank CPU baseline comparison matches stable outputs/exports/checkpoint. Full G4 remains partial: projected FA/FE cross-space, physical/covector and lifecycle-after-refresh evidence is still needed. GPU/HIP remain unverified.

## Next work

Finish review/integration of P4B and proceed to P4C sensitivity ownership as one coherent component. Preserve known baseline scientific failures and do not seek a new F:F fixture solely for G2.

Key evidence: `docs/rom/refactor_validation.md`; architecture and known limitations: `.agents/DECISIONS.md` entries D022–D034. Do not repeat Phase 0 or search for an F:F fixture solely to close G2.
