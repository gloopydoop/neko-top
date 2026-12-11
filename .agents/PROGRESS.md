# Resume pointer

State: ACTIVE. Current integrated source: `56c7c77` on `ROM_REFACTOR_LUNA`; frozen baseline source: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Test runs/builds are isolated under `/tmp`; the older sibling `neko-top-pod-restack` checkout remains unmodified.

## Status

- P1A/P1B/P1C and P2A/P2B/P2C implementation slices are integrated. P1 acceptance and the exercised CPU G1 scope passed.
- G2 is **partially verified, not a complete scientific pass**. The reviewed implementation slices show no candidate regression in exercised configurations. E:E CPU baseline comparison passes. F:F validation failure and F:A/F:E admissibility warnings reproduce on baseline; preserve them as known baseline scientific issues. Projection-transpose and cotangent discrepancies also reproduce on baseline and remain unresolved.
- The projected-cache revision key is implemented. Its mismatch predicate and broader lifecycle coverage are unverified; explicit invalidation remains in place. GPU/HIP and broad configuration coverage are unverified.
- P3A–P3B / G3 are integrated and pass within the representative CPU E:E/URANS case: stable outputs, reduced-system export and logical checkpoint match the G1 reference. The first differential exposed and corrected Q sign ordering; see `docs/rom/refactor_validation.md`. The reference's direct-POD warnings remain unresolved baseline scientific issues.
- G2 remains partially verified, not a scientific pass. Keep conservative explicit cache invalidations.
- P4A–P4C are integrated. Focused ownership, adjoint, closure and exact/projected sensitivity diagnostics pass. P4B/P4C independent boundary review found no arithmetic or ownership defect; the sensitivity diagnostic is now included in the aggregate target. The HDF5-enabled 2+2-rank E:E baseline comparison matches stable outputs, exports and checkpoint. Current E:E and F:E CPU comparisons match stable outputs, reduced-system exports and logical checkpoints; the F:E projection warnings reproduce. G4 remains partial pending full mapped-gradient/covector and refresh-lifecycle coverage. GPU/HIP remain unverified.
- P5A is integrated at `db9934d`: none/algebraic basis operations use the runtime transform interface, with projected retaining its existing spatial pressure projection. The transform JVP/VJP contract diagnostic passes (relative error `3.4694e-18`); the adaptive CPU smoke completes with eight modes. Its experimental algebraic-sensitivity warning remains, so this is not scientific validation. Root restored the missing unsteady-driver parameter check and made the smoke explicitly disable dealiasing and URANS closure. P5B is integrated at `56c7c77`: common transform operations cover none/algebraic/projected/vector-potential alternatives; the vector-potential alternative owns its native cache and exact-dedup maps. Focused CPU transform, VP wrapper, repeated prepare/free, and adaptive smoke checks pass. The E:E frozen-source repeat places observed output spread within baseline run-to-run variability. G5 remains UNVERIFIED; G2 stays partial and conservative explicit cache invalidation remains.

## Next work

Proceed to P6 closure ownership and reuse of existing functional/constraint machinery as one coherent component, preserving the accepted P5B transform boundary. Keep G4 partial, G2 partial and G5 unverified until their stated coverage exists. Preserve the F:E CPU equivalence evidence and known admissibility warning. Preserve known baseline scientific failures and do not seek a new F:F fixture solely for G2.

Key evidence: `docs/rom/refactor_validation.md`; architecture and known limitations: `.agents/DECISIONS.md` entries D022–D036. Do not repeat Phase 0 or search for an F:F fixture solely to close G2.
