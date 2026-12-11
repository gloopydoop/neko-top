# Resume pointer

State: ACTIVE. Current production source: `adba3b9` on `ROM_REFACTOR_LUNA`; frozen baseline source: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Test clones/builds are under `/tmp`; the older sibling `neko-top-pod-restack` checkout remains unmodified.

## Status

- P1A/P1B/P1C and P2A/P2B/P2C implementation slices are integrated. P1 acceptance and the exercised CPU G1 scope passed.
- G2 is **partially verified, not a complete scientific pass**. The reviewed implementation slices show no candidate regression in exercised configurations. E:E CPU baseline comparison passes. F:F validation failure and F:A/F:E admissibility warnings reproduce on baseline; preserve them as known baseline scientific issues. Projection-transpose and cotangent discrepancies also reproduce on baseline and remain unresolved.
- The projected-cache revision key is implemented. Its mismatch predicate and broader lifecycle coverage are unverified; explicit invalidation remains in place. GPU/HIP and broad configuration coverage are unverified.
- P3A–P3B / G3 are now active. P4–P8 remain dependent on later architecture and verification.

## Next work

Implement a cohesive reduced-operator owner and common fixed/adaptive assembly path, reusing existing `rom_assembly` kernels and preserving trial/test, quadrature-weight, scalar metric, lift, host/device, and MPI contracts. Keep explicit invalidations until the revision-key behavior is directly verified. Use focused CPU builds/tests during implementation and run the representative frozen-baseline comparison after the component is integrated.

Key evidence: `docs/rom/refactor_validation.md`; architecture and known limitations: `.agents/DECISIONS.md` entries D022–D031. Do not repeat Phase 0 or search for an F:F fixture solely to close G2.
