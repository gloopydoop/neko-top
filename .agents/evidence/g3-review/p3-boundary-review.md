# P3/G3 boundary review

Reviewer: Luna High, read-only review of integrated `rom_operators_t` and the
sign-order correction at `e187ffd`.

- The common forward helper negates velocity convection immediately after its
  assembly and before optional scalar transport. The adaptive path therefore
  preserves velocity-Q → sign → scalar-Q ordering.
- Fixed initialization calls the helper for velocity first, performs enriched
  assembly into separate linear/constant/implicit storage, then calls the
  helper for scalar contributions with `velocity_terms=.false.`. Moving the
  sign operation before the enriched call is equivalent because that call does
  not receive or mutate `quad_local`.
- GL/GLL selections and enriched test-space mode inputs are consistent with
  the pre-P3 assembly calls.
- The cache diagnostic calls the production reuse predicate and covers value
  and storage revisions, ranks, backend/dealias eligibility, copying and
  invalidation. It does not cover live `rom_problem_t` cache-key plumbing.

Source-level ordering finding is resolved. Final G3 status still depends on the
corrected 2+2-rank CPU differential. Direct-POD admissibility warnings remain
known baseline scientific issues; G2 is not a scientific pass.
