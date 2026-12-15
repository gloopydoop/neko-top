# Resume pointer

Authoritative requirements: [`FINAL_ARCHITECTURAL_REFACTOR.md`](../docs/rom/FINAL_ARCHITECTURAL_REFACTOR.md). Re-read the complete document on resume and before each major package.

The only active requirement checklist is in the [canonical progress ledger](../docs/rom/refactor_progress.md). Detailed prior verification is in [validation](../docs/rom/refactor_validation.md); historical decisions are in [DECISIONS.md](DECISIONS.md).

Branch: `ROM_REFACTOR_LUNA`; resume from the live Git HEAD. Latest integrated source commit `76a063c` makes ROM GPU contractions rank local and consistently uses packed MPI reductions; linked Neko commit `4597eb8` adds the optional device-local API. CPU/CUDA checks pass; HIP compile/runtime remains unverified. Validation is recorded in `docs/rom/refactor_validation.md`. Current diagnostics additionally verify shared equal-space GL mode/gradient storage. All architectural checklist groups remain partial. Preserve existing untracked user instructions, archives, CASE outputs, and closure CSVs. Continue with unresolved integrated numerical checks, auxiliary/time-varying closure composition, basis provenance/ownership, HIP contraction build coverage, optimizer workflow/public-state cleanup, and final source acceptance review. Current working estimate is roughly 65%; do not treat it as a completion claim.
