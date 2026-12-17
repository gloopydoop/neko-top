# Resume pointer

Authoritative requirements: [`FINAL_ARCHITECTURAL_REFACTOR.md`](../docs/rom/FINAL_ARCHITECTURAL_REFACTOR.md). Re-read the complete document on resume and before each major package.

The only active requirement checklist is in the [canonical progress ledger](../docs/rom/refactor_progress.md). Detailed prior verification is in [validation](../docs/rom/refactor_validation.md); historical decisions are in [DECISIONS.md](DECISIONS.md).

Branch: `ROM_REFACTOR_LUNA`; resume from the live Git HEAD. A focused repair now removes the `76a063c` dependency on Neko's private `global=.false.` additions and compiles Neko-TOP against unmodified Neko parent revision `445b58032f946ff39eb0aea00192ff8e89da17b7`. CUDA one-/two-rank operator equivalence checks pass. HIP/LUMI remains unverified. See decisions D257–D258 and the latest validation entry. The broader ROM architectural checklist remains partial; continue with its unresolved integrated numerical checks, closure composition, basis provenance/ownership, optimizer workflow/public-state cleanup, and final source acceptance review. Preserve unrelated user files.
