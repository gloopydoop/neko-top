# ROM refactor progress

The canonical concise progress ledger is [.agents/PROGRESS.md](../../.agents/PROGRESS.md). This file is retained as a compatibility pointer; detailed frozen-baseline and numerical evidence remains in [refactor_validation.md](refactor_validation.md), and architecture/scientific decisions remain in `.agents/DECISIONS.md`.

Current package: P8 integrated validation. P7C is integrated at `1eb90e2`; focused CPU `dp` review/equivalence passed. Full diagnostics compilation passes after per-target module isolation. The final-SHA F:E CPU MPMD comparison using `prepare.env` was independently accepted as engineering equivalence; the remaining G2/G6/G7, F:F runtime, GPU/HIP and HPC limitations are tracked in [.agents/PROGRESS.md](../../.agents/PROGRESS.md) and [validation](refactor_validation.md).
