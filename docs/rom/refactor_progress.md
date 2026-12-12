# ROM refactor progress

The refactor remains **active**. The canonical package and gate ledger is
[.agents/PROGRESS.md](../../.agents/PROGRESS.md); implementation decisions are
in [.agents/DECISIONS.md](../../.agents/DECISIONS.md), and frozen-baseline and
numerical evidence is in [refactor_validation.md](refactor_validation.md).

The integrated CPU architecture now has concrete owners for trial/test basis
storage, projection, reconstruction, metrics, transforms and reference
lifecycle; fixed/adaptive spatial operators; closure-specific configuration
and fitting; objective definitions and volume constraints; sensitivity; dense
algebra; and ROM IO. `rom_config` and the production modules are grouped under
the basis, operators, schemes, closures, objectives, sensitivity, math and IO
directories. Recent CPU cleanups removed unused assembly storage and the
obsolete BDF1 closure alias. The latest implementation SHA is recorded in the
canonical ledger.

Remaining work is substantive. The large problem routines still need review for
any mathematical responsibility or duplicated assembly that can move behind a
narrow owner API without passing the whole problem object. Fixed/constrained
production assembly and streamed memory/eddy/spatial closure fits still need
the applicable integrated CPU comparisons. G2, G6, G7 and G8 remain partial;
GPU/HIP and HPC coverage remain unverified. These gaps do not block unrelated
CPU architecture work. No completion or unverified accelerator claim is made.
