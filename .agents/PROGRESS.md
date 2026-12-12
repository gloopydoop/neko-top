# Resume pointer

Active task: complete the Neko-TOP ROM refactor after P8, preserving existing
scientific behavior. The canonical phase/gate ledger is
[docs/rom/refactor_progress.md](../docs/rom/refactor_progress.md); detailed
commands and numerical evidence are in `docs/rom/refactor_validation.md`, and
accepted interface decisions are in this file's sibling `DECISIONS.md`.

Current branch: `ROM_REFACTOR_LUNA`. Latest source implementation: `6307367`.
The next package is the narrow ownership/de-duplication review of
`rom_problem_assemble_fixed` and `rom_problem_reassemble_adaptive_operators`,
then remaining sensitivity/transform work in `rom_problem_add_adaptive_mode_density`
and `rom_problem_update_adaptive_modes`. Keep working serially in the existing
CPU checkout; preserve all untracked user artifacts. Current gate states and
open integration resources are in the canonical ledger. Do not repeat a full
regression after mechanical changes; use targeted CPU checks and integrated
comparisons at major boundaries.

- Architecture continuation, commit pending: replace copy-then-divide scalar diffusivity setup with linked Neko `field_invcol3`, retaining `rho*cp`, division order and vector conversion. CPU mini-app builds; scalar transport and nonorthogonal regressions pass. Streamed production setup runtime and performance are unclaimed.

Latest bounded source change: `field_invcol3` now forms the scalar diffusivity field without copying `lambda_tot`; see the validation ledger. Continue with the first unfinished package in `docs/rom/refactor_progress.md`.

The scalar diffusivity field operation now has direct regression coverage in `ROM_rugby_ball_cpu_assembly_regression_diagnostic`: on the one-rank CPU fixture `field_invcol3` vs copy/`field_invcol2` relative error is `0.0`; full assembly equivalence exits 0 under `5e-13`.

The scalar diffusivity field assertion and full CPU assembly regression also pass on two ranks (`OMP_NUM_THREADS=1`): field relative error `0.0`, packed-vs-legacy tolerance `5e-13`, exit 0. Output artifacts are under `/tmp/rom_cpu_assembly_field_invcol3_2rank.*`.
