# Resume pointer

Active task: complete the Neko-TOP ROM refactor after P8, preserving existing
scientific behavior. The canonical phase/gate ledger is
[docs/rom/refactor_progress.md](../docs/rom/refactor_progress.md); detailed
commands and numerical evidence are in `docs/rom/refactor_validation.md`, and
accepted interface decisions are in this file's sibling `DECISIONS.md`.

Current branch: `ROM_REFACTOR_LUNA`. Latest source implementation: pending D149 integration on `bdc76bc`.
The fixed/adaptive assembly review found their shared basis metrics and spatial
kernel are already owned by components; the remaining branches encode distinct
policies. Closure value checks, active basis metric validation, volume
constraint scaling and adaptive reduced-block storage now reside with their
owners. Continue targeted CPU closure/operator owner diagnostics and the open
G2/G3/G6/G8 integration evidence. Keep working serially in the existing
CPU checkout; preserve all untracked user artifacts. Current gate states and
open integration resources are in the canonical ledger. Do not repeat a full
regression after mechanical changes; use targeted CPU checks and integrated
comparisons at major boundaries.

- Architecture continuation, commit pending: replace copy-then-divide scalar diffusivity setup with linked Neko `field_invcol3`, retaining `rho*cp`, division order and vector conversion. CPU mini-app builds; scalar transport and nonorthogonal regressions pass. Streamed production setup runtime and performance are unclaimed.

Latest bounded source change: `field_invcol3` now forms the scalar diffusivity field without copying `lambda_tot`; see the validation ledger. Continue with the first unfinished package in `docs/rom/refactor_progress.md`.

The scalar diffusivity field operation now has direct regression coverage in `ROM_rugby_ball_cpu_assembly_regression_diagnostic`: on the one-rank CPU fixture `field_invcol3` vs copy/`field_invcol2` relative error is `0.0`; full assembly equivalence exits 0 under `5e-13`.

The scalar diffusivity field assertion and full CPU assembly regression also pass on two ranks (`OMP_NUM_THREADS=1`): field relative error `0.0`, packed-vs-legacy tolerance `5e-13`, exit 0. Output artifacts are under `/tmp/rom_cpu_assembly_field_invcol3_2rank.*`.

Volume constraint integration is now owned by `rom_volume_constraint_t%evaluate`; candidate Brinkman and objective assembly retain same-shape reduced storage. Focused one-rank CPU objective and assembly regressions pass; details are in the canonical validation ledger.
Reduced model operators, adaptive cotangents and vector-potential products, curl fields and correction vectors now retain reusable storage. Physical density writes directly into the caller's vector, and fixed/adaptive assembly reuses same-rank initial-state storage. Nonorthogonal sensitivity, adaptive algebraic smoke and vector-potential owner diagnostics pass; ROM vector-potential directional execution remains unverified because its available fixture fails during Poisson setup.

Adaptive candidate updates no longer request the unused fourth transform field
or diagnostic fields when diagnostics are disabled. The modified `neko-top`
target and adaptive smoke diagnostic build; the one-rank smoke exits 0 with 8
modes and objective `1.88349396E+01`. The existing experimental algebraic
warning remains; this is not derivative verification.

Adaptive operator reassembly retains same-rank reduced blocks until the
operator owner replaces them. One-rank smoke output is unchanged, and the
operator owner diagnostic passes same-rank replacement and rank-change checks.

Candidate forward/enriched Brinkman and objective matrices now share one
shape-aware preparation API with value reset. The operator owner diagnostic
and adaptive smoke pass; closure owner diagnostics pass for memory, spatial,
and URANS projections.
Projected convection cache refresh retains same-rank storage and its diagnostic verifies value replacement and rank-change rebuild.

Vector-potential adaptive sensitivity now retains its three transform cotangent
vectors in the sensitivity workspace. CPU lifecycle, nonorthogonal F:A and
adaptive smoke checks pass; GPU and full vector-potential ROM sensitivity remain
unverified. Continue from the canonical ledger's first unfinished integration
evidence; do not close G2/G4–G8.
