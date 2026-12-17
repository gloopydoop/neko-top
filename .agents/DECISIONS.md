# Decision log (root only)

D000 — Execution policy: Luna Medium orchestrator, Luna High leaf roles, one worker normally, two max, no nested agents or automatic higher-model escalation. Use automated regression evidence and mandatory independent reviews at high-risk gates. No science change authorised by this decision.
D001 — Technical authority: preserve the original specification's scientific contracts and G0–G8; revised section 14 and WORKFLOW govern delegation. The live linked Neko source is authoritative for API availability and discrete semantics. No proposed type/file name is mandatory if an existing cohesive abstraction is better.
D002 — 2026-12-10 / P0 / superseded by D003: G0 baseline evidence may only use artifacts produced from the exact current ROM source/case/dependency state. This rejected the then-known `results/NO_CHANGE/ROM_low_Re_mini` output (`0abcb621…`, different case and `rom_problem.f90` checksum). That rejection does not apply to the subsequently identified production campaign; see D003 and its evidence. Scientific impact: none.
D003 — 2026-12-10 / P0 / accepted: The corrected sibling path contains a frozen E:E rank-4+4 CUDA campaign (`production_20261209-171402_Ju6NHV/01_r4_none_i1_p1_f0`). The four committed ROM-source deltas from recorded `c9915d…` to baseline `ca42fea…` are inactive or logging-only for this case. Since provenance is `c9915d…-dirty`, the exact run-time tree cannot be reconstructed; use only as a qualified historical schema/reference artifact, not an exact-source or CPU oracle. Independently reviewed evidence: `.agents/evidence/g0-baseline/sibling-run-review.md`. Overall G0 remains UNVERIFIED for exact-source spatial and current-backend coverage. Limited P1C dense algebra work may proceed using exact-source dense CPU tests and does not rely on this artifact; this is not a G0 PASS or a waiver of later gates. Scientific impact: none. Follow-up: P0 remains open for spatial exact-source coverage; keep unverified coverage visible through G8.
D004 — 2026-12-10 / P1A / accepted: With G0 still UNVERIFIED, only a first mechanical facade slice is authorized to proceed: expose compact already-computed scalar evaluation diagnostics and replace the optimizer's corresponding direct reads, while preserving all evaluation/call order and logging. No formula, flag, decision, or output schema changes. This is safe independent work under the WORKFLOW limited-scope rule and is not a G0 waiver or P1A completion. Stop if the facade requires broader or numerical edits. Evidence target: exact CPU build and frozen dense smoke; spatial optimizer behavior remains UNVERIFIED. Consumers: subsequent P1A slices and output extraction.
D005 — 2026-12-10 / P1A / accepted: A second mechanical slice may group read-only optimizer control/configuration values into a derived policy view and replace matching optimizer reads; adaptive freeze may use only named begin/end diagnostic operations if the existing save/restore is preserved. No arithmetic, branch condition, call order, configuration, or log changes. Keep paths (P1B), timing/performance diagnostics and unrelated controls out of the policy view. This remains limited independent work under UNVERIFIED G0 and does not complete P1A/G1. Stop if values do not have one coherent configuration owner.
D006 — 2026-12-10 / P1A / accepted: A separate read-only performance metrics view may group the timing and cache/potential counters already serialized by `rom_optimizer_write_performance`. Replace only direct field reads; preserve timer placement, collective packing/reduction order, columns, and precision conversion. Output-directory/lifecycle controls stay in P1B. No numerical or runtime decisions may change. This is another limited mechanical slice under UNVERIFIED G0, not P1A/G1 completion.
D007 — 2026-12-10 / P1B / accepted: Begin a bounded mechanical extraction of BDF1 reduced-system model export and its CSV/logical writers from `rom_model` into a cohesive output module, consuming the already-agreed model/evaluation contracts. Preserve exact filenames, metadata, numeric formatting, write timing, failure export behavior, and replay data. No arithmetic or numerical order changes. G0 spatial provenance remains UNVERIFIED, so this sub-slice is accepted only as an output-code move against the existing replay fixture and deterministic dense checks; it does not pass P1B or G1. Stop if preserving call schedule/schema requires a new broad context or algorithm change.
D008 — 2026-12-10 / P1B / accepted: Continue with problem-owned reduced-system and reference-trajectory export routines. Extract their file-format work into a focused output module using a cohesive read-only export view or explicit arguments; never pass `rom_problem_t` itself or change the device-to-host copies, rank participation/barrier schedule, physical/GLL row order, ABI precision, metadata, or writer timing. This is output-only work permitted under UNVERIFIED G0; exact spatial current-source output comparison remains open and no schema equivalence is claimed until tested. Stop rather than introduce a general context or duplicated production kernels.
D009 — 2026-12-10 / P1B / superseded by D010: Next P1B slice establishes one cohesive ROM output owner for Neko field-output objects, physical output fields, directories/iteration indices and their lifecycle/writers. Numerical kernels remain in problem/basis/model owners and pass explicit data or small purpose-built read views; never pass `rom_problem_t` or make a universal output context. Preserve field stream names/schedule, output root/outer/inner directories, rank semantics, data precision, state reconstruction and all CSV/JSON schemas. Keep public problem entry points as thin delegates only while live optimizer/test callers require them. Exact spatial output runtime was still unverified at the time and D010 records the later available CPU evidence.
D010 — 2026-12-10 / P0-G1 / accepted: Close G0 for the available CPU baseline and G1 for the implemented P1 scope after the isolated 100-step `ROM_low_Re_mini` E:E/URANS baseline/candidate run, exact non-timing outputs and HDF5 logical state, exported BDF1 replay, dense manufactured checks, build, and earlier P1B review all pass. The run uses shortened horizon and one outer/inner iteration; it does not cover the full legal configuration matrix. Keep other basis pairs/transforms/closures and GPU/HIP explicitly UNVERIFIED. G0 status means the prescribed available baseline inventories/artifacts are recorded and the relevant available CPU checks passed, not that every matrix row ran. Evidence: `docs/rom/refactor_validation.md`; source baseline `ca42fea…`, candidate `1bcb50e…`, integrated documentation HEAD `422c368…`. Scientific impact: none. This opens P2A only within the stated limitations; G2 remains mandatory.
D011 — 2026-12-10 / P2A / accepted: Stage basis ownership by first moving the existing storage and metadata under one concrete `rom_basis_t` owner, preserving all materialized role-specific representations and direct numerical call order. Record why each retained representation differs by projection/BC/role. Delay E-deduplication and selection-aware numerical consumer migration until a separate reviewed slice; section 6.1 directs initial adoption before layout changes. No projection, metric, assembly, transform, or closure edits in this stage. Evidence prerequisite: P0/G0 and P1/G1 available CPU PASS at `827ab59…`; P2A base `827ab5975ab9e862663ef3199b9def344b0d49a0`. G2 remains open; it must later verify provenance, coordinate selections, no redundant identical representations where safely eliminated, lifecycle, memory/device lifetime, and numerical equivalence.
D012 — 2026-12-10 / P2A / accepted: Integrate staged basis storage owner at `99897a1bbc665670b5e34940d1d4944eed643711` after root diff/lifecycle review, integrated CPU build, focused smoke/diagnostic checks, and 100-step baseline/candidate E:E/URANS comparison with identical non-timing outputs and HDF5 logical state; BDF1 replay trajectory is byte-identical. This passes P2A storage ownership only. Materialized roles remain and G2 is not passed; P2B reception/projection separation and P2C lift/quadrature/revision work plus independent review remain required. No scientific changes. Evidence: `docs/rom/refactor_validation.md`; implementer commits `d7161fc…`, `c4c9daf…`.
D013 — 2026-12-10 / P2B / accepted: Move only `rom_receive_basis` and `rom_receive_petrov_bases` from `rom_basis_handoff` to `rom_basis_reader`, preserving the existing state-recovery hooks, header/payload sequence, rank participation and field reshape. No stream ABI, schedule, projection, or numerical change. Integrated at `dbadc84` after root diff review, CPU build/smoke, and 100-step E:E/URANS MPMD comparison. HDF5 logical state, non-timing outputs, 53-file reduced-system export, and BDF1 replay match baseline. This verifies the reader slice only; P2B remains incomplete and G2 remains open. Scientific impact: none. Evidence and the diagnostic CLI limitation are in `docs/rom/refactor_validation.md`. Next: projection decomposition/ownership, then P2C and G2 review.
D014 — 2026-12-10 / P2B / accepted: Extract the existing backend-aware B/B-inverse and weighted norm helpers, velocity BC adapter, divergence/BC/weak-continuity checks, and rank/provenance path/report routines into `rom_projection_metrics`. Keep these shared primitives with the metrics that depend on them to avoid a module cycle and duplicated kernels. All 11 procedure bodies are byte-identical to source base `4361cd2`; linked Neko operator/field/projector contracts were checked. Integrated at `28b571a`; Release CPU build, dense smoke, and captured 2+2-rank 100-step E:E/URANS comparison passed (launcher exit 0, `validated`; non-timing CSVs, HDF5 logical state, 53-file export and BDF1 replay match baseline). No formula, output schema, solver or schedule change. The focused projection-transpose diagnostic compiled but its 1,536-element/331,776-point runtime was stopped after 4m25s CPU-bound and remains UNVERIFIED. P2B and G2 remain open for the main projection decomposition, P2C and independent review. Evidence: `docs/rom/refactor_validation.md`.
D015 — 2026-12-10 / P2B / accepted: Move solver-facing basis projection implementation into a source-independent `rom_basis_projection` module; retain `rom_basis_handoff` as the existing public compatibility facade that re-exports reader/projector entry points for current solver/test callers. The reader remains the only module that knows `state_recover`. This establishes reception/processing direction before decomposing the large pressure/velocity routine; do not alter its algorithm in this slice. No scientific changes. Base `ad052ae`; affected symbols are the existing public `rom_basis_handoff` projection API and all implementation routines. Acceptance: exact API/call schedule and numerical behavior, CPU build/smoke, and the same available mini MPMD differential. P2B/G2 remain open pending the internal projection stage split, P2C and independent review.
D016 — 2026-12-10 / P2B / accepted: Integrate the source-independent projection module at `f7b97f9`. The handoff facade preserves the prior 11 public projection symbols and re-exports the reader receive entry points; the 14 moved procedure bodies match the base with comments excluded, the projector has no `state_recover` import, and provenance CSV strings remain unchanged. CPU build and BDF1 smoke pass; captured 2+2-rank mini MPMD run exits 0 with `validated`. Non-timing outputs, HDF5 logical state, reduced-system tree and BDF1 replay match baseline. No scientific changes. This passes only the module-boundary slice; `project_rom_basis_pnpn` still needs its setup/lifetime, per-column action, checks and reporting split. P2B/G2 remain open; see `docs/rom/refactor_validation.md`.
D017 — 2026-12-10 / P2B / accepted: Extract only aggregate pressure/continuity/BC admissibility rank reporting into private `rom_projection_admissibility_report` at `1753db8`. Preserve the exact count expression, rank calls/reasons, output ordering, and all per-mode decisions/fallbacks in the caller. Integrated CPU build/smoke and captured 2+2-rank mini MPMD run pass (exit 0, `validated`; non-timing output/HDF5/reduced export/replay match). This verifies one internal reporting boundary only. Projection scratch ownership, per-mode pressure/velocity action, norm checks and final orthogonalization/rank handling remain. No scientific changes. Evidence: `docs/rom/refactor_validation.md`.
D018 — 2026-12-10 / P2B / accepted: Give `project_rom_basis_pnpn`'s Neko scratch fields and their scratch-registry indices one private `rom_projection_scratch_t` owner in `rom_basis_projection`. The owner is limited to acquired field pointers/IDs and explicit acquire/relinquish lifecycle; keep `fluid`, solver settings, `rom_projection_ax_t`, event, mass/basis buffers and metric arrays outside it. Preserve field request order, initialization point, release order, host/device copies and all operation ordering. Avoid a generic projection context. Base `e79eccd`; accept only a mechanical ownership change with isolated build/smoke and root integrated mini differential. The per-mode projection action and remaining stage split stay open; no scientific changes.
D019 — 2026-12-10 / P2B / rejected: Do not extract the per-mode pressure solve/residual block from `project_rom_basis_pnpn` as a standalone helper in its current form. Inspection at base `d74381ee7a9a3a9106772c50c5699c8d11aa0000` found the pressure work fields are immediately reused by operator/gradient consistency and velocity-correction diagnostics; a helper would need roughly 14 field arguments and 10+ diagnostic outputs, or split lifetimes across caller/helper. That violates the cohesive-owner rule. Worker `/root/p2b_projdiag` made no source changes and ran no tests. Scientific impact: none. Continue with a better-bounded stage; this is not a waiver of P2B/G2.
D020 — 2026-12-10 / P2B / accepted: Initialize `u_zero`, `v_zero`, and `w_zero` in `rom_projection_scratch_acquire` immediately after its final field request. This makes the scratch owner responsible for initializing its owned zero fields; caller validation/KSP configuration, projector initialization and acquire/cleanup ordering remain unchanged. The normalized acquire/caller sequence matches the base, and the change is integrated at `62c3f42`. CPU build/smoke and the exact-SHA 2+2-rank mini differential passed; non-timing CSV data, HDF5 logical state, reduced-system exports and BDF1 replay match baseline. No scientific changes; P2B/G2 remain open.
D021 — 2026-12-10 / P2B / accepted: Extract one mode's basis staging, pressure/velocity continuity projection, norm checks and pressure-pass logging from `project_rom_basis_pnpn` into private `rom_project_basis_mode`, using the existing scratch owner and a purpose-built per-mode diagnostics record. Caller retains aggregate admissibility, CSV/failure reporting, fallback, rank decisions and final orthogonalization. The action body is exactly equal to base after normalizing result-field names; no formula, solver, BC, event, copy, or call order changed. Integrated at `587c751`; CPU build/smoke and 2+2-rank mini differential pass, with all non-timing output/HDF5/reduced replay checks matching baseline. No scientific changes. The larger projection transpose diagnostic remains UNVERIFIED; P2B/G2 remain open.

Append concise entries:
- ID, date/phase, status (proposed/accepted/rejected/superseded)
- Decision, affected interface/owner, reason and alternatives
- Source symbol / baseline SHA / test evidence
- Scientific impact and authorisation (if any)
- Consumers, migration consequences, follow-up package

Do not record an implementation assumption as a verified fact. Preserve superseded decisions for provenance. Only root changes this file.

D022 — 2026-12-10 / P2B diagnostic / accepted: On the temporary eight-element mesh generated for `ROM_low_Re_mini` dimensions, both frozen source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` and candidate `587c751` produce the same projection-transpose diagnostic failure: relative error `3.2554e-2` against `1e-6`, with matching solve metrics, idempotence, and BC residual. The no-KSP projection pairing diagnostic passes on both; CSV SHA-256 is `8316451055f4767e349a2c54556e59c9038ae2dbb4fa51485bc6e0719596c8ec`. Treat transpose failure as pre-existing baseline behavior, not a refactor regression; do not change projection mathematics under this refactor. P2B/G2 remain open and the transpose property is unverified/known failing. Evidence: `docs/rom/refactor_validation.md` and `/tmp/neko-top-g2-p2b-projection-checks-mini/` with isolated builds under `/tmp`.

D023 — 2026-12-10 / P2C / accepted: Move GLL velocity/scalar lift vector staging and gradients under existing `rom_lift_t`; keep the same materialized host representations, original refresh/free call positions and order, numerical consumers, and the export view pointer contract. GL data remains owned by `rom_overintegration_t`. Integrated at `793daaa` from base `587c751`; the source diff matches the isolated worker tree byte-for-byte. Fresh Release CPU build of `neko-top`, `rom_model_smoke`, and `ROM_low_Re_mini` passed; smoke passed. The 2+2-rank mini run on the cloned case exits 0 and reaches `validated`; the same 107 scientific files were produced compared with `587c751`, with byte differences limited to checkpoint container and four timing-bearing CSVs plus run log. All 11 HDF5 datasets/attributes match logically; all 73 `rom_output` files exist and reduced-system tree matches bytewise; BDF1 replay trajectory is byte-identical with 101 rows. No scientific changes. This accepts the lift staging slice only; revision/invalidation and broader P2C/G2 requirements remain. Evidence: `docs/rom/refactor_validation.md` and `/tmp/neko-top-g2-p2c-lift-stage-openmpi-587c751/`.
D024 — 2026-12-10 / P2C / accepted implementation slice: Add monotonic 64-bit active-value and storage revisions to `rom_basis_t`, with marks at completed fixed/adaptive materialization and active storage rebuild/release sites. Key the projected convection cache on both revisions while preserving the original eligibility restrictions, rank keys and cache-shape guard. This addresses same-rank value/order changes without hashing distributed fields or changing assembly math. Integrated at `adba3b9` from `793daaa`; isolated Release targets `neko-top`, `rom_model_smoke`, and `ROM_low_Re_mini` build, smoke passes. No direct same-rank reinitialization target exists. Exact-source `adba3b9` 2+2-rank mini MPMD exits 0 and reaches `validated`; non-timing output columns and all 11 HDF5 datasets/attributes match, the reduced-system tree is byte-identical, and the 101-row finite BDF1 replay trajectory is byte-identical to `793daaa`. This verifies the revision-key slice only; no full P2C/G2 claim. Evidence: `/tmp/neko-top-g2-p2c-revision-adba3b9/` and `docs/rom/refactor_validation.md`.

D025 — 2026-12-10 / G2 / review recorded: Independent Luna High review of production `adba3b9` finds no candidate regression in the reviewed P2A storage, P2B projection and P2C lift/revision slices. Those implementation slices pass within their tested scope; G2 remains UNVERIFIED. The transpose diagnostic is a baseline failure (`3.2554e-2` vs `1e-6` on baseline and candidate), and same-rank refresh/reordering, A→B→A, repeated lifecycle, memory/device lifetime, full legal matrix and GPU/HIP checks remain open. Do not mark G2 PASS or alter scientific projection math under this refactor. Full review: `.agents/evidence/g2-review/p2a-p2c-independent-review.md`.

D026 — 2026-12-10 / P2B diagnostic / accepted as diagnostic evidence only: Add a non-production cotangent pairing diagnostic to compare local `B*y` and `GS_ADD(B*y)` inputs against `B*P(y)`, while asserting only primal mass-pairing symmetry. With diagnostic-only pressure solver settings (`1e-12`, zero relative tolerance, 1600 iterations), primal pairing relative error is `3.2525e-13`; local `B*y` relative error is `9.9903e-2`; gathered `B*y` relative error is `3.3639e-15`. All four Schur solves converged. Identical CSVs (SHA-256 `ec426100742e2fbe84e03d7670c692d285f4c7e339d435328b809dbe4fd065c7`) from frozen baseline `ca42fea…` and candidate `adba3b9` establish this discrepancy predates the refactor. The result does not determine the intended caller representation; production callsite uses `cdtp`-weighted local contributions, and any correction requires a separate scientific decision. No production mathematics changed; G2 remains UNVERIFIED. Evidence: `docs/rom/refactor_validation.md`; builds/runs under `/tmp/neko-top-g2-cotangent-*`.

D027 — 2026-12-10 / G2 / accepted as limited configuration equivalence evidence: Run the eight-element F:F mini case (`forward`/`forward`, pressure admissibility projection, 100 steps) on baseline `ca42fea…` and candidate `adba3b9` in separate clones. Validation CSVs are byte-identical (SHA-256 `328f81ec…`); both fail full-order validation with objective error `1.5877396e-4` and gradient error `7.2990246e-2`. Stable optimization/performance columns and all 18 checkpoint objects match; ROM output differences are limited to three timing fields in two objective diagnostics. The run proves equivalence for this tested F:F path but does not pass its validation criterion or G2. An earlier direct-POD attempt is excluded because it emitted the configured nonadmissibility warning and has no baseline comparison. No scientific change authorized. Evidence and isolated runner details: `docs/rom/refactor_validation.md`, `/tmp/neko-top-g2-matrix-ff-pressure{,-base}/`.

D028 — 2026-12-10 / G2 / accepted as limited configuration equivalence evidence: Run the eight-element F:A mini case (`forward`/`enriched`, closure off, pressure admissibility projection, 100 steps) on baseline `ca42fea…` and candidate `adba3b9` in separate clones. Validation CSVs are byte-identical (SHA-256 `cfd37150…`), and both record `validation_passed=T` with objective error `3.9575701e-3` and gradient error `1.7943498e-2`. Both runs emit forward and adjoint projection warnings that the scientific gate was not met and the ROM is not validated. Stable CSV values and all 18 checkpoint objects match; ROM output differences are limited to three timing fields in two objective diagnostics. This is equivalence evidence only, not a scientific validation or G2 pass. No scientific change authorized. Evidence: `/tmp/neko-top-g2-matrix-fa-{candidate,baseline}/` and `docs/rom/refactor_validation.md`.

D029 — 2026-12-10 / G2 / accepted as limited configuration equivalence evidence: Run the eight-element F:E mini case (`forward`/`enriched`, closure off, pressure admissibility projection, 100 steps) on baseline `ca42fea…` and candidate `adba3b9` in separate clones. Validation CSVs are byte-identical (SHA-256 `426508f9…`), and both record `validation_passed=T` with objective error `3.8744582e-3` and gradient error `1.6824483e-2`. Both runs emit forward and adjoint projection warnings that the scientific gate was not met and the ROM is not validated. Stable optimization/performance columns and all 17 checkpoint objects match; ROM output differences are limited to three timing fields in two objective diagnostics. This is equivalence evidence only, not a scientific validation or G2 pass. No scientific change authorized. Evidence: `/tmp/neko-top-g2-matrix-fe-{candidate,baseline}/` and `docs/rom/refactor_validation.md`.

D030 — 2026-12-10 / G2 / accepted as repeated same-rank refresh evidence only: Increased the isolated F:E `ROM_low_Re_mini` case to two outer iterations, keeping all other settings identical (case SHA-256 `bb16c04324f5b657772089778b5c58dedd6582f25f9e92ca0c13428ba7f7178a`). Candidate `adba3b9` and frozen baseline `ca42fea…` each performed two live basis handoffs with raw forward/adjoint mode counts 8/1 in both iterations. The projected-tensor metric shows miss then hit in each outer iteration on both source revisions. Candidate/baseline validation CSVs are byte-identical (SHA-256 `53fb5052…`); both validation rows are T, but both iterations emit forward and adjoint admissibility warnings and optimizer ends after the requested two iterations without convergence. All stable optimization/performance columns match; all ten streamed basis `.npy` files and POD singular/time-coefficient CSVs match bytewise; both checkpoint files have all 17 logical objects, datasets and attributes equal. The 132-file `rom_output` trees have identical paths; byte differences are only four objective diagnostic files with timing fields. This exercises repeated same-rank outer refresh/handoff and per-cycle cache reuse on CPU; explicit `rom_problem_refresh` invalidation still means it does not directly test revision-key mismatch after an unannounced in-place value mutation, A→B→A selection ordering, repeated free/init, memory high-water or device lifetime. The admissibility warnings keep this engineering-equivalence evidence only; G2 remains UNVERIFIED. Evidence: `/tmp/neko-top-g2-repeat-refresh-{candidate,baseline}/` and `docs/rom/refactor_validation.md`.

D031 — 2026-12-10 / G2 / independent review recorded: Luna High read-only review of the two-outer-iteration F:E evidence confirms changed basis values at stable raw ranks (8/1), matching candidate/baseline basis files, projection diagnostics and rank provenance, identical validation CSV, stable outputs and logical checkpoints, and per-iteration cache miss/hit. The repeated same-rank refresh path passes within this CPU case. The revision-key comparison remains unverified because `rom_problem_refresh` explicitly invalidates before reassembly. Selection-order A→B→A, repeated initialization/free, memory high-water, device lifetime, broader legal matrix, GPU/HIP, and overall G2 remain UNVERIFIED; projection warnings and nonconvergence make this engineering-only evidence. Review report was returned read-only in the root thread; artifacts are `/tmp/neko-top-g2-repeat-refresh-{candidate,baseline}/`.

D032 — 2026-12-10 / G2 diagnostic authorization: Add a bounded diagnostic-only A→B→A same-rank repeated `initialize_from_basis`/evaluation sequence on one live optimizer, reusing an existing production-gradient harness and an already admissible fixed-space fixture. The goal is to verify the supported rebuild/lifecycle path, numerical restoration, and cache invalidation/rebuild after explicit initialization; no production API or numerical behavior changes. Source inspection by the targeted Terra consultation confirms repeated fixed-space initialization frees/rebuilds basis and `rom_model` storage, resets the simulation, and must be followed by a full evaluation before reading objective/trajectory state. It explicitly clears projected-cache validity, so this diagnostic will not be represented as proof of the revision-key mismatch predicate. Stop if no accepted fixture can exercise it without projection warnings or if initialization readiness/lifetime contracts prove unsafe. G2 remains UNVERIFIED pending actual evidence and review.

D033 — 2026-12-10 / G2 diagnostic attempt stopped without edits: The existing `production_rom_gradient_diagnostic` cannot use the available F:E mini case because `initialize_from_basis` rejects dual-basis formulations. A F:F/direct-POD copy of that case (`/tmp/neko-top-g2-reinit-fixture-ff-directpod/ROM_low_Re_mini.case`, SHA-256 `7fbbda45be115b24f9ff293742c32aceb7c1ce63b2d5a250e4e8e309df5dfa25`) caused the harness to emit the explicit direct-POD nonadmissibility warning (`direct_pod ROM basis has nonzero assembled continuity residual`). It then exited 1 with `ROM scalar objective shape mismatch` because the reused scalar mini case retained a scalar-mixing objective; this case is not admissible G2 evidence. The assigned worker also built the existing diagnostic but its F:E manufactured-basis probe emitted a pressure projection warning and was rejected by the dual-basis initializer. No test or production files were changed. Per D032 stop condition, do not add a test hook or count either attempt. This diagnostic remains unverified. Under the revised execution directive, do not spend further time seeking a fixture solely to close G2; the unresolved revision-key and repeated-initialization checks do not block independent architectural work. Repeated same-rank MPMD refresh evidence D030 remains valid.

D034 — 2026-12-11 / P3/G3 / accepted within tested CPU scope: Introduce `rom_operators_t` as owner of coefficient-space reduced blocks/cache state and route fixed/adaptive spatial assembly through shared explicit-input methods while preserving existing basis/lift/quadrature owners and velocity-before-scalar tensor sign order. Focused diagnostics pass; the 2+2-rank G1 case matches all stable CSV values, the 53-file reduced-system export and 27 logical checkpoint objects. Independent boundary review clears the sign-order correction. This is equivalence evidence only; known direct-POD admissibility warnings and optimizer nonconvergence remain, G2 is not a scientific pass, and other configurations/backends remain unverified. Evidence: `docs/rom/refactor_validation.md`, `.agents/evidence/g3-review/p3-boundary-review.md`.

D035 — 2026-12-11 / P4A–P4B / accepted within exercised CPU scope: Keep the concrete BDF1 factor and trajectory under `rom_time_scheme`; move exact and independent projected adjoint recursions into `rom_adjoint` with explicit model/trajectory/factor inputs. Preserve equations and host-replicated dense semantics; the time-varying closure retains per-step factors. Focused diagnostics and one 2+2-rank frozen G1 CPU case match stable outputs, reduced-system export, and logical checkpoint. This does not pass full G4: cross-space FA/FE, physical/covector, refresh lifecycle and GPU/HIP remain unverified; G2 remains partial. Evidence: `docs/rom/refactor_validation.md` and `/tmp/neko-top-p4b-adjoint-candidate/`.

D036 — 2026-12-11 / P4C / accepted within exercised CPU scope: Extract replicated temporal correlations, raw unweighted physical density, and Brinkman mapping/average-SEM projection into `rom_sensitivity` with explicit basis, lift, coefficient-history and design inputs. Keep adaptive mode-motion contribution with `rom_problem` after raw density assembly. Preserve the native `map_backward` → `get_sensitivity` → `project_sensitivity` sequence and existing host/device copies. Focused exact/projected density tests, independent review, and HDF5-enabled 2+2-rank E:E comparison pass within scope. G4 remains partial pending FA/FE mapped-gradient/covector and lifecycle checks; G2 remains partial. Evidence: `docs/rom/refactor_validation.md`, `/tmp/neko-top-p4c-sensitivity-hdf5-candidate/`.

D037 — 2026-12-11 / P5A / accepted within focused CPU scope: Introduce runtime-selected `rom_basis_transform_t` alternatives for none/algebraic pointwise basis operations and exact algebraic density pullback; reuse algebraic pointwise scaling as the projected transform's pre-projection step. Keep pressure projection, vector-potential operations, basis storage/revisions, and lifecycle in their existing owners pending P5B. The transform contract JVP/VJP diagnostic passes at relative error `3.4694e-18`; the adaptive smoke completes with eight modes on the CPU mini case, while reporting the existing experimental/unverified algebraic sensitivity warning. This is implementation smoke only, not scientific validation. No formulas or scientific behavior changed; G2 remains partial. Evidence: `docs/rom/refactor_validation.md`, `/tmp/neko-top-p5a-transform-build/`, `/tmp/neko-top-p5a-algebraic-smoke/`.
D038 — 2026-12-11 / P5B / accepted within focused CPU scope: `rom_basis_transform_t` now owns reference design scaling and provides common column apply/pullback operations; none, algebraic, projected and vector-potential are runtime alternatives. The vector-potential alternative owns its native potential cache and exact-dedup maps/lifecycle, while retaining the existing native Poisson/Helmholtz, boundary, gradient and curl implementation. `rom_problem` delegates transform/cache work; conservative explicit cache invalidations remain. No discrete operator, weighting, host/device order or scientific policy changed. Integrated at `56c7c77`. Integrated Release CPU build and direct JVP/VJP, ownership/cache, manufactured VP wrapper, and eight-mode adaptive smoke pass; adaptive sensitivity remains experimental. An E:E frozen-source repeat shows candidate spatial POD/output spreads within baseline repeat variability. This accepts the architecture and focused operations only; G2 remains partial and G5 is UNVERIFIED pending full adaptive/sensitivity review and broader paths. Projection-transpose and admissibility failures remain unresolved baseline scientific issues; GPU/HIP remains unverified. Evidence: `docs/rom/refactor_validation.md`.
D039 — 2026-12-11 / P6A / accepted as a URANS ownership slice: `rom_urans_closure_t` in `rom_closures` owns streamed reference fields and their metadata, projection through the existing `rom_assembly` kernels, reduced knot operators/lifts, lifecycle and interpolation. The existing BDF1 diagnostic type remains a thin source-compatibility extension; model, integrator, adjoint and exporter consume the closure owner. Integrated at `6ab6477`, with knot-alias fix and direct projection diagnostic at `94800cb`. The projector copies knot times before reinitializing owned storage, avoiding deallocation while the source argument aliases the destination. Equations, operators, weighting, stream protocol and unsupported guards are unchanged. Release CPU app/diagnostic build, field-to-reduced projection ownership test (time/operator/lift errors all zero), time-varying BDF1/NumPy oracle, reduced BDF1 adjoint, reduced export and nonorthogonal dictionary diagnostic pass. G6/P6 remain partial: other closure owners and full production URANS handoff comparison are incomplete; GPU/HIP unverified. Evidence: `docs/rom/refactor_validation.md`.
D040 — 2026-12-11 / P6B / accepted within focused CPU scope: ROM now consumes objective kind/mask/window/scalar target through read-only definitions on the initialized native `problem_t` objectives; objective weights remain sourced from the existing ROM JSON for continuation compatibility. Full-order and ROM window predicates share the base functional endpoint rule while the FOM helper preserves dp/rp mixed precision. Release CPU build and one-rank adapter/time-window diagnostics pass. No full MPMD comparison was run. This does not close functional/constraint reuse or G6; volume-constraint delegation, closure owners, GPU/HIP remain open. No equations or science policies changed. Evidence: `docs/rom/refactor_validation.md`.
D041 — 2026-12-11 / P6B / accepted within focused CPU scope: `rom_memory_closure_t` owns the calibrated explicit/history matrices, fit configuration, SVD/ridge training operation and temporary fit evidence. `rom_problem` retains streamed reference projection, logging and export coordination. The original IMEX-BDF1 defect map, feature selection, interpolation, SVD cutoff, ridge filter, and output schemas are preserved. Synthetic one-rank CPU fits for history and temporal-only alternatives reproduce the manufactured defect map and exercise evidence cleanup. Full streamed-reference production fitting/comparison is unverified; other closures, native constraint reuse, G6, and GPU/HIP remain open. Evidence: `docs/rom/refactor_validation.md`.
D042 — 2026-12-11 / P6B / accepted within focused CPU scope: `rom_eddy_viscosity_closure_t` owns the frozen ratio, objective inclusion flag, calibration metadata, and the shared homogeneous implicit-block and viscous-energy contributions used by the forward and enriched models. Streamed-reference calibration remains coordinated in `rom_problem` because it requires trajectory/model search and objective-window context. One-rank CPU checks pass for both nonzero and disabled contributions; the full calibration path and candidate/baseline production comparison remain unverified. No equation or objective policy changed. Evidence: `docs/rom/refactor_validation.md`.
D043 — 2026-12-11 / P6B / accepted within focused CPU scope: `rom_spatial_closure_t` owns the weighted SVD spatial fit, forward-family reduced operator and fit evidence/CSV outputs; `rom_problem` coordinates high-rank reference reconstruction and residual assembly. A manufactured one-rank CPU test recovers the exact forward-family operator and checks CSV creation. ROM optimization now evaluates constraints through native `problem_t` objects and standard value/raw-sensitivity getters; the prior unsupported mapping guard and ROM configuration rules remain. The diagnostic exercises a native volume constraint. Full spatial streamed-reference production equivalence and production constraint equivalence remain unverified; G6/GPU remain open. No equations or science policies changed. Evidence: `docs/rom/refactor_validation.md`.
D044 — 2026-12-11 / P6B / accepted within available CPU E:E scope: Run the frozen 100-step `ROM_low_Re_mini` G1 case from current source `c5bfba4` on the established 2+2-rank CPU MPMD path. All 104 non-input/non-log output paths match the frozen G1 baseline; stable CSV values, the 53-file reduced-system export, and logical checkpoint objects match. Timing fields were excluded. `rom_validation.csv` is byte-identical (SHA-256 `18e29720e6d04980159ce6dfe2d18ee54b2cecf4a8c4b76515dc2774cd85ae2d`) and both runs pass validation. This covers the standard unconstrained case with memory/spatial/URANS closure fitting disabled; it does not verify constrained optimizer equivalence or closure calibration. The projection/admissibility baseline issues remain unresolved. Evidence: `/tmp/neko-top-p6-cpu-differential-candidate/`, `/tmp/neko-top-g1-rommini-100step-baseline/`, and `docs/rom/refactor_validation.md`.
D045 — 2026-12-11 / P7A / accepted for the linked CPU `dp` configuration: Replace handwritten reduced LU and solve loops with the shared `lapack_interfaces` GETRF/GETRS generics. Keep factor/pivot ownership and `(model revision, dt)` invalidation in the existing BDF1 factor object; use GETRS transpose mode and a single factorization for matrix RHS. Generic wrappers cover `sp` and `dp`; the linked Neko build is `rp=dp` with system LP64 LAPACK. Preserve non-finite checks, the legacy absolute pivot cutoff, and singular failure. Focused manufactured solves and factor-cache invalidation pass; the 100-step 2+2-rank CPU comparison retains its validation pass with floating-point-scale differences (full evidence in `docs/rom/refactor_validation.md`). Independent review found no CPU `dp` correctness or ABI blocker. The whole-run Neko times (187.3291 s candidate, 184.7874 s prior) are not an isolated or controlled dense-kernel benchmark; no speedup is claimed. GPU/HIP, `qp`, and isolated dense timing remain unverified. No discrete equations or tolerances changed.
D046 — 2026-12-11 / P7B / accepted within focused CPU scope: Reuse an operation-scoped, private device-address table for each stable test-vector family in ROM assembly, then call Neko's existing globally reduced `device_glsc3_many` kernel for each trial column. Do not copy or own the vector fields; release each pointer table before its vectors. Keep the CPU local contraction, arithmetic order and MPI reduction unchanged. Preserve `rom_device_collective_seconds` coverage of setup, kernel calls and release, and retain one call/element count per batch. Focused scalar-diffusion/cross-transport checks pass at `1.73e-18`/`3.47e-18`; URANS assembly/BDF1 diagnostics pass on 1 and 2 ranks. The earlier CPU regression covers the initial callsite set; the case-based refresh attempt could not get past the missing `case.mesh_file` lookup. GPU/HIP execution and accelerator timing are unverified, so this does not close G7 and claims no speedup. Evidence: `docs/rom/refactor_validation.md` and `/tmp/neko-top-p7b-*.log`.

D047 — 2026-12-11 / P7C / accepted within focused CPU scope: For CPU `dp` convection assembly at `n>=1024`, `r>=16`, `e>=16`, use bounded panels and linked Neko `mxm_wrapper` for weighted test-mode by mode-pair products; retain existing local/device contractions otherwise. This reuses Neko's configured BLAS/LibXSMM dispatch, bounds each panel at 32 MiB and retains the existing packed `NEKO_COMM` reduction. Manufactured `n=203401,r=e=16` equivalence is `8.76e-15` relative; independent 1/2-rank checks pass. A rectangular `n=4096,e=17,r=16` test passes at relative `1.94e-15` on 1/2 ranks. One-rank focused timing was about 5.0x versus old local contractions, excluding upstream gradients and production case setup. Review found no arithmetic, leading-dimension, ownership or collective defect. A real case entering this large-rank path, other precisions and GPU/HIP remain unverified; no broader performance claim. No discrete equations or configuration changed. Evidence: `docs/rom/refactor_validation.md`, `/tmp/neko-top-p8-rectangular-{run,2rank}.log`.

D048 — 2026-12-11 / P8 integration / accepted: Give each standalone ROM diagnostic its own Fortran module output directory because several targets compile the same mini-case `user.f90`; the shared module directory races under parallel builds. Update the vector-potential ROM diagnostic to access reference map, potential solve state, apply/pullback and design factor through the transform owner introduced by P5B. Full `ROM_rugby_ball_diagnostics` parallel build now passes. No production numerical behavior changes. Evidence: `/tmp/neko-top-p8-parallel-diagnostics-build.log` and the P8 validation entry.

D049 — 2026-12-11 / P8 / accepted as limited CASE-configuration coverage: Repair `formulation_configuration_diagnostic.py` to inspect the two mini CASE files actually present (E:E and F:A), verify their current objective weights, and exercise all four legal basis-pair mappings plus invalid pairs. Remove assumptions that absent F:F/F:E example directories are available or that the CASE files are otherwise identical. Update the mini README to match the checked-in fixtures and settings. The Python diagnostic passes; this is parser/configuration and finite-dimensional algebra coverage, not streamed runtime evidence. G8 remains partial pending F:F/F:E runtime fixtures and GPU/HIP/HPC coverage. No production equations, reference values or tolerances changed. Evidence: `docs/rom/refactor_validation.md`.

D050 — 2026-12-11 / P8 / integrated Release build PASS; alternate runtime UNVERIFIED: At integrated checkout commit `1661197`, a fresh Release build of `neko-top` and `ROM_low_Re_mini` succeeds against linked CPU Neko 1.99.9, OpenMPI 5.0.9 wrappers, ADIOS2 2.11 and parallel HDF5 2.0.0. The preserved F:E MPMD fixture could not be relaunched because the available Python 3.10 environment lacks NumPy/mpi4py/ADIOS2/pySEMTools; Python 3.11 selects an incompatible user-local ADIOS2 2.13 wheel with an unresolved bundled libssl dependency. Do not mix that runtime with the recorded 2.11 setup. No packages or external checkouts changed. Evidence: `/tmp/neko-top-p8-g8-integrated-build.log`, `/tmp/neko-top-p8-g8-python310-runtime-check.log`, `/tmp/neko-top-p8-g8-python311-runtime-check.log`, and `docs/rom/refactor_validation.md`. G8 remains partial.

D051 — 2026-12-12 / runtime setup / user-directed persistent preference: For ROM MPMD runs and validation, source the repository `prepare.env` so pySEMTools Python 3.10, matching ADIOS2 2.11 bindings, and OpenMPI 5.0.9 are selected. When launching a child script, use `set -a; source ./prepare.env; set +a` so its non-exported path variables (especially `ADIOS2_DIR`) reach the subprocess. Do not substitute another environment while `prepare.env` is available. This supersedes the earlier D050 environment blocker for work using this runtime.

D052 — 2026-12-12 / P8/G8 / accepted as integrated F:E CPU equivalence evidence: At candidate source SHA `216254b`, run the preserved F:E case with its exact baseline case and mesh hashes using the user-designated `prepare.env` and a 2+2 MPMD layout. The run log records normal completion for all four Neko executions and finalization of both control peers; the launcher exit code was not retained. The 95 output artifact paths (excluding CASE, mesh, launcher script and logs) match frozen baseline. Validation flags remain T; validation numeric spread is `3.55e-15`, gradient diagnostic spread `1.07e-14`, 11 checkpoint datasets differ by at most `5.55e-16`, basis-array relative L2 spread is at most `1.49e-12`, and reduced Q differs by `2.14e-13`. Both runs retain the same forward/adjoint admissibility warnings, so this is engineering equivalence only and is not scientific validation. Independent read-only G8 review found no blocking comparison flaw and accepted the evidence. F:F runtime, GPU/HIP/HPC and existing G2/G6/G7 gaps remain open. Evidence: `.agents/evidence/g8-review/final-fe-cpu-review.md`, `/tmp/neko-top-p8-g8-fe-integrated/`, `/tmp/neko-top-p8-g8-fe-integrated-comparison.txt`, and `docs/rom/refactor_validation.md`.

D053 — 2026-12-12 / post-P8 architecture / integrated at `8d1ff18`: Move eddy-viscosity reference trajectory fitting, bounded ratio search and calibration evidence into `rom_eddy_viscosity_closure_t`; keep POD recovery and objective-window selection in `rom_problem`. Move fixed-basis GLL derivative preparation and trial/test/cross metric orchestration into `rom_basis_t`, calling the existing native ROM assembly kernels. Preserve the 9-point coarse grid, 12 golden refinements, fit equations, state limit, metric and CSV schema; preserve derivative and cross-mass ordering, scalar weight, and nonorthogonal F:A behavior. A manufactured fit recovers ratio 2.5 exactly; added basis metric checks and the existing nonorthogonal BDF1/adjoint oracle pass. A 2+2 F:F run after derivative extraction matches the preceding integrated run across all 93 artifact paths, stable CSV values, basis arrays and checkpoint datasets; both retain the identical frozen F:F validation failure. That run predates the final commit's small metric-wrapper additions, which have focused diagnostic coverage but no fresh full-case rerun. No scientific formula, optimizer policy, user configuration or tolerance changed. GPU/HIP/HPC and broader lifecycle coverage remain unverified. Next work continues on shared basis storage/selection, remaining closure fitting/configuration, narrow problem-driver decomposition, objective/constraint reuse and source-tree organization. Evidence: `docs/rom/refactor_validation.md`, `/tmp/neko-top-arch-basis-ff-comparison.txt`.

D054 — 2026-12-12 / post-P8 architecture / integrated at `d9cf05f`: Give active ROM trial/test mode and gradient tables pointer-view semantics so equal-rank same-space CPU Galerkin roles can share identical vector objects; retain separate storage for Petrov, constrained-enriched, rank-mismatched and device paths. Teardown nullifies aliased test views before freeing trial-owned vectors. A targeted lifecycle check covers shared mode and gradient tables; the nonorthogonal F:A trajectory/objective/sensitivity diagnostic remains unchanged. The preserved 2+2 F:F MPMD case completed with four Neko `Normal end` markers and both control peers finalized. Compared with the immediately preceding integrated run, all 93 output paths match, stable CSV numeric values are identical, basis arrays are bitwise identical and checkpoint datasets are identical. Both runs retain `validation_passed=F`, objective error `1.58773961329e-4` and gradient error `7.29902464475e-2`; this is engineering equivalence only. No scientific behavior, tolerance or admissibility policy changed. GPU/HIP remains unverified. Evidence: `docs/rom/refactor_validation.md`, `/tmp/neko-top-shared-basis-ff/`.


D055 — 2026-12-12 / post-P8 architecture / integrated at `efba4de`: Move trial/test velocity and scalar coefficient-to-space reconstruction into `rom_basis_t` methods. Keep lift selection and Neko field conversion in `rom_problem`, and preserve trial exact-rank/test maximum-rank validation. The nonorthogonal F:A diagnostic checks reconstructed velocity against both original dictionaries; the CPU mini app and diagnostic build, and the diagnostic passes. No coefficients, quadrature weights, lift conventions or objective behavior changed. The preceding 2+2 F:F comparison covers the shared storage code at `d9cf05f`; this reconstruction extraction has focused coverage only. Evidence: `docs/rom/refactor_validation.md`.

D056 — 2026-12-12 / post-P8 architecture / integrated at `0534a97`: Move memory closure fitting logs, CSV evidence export and fit-data cleanup into `rom_memory_closure_t%write_fit_diagnostics`. Keep reference streaming/recovery and the retained-coordinate mass projection in `rom_problem`; pass explicit sample count, time origin, outer id, root/output policy and setup duration. Preserve fit policy, row/column labels, filenames and output precision, including original forward-family indices in target columns. The owner diagnostic exercises the non-root reporting/cleanup path and passes; the manufactured fit remains unchanged. The full production CSV path has focused structural coverage only; no full streamed-reference fit comparison was run. Evidence: `docs/rom/refactor_validation.md`.

D057 — 2026-12-12 / post-P8 architecture / integrated at `bbe604c`: Give `rom_spatial_closure_t` ownership of the reduced defect-target equation, including lift-convection, linear ROM convection and quadratic ROM convection subtraction. Keep spatial state reconstruction, gradients and high-order convection evaluation in `rom_problem`; pass sampled reduced convection, lift contribution, and low-order operators through a narrow explicit method. A manufactured nonzero linear/quadratic closure diagnostic checks the target equation and passes with zero fitted residual; the integrated CPU application builds. Snapshot order, equations and SVD fit policy are unchanged. No full spatial-reference production comparison was run. Evidence: `docs/rom/refactor_validation.md`.

D058 — 2026-12-12 / post-P8 architecture / integrated at `27feaeb`: Centralize ROM volume-constraint JSON parsing, disabled sentinel, max/min inequality value and gradient sign in `rom_volume_constraint_t` under `rom_objectives`. Keep the design contraction, SEM mask, device transfer and raw MMA sensitivity assembly in `rom_problem`; remove its duplicate constraint parser and repeated sign/value formulas. Preserve the supported single unmapped volume constraint, domain normalization and production smoothed constant-weight MMA sensitivity convention. CPU mini-app and objective-definition diagnostic build; the diagnostic passes and checks both signs plus disabled behavior. No full constrained MPMD comparison was run. Evidence: `docs/rom/refactor_validation.md`.

D059 — 2026-12-12 / post-P8 architecture / integrated at `28f3720`: Put supported objective configuration on `rom_objective_config_t`, taking kind, mask, window and scalar reference from Neko's initialized native objective definitions and ROM-only weights/dealias overrides from case JSON. Remove objective JSON parsing and duplicate objective flags/windows/masks from `rom_problem_t`; retain scalar physics availability separately. Update audit serialization and the focused diagnostic. CPU mini-app and diagnostic build; objective-definition diagnostic passes on the mini case. No objective formula, weight, window or Brinkman dealias rule changed. Evidence: `docs/rom/refactor_validation.md`.

D060 — 2026-12-12 / post-P8 architecture / integrated at `d3c26de`: Make `rom_basis_t` own adaptive basis snapshot/design-factor capture, vector-potential reference preparation and coordinated release. Pass the transform, design field, quadrature weights and optional Pn/Pn fluid through a bounded lifecycle interface; the fluid requirement remains specific to vector potential. CPU app, objective-definition, basis-transform contract and vector-potential directional diagnostic targets build; objective-definition and algebraic transform contract diagnostics pass. The vector-potential directional diagnostic was not run. Adaptive equations, transform selection and reference ordering are unchanged. Evidence: `docs/rom/refactor_validation.md`.

D061 — 2026-12-12 / post-P8 architecture / integrated at `2325bf2`: Move eddy-viscosity objective-window selection, simulation-interval clipping and empty-selection fallback into `rom_eddy_viscosity_closure_t`. `rom_problem` retains POD streaming/projection and passes explicit fit bounds. Add focused clipped-window/fallback assertions to the objective-definition diagnostic; CPU app and diagnostic build and pass. Calibration sampling/formula and configured objective windows are unchanged. Evidence: `docs/rom/refactor_validation.md`.

D062 — 2026-12-12 / post-P8 architecture / integrated at `998df25`: Organize ROM source modules by the requested architectural ownership directories and update the explicit CMake list and the one affected source-path reference in `docs/rom/neko_reuse.md`. The CPU app and objective/memory/spatial closure diagnostics build after CMake regeneration; objective, memory and spatial diagnostics pass. File contents and module APIs are unchanged.

D063 — 2026-12-12 / post-P8 architecture / integrated at `a410180`: Expose forward and adjoint test projection as separate `rom_basis_t` operations, delegating to the existing Neko-backed forward/adjoint projector and retaining the distinct boundary contracts. Route local ordinary, constrained-enriched and Petrov basis handoffs through these methods. Build the CPU app and projection diagnostics; the blocked CPU projection regression passes, but the direct case-based projection diagnostic remains unrun because its mode-field fixture is absent. Projector equations and admissibility policy are unchanged.

D064 — 2026-12-12 / post-P8 architecture / integrated at `f8003c4`: Move the local coupled GLL family Gram check used to skip redundant within-family orthonormalization into `rom_basis_t`. Keep it CPU-only with the existing backend orthogonalizer handling device input; preserve scalar metric weighting and independent F/A family checks. The nonorthogonal dictionary diagnostic's forward/adjoint metric checks and trajectory/objective/sensitivity regression pass. No F-vs-A orthogonalization is introduced.

D065 — 2026-12-12 / post-P8 architecture / integrated at `827ef10`: Add `rom_quadratic_gradient` beside the shared reduced quadratic value evaluator and replace repeated viscous, Brinkman, scalar-mixing and enriched cross-space gradient expressions in `rom_problem`. Preserve `Q*x`, each prior denominator guard, and the eddy-viscosity scale. CPU app/objective diagnostic build; the focused kernel assertion and nonorthogonal BDF1/objective/adjoint finite-difference regression pass.

D066 — 2026-12-12 / post-P8 architecture / integrated at `5e0e48a`: Store memory/spatial/URANS runtime enablement on the respective closure objects and spatial FD-check policy on the spatial closure. Keep cross-closure compatibility and unsupported-combination validation in `rom_config`. CPU app plus memory, spatial and URANS owner diagnostics build; all owner diagnostics pass. No closure equations or supported combinations changed.

D067 — 2026-12-12 / post-P8 architecture / integrated at `ceaebd1`: Move molecular full-stress strain assembly and its reduced implicit/lift contributions to `rom_operators_t`, reusing the existing strain and URANS closure assembly kernels. Preserve replacement (not addition) of the molecular implicit block and subtraction of the lift term. Extend the URANS owner diagnostic to compare against direct existing-kernel assembly. CPU app and URANS owner diagnostic build/pass. A separate deviatoric AX diagnostic cannot build against the current linked Neko API (`ax_helm_deviatoric_t` is not exported); no production source changed for that unrelated failure.

D068 — 2026-12-12 / post-P8 architecture / integrated at `f0beebb`: Move candidate design-factor construction, ratio, vector-potential correction factor and projector-threshold decision into the transform base type. Preserve the positivity/finite guard and threshold expression; keep scratch allocation and spatial mode application in `rom_problem`. Add manufactured factor checks to the transform contract diagnostic. CPU app and transform targets build; algebraic JVP/VJP passes. The vector-potential directional diagnostic was built but not run.

D069 — 2026-12-12 / post-P8 architecture / integrated at `80222d5`: Move configured objective trajectory windows, quadratic value evaluation, Brinkman moment accumulation, and state-gradient assembly into `rom_objective_config_t%evaluate_trajectory`; retain lifecycle/revision checks, scratch ownership, constraints handoff and result publication in `rom_problem`. Preserve objective equations, time weights, and closure scaling. CPU app and objective-definition diagnostic rebuild; the manufactured value/gradient and native definition checks pass (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`). A concurrently running 2+2 CPU mini-case used a pre-extraction binary and does not verify D069.

D070 — 2026-12-12 / post-P8 architecture / integrated at `ea2e368`: Move the reduced viscous/Brinkman first/second trajectory moments used by adaptive design pullback into `rom_objective_config_t%pullback_moments`. The method consumes the coefficient trajectory and explicit time/domain/viscosity inputs, returns replicated coefficient-space arrays without MPI reduction, and leaves evolution moments and spatial cotangent assembly to `rom_problem`. CPU app and focused diagnostics build; manufactured objective pullback coefficients and the nonorthogonal BDF1/objective/exact-adjoint finite-difference regression pass. Objective time windows and scaling are unchanged.

D071 — 2026-12-12 / post-P8 architecture / integrated at `adfec2e`: Add `rom_operators_t%assemble_state_mass` as the shared velocity/scalar metric assembly used for adaptive trial and constrained-adjoint test spaces. The problem retains scalar-cache eligibility and passes cached scalar blocks explicitly; the operator method performs either coupled assembly or velocity mass plus the cached scalar contribution. CPU app and focused diagnostics build; manufactured coupled and cached paths both return `34`. No cache policy or metric weighting changed.

D072 — 2026-12-12 / post-P8 architecture / integrated at `92bc76d`: Move projected-family weighted-metric acceptance and within-family 3-field/coupled 4-field orthonormalization dispatch into `rom_basis_t%prepare_projected_family`. The forward-constrained loader calls the operation independently for forward and adjoint families, preserving their distinct projections and append-only dictionary handling. CPU app and focused diagnostics build; algebraic/nonorthogonal regressions pass. A dedicated local constrained-basis runtime fixture is unavailable, so that path remains runtime-unverified. No F-vs-A orthogonalization was introduced.

D073 — 2026-12-12 / post-P8 architecture / integrated at `019acaa`: Reuse `rom_basis_t%prepare_gradients` for adaptive velocity/scalar derivative regeneration instead of maintaining a second explicit gradient loop in `rom_problem`. Preserve mode transformation, trial/test sharing eligibility, Neko GLL operator and the existing single active-value revision increment. Release transformation scratch fields before basis derivative work and reacquire them afterward for diagnostics. CPU build and nonorthogonal/transform diagnostics pass; no adaptive production case fixture is available to exercise this entry point at runtime.

D074 — 2026-12-12 / post-P8 architecture / integrated at `493f4ae`: Move the reduced temporal contractions of states and adjoints for adaptive BDF1 mode pullback into `rom_sensitivity_adaptive_bdf1_moments`. Return replicated coefficient-space mass, lambda, old/new state and quadratic moments without MPI reductions; leave spatial mode cotangents in `rom_problem`. CPU app and nonorthogonal regression build/pass; a manufactured two-step check verifies every moment. No BDF1 residual derivative formula changed.

D075 — 2026-12-12 / post-P8 architecture / integrated at `8a90fe5`: Move retained-coordinate solve and high-minus-low velocity/scalar diffusion residual formation for spatial POD closure into `rom_spatial_closure_t%project_reference`. Keep POD snapshot reconstruction, spatial operators and scheduling in the driver; preserve the scalar block correction and mass solve. CPU app and spatial closure owner diagnostic build/pass, including manufactured projection/diffusion checks. No fit or residual policy changed.

D076 — 2026-12-12 / post-P8 architecture / integrated at `fad1b21`: Move streamed memory-closure reference projection through the trial mass matrix into `rom_memory_closure_t%project_reference`. Preserve streamed POD recovery, family provenance, mass equation and subsequent fit; report nonfinite times separately in the driver. CPU app and memory/spatial owner diagnostics build/pass, including a nonunit-mass manufactured projection. No truncated-SVD or closure calibration policy changed.

D077 — 2026-12-12 / post-P8 architecture / integrated at `6e29539`: Move the adaptive BDF1 mass, explicit lift diffusion and linear convection contributions to spatial mode value/gradient cotangents into `rom_sensitivity_accumulate_bdf1_linear_mode_cotangents`. Use basis/lift owners and explicit reduced moments; keep local pointwise operations free of MPI reductions. CPU app and nonorthogonal diagnostic build/pass, including a manufactured check for both mass occurrences. Spatial quadratic and transform-transpose calculations remain separate.

D078 — 2026-12-12 / post-P8 architecture / integrated at `82a91b3`: Move frozen memory runtime indices, operator and timescale plus forward recurrence/residual and exact adjoint updates into `rom_memory_closure_t`. Store this owner on `rom_model_t`; BDF1 orchestration delegates closure-specific math, preserving the existing exclusive memory/time-varying URANS check. Export reads a copied runtime view. CPU app and diagnostics build; manufactured runtime checks and actual two-step model forward/adjoint FD pass, fit residual `3.88e-16`. The temporal memory equations are unchanged.

D079 — 2026-12-12 / post-P8 hardening / integrated at pending: Reject nonfinite BDF1 `dt` values at the memory closure's alpha/beta boundary as well as nonpositive values. This closes a NaN comparison hole without changing valid recurrence values. CPU app and memory diagnostic rebuild; memory owner and nonorthogonal BDF1/objective/sensitivity diagnostics pass. Evidence: `docs/rom/refactor_validation.md`.

D080 — 2026-12-12 / post-P8 architecture / integrated at pending: Store the equal enriched-Galerkin test dictionary as a safe owner/index selection of `rom_basis_t%modes`; `rom_basis_storage_t%aliases_trial` records identity without a persistent component pointer. Basis row-copy operations and short-lived export views resolve through the trial owner. Distinct forward-enriched-adjoint and Petrov dictionaries retain independent matrices. CPU mini-app and nonorthogonal diagnostic build; coordinate-invariance and finite-difference errors remain `1.11e-16/1.73e-18/1.08e-19` and `3.06e-13`, and a manufactured selector check confirms no test matrix is allocated. Direct production E:E assembly fixture is not available. Evidence: `docs/rom/refactor_validation.md`.

D081 — 2026-12-12 / post-P8 architecture / integrated at pending: Move BDF1 velocity quadratic and scalar-advection mode cotangent contractions, including CPU blocked-mxm contractions and backend vector fallbacks, into `rom_sensitivity`. The problem routine retains temporal moment creation, implicit/objective terms, and transform pullback. The contractions consume replicated coefficient moments and do no MPI reduction; scratch vectors remain caller-owned. CPU app and nonorthogonal diagnostic rebuild; manufactured velocity/scalar contraction checks pass and coordinate-invariance/FD errors remain `1.11e-16/1.73e-18/1.08e-19` and `3.06e-13`. A new integrated MPMD comparison is pending; the currently running run uses an older executable. Evidence: `docs/rom/refactor_validation.md`.

D082 — 2026-12-12 / post-P8 architecture / integrated at pending: Move the derivative of the initial reduced-state projection through spatial trial modes into `rom_sensitivity_accumulate_initial_projection_cotangents`. The driver retains the ROM mass-transpose solve and provides the homogeneous full-order initial state and its reduced cotangent. CPU app and nonorthogonal diagnostic rebuild; the manufactured initial projection contraction and coordinate-invariance/FD checks pass. No initial-condition or adjoint convention changed. Evidence: `docs/rom/refactor_validation.md`.

D083 — 2026-12-12 / post-P8 architecture / integrated at pending: Centralize ordered trial/test dictionary replacement in `rom_basis_t%set_mode_representations`. The basis owner handles dimensions, storage revisions, teardown and safe equal-storage selection; it rejects alias requests unless values and shapes match. Route ordinary F:F, supplied diagnostic bases, constrained E:E/FE, and independent Petrov basis handoffs through this method. CPU app and nonorthogonal diagnostic build; manufactured checks cover both shared and independent matrix lifecycles, with coordinate-invariance/FD checks unchanged. Existing projections, family order and boundary treatment are unchanged. Evidence: `docs/rom/refactor_validation.md`.

D084 — 2026-12-12 / post-P8 architecture / integrated at pending: Route full `rom_problem_free` basis teardown through `rom_basis_t%free` after the transform-specific adaptive reference release. Remove duplicated trial/test matrix teardown from the problem driver, including special alias handling. CPU app and nonorthogonal lifecycle diagnostic build/pass; the selector diagnostic exercises idempotent aliased and independent teardown. No reference-transform or revision semantics changed. Evidence: `docs/rom/refactor_validation.md`.

D085 — 2026-12-12 / post-P8 architecture / integrated at pending: Move weighted velocity/scalar projection of Neko's homogeneous initial condition into `rom_basis_t%project_initial_state`, including its single global reduction. Keep the trial-mass solve in `rom_problem`. CPU app and nonorthogonal diagnostic build/pass. No field subtraction, lift, scalar metric, or MPI reduction order changed. The field-based production initialization path awaits the fresh integrated mini-case, since no isolated fixture exists. Evidence: `docs/rom/refactor_validation.md`.

D086 — 2026-12-12 / post-P8 architecture / integrated at pending: Move adaptive velocity-mode transformation and equal/independent test-mode refresh into `rom_basis_t%apply_adaptive_velocity`. Preserve vector-potential family maps and `test_mode` role, projected-transform gating and the equal-rank check; keep design-factor construction, scratch fields, timing and diagnostics in `rom_problem`. CPU app, transform-contract and nonorthogonal diagnostics build/pass (`JVP/VJP=3.47e-18`; coordinate/FD errors `1.11e-16/1.73e-18/1.08e-19`, `3.06e-13`). No production adaptive update fixture is available. Evidence: `docs/rom/refactor_validation.md`.

D087 — 2026-12-12 / post-P8 architecture / integrated at pending: Reuse `rom_basis_t%project_initial_state` in adaptive operator reassembly, removing its second copy of the velocity/scalar projection and global reduction already removed from fixed assembly. CPU app and nonorthogonal diagnostic build/pass. The operation has one shared implementation for reference and candidate bases; initial-state projection and solve order are unchanged. Production adaptive reassembly awaits the new integrated mini-case. Evidence: `docs/rom/refactor_validation.md`.

D088 — 2026-12-12 / post-P8 architecture / integrated at pending: Move enriched-to-forward and enriched-to-adjoint POD metric overlap assembly into `rom_basis_t%compute_pod_overlaps`, which owns the overlap arrays and their packed MPI reductions. Remove the duplicate problem helper. CPU app and nonorthogonal diagnostic build/pass; manufactured overlaps match explicit weighted products. Original POD coefficients and metric conventions are unchanged. Evidence: `docs/rom/refactor_validation.md`.

D089 — 2026-12-12 / post-P8 architecture / integrated at pending: Move append-only F/A dictionary family maps and retained-rank provenance into `rom_basis_t%set_family_provenance`; preserve shared F:F mapping and distinct appended A-family mapping. Apply it to supplied diagnostic and constrained basis installation. CPU app and nonorthogonal diagnostic build/pass; manufactured checks verify both map policies. No family orthogonalization or cross-mass convention changed. Evidence: `docs/rom/refactor_validation.md`.

D090 — 2026-12-12 / post-P8 architecture / integrated at `38cbbd3`: Move BDF1 implicit molecular/Brinkman spatial mode cotangents and windowed viscous/Brinkman objective cotangents from `rom_problem_add_adaptive_mode_density` into `rom_sensitivity`. The owner consumes replicated coefficient moments, masks and spatial basis/lift fields; these pointwise contractions do not reduce. CPU app and nonorthogonal diagnostic build/pass, including manufactured values and gradients; coordinate/trajectory/objective/sensitivity/FD errors remain `1.11e-16/1.73e-18/1.08e-19/3.06e-13`. Objective and BDF1 equations are unchanged. Evidence: `docs/rom/refactor_validation.md`.

D091 — 2026-12-12 / post-P8 architecture / integrated at `9e1d0c8`: Move the device-aware `cdtp` SEM gradient transpose for adaptive spatial mode cotangents into `rom_sensitivity_apply_sem_gradient_transpose`. Keep scratch-field lifetime and transform-specific column pullback in the problem/transform owners. CPU app and nonorthogonal diagnostic build/pass; the algebraic regression does not directly invoke this mesh operator, and a fresh adaptive integrated CPU case is pending. The Neko derivative and quadrature weighting order is unchanged. Evidence: `docs/rom/refactor_validation.md`.

D092 — 2026-12-12 / post-P8 architecture / integrated at `2d78625`: Unify fixed/adaptive publication of common forward mass, trial mass, linear, implicit, constant and quadratic blocks in `rom_operators_t%set_forward_blocks`. Keep the distinct local assembly policies and enriched test operators explicit. The CPU app and focused diagnostics build/pass; the operator owner diagnostic verifies replacement lifecycle and exact manufactured values. Dense reduced storage remains host-authoritative.

D093 — 2026-12-12 / post-P8 architecture / integrated at `01a334f`: Move active Gram-matrix SVD rank/condition evaluation and trial/test role metadata updates into `rom_basis_t%evaluate_active_metric`; preserve fixed admissibility tolerance and adaptive `100*epsilon` singularity threshold at callers. CPU app and focused diagnostics build/pass; a manufactured diagonal metric returns rank 2 and condition 2. No rank policy changed.

D094 — 2026-12-12 / post-P8 architecture / integrated at `8e724c5`: Move Petrov trial/test cross-metric construction, LAPACK SVD, retained-rank evidence and fail-closed rank check into `rom_basis_t%evaluate_cross_metric`; move the F-to-A packed local/global cross-metric contraction into `rom_basis_t%compute_family_cross_mass`. `rom_problem` retains only formulation-specific family offset selection, while `rom_operators_t` owns the exported matrix. CPU app and focused diagnostics build/pass; manufactured cross metric gives rank 2/2, condition 1, and family cross mass matches its explicit value. Existing reductions and family coordinates are unchanged. Evidence: `docs/rom/refactor_validation.md`.

D095 — 2026-12-12 / post-P8 architecture / integrated at `32e2af2`: Move append-only enriched dictionary composition into `rom_basis_t%append_family_columns`; compose the full velocity/scalar rows in one allocation after each family has received its own projection and metric preparation. Remove intermediate enriched velocity/scalar copies from the constrained basis loader. CPU app and focused diagnostics build/pass; a manufactured identical F/A pair remains exactly duplicated in append order, confirming no cross-family orthogonalization. BC, family ordering and rank policy are unchanged.

D096 — 2026-12-12 / post-P8 architecture / integrated at `eabfd9e`: Store `rom_objective_config_t%evaluate_trajectory` output once in `rom_problem_t%objective_values`, removing duplicate objective component and total-cost scalar state. Optimizer results, diagnostic output and sensitivity weighting read the same owner result. CPU app, native objective-definition diagnostic (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`) and nonorthogonal BDF1/objective/sensitivity regression pass. Objective formulas and output values are unchanged.

D097 — 2026-12-12 / post-P8 architecture / integrated at `65e4bff`: Move the runtime-selected polymorphic basis transform into `rom_basis_t`. The basis now configures, applies, pulls back, captures and releases its transform and immutable transform reference; `rom_problem` retains only user-level transform policy and workspace/timing orchestration. CPU app, basis lifecycle, algebraic JVP/VJP (`3.47e-18`) and vector-potential manufactured diagnostics pass, including Poisson, reference/free and transform pullback checks. Transform equations and reference sequencing are unchanged.

D098 — 2026-12-12 / post-P8 architecture / integrated at `d1a0167`: Move adaptive cotangent inverse-square and vector-potential reference-ratio factors into `rom_basis_transform_t%prepare_pullback_factors`. Preserve `tau/(1+tau*chi)^2` and `D_reference/D_candidate-1`, including the existing Neko vector-helper operation order. CPU app, expanded transform factor/JVP/VJP diagnostic and nonorthogonal BDF1/objective/sensitivity regression pass. No factor convention or transform equation changed.

D099 — 2026-12-12 / post-P8 architecture / integrated at `96507a6`: Route adaptive transform reference sizing, candidate and pullback factor preparation, and velocity-column pullback through explicit `rom_basis_t` operations. Replace diagnostic reach-through of the transform allocation with a basis lifecycle query. CPU app plus transform-contract and basis/cache lifecycle diagnostics build/pass; lifecycle and algebraic JVP/VJP checks pass. The problem driver no longer accesses the transform object at its adaptive preparation/pullback call sites. Transform selection, formulas and scratch ownership are unchanged.

D100 — 2026-12-12 / post-P8 architecture / integrated at `b85aa94`: Move per-mode strong divergence, weak continuity and BC residual evaluation for adaptive velocity dictionaries behind `rom_basis_t%diagnose_velocity_modes`. The problem driver retains Neko scratch allocation and publishes returned maxima. CPU app and basis/cache diagnostic build/pass; basis lifecycle and nonorthogonal BDF1/objective/sensitivity regression pass. The basis rank, mass weighting, pressure residual and BC checks are unchanged; no mesh-specific adaptive diagnostic fixture is present.

D101 — 2026-12-12 / post-P8 architecture / integrated at `6aae76e`: Move the host-remapped/device-aware GLL vector gradient helper from `rom_problem` into `rom_spatial_derivatives` under the operators tree. All spatial closure sample gradients retain the same Neko `grad` call and host element layout without allocating fields or copying vectors. CMake, CPU app, operator/basis diagnostic and nonorthogonal BDF1/objective/sensitivity regression pass. No discrete derivative or backend behavior changed.

D102 — 2026-12-12 / post-P8 architecture / integrated at `e5410d9`: Move the spatial POD closure's streamed reference projection, high-order diffusion/convection sampling, defect target formation and fit orchestration into `rom_spatial_closure_fit`. Its interface takes explicit simulation, basis, weights, lift, scalar, overintegration, reduced operator and output context; it does not accept `rom_problem_t`. CPU app and closure-owner/nonorthogonal diagnostics pass. The configured production closure case is disabled in the available mini case, so end-to-end streamed fitter execution remains unverified. Existing projection, convection, diffusion, residual and fit equations are unchanged.

D103 — 2026-12-12 / post-P8 architecture / integrated at `842fa9d`: Move independent constrained F/A mass orthonormalization, append-only enriched composition, E:E storage selection, POD overlap refresh and family provenance into `rom_basis_t%install_constrained_families`. Keep basis reception, mode caps, Neko admissibility projection and run metadata in the problem driver. CPU app and basis/operator diagnostic build/pass; a manufactured E:E check verifies independent F/A preparation and shared trial/test storage, and the nonorthogonal BDF1/objective/sensitivity regression passes. No cross-family orthogonalization or configuration policy changed.

D104 — 2026-12-12 / post-P8 architecture / integrated at `e19b8d5`: Move fixed-basis active velocity/scalar vector materialization, trial/test selection, equal-space aliasing and backend publication into `rom_basis_t%materialize_active_modes`. Keep SEM weights and lift staging with the problem/mesh setup. CPU app and basis/operator diagnostic build/pass; the diagnostic checks active vector values and equal-space pointer selection, and the nonorthogonal BDF1/objective/sensitivity regression passes. Fixed-basis representation values and field ordering are unchanged.

D105 — 2026-12-12 / post-P8 architecture / integrated at `787b98d`: Combine fixed velocity/scalar operator assembly into the same operator-owner call used by adaptive forward assembly whenever scalar transport can follow the velocity terms directly. Keep separate passes when the full-stress molecular replacement must retain its prior ordering; combine constrained test-space velocity/scalar assembly. CPU app, scalar transport diagnostic, spatial closure owner diagnostic and nonorthogonal BDF1/objective/sensitivity regression pass. A fresh integrated MPMD comparison was not run for this package, so production assembly equivalence remains open for the next major CPU boundary. No discrete kernel or coefficient convention changed.

D106 — 2026-12-12 / post-P8 architecture / integrated at `cad8f53`: Remove the `rom_basis_handoff` compatibility facade and route production/tests directly to basis reader/projection owners. Update the production gradient diagnostic to set objective state through `rom_objective_config_t` after its former duplicate problem flags were removed. CPU app, projection algebra/transpose/cotangent, production step/gradient and transform-contract targets build; algebraic transform JVP/VJP remains `3.47e-18`. No handoff behavior changed.

D107 — 2026-12-12 / post-P8 architecture / integrated at `5863ad2`: Avoid spatial POD closure scalar temporaries and reduced scalar-diffusion storage when the closure has no scalar state; make the scalar diffusion fit diagnostic optional with a zero default. CPU app and spatial closure owner diagnostic pass, including scalar-free fitting. The available production mini case does not exercise the streamed fitter, so end-to-end memory impact and streamed scalar-enabled equivalence remain unverified. Scalar closure mathematics and enabled-path storage are unchanged.

D108 — 2026-12-12 / post-P8 architecture / integrated at `7a60050`: Move memory-closure streamed POD reference projection and fit/report orchestration into `rom_memory_closure_fit_from_pod`, using explicit spatial, operator and trajectory inputs. CPU app plus memory and spatial closure owner diagnostics pass. No production memory-enabled MPMD comparison has been run on this package; memory equations and ordering are unchanged.

D109 — 2026-12-12 / post-P8 architecture / integrated at `53b26a6`: Move closure parameter assignment behind concrete closure configure methods while retaining cross-closure legality checks in `rom_config`. CPU app, memory/spatial owner and objective-definition diagnostics pass. No settings or compatibility rules changed.

D110 — 2026-12-12 / post-P8 architecture / integrated at `a10e272`: Move configured forward/adjoint mode cap application behind `rom_basis_t` and reuse it across standard, constrained and Petrov basis reception. The caller-preserved point relative to native projection keeps established admissibility behavior. CPU app, basis/operator ownership and nonorthogonal BDF1/objective/sensitivity diagnostics pass; no rank policy changed.

D111 — 2026-12-12 / post-P8 architecture / integrated at `dda2990`: Move eddy-viscosity streamed reference projection, objective-window selection and calibration orchestration into `rom_eddy_viscosity_fit_from_pod`. CPU app, memory closure owner and native objective-definition diagnostics pass. No end-to-end streamed eddy-viscosity fit comparison was run; calibration math and objective window policy are unchanged.

D112 — 2026-12-12 / post-P8 architecture: Keep closure runtime contracts specialized. URANS contributes knot-dependent operator/lift blocks, memory carries auxiliary history state and matching adjoint terms, spatial closure contributes a fitted reduced operator, and eddy viscosity rescales molecular diffusion. These are not interchangeable residual/derivative signatures; the existing model/time-scheme contracts cover the compatible runtime paths. Do not add a universal closure interface without a concrete shared operation and equivalence evidence.

D113 — 2026-12-12 / post-P8 architecture / integrated at `2f1d20f`: Make `rom_basis_t` own scalar-coupled trial/test metric construction, including validated cached scalar mass contributions. Use the same metric owner for fixed and adaptive assembly and remove the duplicate state-mass method from `rom_operators_t`. CPU cache owner, scalar transport and nonorthogonal diagnostics pass; local/global reduction behavior and scalar weighting remain unchanged.

D114 — 2026-12-12 / post-P8 architecture / integrated at `5c6a195`: Preserve full received constrained F/A arrays by moving their allocations into raw-provenance storage, then let `rom_basis_t` allocate only selected working columns. This avoids copying discarded columns when a rank cap is configured. CPU basis/operator diagnostic passes source-preservation checks; no timing claim or mathematical change.

D115 — 2026-12-12 / post-P8 architecture / integrated at `2d5e7bd`: Place `rom_config` in the `io/` source group and update its CMake registration. Retarget the objective-definition diagnostic's cached/uncached state-metric checks to the basis owner. CPU app, basis/operator and objective-definition diagnostics pass; no configuration or metric policy changed.

D116 — 2026-12-12 / post-P8 architecture / integrated at `9414e1c`: Replace the heap-allocated `rom_device_mode_table_t` descriptor array in local cross-mass assembly with an automatic local array sized from the trial family. Keep each table initialized and freed within the same call, preserving the device pointer-view lifetime. CPU app, basis/cache revision and scalar transport diagnostics pass; scalar transport/diffusion/cross errors are `6.94e-18`/`1.73e-18`/`3.47e-18`. This removes one repeated small host allocation pair per assembly call; no performance claim or GPU behavior is inferred.

D117 — 2026-12-12 / post-P8 architecture / integrated at `7dc7b81`: Remove a fixed-assembly scratch scalar field that was requested and relinquished but never referenced. Keep all scalar metric, diffusivity and initial-state inputs unchanged. CPU app, scalar transport and basis/cache diagnostics pass; scalar transport/diffusion/cross errors are `6.94e-18`/`1.73e-18`/`3.47e-18`. This removes an unused scratch registry request for scalar-enabled fixed assembly; no scientific or performance claim.

D118 — 2026-12-12 / post-P8 architecture / integrated at `f665f3c`: Remove obsolete norm temporaries from adaptive basis update after diagnostics moved to `rom_basis_t%diagnose_velocity_modes`. CPU mini-app and basis/cache diagnostic pass; diagnostic confirms the owner reports basis residuals. No diagnostic formula or threshold changed.

D119 — 2026-12-12 / post-P8 architecture / integrated at `779e8bd`: Remove the unused `rom_bdf1_closure_t` subtype alias and its dead optional branch in the reduced BDF1 diagnostic helper; the concrete URANS closure remains the only production type. CPU app builds and reduced BDF1 adjoint diagnostic passes with FD/predicted/relative error `2.92025357e-03`/`2.92025357e-03`/`1.0598e-12`. No time integration or closure behavior changed.

D120 — 2026-12-12 / post-P8 architecture / integrated at `0a37170`: Compose homogeneous initial-velocity extraction, lift subtraction, field-to-vector conversion and initial projection cotangent accumulation in a narrow sensitivity operation. The problem driver now supplies basis/state/fluid/lift and reuses its work field; it no longer allocates and stages a separate three-vector initial-homogeneous array. CPU `ROM_low_Re_mini` builds and the nonorthogonal BDF1/objective/sensitivity regression passes (trajectory/objective/sensitivity errors `1.11e-16`/`1.73e-18`/`1.08e-19`; FD `3.06e-13`). That regression exercises the cotangent formula through its vector API, not the new field adapter; adaptive production invocation remains unverified on an integrated case. Equations and field operation order are unchanged.

D121 — 2026-12-12 / post-P8 architecture / verification follow-up at `0a37170`: Run the one-rank adaptive exact-sensitivity smoke with the matching mini F:F case/mesh and 8-mode four-field basis. It exits 0; finite objective/state/density checks pass and objective is `1.88349396E+01`. The field adapter is now directly exercised. The existing experimental algebraic admissibility warning remains; this is runtime coverage, not scientific acceptance. Full command and fixture paths: `docs/rom/refactor_validation.md`.

D122 — 2026-12-12 / post-P8 architecture / integrated at `226d67a`: Update the objective-weight diagnostic to use `rom_objective_config_t` and `rom_objective_values_t`, remove two remaining test-only branches using the deleted BDF1 closure alias, and retarget vector-potential diagnostics through the basis-owned transform component. The complete `ROM_rugby_ball_diagnostics` CPU target now builds. Objective weight diagnostic passes with raw values `0.367875`/`0.252875`/`0.152850` and signed total `42.64462`; reduced-system export diagnostic exits 0 and writes its manifest. This is diagnostic API alignment; no production formula changed.

D123 — 2026-12-12 / post-P8 architecture / integrated at `610494b`: Move the pure ROM value/gradient trust-gate policy module into `math/` and update its CMake source path. CPU mini-app and validation diagnostic build; trust acceptance/rejection checks pass. Module name and API are unchanged.

D124 — 2026-12-12 / post-P8 architecture / integrated at `a94dc80`: Use automatic local matrix-descriptor arrays for reduced quadratic assembly in fixed and adaptive assembly, retaining explicit per-matrix initialization and teardown. CPU mini-app, basis/cache, scalar transport and adaptive exact-sensitivity smoke pass; scalar transport/diffusion/cross errors are `6.94e-18`/`1.73e-18`/`3.47e-18`, and the smoke objective is `1.88349396E+01`. The change removes repeated heap allocation of the local descriptor arrays; contained matrix storage is unchanged and no performance claim is made.

D125 — 2026-12-12 / post-P8 architecture / integrated at `b3233d4`: Use an automatic local `matrix_t` descriptor array for enriched projected convection Jacobian slices, with actual slice matrices still initialized only when projected-adjoint work is selected and freed at the same lifecycle point. CPU app, nonorthogonal BDF1/objective/sensitivity regression and reduced BDF1 adjoint diagnostic pass. A production manufactured-gradient attempt reached the known projection warning then failed with `ROM BDF1 closure is not initialized`; it did not provide projected-Jacobian runtime evidence. No equation or cache policy changed, and no performance claim is made.

D126 — 2026-12-12 / post-P8 architecture / integrated at `9128452`: Make the manufactured production gradient diagnostic disable the streamed URANS closure in its in-memory CASE because it intentionally runs without the Python state-recovery peer. The diagnostic now reaches finite-difference evaluation, then fails its existing production map-pullback gate at all tested step sizes; at `1e-6`, mapped-density pairing error is `1.107e-7`, while optimizer pairing gap is `2.069e-6`. Projection admissibility warnings remain. Do not adjust thresholds or formulas; this is open scientific diagnostic evidence, not a pass and not projected-Jacobian runtime coverage.

D127 — 2026-12-12 / post-P8 architecture / integrated at `9128452`: Rebuild `ROM_low_Re_mini` and the complete `ROM_rugby_ball_diagnostics` aggregate target after source regrouping and diagnostic API migration. Both targets build successfully on the Release CPU configuration. This is build coverage only; diagnostics are not all executed as a suite.

D128 — 2026-12-12 / post-P8 architecture / integrated at `3913648`: Move adaptive scalar transport cache construction and invalidation into `rom_operators_t`, passing only quadrature weights, scalar metric weight, diffusivity, scalar modes/gradients and lift gradients, with optional constrained adjoint arrays. Keep adaptive CPU eligibility in `rom_problem`. Preserve host-only policy and ensure ineligible setup clears the cache. CPU mini-app, scalar transport and nonorthogonal BDF1/objective/sensitivity diagnostics pass; no streamed performance or GPU claim.

D129 — 2026-12-12 / post-P8 architecture / integrated at `9b7e331`: Move the constrained forward/adjoint basis handoff into `rom_receive_constrained_bases`, which owns ordered stream receive, raw provenance, validation, native admissibility projection, family installation and reporting. The driver retains cache invalidation and forwards only the simulation, basis owner and relevant settings. CPU app, transform contract and nonorthogonal BDF1/objective/sensitivity diagnostics pass. Production streamed constrained reception remains unverified; formulas and ordering are unchanged.

D130 — 2026-12-12 / post-P8 architecture / integrated at `b266b31`: Remove the redundant explicit `rom%free()` before adaptive model replacement because `rom_model_t%init` owns that teardown. CPU mini-app build and nonorthogonal BDF1/objective/sensitivity regression pass. No model contents or initialization order changed.

D131 — 2026-12-12 / post-P8 architecture / integrated at `596fb55`: Replace per-call heap allocation of host `c_ptr` arrays in three batched weighted contraction wrappers with automatic descriptors. Preserve synchronous device copy, native globally reducing batch kernel, local CPU contraction and packed host reduction. Release CPU app, scalar transport, and one-rank CPU assembly equivalence regression pass; GPU/HIP branch is unverified. No performance claim. The case regression uses a temporary checkpoint-recovery fixture because the original URANS case waits for its Python SST peer.

D132 — 2026-12-12 / post-P8 architecture / integrated at `0d9c430`: Remove the unused private `rom_glsc3_many_gradient_modes` implementation after confirming no production or test callsites. The snapshot projector retains its operation-scoped cached device tables and existing local CPU fallback. CPU app, scalar transport and one-rank CPU assembly equivalence diagnostics pass. No device performance or runtime claim.

D133 — 2026-12-12 / post-P8 architecture / integrated at `24280a0`: Replace transient host pointer-array allocations in snapshot-projector and device-mode-table initialization with automatic arrays whose lifetime covers the synchronous transfer. Persistent device pointer tables are unchanged. CPU app, scalar transport and one-rank CPU assembly equivalence diagnostics pass; GPU/HIP initialization remains unverified.

D134 — 2026-12-12 / post-P8 architecture / integrated at `194d6d3`: Move temporary reduced state, state-gradient and optional enriched-gradient scratch lifecycle into `rom_objective_config_t%evaluate_trajectory`. Preserve persistent accumulators and formulas. CPU mini-app, objective-definition diagnostic (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`) and nonorthogonal BDF1/objective/sensitivity regression pass. No objective window/weight policy changed.

D135 — 2026-12-12 / post-P8 architecture / integrated at `032555a`: Remove the transient device pointer-array allocator from uncached snapshot-projector contractions. Normal 2–1024 device batches use the persistent operation-scoped table; absent-table fallbacks use Neko `vector_glsc3` globally reducing scalar contractions, while host fallback remains local then packed-reduced. Snapshot-projector reduction policy prevents double MPI reduction. CPU app, scalar transport and one-rank CPU assembly equivalence checks pass. GPU/HIP remains unverified.

D136 — 2026-12-12 / post-P8 architecture / integrated at `f5c960b`: Remove explicit free before adaptive `initial_state%init(r)`. Linked Neko `vector_t%init` retains same-size storage, handles size changes and zeroes contents; the extra free forced repeated same-rank allocation. CPU app and nonorthogonal BDF1/objective/sensitivity regression pass. No rank or projection changes.

D137 — 2026-12-12 / post-P8 architecture / integrated at `6307367`: Use linked Neko `field_invcol3` to write `lambda_tot/(rho*cp)` directly to the scalar diffusivity scratch field, removing a full-field copy. The `rho*cp` product, division order and vector conversion are unchanged. CPU app builds; scalar transport and nonorthogonal BDF1/objective/sensitivity diagnostics pass. Production streamed setup runtime/performance and GPU coverage are not claimed.

D138 — 2026-12-12 / post-P8 architecture / integrated at `6ee63de`: Retain projected convection cache matrix storage when both mode ranks stay unchanged; replace only values on refresh and rebuild only on shape changes. Diagnostic covers same-rank refresh and 2-to-1 rank rebuild. Release CPU cache diagnostic passes. Cache key and contraction semantics are unchanged; no performance claim.

D139 — 2026-12-12 / post-P8 architecture / integrated at `5bc8787`: Centralize volume constraint raw-design integration and inequality evaluation in `rom_volume_constraint_t%evaluate`, used by candidate objective assembly and constraint-gradient evaluation. Release CPU build and one-rank objective definition diagnostic pass for disabled/max/min cases. Uses one Neko global `vector_glsc3`; raw-design and MMA gradient semantics are unchanged.

D140 — 2026-12-12 / post-P8 architecture / integrated at `96cae9c`: Reuse same-shape reduced matrix/vector storage in forward Brinkman and Brinkman-objective assembly, removing redundant candidate reinitialization after `rom_operators_t` prepares the blocks. CPU packed-vs-legacy regression passes at `5e-13`; objective algebra diagnostic passes, with same-object zero/refill assertions. Existing mathematics and host-global contraction policy are unchanged; no GPU or performance claim.

D141 — 2026-12-12 / post-P8 architecture / integrated at `435776f`: Keep candidate operator blocks alive when `rom_problem_free_trajectories` clears per-evaluation state; full owner teardown still frees them. Adaptive one-rank CPU smoke passes with unchanged objective. This restores the intended shape-aware reuse across optimizer candidates; no performance claim.

D142 — 2026-12-12 / post-P8 architecture / integrated at `81366e1`: Put adaptive mode-value and gradient cotangent storage under a shape-aware sensitivity workspace, retain same-shape spatial vectors across evaluations, clear before accumulation and rebuild on dimension changes. CPU adaptive smoke and workspace/cache diagnostic pass. Pullback formulas and device policy are unchanged; no performance claim.

D143 — 2026-12-12 / post-P8 architecture / integrated at `3a1a702`: Zero reused cotangent vectors through Neko `vector_cfill`, matching the original init behavior for both host and device mirrors. CPU workspace/cache diagnostic and adaptive smoke pass again; GPU runtime remains unverified.

D144 — 2026-12-12 / post-P8 architecture / integrated at `1c50ea2`: Preserve same-rank reduced model matrices and quadratic slices across `rom_model_t%init`, while clearing runtime memory state and advancing revision; rebuild on rank change. Operator/cache, nonorthogonal BDF1, adaptive, URANS BDF1/adjoint and memory closure owner CPU diagnostics pass. Model equations and closure behavior are unchanged.

D145 — 2026-12-12 / post-P8 architecture / integrated at `06c1d8c`: Write the raw physical density directly into the caller's `vector_t`, removing the per-evaluation mesh-sized scratch vector and copy. The sensitivity owner already sizes, clears and assembles this output, including adaptive mode-motion terms. Nonorthogonal sensitivity and adaptive CPU smoke pass; formulas, timing boundary and optional diagnostic constraint output are unchanged.

D146 — 2026-12-12 / post-P8 architecture / integrated at `54d92b1`: Reuse `rom_problem_t%initial_state` across same-rank fixed/adaptive operator assembly; `rom_dense_solve` owns dimension changes and fully overwrites the solution. Nonorthogonal and adaptive CPU checks pass. Initial projection and mass-solve mathematics are unchanged.

D147 — 2026-12-12 / post-P8 architecture / integrated at `5966516`: Retain the three vector-potential curl-correction vectors with the basis across candidate updates; initialize on first use, rebuild on local-size change and free at basis teardown. CPU compile, transform-contract and manufactured vector-potential diagnostics pass. The available production ROM directional fixture fails in Poisson setup before the update path, so this reuse path's end-to-end execution remains unverified; GPU behavior is unverified.

D148 — 2026-12-12 / post-P8 architecture / integrated at `bdc76bc`: Retain the vector-potential apply products and Neko curl input/output/work fields inside the vector-potential owner across mode applications. CPU aggregate build and repeated manufactured transform application pass with unchanged zero reference/pullback errors and curl reconstruction `3.20e-8`. GPU runtime remains unverified; no performance claim is made.

D149 — 2026-12-13 / post-P8 architecture / integrated at `d7c908c`: Retain the three vector-potential transform cotangent vectors in the adaptive sensitivity workspace alongside mode cotangents. Reuse and zero same-shape storage, rebuild on local-size changes, release it when vector-potential mode is disabled or the workspace is freed. Release CPU build, lifecycle diagnostic, nonorthogonal F:A regression and adaptive sensitivity smoke pass. The smoke retains its experimental algebraic warning; GPU and vector-potential end-to-end sensitivity remain unverified. No pullback equations or reduction semantics changed.

D150 — 2026-12-13 / post-P8 native reuse / integrated at `2aff0b1`: Retain the `xp` conversion buffer used by `rom_reduce_buffer` in the ROM assembly owner and grow it only when a larger packed host reduction is required. Device-global contractions still bypass host reduction unless an explicit host reduction is requested; no second MPI reduction was introduced. Release CPU assembly diagnostic passes at one and two ranks, maximum packed-versus-legacy relative errors `4.24e-16` and `2.07e-16` against `5e-13`. No performance claim; buffer reuse assumes the existing serial host assembly call path.

D151 — 2026-12-13 / post-P8 native reuse / integrated at `38de3e9`: Reuse an `rp` staging array in the host matrix, matrix-plus-vector, and matrix-tensor reduction packers, in addition to the `xp` conversion buffer from D150. The buffers grow only when capacity is insufficient and preserve element ordering and the existing global reduction. Release CPU assembly regression passes at one and two ranks with maxima `4.24e-16` and `2.07e-16` against `5e-13`; the device path remains unchanged. No performance claim; both workspaces rely on the serial host assembly path.

D152 — 2026-12-13 / post-P8 closure ownership / integrated at `90b9d92`: Replace the problem driver's direct inspection of `rom_memory_closure_t%explicit_operator` allocation with closure-owned `is_fitted()`, which checks installation of both online operators. Extend the closure owner diagnostic to verify fitted state survives diagnostic export and clears on free. CPU build and memory/eddy closure owner diagnostic pass; fitting equations and runtime closure contributions are unchanged.

D153 — 2026-12-13 / post-P8 closure ownership / integrated at `e52227d`: Move fixed-ratio versus reference-fit selection for eddy viscosity into `rom_eddy_viscosity_t%prepare_calibration`. The problem driver now invokes the reference POD fitter only when the closure requests it. Owner diagnostic verifies fixed ratio selection and the `-1` fit request; the memory/eddy closure CPU diagnostic passes with existing residual `3.88345e-16`. Calibration equations and timing are unchanged.

D154 — 2026-12-13 / post-P8 closure ownership / integrated at `a7f65dc`: Move addition of the fitted memory closure explicit operator into `rom_memory_closure_t%add_explicit_operator`, including fitted-state and reduced-shape checks. The CPU owner diagnostic verifies the added operator value and all existing memory/eddy closure checks pass with fit residual `3.88345e-16`. Reduced residual semantics are unchanged.

D155 — 2026-12-13 / post-P8 basis ownership / integrated at `63187db`: Allow equal trial/test mode and gradient storage sharing on either backend only when the basis owner explicitly marks the ordered representations identical. Preserve separate allocations and materialize the selected test dictionary when equal-rank representations are independent. CPU lifecycle diagnostic verifies both equal and independent cases; nonorthogonal F:A trajectory/objective/sensitivity regression passes at `1.11e-16`/`1.73e-18`/`1.08e-19` with finite-difference error `3.06e-13`. GPU runtime remains unverified.

D156 — 2026-12-13 / post-P8 basis ownership / integrated at `4ed7da1`: Reuse one immutable reference-mode snapshot when the active trial and test arrays are the same ordered representation. Distinct test dictionaries retain an independent snapshot even at equal rank. The CPU lifecycle diagnostic verifies both storage cases; the nonorthogonal F:A regression passes at `1.11e-16`/`1.73e-18`/`1.08e-19`, with BDF1 finite-difference error `3.06e-13`. Release CPU app and diagnostic aggregate compile. GPU execution remains unverified; no performance claim.

D157 — 2026-12-13 / post-P8 objective ownership / integrated at `5bc54d8`: Route viscous, scalar-mixing and Brinkman reduced objective values through the single shape-validating `rom_quadratic_value` evaluator and remove their redundant production wrappers. Preserve FOM objective definitions, time windows and gradients. CPU objective, native-definition and scalar ROM/Neko equivalence diagnostics pass; scalar value error is `4.86e-16` and reduced derivative FD discrepancy `1.31e-9`. No accelerator or performance claim.

D158 — 2026-12-13 / post-P8 basis ownership / integrated at `9569b24`: Add a narrow basis-owned adaptive update that applies the candidate transform and prepares velocity plus optional scalar derivatives. The problem driver retains projection/sharing policy, scratch fields, diagnostics and timing accumulation. Release CPU app and aggregate build, basis transform JVP/VJP diagnostic (`3.47e-18`) and adaptive algebraic smoke (8 modes, objective `1.88349396e+01`) pass. The existing experimental warning remains; vector-potential runtime and GPU are unverified.

D159 — 2026-12-13 / post-P8 closure ownership / integrated at `2d23073`: Move the enabled-and-unfitted fit request into `rom_memory_closure_t%needs_fit()` and make its explicit operator contribution a disabled-safe owner operation. Release CPU aggregate build and memory/eddy closure owner diagnostic pass; memory fit residual remains `3.88345e-16`. Streamed production fitting remains unverified.

D160 — 2026-12-13 / post-P8 objective ownership / integrated at `7dfb8ba`: Make objective configuration own its three point-zone masks and globally reduced domain measures; make the volume constraint own its zone mask and measure. The problem driver delegates lifecycle and retains the established single global reduction per measure, one raw-design global integration, device-copy boundaries and MMA gradient convention. CPU objective-weight, objective-algebra and native objective-definition checks pass; GPU runtime remains unverified.

D161 — 2026-12-13 / post-P8 objective lifecycle / integrated at `dd7220b`: Clear owned objective and volume masks before reconfiguration, preventing stale mask/domain state across repeated setup. Focused objective diagnostics and the integrated CPU aggregate pass.

D162 — 2026-12-13 / post-P8 closure ownership / integrated at `2127505`: Remove the redundant problem-driver spatial-closure enable check; the closure fit owner already returns before using arguments when disabled. CPU spatial closure owner diagnostic and integrated build pass; production streamed fit remains unverified.

D163 — 2026-12-13 / post-P8 objective ownership / integrated at `3c04e26`: Move the masked constant-average MMA volume-gradient row, including its disabled zero case, into `rom_volume_constraint_t%write_gradient`. The problem driver retains raw-design extraction and delegates value/gradient work. CPU disabled/maximum/minimum derivative checks, objective-weight and native-definition diagnostics pass; the integrated CPU aggregate builds. The existing gradient convention and reductions are unchanged; GPU remains unverified.

D164 — 2026-12-13 / post-P8 closure ownership / integrated at `f31d4a9`: Move URANS streamed-reference replacement, receive, and received-field metadata binding into `rom_urans_closure_t%receive`, using the existing recovery transport API and preserving call order. Remove the unused problem-level product helper and imports. Release CPU app and diagnostic aggregate build; one-rank URANS owner projection/assembly reports zero error, memory and spatial owner checks pass, and time-varying closure BDF1/adjoint checks pass. The live MPMD receive path was not exercised; GPU remains unverified.

D165 — 2026-12-13 / post-P8 objective ownership / integrated at `bcbe561`: Move viscous, scalar-mixing and enriched cross-objective operator assembly plus scalar-cache lifecycle into `rom_objective_config_t%assemble_operators`. The problem driver delegates and retains timing. Extend the native objective-definition diagnostic with a manufactured viscous constant/linear/quadratic check (`3`, `12`, `48`) and repeated-call CPU cache-hit check. Release CPU objective-definition diagnostic passes, as do objective algebra, weights and scalar ROM/Neko value/derivative checks. The integrated mini-app and full diagnostics aggregate compile; one-rank CPU assembly equivalence remains at roundoff scale. No GPU/runtime performance claim.

D166 — 2026-12-13 / post-P8 objective ownership / integrated at `1f6e3e2`: Move standard and enriched Brinkman objective-only assembly behind `rom_objective_config_t` methods; retain mapped PDE Brinkman assembly and its timing in the problem driver. The CPU objective-definition diagnostic checks constant/lift-linear/quadratic terms (`3`, `12`, `48`) and enriched cross/lift terms (`24`, `6`). Release CPU app and diagnostic aggregate compile; objective-definition diagnostic passes. No GPU or live constrained optimizer comparison is claimed.

D167 — 2026-12-13 / post-P8 basis ownership / integrated at `695c69c`: Move the Petrov trial/test receive, independent admissibility projections, native adjoint BC check, common retained-rank rule and representation installation into `rom_receive_petrov_basis_spaces`. The problem driver retains cache invalidation and delegates. CPU app and full diagnostic aggregate compile; direct production Petrov MPMD reception remains unverified.

D168 — 2026-12-13 / post-P8 basis storage / integrated at `1c4ea3e`: Make scalar BC restriction operate on the scalar row range in the coupled basis matrix in place, avoiding the temporary scalar block allocation and copy-back. Preserve the existing standalone scalar-basis interface for projection callers. Extend the native objective-definition diagnostic to compare coupled in-place projection with standalone projection and verify velocity rows are untouched. Release CPU app, diagnostics aggregate and objective-definition diagnostic pass. Accelerator projection remains unverified.

D169 — 2026-12-13 / post-P8 basis ownership / integrated at `72477c3`: Move ordinary shared trial/test basis reception, native projection, retained forward provenance, rank/report setup and shared representation installation into `rom_receive_standard_basis`. The problem driver retains branch dispatch, cache invalidation and closure handoff ordering. Release CPU app and diagnostic aggregate compile; the live Python/MPMD basis stream remains unverified.

D170 — 2026-12-13 / post-P8 closure ownership / integrated at `cb78aa8`: Move URANS projection dispatch over the active basis/lift representation into `rom_urans_closure_t%project_basis`, eliminating the problem-level scalar/no-scalar branch. Extend the URANS owner diagnostic to call the new contract; CPU projection/assembly errors remain zero and the time-varying BDF1/adjoint regression passes. No live streamed receive or GPU execution is claimed.

D171 — 2026-12-13 / optimizer facade / integrated at `e0c02df`: Route output-root and outer-output-directory reads through `rom_problem_t` accessors, removing the optimizer's direct reach into the output owner. Preserve paths and writer timing.

D172 — 2026-12-13 / canonical ROM configuration / integrated at `055b80f`: Parse `audit_exact_algebraic` in `rom_config_t` and expose audit/validation settings through the optimizer policy snapshot. Remove the optimizer's duplicate ROM configuration parse; keep solver/MMA options at the optimizer boundary.

D173 — 2026-12-13 / adjoint ownership / integrated at `634594d`: Put the mass-transpose solve mapping coefficient covectors to physical output coefficients in `rom_adjoint`; the problem selects the active trial or enriched test mass and validates rank. Verify nonsymmetric multi-RHS behavior in the reduced BDF1 diagnostic.

D174 — 2026-12-13 / native contraction review: Preserve the distinct contracts in `rom_assembly`: host products are local and packed MPI reductions combine completed reduced buffers; Neko device contractions already reduce globally and the reduced-operator helpers skip a second MPI reduction on device. Pointer tables remain operation-scoped and non-owning. GPU execution was unavailable, so no accelerator kernel or allocation change is accepted from source inspection alone.

D175 — 2026-12-13 / output lifecycle / integrated at `73ea370`: Remove the redundant private `rom_problem_free_outputs` pass-through and release streams directly through `rom_output_t`. Retain driver coordination for basis reconstruction, sampling and value snapshots; file writing stays in the output/export owners.

D176 — 2026-12-13 / CPU integration evidence at `73ea370`: Re-run current one-rank nonorthogonal dictionary, transform-contract, memory/spatial/URANS closure owner and time-varying BDF1/adjoint diagnostics serially. All pass with reported errors/residuals recorded in `docs/rom/refactor_validation.md`. The URANS owner diagnostic requires the mini-case argument. These checks do not substitute for streamed or constrained integrated gates.

D177 — 2026-12-13 / focused CPU integration at `73ea370`: The reduced-system export diagnostic emits the expected metadata plus six matrix/vector files; objective algebra/weights, scalar transport and operator cache/basis ownership diagnostics pass. The measured scalar assembly errors and artifact path are in `docs/rom/refactor_validation.md`. Full replay and streamed optimizer equivalence remain open.

D178 — 2026-12-13 / integrated CPU build at `73ea370`: The Release `neko-top`, `ROM_low_Re_mini`, and full `ROM_rugby_ball_diagnostics` targets all build successfully after the P1A/P1B continuation packages. This is compilation evidence only; streamed MPMD and all scientific gate executions remain distinct.

D179 — 2026-12-13 / closure contract / integrated at `0d71085`: Add `rom_closure_capabilities_t` as a declarative contract for contribution classes, frozen/reference data, auxiliary state, objective terms and adjoint/quadrature/recovery support. Eddy, memory, spatial and URANS owners report capabilities while retaining distinct residual/derivative APIs; `rom_problem` uses aggregate exact/projected-adjoint support to select or reject those paths. Owner diagnostics and the integrated CPU build pass. No closure fit mathematics or compatibility matrix changed; streamed fit integration remains open.
D180 — 2026-12-13 / candidate storage / integrated at `27069f3`: Reuse the
constrained-enriched candidate's temporary implicit matrix through the Neko
scratch registry. Preserve the same matrix difference and initialize the
linearized adjoint before relinquishing the scratch object. Release CPU app
and diagnostics aggregate compile; constrained runtime and allocation
performance are not claimed.
D181 — 2026-12-13 / adaptive transform storage / integrated at `34a8ac2`:
Build the adaptive candidate D field in the existing reference-difference
workspace, form the ratio, then overwrite the workspace with the absolute
reference difference used for the projection-change decision. Remove one
design-sized vector from `rom_problem_update_adaptive_modes`; preserve the
order and values of the design, ratio, and optional vector-potential factor.
The transform contract diagnostic, one-rank adaptive smoke, and Release CPU
aggregate build pass. No performance claim; the experimental algebraic path
remains scientifically unverified.
D182 — 2026-12-13 / closure contract / integrated at `5b75623`: Put capability
composition on `rom_closure_capabilities_t`. Contribution support combines by
union; requested exact/projected adjoint support combines by intersection
across active owners. The problem retains active-owner selection, with no
change to closure mathematics, capability declarations, or supported
configuration decisions. Integrated Release CPU app and diagnostic aggregate
build pass.
D183 — 2026-12-13 / basis lifecycle / integrated at `1ca3365`: Remove the
problem-level pass-through for releasing adaptive reference modes. The
problem calls the basis owner directly and retains reset of its own potential
timing counters. The Release CPU app, diagnostics aggregate and basis/cache
lifecycle diagnostic pass; scientific state and reference semantics are
unchanged.
D184 — 2026-12-13 / closure dispatch / integrated at `7f61099`: Remove the
problem-level URANS receive pass-through that accepted the whole problem.
Basis handoff branches call `rom_urans_closure_t%receive` directly under the
same enabled check and after the same basis payload. Release CPU app and
diagnostic aggregate build; case-backed projection errors are zero. The live
stream protocol remains unverified.
D185 — 2026-12-13 / adjoint output storage / integrated at `4a3acf0`: Retain
the physical-adjoint mass-transpose matrix, RHS coefficients and LAPACK
pivots in an explicit adjoint output workspace across same-shape writes.
Rebuild on dimension change and free with the problem lifecycle. Preserve the
mass-transpose solve and output timing. The Release CPU app/diagnostic
aggregate and nonsymmetric reduced BDF1 transpose/FD check pass; no performance
or GPU claim is made.
D186 — 2026-12-13 / adaptive sensitivity ownership / integrated at `49beeb5`:
Move the full adaptive frozen-basis mode-density pullback and its scratch
lifecycle into `rom_sensitivity`. `rom_problem` retains guards, fluid/design
field lookup, policy extraction and performance aggregation; sensitivity
receives explicit mathematical owners and histories rather than the whole
problem. Preserve adjoint selection, objective moments, transform policy,
formula and supported configurations. Release CPU app/diagnostic aggregate,
adaptive smoke, and transform JVP/VJP checks pass; production constrained
integration and vector-potential coverage remain open.
D187 — 2026-12-13 / closure fit dispatch / integrated at `03c9f84`: Move
eddy-viscosity one-time calibration selection and memory fit eligibility into
their closure-specific fit modules. The problem passes explicit simulation,
basis, lift, operator, and trajectory inputs. Fit equations, calibration
criteria, and support remain unchanged. The integrated CPU build and
memory/eddy plus spatial owner diagnostics pass; streamed production fitting
remains unverified.
D188 — 2026-12-13 / candidate PDE assembly / integrated at `bac6ab0`: Move
forward and constrained enriched Brinkman candidate assembly into
`rom_operators_t`. The owner uses registry-backed dense scratch and returns
separate forward/test timing increments. The problem retains orchestration
across operator, objective and volume owners, with no candidate output aliases.
Retain the existing Galerkin/Petrov kernels and assembly order. CPU app and
diagnostic aggregate build, adaptive smoke, CPU assembly equivalence and
nonorthogonal F:A checks pass. Fixed/adaptive spatial unification and
constrained enriched integration remain open.
D189 — 2026-12-13 / Brinkman scratch lifetime / integrated at `9c923e6`: Add
an optional contraction-result workspace to the existing Brinkman assembly
routine and retain it at the operator-owner lifetime. Grow to the largest
observed rank; keep the local-allocation path for callers without a workspace.
No arithmetic or collectives change. Release CPU aggregate, adaptive smoke,
one-rank assembly comparison and nonorthogonal F:A regression pass. No timing
claim is made; GPU remains unverified.
D190 — 2026-12-13 / Brinkman table lifetime / integrated at `ab62655`: Retain
non-owning test-vector device address tables inside the operator-owned
Brinkman workspace, keyed by test rank and active basis storage revision.
Refresh on storage replacement, retain across in-place value changes, and
free with the operator owner. Keep the existing local-table path for callers
without an owner workspace. CPU aggregate, adaptive smoke and assembly
equivalence pass; GPU pointer execution remains unverified, with no speedup
claim.
D191 — 2026-12-13 / Brinkman role cache keys / integrated at `5bd9b39`:
Keep distinct forward and constrained enriched address-table workspaces. Rank
and overall storage revision alone cannot identify two simultaneously live
roles when their ranks happen to match. The owner diagnostic now checks
distinct equal-rank spaces, in-place value changes, and storage revision
refresh against direct kernels. CPU comparisons pass within `1e-12`; GPU
pointer execution remains unverified.
D192 — 2026-12-13 / fixed full-stress composition / integrated at `77690bc`:
Keep molecular full-stress selection and its order with velocity convection
and scalar transport in `rom_operators_t`. Fixed problem assembly supplies
the policy and explicit spatial inputs; adaptive reassembly retains the
ordinary path. The URANS CPU owner diagnostic compares composed and explicit
blocks exactly.
D193 — 2026-12-13 / eddy-viscosity configuration ownership / integrated at
`a7e132f`: Parse maximum calibration ratio and objective inclusion inside the
eddy-viscosity closure. Keep the requested ratio in shared ROM configuration
because formulation validation consumes it. Default and explicit override
diagnostics pass, as does the CPU adaptive smoke.
D194 — 2026-12-13 / adaptive reference ownership / integrated at `f08b618`: Keep immutable
reference mode arrays and alias/lifecycle metadata private to `rom_basis_t`.
Provide rank/state queries and a borrowed trial-column view for synchronous
transform and sensitivity calls, avoiding copies of distributed spatial modes.
Basis cache lifecycle and adaptive sensitivity CPU checks pass. The available
vector-potential runtime fixture still fails its Poisson convergence gate.
D195 — 2026-12-13 / adaptive operator assembly ownership / integrated at `19b81f1`: Put
adaptive trial/test local reduced-block assembly, its scratch lifecycle and
operator publication in `rom_operators_t`. Keep cache eligibility, timing
accounting, problem lifecycle and initial-state reprojection in the problem
driver. Preserve existing scalar cache keys and fixed operator ordering. CPU
aggregate build, cache diagnostic and adaptive smoke pass; constrained enriched
production equivalence remains open.
D196 — 2026-12-13 / fixed metric and spatial assembly ownership / integrated at `5f120d3`:
Prepare fixed trial/Petrov metrics inside `rom_operators_t` immediately after
GL setup, before material coefficients and scalar-cache preparation. Assemble
and publish fixed spatial terms through the same owner, preserving fixed-path
full-stress, scalar, and constrained-test policies. Keep GL/coefficient/cache
eligibility, closure fit and initial-state sequencing in the problem driver.
CPU aggregate and adaptive scalar smoke pass; independent review confirms the
original ordering. Full-stress and constrained production comparisons remain
open.
D197 — 2026-12-13 / output reconstruction ownership / integrated at `62b2c73`: Route
candidate velocity/scalar field output through `rom_basis_t` reconstruction
methods, keeping lift inclusion and output sampling order. Remove the duplicate
manual spatial-mode expansion in `rom_problem_write_outputs`. CPU build and
adaptive scalar smoke pass; full serialization schema/replay coverage remains
open under G8.
D198 — 2026-12-13 / active trial/test sharing policy / integrated at `5a1676a`: Centralize
the active vector-storage alias predicate in `rom_basis_t` and use it in both
materialization and adaptive update sequencing. Retain the existing condition
that sharing is limited to equal selected spaces outside Petrov and constrained
test roles. The cache/basis ownership diagnostic passes; broader G2 evidence
remains open.
D199 — 2026-12-13 / test dictionary encapsulation / integrated at `f5640e4`: Make
the test-role dictionary descriptor private to `rom_basis_t`. Expose rank,
row-count, alias, ownership and borrowed export-view operations; migrate
reader, objective, audit and problem callers to these basis-owned operations.
Keep the existing test dictionary row-copy path and all alias/projection
selection unchanged. CPU application, nonorthogonal dictionary and operator
cache diagnostic builds pass; both focused diagnostics pass with existing
roundoff and finite-difference errors. Constrained production comparison and
the broader basis gate remain open.
D200 — 2026-12-13 / trial dictionary encapsulation / integrated at `2bbf5cf`: Make
the retained host trial matrix private to `rom_basis_t`. Expose borrowed views
for export/streamed projection, row-copy access for diagnostics, and route
scalar boundary restriction through the basis owner. The existing Neko scalar
BC projector and row selection remain unchanged; the value revision advances
when this preprocessing modifies the representation. CPU app and diagnostic
aggregate builds pass; nonorthogonal, cache, scalar transport and adaptive
scalar smoke checks pass. No spatial dictionary copy was introduced.
D201 — 2026-12-13 / closure configuration ownership / integrated at `2630dd8`:
Keep closure-specific JSON parsing and closure compatibility validation with
the memory, spatial POD, URANS, and eddy-viscosity owners. `rom_config_t`
retains shared ROM controls; `rom_problem` passes only a small compatibility
record to concrete validators. Preserve all former defaults and reject rules.
The CPU aggregate and closure owner diagnostics build/pass; Python formulation
configuration passes all supported basis pairs. The early lift still reads
URANS mode to enforce fixed native BCs before closure initialization. Full
streamed production fitting remains unverified. Independent review found no
blocking defect; first-error precedence may change for multiply-invalid
configurations because closure parsing now precedes compatibility checks.
Independent diagnostic rerun is unverified because system `mpi4py` cannot
import `MPI`; the package's recorded CPU diagnostic runs passed.
D202 — 2026-12-13 / adaptive basis update ownership / integrated at `56703e0`:
Move candidate design transform construction, scratch allocation, active mode
application, gradient preparation, optional admissibility diagnostics and
revision advancement into `rom_basis_t%update_from_design`. The problem passes
narrow Neko field/map, weight and transform-policy inputs and retains timer
aggregation. CPU app and diagnostic aggregate builds pass; adaptive sensitivity
smoke exits 0 with 8 modes and objective `1.88349396E+01`. The established
experimental algebraic warning remains; vector-potential runtime convergence
is still unverified. Independent Terra review passes with no blocking defect
and reproduced the scalar algebraic smoke. No-scalar, projected and
D203 — 2026-12-13 / shared volume constraint definitions / integrated at
`81b8796`: Define the volume inequality value and raw density sign once in
Neko-TOP's native constraint module and use them from both the FOM and ROM
constraints. Keep their distinct masks, mapping, normalization and lifecycle
paths; ROM continues to reject mapping. Repair the objective-definition
diagnostic's stale trajectory-evaluator/cache access and set its explicit
viscous domain. CPU app/test build and native-versus-ROM objective diagnostic
pass. Independent Terra review confirms the scalar contract and G6 focused
check pass; streamed closure and integrated optimizer checks remain open.
D204 — 2026-12-13 / shared volume constraint JSON / integrated at `4814b03`:
Read `name`, `mask_name`, `is_max`, `limit` and mapping presence through one
native volume-constraint JSON helper. The FOM initializer and ROM configuration
owner use the same attribute defaults; the ROM still checks `type=volume` and
rejects mapping while the FOM retains its mapping handler. CPU build and the
objective-definition diagnostic pass. Independent Terra review confirms the
default and rejection behavior; full optimizer equivalence remains open.
D205 — 2026-12-13 / eddy objective contribution ownership / integrated at
`b3a0157`: Remove the objective module dependency from the eddy-closure core,
move objective fit-window selection into the fitting module, and have the
objective evaluator consume the closure's energy and quadratic derivative
scale methods. Preserve closure breakdown even when excluded from the weighted
objective. The focused diagnostic checks ratio 0, ratio 2 included and ratio 2
excluded values/gradients; CPU app and diagnostic aggregate build pass. Terra
G6 review passes; streamed fitting and full optimizer integration remain open.
D206 — 2026-12-13 / uniform physical coefficient ownership / integrated at
`bd79603`: Move weighted mean and relative-variation validation for uniform
viscosity/density fields from `rom_problem` to the operator owner. Preserve
the weighted contractions, `1e-12` tolerance, global reduction behavior,
scratch lifecycle, error handling, and fixed-assembly call order. CPU app and
diagnostic aggregate build pass; adaptive scalar smoke passes with the same
8-mode objective. Independent Terra review confirms the move is source
equivalent and introduces no operator or adjoint change. Full production
integration remains subject to open G2/G3/G6/G8 gates.
D207 — 2026-12-13 / adaptive scalar cache policy ownership / integrated at
`76ed50c`: Move adaptive scalar transport cache eligibility checks from
`rom_problem` into `rom_operators_t%assemble_adaptive_spatial_blocks`. Keep
the CPU-only gate, active scalar mode presence, basis value/storage and lift
revision keys, and the conditional enriched-test rank check unchanged. The
CPU aggregate build, cache revision diagnostic and adaptive scalar smoke pass;
the smoke retains its existing experimental algebraic warning. Independent
Terra review found no blocker and confirmed no new collective or assembly
path. Constrained enriched production reuse and GPU runtime remain unverified.
D208 — 2026-12-13 / fixed scalar cache setup ownership / integrated at
`13449ff`: Move fixed scalar transport cache eligibility, invalidation and
forward/optional enriched-test cache preparation into
`rom_operators_t%prepare_fixed_scalar_transport_cache`. Preserve adaptive-CPU
eligibility, exact basis/lift inputs and revisions, and the cache-before-fixed
spatial-assembly order. CPU aggregate build, cache-revision diagnostic and
adaptive scalar smoke pass. Independent Terra review found no blocker and no
dependency cycle. Constrained enriched production reuse and GPU runtime remain
unverified.
D209 — 2026-12-13 / basis cache invalidation lifecycle / integrated at
`b5fd260`: Consolidate projected-tensor, scalar-mixing and optional scalar
transport invalidation in `rom_operators_t`. Standard basis reception keeps
revision-keyed scalar transport storage; Petrov/constrained transitions clear
it. Remove duplicate resets in the shared dispatcher while preserving the
same invalidation state before each receive path. CPU aggregate build, cache
revision diagnostic and adaptive scalar smoke pass. This does not close
streamed constrained/Petrov integration coverage.

D210 — 2026-12-13 / split concrete closure ownership / integrated at
`9b106fa`: Replace the combined URANS, memory and spatial POD implementation
module with one shared capability/compatibility contract and a module per
concrete closure. Preserve each type-bound API and all 46 existing procedure
bodies exactly; update CMake and every source/test consumer to import the
owner directly. CPU application and diagnostic aggregate build pass. URANS
owner exits 0 with zero full-stress policy and projection errors; memory and
spatial owners pass; time-varying BDF1 retains its finite-difference and state
dot checks. Terra review confirms the module graph is acyclic. This does not
complete a shared residual/derivative contribution contract or close G6.

D211 — 2026-12-13 / shared closure capability aggregation / integrated at
`631bfd8`: Move active capability union and adjoint support intersection into
`rom_closure_contract::rom_combine_closure_capabilities`. Keep concrete active
selection and declaration collection in the problem driver. Preserve closure-
free exact/projected-adjoint defaults. The CPU application/diagnostic aggregate
build and memory owner diagnostic pass; the diagnostic covers active, inactive,
unsupported and empty cases. Terra review confirms the previous semantics.
Residual/derivative implementations and their signatures remain closure-owned.
D212 — 2026-12-13 / operator-owned quadratic storage / integrated at
`16e242a`: Assemble the reduced quadratic tensor directly into
`rom_operators_t%quadratic`, remove the full temporary tensor and the later
copy, and retain same-rank matrices during adaptive assembly. Preserve the
convection reset/sign, scalar accumulation, full-stress ordering, and fixed/
adaptive publication behavior. CPU aggregate build, cache lifecycle diagnostic,
adaptive smoke and 1/2-rank packed assembly comparisons pass; scalar quadratic
error is zero and convection relative errors are `9.23e-17` / `1.62e-16`
under `5e-13`. Terra review passes CPU lifecycle/order. GPU matrix-mirror
coherence remains unverified; no accelerator performance claim is made.
D213 — 2026-12-13 / operator-owned forward spatial storage / integrated at
`b45ad54`: Assemble fixed and adaptive forward linear, implicit and constant
blocks directly into `rom_operators_t` storage, eliminating three local
scratch containers and the fixed-path publication copy. Keep same-shape
storage, zero outputs before assembly, and make lift/diffusion reset paths
shape-aware; remove the now-unused fixed-block copy setter. Preserve enriched
test blocks separately. CPU aggregate build, cache diagnostic, adaptive smoke
and 1/2-rank packed assembly comparison pass; independent Terra review finds
no alias or lifecycle blocker. Constrained enriched production and GPU mirror
behavior remain unverified.
D214 — 2026-12-13 / common fixed-linear closure contribution / integrated at
`432c961`: Add an abstract closure operator contract for fixed explicit and
implicit linear residual blocks. Memory contributes its fitted operator to the
explicit residual block; eddy viscosity adds its calibrated molecular term to
the implicit BDF1 block, including the enriched path. These same blocks feed
the model residual and exact derivative/adjoint. Keep memory auxiliary-state
residual/adjoint and URANS time-varying operator/lift methods closure-specific;
the spatial POD closure is fit-only. CPU build and memory/URANS owner plus
time-varying BDF1 diagnostics pass. Adaptive smoke retains its objective.
Independent Terra review finds no placement/sign/derivative blocker. Streamed
production closure fits and constrained optimizer equivalence remain open.

D215 — 2026-12-13 / fixed objective block storage ownership / integrated at
`5d6e92e`: Move fixed viscous objective reduced-block preparation into
`rom_operators_t%prepare_objective_blocks`. Same-rank storage is retained and
reset; rank changes rebuild all three blocks. `rom_problem_assemble_fixed`
continues to coordinate assembly while the operator owner controls storage.
The integrated CPU aggregate build, operator cache revision diagnostic and
adaptive scalar smoke pass. Accelerator mirror coverage remains unverified.
D216 — 2026-12-13 / basis-owned streamed reference projection / integrated at
`a4701ec`: Move trial dictionary selection, host weight staging and ordinary
POD reference projection into `rom_basis_t%project_reference_trajectory`.
Eddy-viscosity and memory fitters retain their own fit windows, forward-family
rank check, calibration/fitting, and closure math. The CPU application and
aggregate diagnostics build passes; memory owner and cache diagnostics pass,
and the adaptive scalar smoke retains 8 modes and objective
`1.88349396E+01`. No live streamed closure fit ran in these checks, so that
integration remains open.
D217 — 2026-12-13 / shared fixed-adaptive initial projection / integrated at
`c5531fa`: Add a narrow simulation adapter in `rom_initial_projection` that
selects the optional scalar state/lift and delegates to the existing basis
projection and reduced Gram solve. Fixed and adaptive reassembly now use the
same operation, preserving canonical Neko state and lift subtraction. The CPU
aggregate build, operator cache diagnostic and adaptive scalar smoke pass; the
smoke retains 8 modes and objective `1.88349396E+01`.
D218 — 2026-12-13 / direct basis dictionary lifetime / integrated at `89390de`:
The basis-owned reference projection now passes its private owned matrix directly
to POD recovery instead of retaining a pointer returned from a binding method
whose actual basis dummy lacked TARGET. CPU application build passes. Terra
review identified and verified this repair; no mathematical contract changed.
D219 — 2026-12-13 / remove unused objective window wrapper / integrated at
`18711df`: Remove the unreferenced `rom_problem` window-measure wrapper and its
sole import. The shared objective window implementation remains the only
production path. CPU application and example builds pass.
D220 — 2026-12-13 / closure-owned URANS lift policy / integrated at `87723ca`:
`rom_problem` now passes the already configured URANS owner's enabled state to
`rom_lift_init`; production lift construction no longer reparses
`urans_closure.mode`. Standalone lift callers retain JSON-derived behavior
when the optional policy is omitted. CPU app and diagnostic aggregate build,
lift weak-decomposition diagnostic, and URANS owner diagnostic pass; the latter
reports exact zero full-stress policy and projection errors.
The `87723ca` package's one-rank adaptive scalar smoke was rerun on the
integrated source and exits 0 with 8 modes and objective `1.88349396E+01`;
the pre-existing experimental algebraic warning is unchanged.
The current integrated one-rank CPU operator equivalence diagnostic was rerun
with the maintained `/tmp/rom_adaptive_scratch_regression/ROM_cpu_assembly.case`
fixture after `87723ca`; exit 0 at `5e-13`, including rectangular Petrov
convection error `1.07e-16`. The diagnostic launched earlier with the ordinary
ROM mini case was stopped after identifying that it opens an SST recovery
stream; it produced no test result and was not a regression failure.
At `f5897bb`, the URANS owner diagnostic adds an explicit policy test with case
JSON set to `off` and the configured closure owner enabled. The lift initializes
through the owner-provided flag and the existing owner diagnostic still exits
0 with zero full-stress and projection errors. This verifies the production
ownership handoff; standalone JSON fallback remains covered by the lift checks.
D221 — 2026-12-13 / eddy-viscosity calibration lifecycle / integrated at
`222bddc`: Add `reset_calibration` to the closure owner and replace direct
problem-driver writes to `calibrated`, `ratio`, and `fit_error`. The operation
preserves requested ratio, maximum ratio and objective policy. The integrated
CPU app and diagnostic aggregate build pass; the memory/eddy closure owner
diagnostic passes with fit residual `3.88345e-16` and verifies policy survives
calibration reset.
The current `222bddc` source also passes the one-rank adaptive scalar smoke:
8 modes, objective `1.88349396E+01`; the pre-existing experimental algebraic
warning is unchanged.

D222 — 2026-12-13 / URANS closure state access / integrated at `0476237`: Make the URANS activation, received-readiness, and molecular full-stress policy fields private and expose side-effect-free owner queries. Update `rom_problem` and URANS diagnostics to use the queries. CPU application and diagnostic aggregate compilation pass; targeted URANS owner diagnostic exits 0 with zero full-stress policy and projection errors. Adaptive CPU sensitivity smoke exits 0 with 8 modes and objective `1.88349396E+01`. Independent Terra review passes. No configuration, combination guard, operator, or numerical behavior changed. Production streamed closure fit remains unverified.

D223 — 2026-12-13 / memory closure configuration ownership / integrated at `fcdd816`: Make memory closure enable, history-state and timescale fields private and expose side-effect-free owner queries. Replace `rom_problem` reads and diagnostic direct configuration with owner bindings. CPU application and diagnostic aggregate compilation pass; focused memory owner diagnostic exits 0 with fit residual `3.88345e-16`. Independent Terra review passes. No recurrence, fit, adjoint, compatibility or MPI behavior changed. Production streamed fit remains unverified.

D224 — 2026-12-13 / spatial closure configuration ownership / integrated at `636e0f3`: Make spatial closure enabled and finite-difference-check policy private and expose side-effect-free owner queries. Update problem orchestration, streamed-fit entry and owner diagnostic. CPU aggregate build and focused owner diagnostic pass (rank 1/1, residual 0); independent Terra review passes. No compatibility, fit, residual or FD-check policy changed. Production streamed fit remains unverified.

D225 — 2026-12-13 / eddy-viscosity policy and calibration ownership / integrated at `82e256f`: Make requested/effective/max ratios, fit error, objective inclusion and calibration status private; expose read-only owner queries. Update problem, objective evaluator and diagnostics to use configuration/calibration methods. CPU app and diagnostics aggregate build pass; memory/eddy owner diagnostic passes at residual `3.88345e-16`; native objective-definition diagnostic passes 3 definitions; URANS owner diagnostic has zero policy/projection error. Independent Terra review passes. No calibration or objective policy changed. Production streamed calibration remains unverified.

D226 — 2026-12-13 / objective state deduplication / integrated at `16c573d`: Remove unused molecular and closure viscous scalar fields from `rom_problem_t`; diagnostic/output values already flow from the single `rom_objective_values_t`. Repository-wide source search confirms no remaining uses; CPU `neko-top` build passes. No output schema or objective behavior changed.

D227 — 2026-12-13 / volume constraint policy ownership / integrated at `b8938fc`: Make enabled/max-min/limit fields private, expose policy queries and a typed configuration operation, and replace problem/test field access. CPU app and diagnostic aggregate build pass; native objective-definition diagnostic passes all 3 definitions including max/min values and gradient signs. Independent Terra review passes. Constraint formula, mask weighting and normalization are unchanged.

D228 — 2026-12-13 / URANS step-time interpolation ownership / integrated at `5b2925f`: Make `integration_start_rel` private, add closure-owned `interpolate_step`, route forward and exact adjoint through it, and remove the shared time-scheme interpolation wrapper. CPU app, mini-app and diagnostics aggregate build pass. Manufactured URANS BDF1 diagnostic and independent NumPy oracle pass: FD error `6.9215e-11`, state-dot error `1.9003e-11`, zero-closure error 0, state/lambda/adjoint errors below `1.74e-17`. Terra review passes. The exact step-time expression and equations are unchanged.

D229 — 2026-12-13 / URANS reduced export ownership / integrated at `24900a7`: Make reduced knot operators/lifts and received outer ID private. Add closure-owned reduced-data snapshot and knot/outer queries; route CSV export and diagnostics through them. CPU app and diagnostic aggregate builds pass; the URANS owner diagnostic reports zero projection/time/operator/lift errors; the reduced-system export diagnostic passes and confirms shifted knot times plus operator/lift CSV ordering. Independent Terra review reran the export diagnostic and found no lifecycle, MPI, host/device or numerical blocker. Full streamed reference fields and knot-time storage remain public, so URANS encapsulation is still incomplete.

D230 — 2026-12-13 / objective-kind flag ownership / integrated at `9470206`: Make viscous/Brinkman/scalar-mixing presence flags private, expose read-only owner queries, and update problem, sensitivity, eddy fit and diagnostics. CPU app, mini-app and diagnostics aggregate builds pass; objective weight, sensitivity-correlation, objective algebra and native objective-definition diagnostics pass (3 native definitions). Independent Terra review confirms no external direct flag access or equation/window/weight change. `configure_presence` remains a typed mutation for synthetic diagnostics and can express all-false state; production JSON configuration still rejects an empty objective set.

D231 — 2026-12-13 / objective-owned eddy-fit interval / integrated at `77d46c5`: Move the reference fit time-window union, clipping and full-trajectory fallback from `rom_eddy_viscosity_fit` to `rom_objective_config_t%fit_window`; remove the redundant free helper. The CPU application, mini-app and diagnostics aggregate build pass. Native objective-definition diagnostic passes all 3 definitions. Independent Terra review confirms exact selection order and interval behavior. No calibration objective/window policy changed.

D232 — 2026-12-13 / URANS reference-payload lifecycle / integrated at `ef6872d`: Make knot times, streamed reference fields and fields-per-knot private. Recovery now fills local buffers and transfers them through `adopt_reference_payload`, which validates metadata/count and move_allocs field storage; received marking is private. CPU app, mini-app and URANS owner/FF diagnostic targets build; owner diagnostic exits 0 with zero full-stress and projection errors. Independent Terra review confirms the prior receive protocol and projection path are unchanged. Production recovery/downstream validation still owns finite/order and DOF checks; the adoption API itself only checks metadata/count. Production streamed-fit evidence remains unverified.

D233 — 2026-12-13 / URANS payload time/field ownership / integrated at `ef6872d`: `rom_urans_closure_t` now privately owns knot times, reference fields and fields-per-knot. Recovery fills local allocatables and the closure adopts them through metadata validation and `move_alloc`; direct received marking is private. CPU app, mini-app and URANS owner/FF diagnostic targets compile, and owner projection/full-stress errors are zero. Terra review passes and confirms state-recovery protocol, field data and projection are unchanged. Finite/order and DOF checks remain in production recovery/projection, not the adoption boundary.

D234 — 2026-12-13 / fitted memory history operator ownership / integrated at `0219817`: Make the fitted history matrix private and expose presence/copy operations. The problem driver now asks the fitted owner to install runtime data directly into the model, preserving one owned runtime copy and a single model revision increment; reduced-system export receives a temporary allocatable snapshot only when memory history is enabled. CPU app, mini-app and diagnostics aggregate build pass after a standalone aggregate rerun; memory owner diagnostic exits 0 with fit residual `3.88345e-16`. Independent Terra review confirms export selection and runtime lifecycle unchanged. Production streamed-fit integration remains unverified.

D235 — 2026-12-13 / spatial closure fit-state ownership / integrated at `11495d6`: Make all spatial closure configuration/results private and expose a cutoff query plus a result snapshot for focused diagnostics. Update the owner diagnostic; production has no direct result reads and no new copy path. CPU app, mini-app, spatial owner diagnostic and diagnostics aggregate build pass. Owner diagnostic exits 0 with retained rank 1/1, residual 0 and `SPATIAL_CLOSURE_OWNER_PASSED`. Independent Terra review confirms fit equations, state and lifecycle unchanged. G6 production streamed fitting remains unverified.

D236 — 2026-12-13 / memory closure fit-state ownership / integrated at `3e99f8b`: Make fit configuration/results (ridge/error/rank, explicit operator, indices, SVD values, fit samples/reference/target/prediction) private. Add fit-result snapshot and fit-sample lifecycle query; update the owner diagnostic. CPU app, mini-app and diagnostics aggregate build pass. Memory owner diagnostic exits 0 with fit residual `3.88345e-16` and `MEMORY_CLOSURE_OWNER_PASSED`. Independent Terra review confirms no external direct field use or fit/report change. Streamed production-fit integration remains unverified.

D237 — 2026-12-13 / memory closure fit-state privacy / integrated at `3e99f8b`: The full retained fit configuration/results/work buffers are now private. Closure diagnostics use `copy_fit_result` and `has_fit_samples`; production fitting, residual/derivative contribution and reporting remain owner-internal. CPU app, mini-app and diagnostics aggregate builds pass; memory diagnostic residual is `3.88345e-16`. Terra review confirms no external direct field use or behavior change. Streamed production-fit integration remains unverified.

D238 — 2026-12-13 / objective scalar-policy ownership / integrated at
`82205e0`: Make objective weights and window endpoints private to
`rom_objective_config_t`. The owner provides typed configuration and
read-only query methods; problem evaluation results, audit output, and
synthetic diagnostics use those methods. The CPU application/mini-app and
full diagnostics aggregate build pass. Focused weighted-objective and native
objective-definition diagnostics exit 0; the latter reports all 3 native
objective definitions. Independent Terra review passes, including review of
the test's retained-weight update. No JSON registration, weighting, interval,
formula, or audit schema change. G6 production streamed closure-fit and
constrained optimizer comparisons remain open.

D239 — 2026-12-13 / objective spatial-mask ownership / integrated at
`e372e07`: Make objective masks and their mesh measures private to
`rom_objective_config_t`. Adaptive sensitivity now requests objective-owned
mask application and measure queries; it retains the same local `vector_col3`
products, subsequent normalization, and replicated/no-extra-reduction data
flow. Synthetic diagnostics install prepared mask/measure pairs through the
owner. CPU app, mini-app and diagnostics aggregate builds pass; sensitivity
correlation, objective-weight, and native-definition diagnostics exit 0. Terra
review passes after correcting an uninitialized synthetic mask fixture. No
objective, sensitivity, MPI, or normalization equation changed. GPU-side
fixture synchronization remains unverified.

D240 — 2026-12-13 / ROM output-policy facade / integrated at `42f4eec`:
Make `rom_problem_t%enable_output` private and expose
`set_output_enabled`. Optimizer initialization and the URANS reference
diagnostic use the operation instead of writing problem state. CPU app,
mini-app and `ROM_rugby_ball_URANS_FF_reference_diagnostic` compile. No output
policy or lifecycle change; the diagnostic was compile-checked, not run in this
package.

D241 — 2026-12-13 / volume-constraint mask ownership / integrated at
`21418bf`: Make the prepared constraint mask and domain measure private to
`rom_volume_constraint_t`. Production preparation retains the same weighted
global measure; prepared synthetic fixtures use a deep-copy setter. The CPU
application, mini-app, diagnostics aggregate and native objective-definition
diagnostic build; the focused diagnostic exits 0 and reports all 3 native
definitions. Independent Terra review confirms the inequality, sign, and
design/gradient paths are unchanged. Device-side fixture synchronization
remains unverified.

D242 — 2026-12-13 / objective configuration privacy / integrated at
`d4bbb59`: Make objective mask names and the scalar-mixing reference value
private to `rom_objective_config_t`; expose a read-only scalar-reference
query for the focused diagnostic. CPU application, mini-app and diagnostics
aggregate build; native objective-definition diagnostic exits 0 and reports
all 3 definitions. No JSON, mask selection, scalar reference, or objective
formula changed.

D243 — 2026-12-13 / shared fixed/adaptive forward spatial assembly / integrated
at `4a2203c`: Centralize the common forward-space contraction call inside
`rom_operators_t`. Fixed and adaptive callers retain distinct metric, cache,
and enriched-test lifecycles and pass their prior stress, dealiasing,
Petrov, scalar-enable, overintegration, and cache-reuse policy explicitly.
Independent Terra review identified and verified the explicit scalar-enable
repair. CPU build, assembly equivalence, cache-revision diagnostic, and
adaptive scalar smoke pass. No operator equation or assembly order changed.

D244 — 2026-12-13 / shared enriched-test spatial assembly / integrated at
`92050b9`: Route fixed and adaptive constrained-enriched test-space spatial
blocks through a common operator-owned helper. Test velocity/scalar selections,
fixed dealiasing/overintegration, adaptive cache-reuse policy, and assembly
order are preserved. Terra review and the CPU build, one-rank assembly
equivalence (`4.23e-16` maximum versus `5e-13`), cache revision diagnostic,
and adaptive scalar smoke all pass. Full G3 formulation/MPI/GPU coverage
remains open.

D245 — 2026-12-13 / production map-pullback diagnostic resolution / checked
on `92050b9`: Add `2e-3` and `1e-3` finite-difference points and require both
mapped-chi and design-pullback comparisons to pass at no fewer than two steps.
The existing per-step tolerances and production formulas are unchanged. The
CPU diagnostic passes with scaled best errors `0.02612`/`0.02588`; errors at
the two largest steps are below `2.2e-13` against a `4.188e-12` tolerance, and
the finite-difference estimates agree within about `1.1e-13`. The manufactured
basis still fails its pressure/admissibility gate; the separately reported
optimizer-gradient gap remains outside this diagnostic's map-pullback
acceptance. This narrows the map-pullback finding but does not close G4–G5.

D246 — 2026-12-13 / adaptive sensitivity dispatch ownership / integrated at
`bd5d1c2`: `rom_sensitivity_compute_density` now returns whether the selected
source requires the adaptive mode-motion pullback; `rom_problem` dispatches on
that result instead of repeating source/tau policy. The exact condition and
validation order are unchanged. CPU `neko-top` and sensitivity-diagnostic
builds pass; the 16-case source/adaptive/tau truth table, raw-density
diagnostic, and current-source adaptive smoke pass (8 modes, objective
`1.88349396E+01`). Terra review passes. A bounded production-step probe was
not usable: the original mini fixture hits Neko's dummy user-initial-condition
callback; a `/tmp` uniform-condition copy reaches the existing scalar
objective shape mismatch. Neither attempt is regression evidence. No
equations, configuration combinations, or optimizer policy changed.

D247 — 2026-12-13 / enriched test-rank metadata ownership / integrated at
`70e7235`: `rom_basis_materialize_active_modes` now publishes
`enriched_adjoint_rank` from its active test rank when constrained-enriched
roles are materialized. Remove the duplicate writes from fixed assembly and
adaptive operator reassembly; adaptive transforms preserve that rank. The
CPU operator-cache/lifecycle diagnostic checks trial rank 2/test rank 3 and
repeated same-shape materialization. Target build and run pass; independent
Terra review also reruns the diagnostic successfully. Terra's fixed-assembly
review found it is a coordinator, with no remaining substantial mathematics
to relocate. No equation, role policy or supported configuration changed.

D248 — 2026-12-13 / enriched test-rank encapsulation / integrated at
`a49f80b`: Make `rom_basis_t%enriched_adjoint_rank` private and expose a
read-only query. Update problem, sensitivity, and audit consumers; diagnostic
export retains the same JSON field/value. The synthetic sensitivity fixture
now establishes its unequal-rank basis and teardown through basis owner
operations. The full ROM diagnostics aggregate builds; operator-cache,
sensitivity-correlation, and adaptive-sensitivity CPU diagnostics pass.
Independent Terra review confirms lifecycle and output behavior. No numerical
policy or scientific behavior changed.

D249 — 2026-12-13 / adaptive sensitivity workspace allocation ownership /
integrated at `bf665e2`: Reuse same-rank reduced BDF1 and objective pullback
moment storage in the existing adaptive cotangent workspace. Preparation clears
each bundle; rank changes reallocate it; workspace teardown frees it. The
reduction and contraction order is unchanged. Current-source nonorthogonal
BDF1/objective, objective-definition, and adaptive-sensitivity diagnostics pass;
repeated same-shape preparation is exercised by the moment diagnostics.
Independent Terra review passes and reruns the three diagnostics. No performance
claim is made; GPU allocation behavior remains unverified.

D250 — 2026-12-13 / canonical ROM CASE schema / integrated at `77f4dec`:
Select ROM through `optimization.solver.type =
rom_mma`; make `optimization.solver.rom` the sole ROM configuration object;
use basis-owned nested options and a list of active closure objects; use common
`forward_stream` and `adjoint_stream` settings for ROM POD and URANS recovery.
Remove obsolete ROM aliases and the ROM state-recovery factory alias while
retaining ordinary non-ROM flat POD/URANS parsing. Keep adjoint POD
normalization at its existing zero default; use supported `mean_only` URANS
statistics and depth-one history for URANS/memory/spatial closures. Implemented
in `rom_config_tools`, `rom_config`, recovery parsers, closure owners, examples
and focused schema/parser diagnostics. Python schema, non-ROM parser, four-pair
mapping, incremental integrated CPU build, lifecycle and closure-owner checks
pass. No scientific formula or objective/optimizer policy changed. Final-source
production MPMD comparison remains UNVERIFIED while the prior 2+2 process is
active; GPU/HIP remains UNVERIFIED. Follow-up: run representative final-source
E:E and F:E CPU MPMD comparisons when the existing process completes, then
close remaining feasible numerical gates.

D251 — 2026-12-13 / strict history rank types / integrated at `a0e0881`: Require Python POD
CASE `basis.history.forward_rank` and `adjoint_rank` to be JSON integers in
`[1, recovered stream rank]`. This rejects coercion of strings/floats and
unavailable history modes before streaming; the table-driven parser diagnostic
covers each case. Ordinary non-ROM parsing is unchanged. Current Python parser
and schema diagnostics pass. No numerical change. The full spatial assembly
regression needs a live ADIOS2 peer and remains unverified pending the active
production MPMD run.

D252 — 2026-12-13 / basis lifecycle regression matrix / accepted: Extend the
existing operator-cache revision diagnostic with shared/independent velocity
mode and gradient teardown, including modes-only partial preparation. Existing
scalar lifecycle checks already cover partial/full storage, repeated
materialization, scalar-disabled operation, reference snapshots and teardown.
The rebuilt diagnostic passes. No ownership design or numerical behavior
changed. Device-pointer lifetime remains unverified pending GPU/HIP hardware.

D253 — 2026-12-13 / URANS recovery hierarchy / integrated at `315fcc6`: Group
URANS averaging under `state_recovery.averaging` (`window_duration`, `method`)
and recovered turbulent-transport fit settings under
`state_recovery.turbulent_transport`. ROM Python preflight validates these
objects; Python and Fortran URANS readers consume them. Flat settings remain
supported for non-ROM cases. Update ROM mini/production examples and the
configuration reference. Cadence, averaging algorithm, transport fit controls,
stream semantics and scientific methods are unchanged. Six-case schema/parser
checks, ordinary non-ROM compatibility, the clean integrated CPU build and the
nested-case URANS owner diagnostic pass. Production final-source MPMD and GPU
execution remain unverified.

D254 — 2026-12-15 / rank-local GPU contractions and packed MPI reductions /
accepted: Linked Neko `device_glsc2`, `device_glsc3`, and `device_glsc3_many`
now expose optional rank-local mode while retaining global behavior by default.
CUDA and HIP reuse device `xp` contractions; the batched result is transferred
once per batch. ROM operator, basis, and objective assembly pack local results
and use the existing MPI reduction. No weighting, scientific method, or
optimizer policy changed. CPU and CUDA one-/two-rank operator and communication
contract diagnostics pass; focused CUDA before/after timings show no material
regression. An independent source review found no blocking issues. HIP
compile/runtime remains unverified. Neko-TOP commit `76a063c` and linked Neko
commit `4597eb8`; full commands, errors, timing data, and logs are recorded in
`docs/rom/refactor_validation.md`.

D255 — 2026-12-15 / POD–ROM trajectory diagnostics / active: Add the
diagnostic under canonical `rom.output.trajectory_diagnostics.enabled`; require
the existing reduced-system shard export so the diagnostic does not establish a
second active-basis data path. Compute direct original-POD-to-active-ROM Gram
products, never compose recycling maps. Reuse existing POD factor output in
ordinary recovery and the already-written unprocessed mode shards in URANS;
write only compact reference histories and reduced matrices. Treat raw overlaps
and solved coordinate maps as separate files. Convert the actual streamed
adjoint elapsed clock using `T_FOM - t_adjoint` and scale by the accumulated
FOM runtime. The current supported ROM state recovery shares one case lift;
distinct-lift algebra is covered by a manufactured test, but no configured
distinct-lift path exists. Adaptive runs are compared only at the reference
basis revision. Integrated E:E CUDA evidence is recorded in
`docs/rom/refactor_validation.md`; other formulations remain unverified.

D256 — 2026-12-16 / truncated forward ROM state in adjoint / accepted:
Add `optimization.solver.rom.adjoint.forward_state_modes` (zero means full
rank). The forward solve and reported objective values stay full rank; the
adjoint-only coefficient trajectory retains the leading active forward
coordinates. Residual Jacobians, objective forcing/state-dependent moments,
residual sensitivity correlations and adaptive mode pullback use the truncated
view. This deliberately computes an approximate gradient when truncation is
active. CUDA E:E URANS-POD integration and focused parser tests pass; the other
basis pairs and HIP remain unverified. Evidence is in
`docs/rom/refactor_validation.md`.

D257 — 2026-12-17 / remove private Neko GPU-reduction dependency / accepted:
Replace every ROM `global=.false.` call to Neko `device_glsc2`, `device_glsc3`,
and `device_glsc3_many` with the pre-existing rank-local `device_vlsc3` API.
Two-vector contractions use a scratch-registry ones vector. Local scalar
contractions and the existing packed Neko-TOP MPI reductions preserve the
single-collective data flow. The initial implementation used repeated native
scalar contractions for local batches pending review of the synchronization
cost; the final batched path is recorded in D258.

D258 — 2026-12-17 / Neko-TOP local CUDA/HIP batch contraction / accepted:
Add a local batched weighted-contraction kernel to the existing Neko-TOP device
math extension for CUDA and HIP. It computes rank-local results with Neko's
device precision accumulator, returns one host result array per batch, and does
not perform MPI. Reuse operation-scoped vector pointer tables; keep the packed
Neko-TOP collective as the sole cross-rank sum. CUDA build and one-/two-rank
legacy comparisons pass at the existing tolerance. Compilation against the
unmodified Neko parent also passes on CPU. CUDA objective value verification
passes before the separate Brinkman density finite-difference check fails; the
full CPU diagnostic passes. HIP/LUMI remains UNVERIFIED. Performance columns
distinguish local device contractions from MPI collectives. Details are in
`docs/rom/refactor_validation.md`.
