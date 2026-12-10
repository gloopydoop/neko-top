# Decision log (root only)

D000 — Execution policy: Luna Medium orchestrator, Luna High leaf roles, one worker normally, two max, no nested agents or automatic higher-model escalation. Use automated regression evidence and mandatory independent reviews at high-risk gates. No science change authorised by this decision.
D001 — Technical authority: preserve the original specification's scientific contracts and G0–G8; revised section 14 and WORKFLOW govern delegation. The live linked Neko source is authoritative for API availability and discrete semantics. No proposed type/file name is mandatory if an existing cohesive abstraction is better.
D002 — 2026-12-10 / P0 / superseded by D003: G0 baseline evidence may only use artifacts produced from the exact current ROM source/case/dependency state. This rejected the then-known `results/NO_CHANGE/ROM_low_Re_mini` output (`0abcb621…`, different case and `rom_problem.f90` checksum). That rejection does not apply to the subsequently identified production campaign; see D003 and its evidence. Scientific impact: none.
D003 — 2026-12-10 / P0 / accepted: The corrected sibling path contains a frozen E:E rank-4+4 CUDA campaign (`production_20261209-171402_Ju6NHV/01_r4_none_i1_p1_f0`). The four committed ROM-source deltas from recorded `c9915d…` to baseline `ca42fea…` are inactive or logging-only for this case. Since provenance is `c9915d…-dirty`, the exact run-time tree cannot be reconstructed; use only as a qualified historical schema/reference artifact, not an exact-source or CPU oracle. Independently reviewed evidence: `.agents/evidence/g0-baseline/sibling-run-review.md`. Overall G0 remains UNVERIFIED for exact-source spatial and current-backend coverage. Limited P1C dense algebra work may proceed using exact-source dense CPU tests and does not rely on this artifact; this is not a G0 PASS or a waiver of later gates. Scientific impact: none. Follow-up: P0 remains open for spatial exact-source coverage; keep unverified coverage visible through G8.
D004 — 2026-12-10 / P1A / accepted: With G0 still UNVERIFIED, only a first mechanical facade slice is authorized to proceed: expose compact already-computed scalar evaluation diagnostics and replace the optimizer's corresponding direct reads, while preserving all evaluation/call order and logging. No formula, flag, decision, or output schema changes. This is safe independent work under the WORKFLOW limited-scope rule and is not a G0 waiver or P1A completion. Stop if the facade requires broader or numerical edits. Evidence target: exact CPU build and frozen dense smoke; spatial optimizer behavior remains UNVERIFIED. Consumers: subsequent P1A slices and output extraction.

Append concise entries:
- ID, date/phase, status (proposed/accepted/rejected/superseded)
- Decision, affected interface/owner, reason and alternatives
- Source symbol / baseline SHA / test evidence
- Scientific impact and authorisation (if any)
- Consumers, migration consequences, follow-up package

Do not record an implementation assumption as a verified fact. Preserve superseded decisions for provenance. Only root changes this file.
