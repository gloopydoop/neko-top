# Decision log (root only)

D000 — Execution policy: Luna Medium orchestrator, Luna High leaf roles, one worker normally, two max, no nested agents or automatic higher-model escalation. Use automated regression evidence and mandatory independent reviews at high-risk gates. No science change authorised by this decision.
D001 — Technical authority: preserve the original specification's scientific contracts and G0–G8; revised section 14 and WORKFLOW govern delegation. The live linked Neko source is authoritative for API availability and discrete semantics. No proposed type/file name is mandatory if an existing cohesive abstraction is better.
D002 — 2026-12-10 / P0 / accepted: G0 baseline evidence may only use artifacts produced from the exact current ROM source/case/dependency state. Historical outputs in the sibling `neko-top-pod-restack` checkout are rejected for comparison: their metadata names source `0abcb621…`, the corresponding `rom_problem.f90` checksum differs from current, and the archived case changes timestep, dealiasing, and boundary conditions. Do not copy or reuse those outputs as numerical references. Basis owner: P0 baseline; evidence in `.agents/evidence/g0-baseline/manifest.md`. Scientific impact: none. Follow-up: obtain a current-source fixture and complete G0 before production packages.

Append concise entries:
- ID, date/phase, status (proposed/accepted/rejected/superseded)
- Decision, affected interface/owner, reason and alternatives
- Source symbol / baseline SHA / test evidence
- Scientific impact and authorisation (if any)
- Consumers, migration consequences, follow-up package

Do not record an implementation assumption as a verified fact. Preserve superseded decisions for provenance. Only root changes this file.
