# Execution protocol — Luna-only, evidence gated

## 1. Ownership and role separation
The root is the only orchestrator. It owns scheduling, branch/merge decisions, public interface contracts, worktree setup and cleanup, gate acceptance, scope changes, central decisions and progress. It must understand the contracts of interfaces it approves, but should not independently redo the leaf's implementation or exploration. Use deterministic shell/Python comparisons in preference to reasoning about long logs. Small root-only edits (build registration, ledger, integration conflict resolution, trivial mechanically verifiable changes) are encouraged if safe. Subagents are leaf roles, never orchestrators. No nested agents. Every spawn consumes additional tokens; the cap is not a requirement to fill both slots.

| Role | When to use | Writes |
|---|---|---|
| baseline | G0 / missing reference | assigned baseline tooling, evidence only |
| implementer | cohesive numerical/architecture change | exclusively assigned source/tests |
| neko_auditor | unresolved native API contract; usually let implementer inspect directly | none; inventory delta returned |
| debugger | reproducible nontrivial regression after implementer repair attempt | only if explicitly authorised |
| reviewer | mandatory gates and high-risk diffs; independent from implementer | no production/reference/test edits |

## 2. First launch and resume
1. Read TASK, this workflow, and the complete authoritative `docs/rom/FINAL_ARCHITECTURAL_REFACTOR.md`, plus relevant local instructions, progress and decisions. The new specification takes precedence over conflicting legacy package plans and progress prose. Re-read it after compaction, on session resume, and before each major package. Any delegate must read it and the relevant acceptance criteria. Verify model/config discovery in CLI; if unavailable do not silently switch to a costlier model. If subagents unavailable, root can work serially and record that independent review is outstanding; do not claim independent review by relabelling yourself.
2. Inspect `git status --short`, branch, HEAD, actual linked Neko dependency and existing build instructions. Record user changes and never overwrite them. Establish a dedicated integration branch only when safe; if dirty files overlap, preserve them in place and use a clean authorised worktree or report blocker. Baseline must include the exact intended source state; do not silently drop intended changes. Do not stash/reset/clean automatically. No remote writes.
3. Set paths for scratch, reference source/build, candidate builds and evidence. Use existing project build/testing procedures. Verify worktree dependency and library resolution; worktrees may not automatically have submodule content. Do not independently mutate a shared dependency checkout. If worktree isolation is impossible, use serial tasks in the authorised checkout with separate builds as feasible.
4. Open G0. Commission one baseline agent, with root handling branch setup and review. Establish the compatibility matrix, frozen artefacts/tolerances, test commands, API inventory and source ownership map. Record what cannot be run. Do not spend tokens recreating the historical audit if the code is unchanged; verify only the claims on which implementation relies.
5. Maintain one concise requirement checklist in the canonical progress ledger, mapped directly to the new specification. Mark items complete only when source changes and appropriate verification support them; preserve detailed historical evidence separately without duplicating the active checklist. On later sessions re-read the complete new specification, then read the current package entry, decisions since last verified SHA and live Git status/history; inspect worktrees and pending patches. Do not repeat valid tests unless dependency, code, fixture, environment or acceptance criterion changed, or earlier evidence is unreliable.

## 3. Scheduling algorithm (repeat until G8)
Select the earliest ready package from PACKAGES with satisfied prerequisites. Read the corresponding technical sections and gate. Decide whether root can do the tiny deterministic work itself, or delegate. Assign exactly one owner, record base SHA, allowed files, agreed interfaces, build/test path, and stopping condition. If two packages truly have no overlapping writes, no shared unresolved API, and separate builds, a second leaf is allowed. Do not parallelise merely because time is available. If dependency is discovered, stop or serialise the second package. One writer for `rom_problem.f90`, common CMake files, config and public interfaces at a time; even in separate worktrees, avoid conflicting extractions from the same driver. Workers do not write central docs or integrate.

Use Codex spawn/wait/steer/close tools as available; do not invent commands or run nested Codex CLI processes. Wait without a tight polling loop; use a running worker for a clarification or one bounded repair instead of a new scan. On return, inspect `git diff --stat` and actual diff of the recorded base to candidate, plus test exit status and small numerical summary. Run cheap automated gate checks. Do not require a separate reviewer for a trivial extraction with exact reference equality unless a mandatory milestone applies. After significant scientific interface changes or at G2–G6 and G8, use an independent reviewer. G0/G1 and G7 use targeted independent review where high-risk or ambiguous; every numerical replacement at G7 requires independent equivalence review. At least one reviewer must independently check G0 baseline evidence before substantial production edits; root may do this since the baseline leaf created it. If two independent packages finish, review both in one bounded review only when relevant expertise/context overlaps; otherwise review separately. Close workers after their handoff is saved, freeing a slot for review.

Apply fixes only to the offending package, rerun affected tests, re-review blocking findings. Merge/cherry-pick only reviewed changes with a clean known base and no failed required gate. Integrate in dependency order, one package at a time, and rerun affected regressions on the resulting integration SHA (component success is not integrated success). No merge of speculative patches. An unavailable backend may remain explicitly UNVERIFIED under the technical gate's allowances; do not waive a required CPU/scientific check. Record the result and next task. Continue without asking the user after each phase unless a decision truly requires their authority.

## 4. Work order template (root sends this, filling every relevant field)
```text
Package ID / title:
Technical spec sections and gate: (include section 3; precise subsections)
Prerequisite verified SHA(s) / gate evidence:
Assigned branch / worktree / actual base SHA:
Allowed source/test files and exclusive shared-file owner:
Read-only dependencies / forbidden changes:
Existing interfaces to use; signatures, owner, lifetime, host/device, MPI/weights:
Concrete implementation tasks and old paths to remove:
Frozen fixture / reference manifest / tolerances:
Build dir / output dir / exact commands or existing script entry points:
Required checks (including invalid configuration or failure paths as relevant):
Expected handoff: commit, diff summary, evidence, remaining risks:
Stop if: ownership/API contract changes, unavailable prerequisite, unexpected scientific difference, or unrepairable failure.
Do not spawn agents, re-audit the whole repository, or expand the scope. Read only the referenced parts of the specification plus needed source. Return compact evidence.
```
Do not delegate a vague instruction such as "refactor the basis" without giving the actual phase, owned files, expected data contracts and tests. The package catalogue supplies scope, but the live inventory determines concrete paths/signatures. A reviewer receives the actual candidate SHA/diff, relevant contract, test manifest, log locations and acceptance criteria, not just the implementer's narrative. A debugger receives one reproducible failure and one expected contract, not an open-ended task.

## 5. Evidence and gate rules
Status vocabulary: NOT_STARTED, ACTIVE, PASS, FAIL, UNVERIFIED, BLOCKED. PASS means all checks required for that gate actually ran and met predeclared criteria, except separately labelled optional/unavailable coverage expressly allowed by the specification; report these distinctly. A prerequisite FAIL stops dependent work. UNVERIFIED never silently becomes PASS; advance only on nondependent tasks or with a documented permitted limited-scope gate. BLOCKED needs exact missing input/resource and next action. Use `.agents/DECISIONS.md` to record interface choices and reasons, not long discussion. Preserve old outputs and baseline hash. Record command, exit code, source/fixture SHA, dimensions/ranks, error/tolerance, backend and artifact path. For mechanical moves expect exact equality where deterministic; numerical reorderings need justified tolerances. Never compare raw coefficients across differing bases without coordinate maps. Independent projected adjoints need not pass the exact discrete Taylor test; test the appropriate contract. No changes to frozen references to make tests pass. Test failures must be classified by reproducing the baseline where feasible.

## 6. Escalation and token economy
If an implementation fails, give the same worker one focused repair instruction. If still failing, use a debugger or reviewer to diagnose once; allow a second repair only with new evidence. If still blocked, stop that package, save a compact escalation note, continue safe independent work if any, and report to the user. Do not loop indefinitely or create a chain of agents repeating the same investigation. Mathematical discrepancies, uncertain transpose/mass/BC/collective contracts, or proposals to change science require explicit derivation and independent review. The root can request user-authorised stronger-model assistance, but MUST NOT automatically spawn or switch to Terra/Sol/Astra. A stronger-model request must identify the exact question, attempted tests, relevant file/symbol and why Luna was insufficient; no broad re-audit.

Prefer scripted comparisons and filtered logs (retain full logs on disk), read changed functions instead of entire files, and use existing inventories and decisions. No continuous auditor, reviewer, debugger, full-repository scanner or all-agent brainstorming. Do not create a new worker for routine integration, formatting or a one-line fix. Keep handoffs brief (normally under 500 words; link paths for details). Do not duplicate the full task spec in a prompt. Reuse a worker for a coherent package and its repair; close when done. Do not duplicate a worker's tests blindly; independently test the most discriminating risks. No artificial token-count claim or hard token cap: these are behavioural rules, not billing guarantees.

## 7. Handoff template (leaf to root)
```text
Package / role / base SHA / candidate SHA:
Files changed and old responsibilities removed:
Native API evidence (revision, path, symbol, contract), or N/A:
Tests: exact command | exit | measured error | tolerance | backend | log path
Scientific contract changes: NONE or explicit discrepancy (do not conceal)
Known risks / unavailable coverage / blocking findings:
Gate(s): PASS / FAIL / UNVERIFIED with reasons:
Integration order or next minimal action:
```
Root records evidence before closing agent or session, and updates the ledger after each merge and before compaction/handoff. A user pause or genuine environment limit is not completion. Resume from the first unfinished dependency rather than generating a fresh plan.
