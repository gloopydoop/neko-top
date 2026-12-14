# Install and run

Extract the bundle at the root of your new Neko-TOP checkout. It includes hidden `.codex` and `.agents`, the root AGENTS.md and the complete revised technical specification. No earlier setup is required. Review existing files first; `unzip -n` avoids overwriting them. If AGENTS.md or config already exists, merge relevant instructions manually rather than ignoring either file. Start Codex from the trusted repository root. Project-local config loads only in a trusted project; verify effective model and agent discovery in your installed CLI. Model IDs and config keys were checked against current documentation, but this bundle has not been run against your installed Codex or account. Keep existing permissions and approvals; no full-access switch is included. `reviewer` is behaviourally read-only, not a separate sandbox. `.agents` is ordinary project documentation, not automatically loaded as agent roles. AGENTS.md and the launch prompt explicitly reference it.

```bash
unzip -n ~/Downloads/neko_top_rom_codex_luna.zip
codex
```

Initial prompt (paste into Codex):
```
Execute `.agents/TASK.md` under `AGENTS.md` and `.agents/WORKFLOW.md`. The authoritative remaining-refactor requirements are the complete `docs/rom/FINAL_ARCHITECTURAL_REFACTOR.md`; read it fully and follow its package and acceptance criteria. Preserve the current source and uncommitted user files. Begin substantive implementation after the required source and architecture inspection. Do not replace implementation with planning or progress administration. Keep the concise checklist in `docs/rom/refactor_progress.md` current and report only verified outcomes.
```

Resume prompt:
```
Resume `.agents/TASK.md`. Re-read all of `docs/rom/FINAL_ARCHITECTURAL_REFACTOR.md`, inspect live Git state, then use the active checklist in `docs/rom/refactor_progress.md` and relevant decision/evidence records. Continue the first incomplete substantive package. Preserve user changes, and do not mark requirements complete without source and verification evidence.
```

Configuration references (checked 10 December 2026): https://developers.openai.com/codex/config-reference ; https://developers.openai.com/codex/subagents ; https://developers.openai.com/api/docs/models . `max_concurrent_threads_per_session` excludes the root; older clients may recognise legacy `max_threads` instead. Use only one key; if the installed CLI rejects the current one, check its documentation before changing. Subagents inherit parent permissions. No model cost or runtime guarantee. The execution policy uses the cheaper model deliberately; independent review and tests are the safeguards.
