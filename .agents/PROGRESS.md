# Resume pointer

State: ACTIVE (P0 / G0 overall UNVERIFIED; P1C dense extraction passed; one limited mechanical P1A slice in progress).
Integration branch / SHA: `ROM_REFACTOR_LUNA` / `1ffb84bd26b156a53bf34775ce3db09ecc9684de` (latest integrated commit; baseline source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`). Task inputs remain untracked and preserved.
Frozen baseline SHA and Neko revision: source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`; Neko `445b58032f946ff39eb0aea00192ff8e89da17b7` plus protected local data_streamer change. Sibling case is supplemental only due dirty source provenance.
Active package: P1A mechanical scalar-result slice only; P0/G0 remains open.
Canonical phase ledger: `docs/rom/refactor_progress.md` (create at G0; until then this file is the pointer)
Current worker(s): `/root/p1a_facade` (P1A, only `rom_problem.f90` and `rom_optimizer.f90`).
Next action: review the P1A diff and exact CPU build, then continue P0/G0 evidence or another explicitly limited safe slice. Canonical ledger: `docs/rom/refactor_progress.md`.
Open blockers: no exact-source spatial modes/case; sibling E:E CUDA campaign is qualified but recorded `c9915d…-dirty` and cannot provide current CPU evidence. Existing deviatoric-closure diagnostic has a pre-existing missing symbol. External Neko user changes remain protected.

Update this short pointer after each verified merge, interruption or handoff. Do not duplicate the full ledger. Keep exact branch, last integrated SHA, first unfinished package, and blocker pointers. Do not mark any gate passed on installation alone.
