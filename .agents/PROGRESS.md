# Resume pointer

State: ACTIVE (G0 PASS for available CPU baseline/inventories; G1 PASS for available representative CPU evaluation; broader configuration matrix and GPU/HIP remain UNVERIFIED; P1A/P1B/P1C passed).
Integration branch / current source SHA: `ROM_REFACTOR_LUNA` / `587c751` (latest production source commit `587c751`; frozen source baseline `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`). Task inputs remain untracked and preserved.
Frozen baseline SHA and Neko revision: source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`; Neko `445b58032f946ff39eb0aea00192ff8e89da17b7` plus protected local data_streamer change. Sibling case is supplemental only due dirty source provenance.
Active package/gate: P2C lift/quadrature/revision ownership / G2. P2B implementation slices through `587c751` are integrated. The pairing diagnostic passes; the transpose diagnostic fails identically on frozen baseline and candidate, so that property remains an open baseline issue and G2 is not passed.
Canonical phase ledger: `docs/rom/refactor_progress.md` (create at G0; until then this file is the pointer)
Current workers: no active worker. The exact integrated `587c751` CPU build/smoke and 2+2-rank mini differential passed with cloned JSON dependency metadata. The larger projection transpose diagnostic remains UNVERIFIED.
Next action: implement a bounded P2C lift/cache ownership slice, preserving field/vector representations and equations; then continue revision invalidation work, assess remaining P2B checks, and perform independent G2 review. Canonical phase ledger: `docs/rom/refactor_progress.md`.
Open blockers: no representative CPU baseline for all basis pairs/transforms/closure modes and no GPU/HIP evidence; these remain UNVERIFIED through later gates. The 15,000-step campaign case has dirty source provenance and no archived replay streams. Existing deviatoric-closure diagnostic has a pre-existing missing symbol. G0 ownership map is complete at source `1ffb84f`; external Neko user changes remain protected. The original `neko-top-pod-restack` checkout was not modified; tests used `/tmp/neko-top-pod-restack-test`.

Update this short pointer after each verified merge, interruption or handoff. Do not duplicate the full ledger. Keep exact branch, last integrated SHA, first unfinished package, and blocker pointers. Do not mark any gate passed on installation alone.
