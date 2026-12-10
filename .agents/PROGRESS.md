# Resume pointer

State: ACTIVE (P0 / G0 and G1 UNVERIFIED; P1A facade milestone passed; P1B output ownership integrated/reviewed with exact short CPU E:E one/two-rank comparisons; P1C dense slice passed).
Integration branch / latest ledger SHA: `ROM_REFACTOR_LUNA` / `a19cb9e` (latest production source commit `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7`; frozen source baseline `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`). Task inputs remain untracked and preserved.
Frozen baseline SHA and Neko revision: source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`; Neko `445b58032f946ff39eb0aea00192ff8e89da17b7` plus protected local data_streamer change. Sibling case is supplemental only due dirty source provenance.
Active package/gate: P0/G0 full 15,000-step CPU reference and G1 full representative comparison. Short E:E CPU output/replay comparisons at one and two Neko ranks passed, but do not close the full case gate.
Canonical phase ledger: `docs/rom/refactor_progress.md` (create at G0; until then this file is the pointer)
Current workers: none (P1B implementer and targeted reviewer completed).
Next action: complete the original 15,000-step baseline/candidate CPU comparison in isolated scratch when the several-hour runtime is practical; do not write to the sibling checkout. The archived case has no replayable stream inputs. Canonical ledger: `docs/rom/refactor_progress.md`.
Open blockers: original full case comparison not complete (serial measured ~2 s/step; two Neko ranks ~1 s/step), so G0/G1 stay UNVERIFIED and P2 is gated. Sibling E:E CUDA campaign remains qualified historical evidence only (`c9915d…-dirty`). Existing deviatoric-closure diagnostic has a pre-existing missing symbol. G0 ownership map is complete at source `1ffb84f`. External Neko user changes remain protected.

Update this short pointer after each verified merge, interruption or handoff. Do not duplicate the full ledger. Keep exact branch, last integrated SHA, first unfinished package, and blocker pointers. Do not mark any gate passed on installation alone.
