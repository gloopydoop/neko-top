# ROM refactor progress ledger

## Active specification checklist

Authoritative requirements: [`FINAL_ARCHITECTURAL_REFACTOR.md`](FINAL_ARCHITECTURAL_REFACTOR.md). This is the single status checklist; detailed commands and outputs are in [`refactor_validation.md`](refactor_validation.md). A requirement stays open until source and required verification both support closure.

| Specification | Status | Remaining acceptance work |
|---|---|---|
| §§2–3, 8 | PARTIAL | Objective adapters and governing-operator separation are in place; separate finite-difference checks now pass for viscous and Brinkman objective mode cotangents. The objective list now records the complete initialized FOM-position-to-adapter mapping, preserves gaps for auxiliary functionals, and validates both mapped identities and unmapped auxiliary slots before continuation-weight sync. The native objective-definition diagnostic passes with the FOM auxiliary objective present; an interleaved-auxiliary runtime fixture is still unavailable because the current FOM constructor appends that auxiliary functional after CASE objectives. The integrated adaptive mapped-gradient mismatch persists on the experimental manufactured basis (including viscous-only), which fails the admissibility projection gate; its coupling/source remains unresolved. Complete per-instance sensitivity ownership and multi-window/mask end-to-end coverage remain open. |
| §4 | PARTIAL | Factory-created closure list and capability dispatch exist; singleton auxiliary/time-varying/objective contributions remain restricted and explicitly fail validation when duplicated. The test-only closure diagnostic now attaches two independent linear instances through the list API and verifies explicit and implicit contributions compose while one objective-capable instance remains valid. Singleton capability cardinality is now computed from active instances' declared capabilities instead of enumerating specialized closure classes; current limits remain until the BDF1/adjoint consumers support multiple auxiliary or time-varying instances. URANS runtime diagnostics now flow through its closure instance and list interface, not a concrete problem member. A closure-free URANS-POD 2+2 MPMD now completes; its forward/adjoint basis files match the active-closure run bit-for-bit, confirming recovery is independent of transport-closure activation for that fixture. Active auxiliary problem-level export and supported streamed fitting combinations need valid integrated fixtures. |
| §5 | PARTIAL | Generic auxiliary trajectory state and exact BDF1/adjoint paths pass focused checks; closure composition and integrated auxiliary-state checks remain open. Linearised adjoint has no cubic zero tensor (verified). |
| §§6–7 | PARTIAL | Transformation operations and separate-module manufactured JVP/VJP dispatch pass (`3.47e-18` and `6.94e-18`); equal-space storage is shared. Projected runtime pairing, provenance/recycling and full spatial-copy ownership review remain open. |
| §§9–10 | PARTIAL | Objective and residual sensitivities are separated; design-only constraints use Neko-TOP machinery. Design sensitivity retrieval, metric projection, and directional conversion now dispatch through `design_t`; Brinkman preserves its existing SEM conventions. The optimizer now obtains raw density and mapped gradient through one `compute_mapped_sensitivity` operation with separate timing outputs; exact/projected audit variants retain explicit raw-source paths and use the same mapped operation; the audit-specific runtime branch remains unverified on an admissible integrated basis. The native constraint diagnostic and 2+2 MPMD constraint projection check pass. Isolated objective cotangents pass directional checks; the integrated adaptive mapped-gradient mismatch remains open and its current production reproduction uses an explicitly inadmissible experimental basis. |
| §§11–13 | PARTIAL | Canonical configuration defects are addressed; four malformed example ROM subtrees are now correctly nested and the six-example CASE schema diagnostic passes. Objective logging is component-driven, and FOM/ROM objective-log order is validated by the objective list through the ROM problem facade; the optimizer no longer reaches into the objective list for this contract. Reduced-system export now borrows the closure list and asks it for generic diagnostics/runtime exports instead of carrying concrete auxiliary-closure and copied diagnostic fields. A current-source 2+2 CPU MPMD exercised the facade and matched the prior fixture's non-timing objective/design/constraint values to roundoff. Disabling optimizer output now suppresses validation/gradient CSVs without skipping calculations. Reference/candidate ROM evaluation, FOM validation, and candidate metric/policy assessment are factored as workflow operations. FOM sensitivity retrieval and diagnostic-audit gradient conversion use generic design contracts, with mapped-density fallback preserved for identity designs; reduced candidate assembly requests the mapped coefficient through `design_t` rather than selecting Brinkman. This package made integrators, equation operators, spatial staging, output configuration and most resolved problem settings private; audit clients now consume the policy snapshot for substeps and formulation. Outer-step reference sync, design indexing, basis refresh, ROM output and audit initialization now form one optimizer lifecycle helper. The objective and closure list components are now private and exposed to diagnostics through cohesive borrowed owner accessors; the objective-definition diagnostic verifies the empty-list case, and the polymorphic closure diagnostic reaches both factory-created and manufactured instances through the borrowed owner accessor. The reduced-system export view now borrows basis, governing-operator and lift owners instead of flattening their many members; a fresh 2+2 CPU MPMD matched stable objective/design/constraint records and exported operator values to at most `2.01e-13`. Test diagnostics still access basis and selected reduced work arrays directly, and remaining problem settings plus audit-heavy `rom_optimizer_step` remain. |
| §14 | PARTIAL | CPU rank-local assembly checks pass on one and two ranks (two-rank max relative error `2.06e-16`); device assembly still mixes `device_vlsc3` rank-local capability with globally reducing `device_glsc3`/`device_glsc3_many`, and Neko exposes no local pair-contraction counterpart. The reusable pointer-table path depends on the batched global operation. A uniform contract preserving that path remains open; GPU/HIP/OpenCL execution is unverified. |
| §§16–17 | PARTIAL | A fresh Release build at source SHA `3c9d921` completed for `neko-top`, the full rugby-ball diagnostics aggregate, and `ROM_low_Re_mini`; a 2 Python + 2 Neko MPMD with that linked executable completed with four `Normal end.` markers and control `STOP`. Stable objective/design/constraint records agree within `1e-12`, and exported H/Q/b within `2.01e-13`, against the prior passing fixture. A first fresh run had small ROM objective differences (`2.5e-10` reference, `1.2e-10` candidate); a repeat reproduced the frozen records exactly, so that single run-to-run variation remains unexplained. Broader scientific equivalence and GPU/HIP/OpenCL execution remain open. |
| §19 | OPEN | Answer the design-review questions against final source with exact references, evidence and limitations. |


## Current implementation notes

The source keeps the completed objective, closure, transformation, basis,
constraint, BDF1/adjoint, and exporter work. Detailed implementation evidence,
commands, numerical results, failed attempts, and limitations remain in
[`refactor_validation.md`](refactor_validation.md); architectural choices are
in [`.agents/DECISIONS.md`](../../.agents/DECISIONS.md).

Latest commits on `ROM_REFACTOR_LUNA` include `0c33c3b` (objective weight
refresh diagnostic), `1860903` (private lifecycle state), `acdb19c` (private
performance internals), `4d88371` (filtered objective weight synchronization),
`432458d` (grouped private time grid), `e807387` (objective basis cotangent
finite differences), `d17778b` (private objective accumulator), and `b452a59`
(candidate assessment extraction and native contraction audit). Preserve
pre-existing unrelated untracked user assets.

## Next implementation focus

Continue with a substantive remaining architecture item. Highest-priority open
technical issues are the reproduced adaptive cotangent mismatch, further
optimizer workflow decomposition and public-state ownership, closure capability
composition/active auxiliary integration, projection and basis-provenance
review, and backend-consistent local contraction semantics. The architectural
acceptance checklist remains partial; do not mark the refactor complete until
§19 has been checked against final source and the specified integrated
numerical evidence is present.
