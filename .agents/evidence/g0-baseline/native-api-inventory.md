# G0 linked Neko API inventory (root review)

Source revision is Neko `445b58032f946ff39eb0aea00192ff8e89da17b7`, version
1.99.9, precision `dp`, CPU backend. The checkout has the protected local edit
to `src/io/data_streamer.F90` described in `manifest.md`; the linked
`external/neko/lib/libneko.a` was rebuilt after that edit. No replacement is
approved by this inventory; API reuse candidates need phase-specific
equivalence tests.

| API / linked source | Observed contract | ROM implication |
|---|---|---|
| `vector_math::vector_glsc2(a,b,n)` / `vector_glsc3(a,b,c,n)`, `external/neko/src/math/vector_math.f90:730-768` | Dispatches CPU to `math::glsc2/glsc3`; device to `device_math::device_glsc2/device_glsc3`. Device `glsc*` is global; CPU `glsc*` is the established global math path. | Do not treat these wrappers as rank-local contractions. |
| `math::glsc2(a,b,n)` / `glsc3(a,b,c,n)`, `external/neko/src/math/math.f90:1304-1349` | Host OpenMP local accumulation in `xp`, followed by one `MPI_Allreduce` with `MPI_EXTRA_PRECISION` on `NEKO_COMM`. | The global host wrapper has a different precision/communication contract from local `vlsc*`. |
| `math::vlsc2(u,v,n)` / `vlsc3(u,v,w,n)`, `external/neko/src/math/math.f90:906-935` | OpenMP local accumulation in `rp`, no MPI call. | Suitable only for local host contractions; ROM currently uses explicit `xp` accumulation for precision. |
| `device_math::device_vlsc3(u_d,v_d,w_d,n,strm)`, `external/neko/src/math/bcknd/device/device_math.F90:1331-1361` | Device local vector reduction into `rp`; dispatches HIP/CUDA/OpenCL/Metal. No MPI reduction in this wrapper. | Candidate for local device work only after precision and synchronization comparison. |
| `device_math::device_glsc3(a_d,b_d,c_d,n,strm)`, same file `:1364-1398` | Device weighted contraction accumulated through `xp`; calls `MPI_Allreduce` unless `HAVE_DEVICE_MPI`; returns converted `rp`. | ROM device scalar contractions are already global. A second packed MPI reduction would overcount. |
| `device_math::device_glsc3_many(h,w_d,v_d_d,mult_d,j,n,strm)`, same file `:1401-1439` | Batch result uses `xp`; global `MPI_Allreduce` on the `j` results unless `HAVE_DEVICE_MPI`; pointer-table and fields supplied by caller. | Current `rom_glsc3_many_ptrs` uses this kernel and frees its table each call; persistence is a later measured optimization, not a G0 replacement. |
| `projection::projection_t`, `external/neko/src/common/projection.f90:63+` | Owns host/device basis arrays, raw device pointer tables and projection workspace; device path uses `device_glsc3_many` or device projection kernels. MPI behavior depends on `NEKO_DEVICE_MPI` and backend branches. | Preserve `rom_projection_ax_t extends(ax_t)` and its current BC/solver contract; do not infer a generic admissibility projector from batched contractions. |
| `operators::opgrad(ux,uy,uz,u,coef,es,ee)`, `external/neko/src/math/operators.f90:308-344` | Backend-dispatched weak gradient (`wgradm1` per source comment); `coef` owns SEM metrics and element space. | Weighted/assembled semantics must be checked before using as an unweighted contraction input; GLL/GL mass factors must not be duplicated. |
| `operators::conv1(du,u,vx,vy,vz,Xh,coef,es,ee)`, same file `:432-473` | Backend-dispatched SEM convection action, field-shaped inputs and vector-shaped output, element range optional. It is not a reduced bilinear pair API. | Do not replace explicit ROM bilinear assembly without proving both-argument derivative, lift, scalar, weighting and history semantics. |
| `operators::convect_scalar(...)`, same file `:492-521` | GLL/GL OIFS action, with explicit interpolator and both coefficient sets; assembles/scatters and applies inverse mass according to its contract. | Not a drop-in for reduced tensor assembly. Inspect mappings and GL weights before any reuse. |
| `adv_dealias_t`, `external/neko/src/fluid/bcknd/advection/adv_dealias.f90:53-100`; `adv_no_dealias_t`, corresponding file `:50-68` | Runtime advection implementations own compute, compute_scalar, ALE, init/free; dealias version owns GL coefficients, GLL/GL spaces, interpolator and work arrays. | Existing ROM `rom_overintegration_t` is the nearer owner to preserve; a full time-dependent scheme may include unwanted terms. |
| `operators::strain_rate_r4(s11,s22,s33,s12,s13,s23,u,v,w,coef)`, `external/neko/src/math/operators.f90:716-785` | Forms symmetric velocity gradient with diagonal derivatives and half-sum off-diagonal terms; implicit device path is deprecated in favor of `strain_rate_d`. | Compare component ordering and `2*S:S` shear weighting before reuse for URANS/full stress. |
| `ax_product::ax_t`, `external/neko/src/math/ax.f90:34+` | Abstract matrix-vector product with deferred `compute`, `compute_vector`, and `free`; factory registry is for genuine runtime alternatives. | Existing `rom_projection_ax_t extends(ax_t)` follows native contract; retain unless new evidence changes it. |

Live Neko-TOP production wrapper locations checked:

- `sources/rom/rom_assembly.f90:183-300`: three batch selection paths create a
  host pointer array, call a per-invocation device pointer-table allocation,
  copy, native `device_glsc3_many`, and free.
- `sources/rom/rom_assembly.f90:302-384`: CPU local contractions accumulate
  in `xp`; device fallback uses globally reducing vector contractions; host
  batch buffers are reduced once in `xp` using `NEKO_COMM` and
  `MPI_EXTRA_PRECISION`. Preserve this backend-dependent mathematical
  contract until a separately reviewed equivalence replacement exists.
- `sources/rom/rom_projection_operator.f90`: existing ROM projection operator
  extends native `ax_t`; `sources/rom/rom_basis_handoff.f90` owns its use with
  native KSP/PC, coefficients, gather-scatter and BC machinery.

G0 review disposition: this source/API inventory is **PASS** for the listed
contracts. Overall G0 remains **UNVERIFIED** because spatial stream/case
reference data are absent and some existing diagnostics do not compile/run in
this checkout; see `manifest.md` for exact blockers and baseline results.
