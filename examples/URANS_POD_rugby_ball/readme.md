# URANS/POD rugby ball comparison

## Windowed statistics input

The opt-in selector is `state_recovery.type: "urans_pod"`, with a positive
`window_duration` in physical time units. The duration must be an integer
multiple of the solver timestep, and the complete forward duration must be an
integer number of windows. Each call to the state-recovery save path contributes
one endpoint sample; the window starts empty at forward initialization, emits
after exactly `window_duration / timestep` samples, and resets immediately.
An incomplete final window is an error and is never silently normalized as a
complete one. The emitted timestamp is the configured window center, computed
from the final solver time minus half the window duration.

At each completed window, Neko streams one record to Python in this order:

1. Time means of `u`, `v`, `w` and, when enabled, the scalar.
2. The six unique components `uu`, `vv`, `ww`, `uv`, `uw`, `vw` of the
   symmetric central Reynolds covariance tensor.
3. When a scalar is enabled, `u'phi'`, `v'phi'`, `w'phi'` and scalar variance.

The moments use equal-weight endpoint samples: mean of the samples and mean of
the raw products minus products of means. TKE is `0.5 * trace(R)` and is
computed from the received covariance. This convention is a discrete sample
average, not a time integral for nonuniform timesteps. The standard
`state_recovery.type: "pod"` path remains the instantaneous snapshot streamer;
choosing it reproduces the legacy input path. Neither path changes the
full-order instantaneous adjoint into an adjoint of averaged equations.

Window accumulators are Neko `field_t` objects. Products, sums, centralization
and scaling use Neko's native `field_col3`, `field_add2`, `field_subcol3`,
`field_cmult` and `field_rzero`, so the active backend performs per-sample
accumulation locally. Device fields are copied to host only after a complete
window, then passed to Neko's native ADIOS2 `data_streamer_t`. This is source
and compile verified; GPU runtime consistency and performance remain
unverified.

This is an opt-in statistical-POD comparison case using the separate
`type: "urans_pod"` recovery implementation. The standard `type: "pod"`
implementation is unchanged. Fortran accumulates velocity/scalar means,
Reynolds-stress moments, scalar-flux moments and scalar variance over each
fixed window and sends one statistics record to Python at the end of that
window. Python derives TKE, fits closure fields from the record and submits one
POD snapshot containing the window means plus the fitted closure fields.

The Python side intentionally does not use pySEMTools mesh connectivity to
enforce continuity. After the modes are transferred back, Neko gathers and
scatters every velocity, scalar, and closure mode and applies its inverse
multiplicity field, so shared GLL points are arithmetic-averaged before the
modes are used by reconstruction or the adjoint.

Run it through the repository root runner:

```bash
./run.sh URANS_POD_rugby_ball -c
```

The legacy instantaneous comparison remains available as
`examples/POD_rugby_ball`. Window metadata is written to
`window_statistics_manifest.json`, and closure-fit diagnostics to
`closure_diagnostics.csv` in the run directory. The recovered eddy-viscosity
mode is registered as `adjoint_nut` and is consumed by the full-stress adjoint
operator. Closure fields use an epsilon-sized inner-product weight, so they
remain reconstructible without materially contributing to POD energy; the
velocity/scalar fields use unit weight. The fluid and optimization setup is
otherwise aligned with the standard POD rugby-ball case.

For a scalar-enabled case, `scalar_closure` defaults to
`"flux_least_squares"`, together with the configured `gammat_regularisation`
and optional `gammat_max`. Use `scalar_closure: "schmidt"` to select the
explicitly labelled `Gamma_T = nu_T/Sc_T` fallback and set
`turbulent_schmidt`. Set `scalar_closure: "off"` only when the scalar closure
is deliberately not wanted.
