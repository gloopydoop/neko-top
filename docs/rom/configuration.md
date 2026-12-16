# ROM CASE configuration

ROM optimisation is selected by `optimization.solver.type: "rom_mma"`. State
recovery remains a separate operation: use `state_recovery.type: "pod"` for
ordinary snapshot POD and `"urans_pod"` when window statistics are required.
ROM cases use `forward_stream` and, when needed, `adjoint_stream` objects. The
same ordinary POD recovery implementation remains available to non-ROM Neko-TOP
applications.

## Minimal fixed-basis optimisation

```json
{
  "state_recovery": {
    "type": "pod",
    "forward_stream": {
      "batch_size": 10,
      "n_modes": 16,
      "i_stream": 4,
      "dtype": "double"
    },
    "adjoint_stream": {
      "normalization_exponent": 0.0
    }
  },
  "optimization": {
    "solver": {
      "type": "rom_mma",
      "rom": {
        "inner_iterations": 5,
        "basis": {
          "forward": "enriched",
          "adjoint": "enriched"
        }
      }
    }
  }
}
```

The adjoint normalization exponent defaults to **0.0**, preserving the
unweighted snapshot convention. The explicit value above is illustrative; set
it to the exponent intended for a particular experiment. Basis selections
default to `forward`/`forward`. Valid pairs are F:F, F:A, F:E and E:E:

| `basis.forward` | `basis.adjoint` | Mathematical spaces |
| --- | --- | --- |
| `forward` | `forward` | F:F |
| `forward` | `adjoint` | F:A |
| `forward` | `enriched` | F:E |
| `enriched` | `enriched` | E:E |

For E, the dictionary remains `[F,A]`; A is not orthogonalised against F. The
forward baseflow always uses the forward space, independent of the adjoint
selection.

## Ranks, history and transformations

POD stream ranks (`forward_stream.n_modes` and `adjoint_stream.n_modes`),
streaming SVD working ranks (`internal_pod_rank`), retained ROM ranks
(`basis.forward_modes` and `basis.adjoint_modes`), and history ranks
(`basis.history.forward_rank` and `.adjoint_rank`) are distinct. If a retained
ROM rank is omitted or zero, the recovered rank is used. History ranks default
to the corresponding recovered stream rank. History defaults to a fixed depth
of three; URANS, memory, and spatial closures default to depth one because
their current methods require one reference window.

The optional `adjoint.forward_state_modes` limits the leading active forward
ROM coordinates retained when the exact or independently projected ROM
adjoint evaluates its state-dependent residual Jacobian and residual
sensitivity correlations. It mirrors
`state_recovery.reconstruction_n_modes`: the forward ROM is still integrated
and its objective and exported forward trajectory remain full rank. A value
of zero (the default) uses the complete active forward rank; a positive value
must not exceed that rank. Coordinates after the selected prefix are zeroed in
an adjoint-only view of the stored trajectory. This is a truncated-state
adjoint approximation, so with a value below the active rank the resulting
sensitivity is not the exact gradient of the full-trajectory ROM objective.
Objective forcing gradients and state-dependent objective sensitivity moments
are recomputed from the truncated trajectory; objective scalar values and
reported objective logs remain based on the full forward ROM trajectory.

```json
"rom": {
  "basis": {
    "forward": "forward",
    "adjoint": "enriched",
    "forward_modes": 8,
    "adjoint_modes": 16,
    "history": {
      "type": "fixed_depth",
      "depth": 3,
      "forgetting_factor": 0.7
    },
    "transformation": {
      "type": "algebraic",
      "tau": 1.0,
      "differentiate": true
    },
    "projection": {
      "type": "pressure",
      "tolerance": 1.0e-8,
      "strict": false,
      "solver": {
        "absolute_tolerance": 1.0e-10,
        "relative_tolerance": 0.0,
        "max_iterations": 80,
        "outer_iterations": 1
      }
    },
    "scalar_metric_weight": 1.0
  },
  "time_integration": {"substeps": 1}
}
```

For example, add `"adjoint": {"forward_state_modes": 6}` inside the ROM
object to linearize the ROM adjoint using only the first six active forward
coordinates.

Transformation types are `none`, `algebraic`, `projected`, and
`vector_potential`. The type defaults to `none`. `tau` (default 1) and
`differentiate` (default false) apply to adaptive transformations; do not
specify them for `none`. Only the implemented compatible combinations are
accepted. Sensitivity-source metadata is derived by the implementation. The
ROM time scheme remains BDF1; pressure treatment remains solenoidal Galerkin.
Projection defaults to pressure projection with tolerance `1e-8`; solver
settings inherit the existing Neko pressure-solver defaults. The implemented
projection selectors are `pressure`, `direct_pod`, `direct`, `none`, `legacy`,
and `velocity_inlet_xmin`.

## Closures

## POD–ROM trajectory diagnostics

To save the original recovered POD modes needed for exact projection into the
active ROM spaces, enable both the existing reduced-system export and the
trajectory diagnostic option:

```json
"rom": {
  "output": {
    "reduced_system": {"enabled": true},
    "trajectory_diagnostics": {"enabled": true}
  }
}
```

This adds compact rank-local POD mode factors only when enabled. The existing
reduced-system exporter supplies rank-local active basis, quadrature weights,
and the ROM lift; no additional MPMD stream or full reconstructed trajectory
is created. After the run, invoke
`python scripts/python/pod_state_recover_tools.py rom_output/outer_NNN` with
the same Python MPI rank count used to save the POD factors. It writes
`*_pod_in_rom_basis.csv`, the active `forward_gram.csv` and `adjoint_gram.csv`,
raw mass-weighted overlaps, and snapshot-resolution representation and
dynamical errors. Run `python scripts/python/plot_rom_trajectory_diagnostics.py
rom_output/outer_NNN` to compare the projected reference and integrated
coefficients.

The adjoint reference uses restored physical POD coefficients, maps saved
adjoint elapsed time to physical forward time as `T_FOM - t_adjoint`, and
applies `1/T_FOM` from the accumulated FOM runtime. F:F cases without an
adjoint POD report no adjoint reference. Adaptive basis transformations are
projected for the reference basis revision; later inner candidates are not
compared unless their active basis revision is available in a matching export.
The reduced-system spatial export can be large, so it remains opt-in.

## Closures

`closures` is optional and defaults to an empty list. Presence activates an
entry; do not add `enabled`.

```json
"closures": [{"type": "eddy_viscosity", "mode": "fixed", "ratio": 2.0}]
```

For automatic fitting:

```json
"closures": [{
  "type": "eddy_viscosity",
  "mode": "fit",
  "max_ratio": 20.0,
  "include_in_objective": true
}]
```

The fitted ratio uses the existing bounded trajectory fit. `max_ratio` defaults
to 20 and objective inclusion defaults to true. For memory closure:

```json
"closures": [{
  "type": "memory",
  "tau": 0.1,
  "relative_ridge": 0.01,
  "use_history": true
}]
```

Memory defaults are `tau=0.1`, `relative_ridge=0.01`, and `use_history=true`.
For spatial closure:

```json
"closures": [{"type": "spatial", "relative_cutoff": 0.0}]
```

Its cutoff defaults to zero. This method uses the recovered POD space for the
spatial fit and may retain a smaller ROM rank. For URANS closure:

```json
"state_recovery": {
  "type": "urans_pod",
  "forward_stream": {"batch_size": 10, "n_modes": 8, "i_stream": 1,
                      "dtype": "double"},
  "averaging": {"window_duration": 0.05, "method": "constant"},
  "turbulent_transport": {"fit_eddy_viscosity": true}
},
"optimization": {"solver": {"type": "rom_mma", "rom": {
  "basis": {"forward": "forward", "adjoint": "forward"},
  "closures": [{"type": "urans"}]
}}}
```

URANS objective statistics default to `mean_only`; `reference` remains
unsupported by the current streamed payload. Fixed and fitted eddy viscosity,
memory, and spatial closure combinations are checked against the existing
closure contracts. The current methods reject unsupported combinations before
streamed fitting. At present, use no closure or one closure entry per CASE;
eddy viscosity, memory, spatial, and URANS closures cannot be combined with
one another under their current basis, recovery, history, and adjoint
restrictions. Duplicate closure types are rejected. The `fit_eddy_viscosity`
and scalar diffusivity settings under `state_recovery` govern POD field fitting
for the recovered reference data; they are separate from the ROM `closures`
list.

Current closure compatibility is intentionally narrow:

| Closure | Recovery requirement | Basis and transformation limits |
| --- | --- | --- |
| `eddy_viscosity` | POD; fitted mode uses the existing reference fit | Any supported basis pair with a fixed basis (`transformation.type: "none"`) |
| `memory` | POD | F:F or E:E, fixed basis, history depth 1 |
| `spatial` | POD | F:F or E:E, fixed basis, history depth 1; fit in recovered POD space and retain an independently smaller ROM rank when needed |
| `urans` | URANS-POD | F:F or E:E, fixed basis, history depth 1, `objective_statistics: "mean_only"` |

Only one closure entry is currently supported per CASE. Any combination of
distinct closures is rejected before streamed fitting; duplicate types are
also rejected. Fixed eddy viscosity is inactive at ratio zero, but use an empty
closure list to express no closure. A memory or spatial closure cannot be
paired with an adaptive transformation or a non-unit history depth. These
restrictions reflect the implemented closure contracts; the list syntax does
not imply unsupported composition.

## Recovery stream settings

Ordinary POD and URANS POD share `forward_stream` and `adjoint_stream` for
equivalent stream controls: `batch_size`, `n_modes`, `i_stream`, `dtype`,
`write_modes`, and output policy. The adjoint stream inherits omitted common
values from the forward stream. `adjoint_stream.normalization_exponent` defaults
to 0.0 and retains its existing weighting meaning. URANS averaging-window and
turbulent-transport fitting controls are grouped under
`state_recovery.averaging` and `state_recovery.turbulent_transport`:

```json
"state_recovery": {
  "averaging": {"window_duration": 0.05, "method": "constant"},
  "turbulent_transport": {
    "fit_eddy_viscosity": true,
    "scalar_closure": "flux_least_squares",
    "strain_regularisation": 1.0e-8,
    "nut_max": 1.0,
    "gammat_regularisation": 1.0e-8,
    "gammat_max": 1.0,
    "turbulent_schmidt": 0.7
  }
}
```

`averaging.method` is `constant` or `piecewise_linear` and defaults to
`constant`. Transport options keep existing fitting defaults and algorithms.
Ordinary non-ROM URANS recovery continues to accept its existing flat settings.
For ROM optimisation, `urans_pod` is currently paired with an active `urans`
closure; use ordinary `pod` recovery for no closure, eddy viscosity, memory,
or spatial closure.

## Acceptance, output and diagnostics

`validation` owns full-order acceptance settings, `output` owns trajectories
and reduced-system export, and `diagnostics` owns projection audits. These are
optional. Normal CASE files should omit defaults. The parser rejects unknown
ROM keys, invalid JSON types, invalid enum values, incompatible ranks, and
unsupported closure combinations with configuration paths in the error.

At startup the ROM reports its effective basis pair and ranks, history,
transformation, closures, stream settings, and reduced time integration.

## GPU/HIP verification

Configure and build with the repository's linked Neko/HIP backend:

```bash
export NEKO_DIR=/path/to/hip-enabled/neko/install
cmake -S . -B build-hip -DNEKO_DIR="$NEKO_DIR" -DBUILD_TESTING=ON
cmake --build build-hip --target neko-top ROM_rugby_ball_diagnostics -j
cmake --build build-hip --target ROM_low_Re_mini -j
```

Then run the focused lifecycle, basis, operator, sensitivity and closure
diagnostics with the site's normal HIP/MPI launcher. For a representative
MPMD case, use the normal example runner with the executable produced by that
build:

```bash
cd examples/ROM_low_Re_mini
export MAIN_DIR="$(cd ../.. && pwd)"
export NEKO_BIN="$MAIN_DIR/examples/ROM_low_Re_mini/neko"
export NEKO_RANKS=2 PY_RANKS=2 OMP_NUM_THREADS=1
./run.sh ROM_low_Re_mini.case
```

On a scheduler, run this through the site's standard allocation/launcher setup
and match the rank counts to the allocation. The exact launcher is site
specific; no GPU execution or performance result is claimed here.
