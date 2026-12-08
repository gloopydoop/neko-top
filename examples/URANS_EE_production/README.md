# Small E:E URANS production case

This case uses the ordinary `ROM_low_Re_mini` executable and the standard MPMD launcher. It has 24 elements, eight time steps, four statistics windows, two modes per family, and zero inner MMA updates. It is an execution test, not a resolved turbulence case. The FOM adjoint uses `nut_field`, a coupled velocity solver, and scalar variable material properties; the ROM closure is configured separately. The closure-enabled adjoint and ROM use full-stress molecular diffusion. The DNS retains its original formulation.

From the repository root, using the existing local dependencies:

```bash
source prepare.env
export NEKO_DIR ADIOS2_DIR HDF5_DIR JSON_FORTRAN_DIR
export LD_LIBRARY_PATH="$JSON_FORTRAN_DIR/lib:$ADIOS2_DIR/lib:$HDF5_DIR/lib:${LD_LIBRARY_PATH:-}"
cmake --build build_urans_ee_cpu --target ROM_low_Re_mini --parallel 4
cd examples/URANS_EE_production
./prepare.sh
NEKO_RANKS=2 PY_RANKS=2 ./run.sh
python plot_ee_coefficients.py rom_output/outer_000
```

Run in a fresh directory or preserve prior output first. `prepare.sh` preserves an existing mesh. `inner_iterations=0` performs the reference evaluation and a fixed-basis, frozen-closure directional Taylor check; no MMA design update occurs. The plot uses coefficient CSVs and small Neko-side `T_F`/`T_A` overlaps, not rank-local spatial basis files. The reduced-system export includes closure time knots, operators, and lifts.

The logged FOM objective is evaluated on instantaneous DNS, while the ROM uses the explicitly selected mean-only surrogate. The FOM adjoint forcing uses the restored POD mean. The labeled sensitivity comparison therefore compares approximate regularized mean-state and ROM sensitivities on different trajectories; it is not the derivative of the logged DNS objective. Direct POD reports nonzero continuity residuals. The CPU run does not establish GPU execution or physical model validation.
