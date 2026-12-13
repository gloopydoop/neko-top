# ROM closure campaign

This example uses ordinary POD state recovery with an E:E reduced basis and a
memory closure. The CASE file uses the canonical ROM configuration described
in [the ROM configuration reference](../../docs/rom/configuration.md).

From this directory, `rom_campaign_v4.sh` generates cases using the current
CASE schema. The sweep compares no closure, fixed eddy viscosity, and memory
closure while varying inner iterations, retained ranks, adjoint snapshot
normalisation, and history forgetting. Start with a dry run:

```bash
DRY_RUN=1 CASE_IDS='01 04 07' bash rom_campaign_v4.sh smoke
```

Remove `DRY_RUN=1` only when the executable and MPMD environment are ready.
Each campaign creates a new run directory. Smoke cases set objective start
times to zero; production cases retain the objective windows in the template.
The campaign's fixed eddy-viscosity case uses ratio 1.0, and memory cases use
the configured `tau`, relative ridge, and history option. The supported
closure combinations and numerical limitations are documented in the ROM
configuration reference.
