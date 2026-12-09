# Science workflows

How do Roman WFI's data models, PSF sampling, and detector systematics translate into practical
analysis strategies for our primary extragalactic and stellar-population science cases?

:::{note}
**Stage 0 placeholder** — Planned for **Stage 1, Phase 1D** (see {doc}`../todo`). Recipes will be
tagged *Documented (Stage 1)* until validated on live commissioning/early-science data in Stage 2.
:::

## Planned Coverage

- **Extended & LSB galaxies and 2D modeling**: preserving faint stellar halos during sky
  subtraction, masking persistence/ghosts/stray light, handling mosaic weights and correlated
  variance, and modeling extended PSF wings.
- **Compact stellar systems (GCs, UCDs, dwarf galaxies)**: morphology separation near the
  undersampled PSF limit, crowding, astrometric precision, and multi-band color selection.
- **Spatially resolved CMDs**: crowded-field PSF photometry across 18 SCAs (e.g., DOLPHOT /
  empirical ePSF readiness), CRNL calibration from bright standards to faint RGB/TRGB stars, and
  persistence/artifact rejection.
- **Semi-resolved SBF & pixel-CMD analysis**: impact of `IPC` and Level-3 resampling noise
  correlation on fluctuation power spectra and pixel-color variance, Level-2 `cal` vs. Level-3
  `coadd` trade-offs, background flatness, and optimal WFI filter baselines.
