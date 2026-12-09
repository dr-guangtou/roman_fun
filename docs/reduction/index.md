# Data products & reduction

How does `romancal` process WFI exposures from Level-1 ramps to Level-3 mosaics and Level-4
catalogs, and how are Roman's native ASDF files structured?

:::{note}
**Stage 0 placeholder** — Planned for **Stage 1, Phase 1C** (see {doc}`../todo`), including TikZ
Flowchart 1 (`wfi_data_reduction_pipeline`).
:::

## Planned Coverage

- Native **ASDF** data format (`roman_datamodels` and `rad` schemas) compared to legacy FITS
  conventions: tree structure, units, `data`, `err`, `var_poisson`, `var_rnoise`, `var_flat`,
  `dq` bitmasks, `weight`, `context`, exposure maps, and `gwcs`.
- Level-1 (`uncal`), Level-2 (`cal` per-SCA), Level-3 (`coadd` / skycell mosaic), and Level-4
  (source catalog, segmentation map, forced photometry) products for imaging and grism modes.
- `romancal` pipeline steps (`ExposurePipeline`, `MosaicPipeline`, sky matching, outlier
  detection, resampling, source cataloging) and CRDS reference files.
- Commissioning `romancal` version and calibration maturity caveats.
