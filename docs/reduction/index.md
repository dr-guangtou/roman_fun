# Data products & reduction

How are Roman WFI observations structured in native **ASDF** and **Parquet** formats across
Levels 1–4, and what exact calibration steps does `romancal` v1.2.0 (plus the SSC spectroscopy
pipeline) apply?

:::{note}
**Version & epistemic tag**: Pipeline steps and array schemas below correspond to **`romancal`
1.2.0**, **`roman_datamodels` 1.2.0**, and **`rad` 1.2.0** (verified from RDox Data Handbook and
GitHub releases on `2026-12-09`). Commissioning-specific availability notes (such as L1/L2-only
spectroscopic availability as of `2026-12-08`) are flagged explicitly.
:::

## Data Levels and File Naming Conventions

Roman classifies WFI science data into **Levels 0 through 5** (RDox `WFI Data Levels and
Products`; MAST `WFI Science Data Products in MAST`):

| Level | Primary file suffixes | Native units | Description |
| --- | --- | --- | --- |
| `L0` | *(not public)* | Telemetry | Raw packetized spacecraft data |
| `L1` | `_uncal.asdf`, `_wcs.asdf`, `_gw.asdf`, `_face.asdf` | `DN` (`uint16`) | Uncalibrated detector ramps (`N_res × 4096 × 4096`), guide-window cubes (`_gw`), fine attitude telemetry (`_face`), and Gaia-aligned `_wcs` (derived from L2) |
| `L2` | `_cal.asdf` | `DN / s` (`float32` data; `float16` err/var) | Calibrated per-SCA count-rate images (`4088 × 4088` science-active pixels) for both imaging and grism/prism modes |
| `L3` | `_coadd.asdf`, `_asn.json` | `MJy / sr` (`float32`) | Re-pixelated co-added skycell mosaics (`5000 × 5000` pixels) and their JSON association files (imaging; microlensing uses separate MSOS reference grids) |
| `L4` | `_cat.parquet`, `_segm.asdf` | `nJy`, `AB mag` | Extracted source catalogs (Apache Parquet) and segmentation maps (imaging), plus 1D/2D extracted spectra (GDPS) and microlensing light curves (MSOS) |
| `L5` | *(community-defined)* | Varies | High-level Community-Contributed Science Products (CCSPs) from Project Infrastructure Teams (PITs) and users |

### File Identifiers and Prompt vs. Data Release Products

- **L1/L2 Visit & Exposure IDs**: `visit_id` follows `pppppccaaasssooovvv` (`ppppp` = program ID,
  `cc` = execution plan, `aaa` = pass, `sss` = segment, `ooo` = observation, `vvv` = visit), plus
  4-digit `exposure_id` (`eeee`).
- **L3/L4 Prompt vs. Data Release**: Filenames encode `prdr` (`p` = prompt visit-level product;
  `r1` / `r1-ultradeep` = formal data release) and `subset` (`v...` = single visit, `s02002` =
  pass-level stack, `full` = full-depth stack) plus `skycell` name (e.g., `274p63x31y81` encoding
  projection region center RA/Dec and skycell `(X, Y)` index).

---

## Native ASDF Array Schemas & Critical Engineering Gotchas

Unlike HST, JWST, and Euclid FITS files, Roman stores pixel data and hierarchical metadata in
**ASDF** (Advanced Scientific Data Format) with `gwcs` coordinate objects and `lz4` compression,
and tabular catalogs in **Apache Parquet**. Installing `roman-datamodels` pulls in `asdf`, `gwcs`,
and `lz4` (or install those three packages directly for minimal read-only inspection).

### Level-2 Calibrated Detector Image (`_cal.asdf`)

| Array path | Units | Dtype | Shape | Meaning |
| --- | --- | --- | --- | --- |
| `data` | `DN / s` | `float32` | `(4088, 4088)` | Calibrated count-rate image (4-px reference borders trimmed) |
| `err` | `DN / s` | **`float16`** | `(4088, 4088)` | Total per-pixel uncertainty |
| `dq` | Bitmask | `uint32` | `(4088, 4088)` | Per-pixel Data Quality flags |
| `var_poisson` | `DN² / s²` | **`float16`** | `(4088, 4088)` | Poisson noise variance |
| `var_rnoise` | `DN² / s²` | **`float16`** | `(4088, 4088)` | Read noise variance |
| `var_flat` | `DN² / s²` | **`float16`** | `(4088, 4088)` | Flat-field uncertainty variance |
| `chisq` | — | **`float16`** | `(4088, 4088)` | Reduced $\chi^2$ of the up-the-ramp fit |
| `dumo` | `DN / s` | **`float16`** | `(4088, 4088)` | **Difference Uniform Minus Optimal** ramp fit (`uniform - optimal`) |
| `amp33`, `border_ref_pix_*` | `DN` | `uint16` | `(4096, 128)` / borders | Preserved reference pixel arrays + border DQ |

:::{warning}
**Two critical Level-2 gotchas**:

1. **Half-precision (`float16`) variance and error arrays**: In `_cal.asdf`, `err`, `var_poisson`,
   `var_rnoise`, `var_flat`, `chisq`, and `dumo` are stored as **`float16`**. Always cast them to
   `float32` or `float64` before squaring, summing, inverting, or passing them to photometry/modeling
   libraries to avoid silent overflow (`> 65504`) or underflow (`< 6 × 10⁻⁵`).
2. **Using `dumo` on commissioning exposures**: When commissioning 0.1 Hz heater-driven attitude
   jitter causes overly aggressive jump flagging in `romancal`, STScI documents `data + dumo`
   (after casting `dumo` to `float32`) as a mitigation that recovers the uniform-weight ramp slope.
:::

### Level-3 Co-Added Skycell Mosaic (`_coadd.asdf`)

| Array path | Units | Dtype | Shape | Meaning |
| --- | --- | --- | --- | --- |
| `data` | **`MJy / sr`** | `float32` | `(5000, 5000)` | Flux-calibrated, drizzled skycell mosaic |
| `err` | `MJy / sr` | `float32` | `(5000, 5000)` | Total per-pixel uncertainty |
| `weight` | Relative | `float32` | `(5000, 5000)` | Drizzle output weight map (`0` where unpopulated/masked) |
| `context` | Bitmask | `uint32` | `(N, 5000, 5000)` | Tracks which input L2 files contributed to each pixel (1 plane per 32 input L2 images; popcount gives exact exposure depth!) |
| `var_poisson` | `MJy² / sr²` | `float32` | `(5000, 5000)` | Resampled Poisson variance |
| `var_rnoise` | `MJy² / sr²` | `float32` | `(5000, 5000)` | Resampled read-noise variance |
| `var_sky` | `MJy² / sr²` | `float32` | `(5000, 5000)` | Background/sky variance |

:::{important}
**Live Stage 2 schema verification (`2026-12-09`, `romancal 1.2.0`, CRDS `roman_0104.pmap`)**:
Direct inspection of `26` real commissioning L2, L3, and L4 files ({doc}`../demos/index`) reveals
four concrete differences between RDox baseline tables and live commissioning products:

1. **L2 `_cal.asdf` (`~215 MB`)**: Contains `data` (`float32`), `dq` **plus an extra `dq2`**
   (`uint32`), and `float16` `err`, `var_poisson`, `chisq`, `dumo`; **`var_rnoise` and `var_flat`
   are not present** as separate arrays on commissioning L2 files. Photometric zero-point metadata
   (`meta.photometry.conversion_megajanskys`) carries a `~5.85%` commissioning calibration
   uncertainty (e.g., `0.5884 ± 0.0344` in `F158`).
2. **L3 `_coadd.asdf` (`~507 MB`)**: Sampled at **`0.05498–0.05500"/px`** (`pixel_scale_ratio =
   0.5036`, so each `5000 × 5000` skycell spans **`4.58' × 4.58'`**, NOT `9.17' × 9.17'`).
   Contains `float32` `data`, `err`, `weight`, `var_poisson`, `var_rnoise`, and `uint32` `context`
   (`(2, 5000, 5000)` for 44 input frames); **`var_sky` is not present**.
3. **Single-band Prompt L4 `_cat.parquet`**: Contains **`80` un-suffixed column names**
   (`kron_abmag`, `psf_flux`, `aper01..16_flux`, `fwhm`, `ellipticity`, `is_extended`,
   `image_flags`, `image_flags2`, `dust_ebv`) rather than the multi-band `_<band>_` Data Release
   naming in RDox Table 10, plus `120+` `roman.meta.*` keys preserved by `pyarrow`.
4. **L2 `G150` grism `_cal.asdf`**: Confirmed `flat_field = SKIPPED` and L1/L2-only in MAST
   ({doc}`../demos/ngc1316_demo`).
:::

### Level-4 Source Catalog (`_cat.parquet`) and Segmentation (`_segm.asdf`)

The Level-4 imaging catalog (`_cat.parquet`) provides `74` standardized column families (RDox `WFI
Data Levels and Products` Table 10), including:

- **Astrometry**: `ra`, `dec`, windowed centroids (`dec_centroid_win`), and PSF-fitted positions
  (`dec_psf_<band>`).
- **Photometry (in `nJy` and `AB mag`)**: circular apertures (`aper<radius>_<band>_flux`),
  PSF-matched apertures (`aper<radius>_<band>m<band>_flux`), local annulus backgrounds
  (`aper_bkg_<band>_flux`), elliptical Kron photometry (`kron_<band>_flux`, `kron_<band>_abmag`),
  and total PSF-fitted flux (`psf_<band>_flux`, `psf_gof_<band>`, `psf_flags_<band>`).
- **Morphology & quality**: `is_extended_<band>`, `fluxfrac_radius_50_<band>`, `fwhm`,
  `ellipticity`, `orientation_sky`, quadratic ellipse moments (`cxx`, `cxy`, `cyy`), nearest
  neighbor (`nn_distance`, `nn_label`), `image_flags` (`0 = good`), `label` (matching
  `_segm.asdf`), and `flagged_spatial_id`.

---

## `romancal` v1.2.0 Pipelines and Skycell Tessellation

```{figure} ../../figures/flowcharts/wfi_data_reduction_pipeline.png
:name: fig_wfi_data_reduction_pipeline
:alt: Flowchart of the Roman WFI data reduction pipeline from Level 1 ramps through romancal Exposure and Mosaic pipelines and the SSC spectroscopy pipeline to Level 3 and Level 4 products.

End-to-end Roman WFI calibration pipeline (`romancal` v1.2.0 imaging and SSC GDPS spectroscopy)
with critical science touchpoints for LSB galaxies, resolved CMDs, and SBF / pixel-CMD analysis.
TikZ source: `scripts/flowcharts/wfi_data_reduction_pipeline.tex`.
```

### 1. Exposure Pipeline (`L1 → L2`, per SCA)

Thirteen sequential steps convert `_uncal.asdf` (`DN`) to `_cal.asdf` (`DN/s`) using CRDS
reference files (`MASK`, `SATURATION`, `REFPIX`, `DARK DECAY`, `LINEARITY` + `INTEGRAL
NON-LINEARITY`, `DARK`, `GAIN`, `READNOISE`, `DISTORTION`, `FLAT`, `PHOTOM`):

1. `Data Quality Initialization` (`MASK`)
2. `Saturation Detection` (`SATURATION`)
3. `Reference Pixel Correction` (`REFPIX` — uses border reference pixels and `amp33` to remove
   correlated $1/f$ / pedestal drifts)
4. `Dark Decay Correction` (`DARK DECAY`)
5. `WFI18 Correction` (detector-specific correction for SCA `WFI18`)
6. `Linearity Correction` (`LINEARITY` and `INTEGRAL NON-LINEARITY`)
7. `Dark Current Subtraction` (`DARK`)
8. `Ramp Fitting and Jump Detection` (`GAIN`, `READNOISE` — fits count-rate slope, detects
   cosmic-ray jumps, populates `chisq` and `dumo`)
9. `WCS Assignment` (`DISTORTION` — assigns `gwcs`; **last step run on spectroscopic data**)
10. `Flatfield Correction` (`FLAT`, imaging only)
11. `Photometric Calibration` (`PHOTOM`, imaging only — attaches flux conversion metadata)
12. `Source Catalog` (L2 single-exposure catalog, imaging only)
13. `TweakReg` (astrometric alignment to Gaia, generating L1 `_wcs.asdf`)

### 2. Mosaic Pipeline (`L2 → L3/L4`, Imaging) and Skycell Tessellation

The Mosaic Pipeline runs five steps on an input `_asn.json` association:

1. **`Flux`**: converts L2 `DN/s` into calibrated surface-brightness units (`MJy/sr`).
2. **`SkyMatch`**: computes additive sky offsets across overlapping exposures (default
   `skymethod="Match"`, `match_down=True`, `dqbits="~DO_NOT_USE"`).
3. **`Outlier Detection`**: flags unrejected cosmic rays, bad pixels, and transient artifacts across
   dithered frames.
4. **`Resample`**: drizzles exposures onto fixed **`5000 × 5000`-pixel Skycells** (default
   `resample_on_skycell=True`, `pixfrac=1.0`, `pixel_scale_ratio=1.0`, `weight_type="ivm"` using
   `var_rnoise`, `good_bits="~DO_NOT_USE"`).
5. **`Source Catalog`**: builds L4 `_cat.parquet` and `_segm.asdf`.

**Skymap Tessellation**: Rather than PanSTARRS/LSST `RINGS.V3` (which suffers polar gaps) or raw
rhomboidal HEALPix tiles (Euclid), Roman SOC adopts the **Calabretta & Roukema (2007)
double-pixelized HEALPix** scheme partitioning the full celestial sphere into **4,058 projection
regions** ($\sim 10\,\mathrm{deg}^2$ each), subdivided into north-aligned rectangular `5000 ×
5000`-pixel tangential skycells that can be assembled seamlessly without extra resampling.

:::{tip}
**Alternative coaddition — IMCOM (`pyimcom`)**: Because `romancal`'s default Drizzle (`pixfrac=1.0`,
`pixel_scale_ratio=1.0`) leaves undersampled pixels and spatially varying correlated noise, the
Roman HLIS Cosmology PIT develops **IMCOM** (`Roman-HLIS-Cosmology-PIT/pyimcom`, Rowe et al. 2011;
Hirata et al. 2024; compared live against Drizzle on Chun-Hao To's commissioning page) to
reconstruct oversampled mosaics with a **uniform target PSF and explicitly controlled noise
covariance** — highly relevant for precision galaxy shapes, compact sources, and SBF!
:::

### 3. Wide Field Spectroscopy Pipelines (GDPS at SSC/IPAC)

`romancal` stops at **Step 9 (`WCS Assignment`)** for `G150` grism and `P127` prism exposures.
Downstream L3/L4 spectral extraction runs in the **Grism/Prism Data Processing System (GDPS)** at
IPAC/Caltech (`G2DP` 2D pipeline → `G1DP` 1D pipeline):

- `G2DP` modules: `WCSUpdate` → `CoordMapping` → `2DStamps` → `FlatField` → `Bkgd_Large` →
  `ContamIdentify` → `Decontamination` → `1DExtract` → `FluxCal_Relative` → `FluxCal_Absolute` →
  `SpectraCoadd`.
- **Mandatory direct imaging**: `G2DP` requires L3 direct images and L4 catalogs of the same sky
  region; RDox strongly recommends **at least two imaging filters** so `Decontamination` can build
  color-informed SED models of overlapping spectra.
- **Commissioning reality (`2026-12-08`)**: Only **L1 and L2** spectroscopic products are
  currently available in MAST; users inspecting commissioning grism/prism data today must run
  custom/community extraction tools (e.g., `slitlessutils`, `grizli`, or `roman_disperser`) on L2
  `_cal.asdf` exposures.

## Sources

- RDox `WFI Data Levels and Products`, `ASDF Format Information`, `Skymap Tessellation`, `Exposure Pipeline`, `Mosaic Pipeline`, and `Wide Field Spectroscopy Pipelines` (retrieved `2026-12-09`)
- MAST Roman Archive Manual `WFI Science Data Products in MAST` and `File Formats: ASDF and Parquet` (retrieved `2026-12-09`)
- GitHub release tags: `spacetelescope/romancal` `1.2.0`, `spacetelescope/roman_datamodels` `1.2.0`, `spacetelescope/rad` `1.2.0` (`2026-12-09`)
