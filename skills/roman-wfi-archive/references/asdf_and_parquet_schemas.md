# Live Roman WFI ASDF & Parquet Schemas (`romancal 1.2.0`, `roman_0104.pmap`)

Verified directly on live commissioning downloads (`2026-12-09..10`).

## 1. Level-2 Calibrated Exposure (`*_cal.asdf`, `ImageModel`, `~215 MB`)

- **Shape**: `4088 × 4088` native active H4RG-10 pixels (`~0.1076–0.110"/px`, `~7.5' × 7.5'` per SCA).
- **Units**: `DN/s` (`cal_step.flux = 'INCOMPLETE'`).
- **Exact conversion to `MJy/sr` and AB magnitude**:
  - `conv = float(dm.meta.photometry.conversion_megajanskys)` (`MJy/sr` per `DN/s`)
  - `pixarea = float(dm.meta.photometry.pixel_area)` (`sr/px`)
  - `I_MJy_sr = data_dn_s * conv`
  - `F_Jy_per_dn_s = conv * pixarea * 1e6`
  - `ZP_AB(1 DN/s) = -2.5 * log10(F_Jy_per_dn_s / 3631.0)` (typical: `F062 ≈ 25.94`, `F158 ≈ 25.75–25.93`, `F184 ≈ 25.28`)
  - Surface brightness: `mu_AB = -2.5 * log10(I_MJy_sr * 2.350443054e-5 / 3631.0)` (`1 MJy/sr = 20.472 AB mag/arcsec²`)
- **Live array attributes & dtypes**:
  - `data`: `float32` (`DN/s`)
  - `dq`, `dq2`: `uint32` (bit 0 = `DO_NOT_USE`)
  - `err`, `var_poisson`, `chisq`, `dumo`: **`float16`** — always cast to `float32`/`float64` before numerical operations or FITS export!
  - **Omitted as separate arrays in `romancal 1.2.0`**: `var_rnoise`, `var_flat` (folded into `err`).
- **Exposure timestamps**: `meta.exposure.start_time`, `meta.exposure.end_time`, `meta.exposure.effective_exposure_time` (**`meta.exposure.mid_time` is NOT present** in `romancal 1.2.0`; compute midpoint from `start_time` and `end_time`).

## 2. Level-3 Prompt Skycell Coadd (`*_coadd.asdf`, `MosaicModel`, `~507 MB`)

- **Shape & live pixel scale**: `5000 × 5000` pixels at **`0.05498–0.05500"/px`** (`pixel_scale_ratio = 0.5036`, spanning `4.58' × 4.58'`), **NOT `0.11"/px`**! Always read `float(dm.meta.wcsinfo.pixel_scale) * 3600.0`.
- **Units**: `MJy/sr` directly (`cal_step.flux = 'COMPLETE'`).
- **Skycell tiling geometry**: Adjacent `5000 × 5000` skycells within the same projection region (e.g., `052m38x63y60` and `052m38x64y60`) share the exact same tangent-plane projection with **`4800.00000`-pixel exact integer stride** (`200`-pixel = `11"` overlap) and `0.0000 mas` inter-band WCS offset.
- **GWCS multi-tile gotcha**: Always set `dm.meta.wcs.bounding_box = None` before evaluating `world_to_pixel` outside a single skycell's `[0, 4999]` bounds (otherwise `gwcs` returns `NaN`).
- **Live array attributes**: `data`, `err`, `weight`, `var_poisson`, `var_rnoise` (`float32`), `context` (`uint32`, bitmask planes). `var_sky` is omitted in `romancal 1.2.0`.

## 3. Prompt Level-4 Single-Band Catalog (`*_cat.parquet`)

- Read via `pyarrow.parquet.read_table(path)` to preserve `120+` `roman.meta.*` schema metadata keys.
- Single-band Prompt L4 columns are **un-suffixed** (unlike planned multi-band Data Release `_<band>_` schemas):
  - Positions: `ra`, `dec`, `ra_psf`, `dec_psf`, `x_centroid`, `y_centroid`, `x_psf`, `y_psf`
  - Photometry: `kron_abmag`, `kron_abmag_err`, `kron_flux`, `psf_flux`, `psf_flux_err`, `aper01_flux`..`aper16_flux`
  - Morphology & flags: `fwhm`, `ellipticity`, `sharpness`, `roundness1`, `is_extended`, `fluxfrac_radius_50`, `det_significance`, `image_flags`, `psf_flags`, `psf_gof`, `dust_ebv`
- **Crowding caveat**: In dense galaxy disks (e.g. NGC 300 spiral arms), Prompt L4 `SourceCatalog` loses `95–98%` of stars to blending; use `roman-wfi-crowded-photometry` (`CrowdPhot.jl` / DOLPHOT 2.1) for resolved stellar populations and residual-map detection (`roman-wfi-galaxies-sbf`) for GCs/UCDs inside bright galaxies.

## 4. Public AWS S3 Path Convention

```text
s3://stpubdata/roman/public/{program_id_int}/{L2|L3|L4}/{filename}
```

- Strip leading zeros from `{program_id_int}` (e.g. `1060` for `r01060...`, `1089` for `r01089...`, `1061` for `r01061...`).
- Access anonymously via `s3fs.S3FileSystem(anon=True)` (no AWS credentials required).
