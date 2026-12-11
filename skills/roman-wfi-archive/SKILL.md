---
name: roman-wfi-archive
description: Use when working with Nancy Grace Roman Space Telescope Wide Field Instrument (WFI) imaging or grism archive data — checking whether coordinates are covered by Roman commissioning or survey footprints, querying MAST via astroquery MastMissions(mission="roman_wfi"), bypassing MAST timeouts with public AWS S3 (s3://stpubdata/roman/public/), inspecting Level-2 (_cal.asdf), Level-3 (_coadd.asdf), or Prompt Level-4 (_cat.parquet) files, building ASDFCutout(lite=False) cutout + variance + mask + PSF + catalog bundles, or guarding against live commissioning systematics (0.055"/px L3 skycells, float16 L2 arrays, WFI18 bottom rows, Nov 1-5 AMS thermal PSF bump, G150 grism L1/L2-only status).
category: astronomy
tags: [roman, wfi, mast, aws-s3, asdf, parquet, astrocut, cutout, psf, commissioning]
author: Song Huang
date: 2026-12-11
version: 1.0.0
requirements:
  - roman-datamodels
  - astroquery>=0.4.12
  - astrocut>=1.5.1
  - s3fs
  - pyarrow
  - astropy>=7.0
  - numpy
  - scipy
  - photutils>=3.0
  - stpsf>=2.3.1 (optional, for theoretical PSF comparison)
---

# Roman WFI Archive Access, ASDF Schemas & Cutout Bundles

Verified against live Roman WFI commissioning releases (`romancal 1.2.0`, CRDS `roman_0104.pmap`,
MAST `roman_wfi`, and AWS S3 `s3://stpubdata/roman/public/`) on `2026-12-10`. Roman commissioning
products evolve rapidly; always inspect live ASDF `meta.cal_step`, `meta.ref_file.crds.context`,
and `meta.wcsinfo.pixel_scale` rather than assuming pre-launch defaults.

## Fast Decision Rules (Read First)

1. **Always include `program_category="COM"`** when querying commissioning fields with
   `MastMissions(mission="roman_wfi")` — MAST omits commissioning programs by default!
2. **Never hardcode `0.11"/px` for Level-3 Skycells**: Live `romancal 1.2.0` prompt L3 Skycells
   (`5000 × 5000` px) are drizzled at **`0.05498–0.05500"/px`** (`pixel_scale_ratio = 0.5036`,
   `4.58' × 4.58'`), not `0.11"/px`. Always compute `float(dm.meta.wcsinfo.pixel_scale) * 3600.0`.
3. **Prefer anonymous AWS S3 over MAST HTTP** for downloads: public files follow the deterministic
   path `s3://stpubdata/roman/public/{pid}/{L2|L3|L4}/{filename}` (`12–29 MB/s`, zero MAST
   timeouts). Note `MastMissions.get_cloud_uri_map` raises `InvalidQueryError` if both
   `full_url=True` and `include_bucket=True` are passed.
4. **Download locally before `ASDFCutout(..., lite=False)`**: Off-cloud HTTPS `lite=False` cutouts
   on `507 MB` L3 files stall (`> 60 s`), whereas local `ASDFCutout(..., lite=False)` runs in
   `0.33–1.0 s`.
5. **Cast L2 `float16` arrays to `float32` before math or FITS export**: Live L2 `_cal.asdf`
   stores `err`, `var_poisson`, `chisq`, and `dumo` as `float16` (and omits `var_rnoise`/`var_flat`
   as separate arrays).
6. **Read Prompt L4 `_cat.parquet` with `pyarrow`**: Single-band Prompt L4 uses un-suffixed column
   names (`kron_abmag`, `psf_flux`, `fwhm`, `is_extended`, `image_flags`) plus `120+`
   `roman.meta.*` metadata keys.

## Standard Workflow

### Step 1: Check Coverage & Discover Datasets

Use `scripts/check_coverage.py` (instant offline L1 grid if cached at
`$ROMAN_DATA_DIR/sources/chunhaoto_footprint_L1.html`, plus timeout-resilient live MAST
`roman_wfi` query with `program_category="COM"`):

```bash
python scripts/check_coverage.py --ra 50.6738 --dec -37.2082 --radius-arcmin 5.0 --label ngc1316
```

Use `--offline-only` for zero-latency footprint screening, or `--save-csv manifest.csv` to record
exact dataset IDs and deterministic S3 URIs.

### Step 2: Fetch L2 / L3 / L4 Products via Anonymous AWS S3

Use `scripts/fetch_roman_s3.py` to cache files into `$ROMAN_DATA_DIR/downloads/<target>/` with
SHA-256 verification and automatic resume:

```bash
python scripts/fetch_roman_s3.py \
  --pid 1060 --level L3 --target ngc1316 \
  r01060_p_v01001001003001_052m38x64y60_f158_coadd.asdf \
  r01060_p_v01001001003001_052m38x64y60_f158_cat.parquet
```

(Pass `--level L4` for `_cat.parquet` / `_segm.asdf`, `--level L2` for `_cal.asdf`.)

### Step 3: Build a Science-Ready Cutout + PSF + Catalog Bundle

Use `scripts/make_cutout_bundle.py` on any local L2 or L3 ASDF file to generate:
- `cutout.asdf` (`ASDFCutout(..., lite=False)` preserving full arrays + GWCS)
- `cutout_science.fits` (multi-extension FITS with `float32`-cast `SCI/ERR/VAR_*/DQ/WEIGHT/DUMO` +
  FITS WCS)
- `empirical_psf.fits` & `empirical_psf_stars.csv` (stacked from isolated stars in the same image)
- `stpsf_model.fits` (optional `--with-stpsf`, requires `$STPSF_PATH`)
- `catalog_cutout.csv` (optional `--parquet` cross-match)
- `bundle_manifest.json` (provenance, units, dtypes, and empirical vs. STPSF FWHM)

```bash
python scripts/make_cutout_bundle.py \
  --asdf "$ROMAN_DATA_DIR/downloads/ngc1316/L3/r01060_p_v01001001003001_052m38x64y60_f158_coadd.asdf" \
  --ra 50.6738 --dec -37.2082 --size-px 600 \
  --out-dir "$ROMAN_DATA_DIR/downloads/bundles/ngc1316_f158" \
  --parquet "$ROMAN_DATA_DIR/downloads/ngc1316/L4/r01060_p_v01001001003001_052m38x64y60_f158_cat.parquet"
```

## Detailed References

- [references/asdf_and_parquet_schemas.md](references/asdf_and_parquet_schemas.md): Exact
  `romancal 1.2.0` L2/L3/L4 schemas, surface-brightness vs. `DN/s` unit conversions, AB zero
  points, and `gwcs` tips.
- [references/commissioning_caveats.md](references/commissioning_caveats.md): Live commissioning
  systematics (`WFI18`, `dumo`, Nov 1–5 AMS thermal PSF bump, single-zone L-flats, jitterless
  CRDS ePSFs, `G150` grism L1/L2-only status).
