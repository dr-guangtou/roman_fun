---
name: roman-wfi-crowded-photometry
description: Use when running crowded-field PSF photometry, resolved color-magnitude diagrams (CMDs), or star-by-star astrometry on Nancy Grace Roman Space Telescope WFI Level-2 (_cal.asdf) exposures — setting up and running CrowdPhot.jl (CrowdPhotCLI on Metal/CUDA GPU or CPU with empirical 9-node ePSF refinement and Gaia DR3 registration) or DOLPHOT 2.1 Roman module (patching romanASDF_to_fits.py missing mid_time on live romancal 1.2.0 ASDF, preventing the Force1=0 objtype=4 commissioning failure, configuring FitSky=2 and ROMANvega=0, interpreting CrowdPhot vs. DOLPHOT quality cuts, and auditing 2D PSF-subtracted residuals).
category: astronomy
tags: [roman, wfi, crowdphot, dolphot, psf-photometry, cmd, resolved-stars, julia, gpu]
author: Song Huang
date: 2026-12-11
version: 1.0.0
requirements:
  - julia>=1.12 (for CrowdPhot.jl / CrowdPhotCLI, primary recommended workflow)
  - dolphot>=2.1 + Roman module + Roman PSF tables (optional secondary cross-check)
  - roman-datamodels
  - astropy>=7.0
  - pyarrow
  - numpy
---

# Roman WFI Crowded-Field PSF Photometry (`CrowdPhot.jl` & DOLPHOT 2.1)

Verified head-to-head on six NGC 300 `WFI01` commissioning Level-2 exposures (`0003` + `0004`
across `F062`, `F158`, `F184`; observed `2026-11-05`) on `2026-12-10`.

## Which Engine Should You Use?

- **Default primary engine: `CrowdPhot.jl` (`CrowdPhotCLI`)**:
  - Reads Roman L2 `_cal.asdf` natively, downloads CRDS `epsf` + `apcorr` automatically, ties
    astrometry to Gaia DR3, and runs on Apple Silicon Metal / NVIDIA / AMD GPUs (`21.8×` faster
    per megapixel than single-threaded DOLPHOT 2.1 on Apple M1 Max: `1,243,420` 3-band stars across
    an entire `4088 × 4088` chip in `18m 43s`).
  - **Crucial commissioning advantage**: Built-in empirical 9-node PSF refinement
    (`[photometry.image.psf.refine]`) automatically adapts to broadened commissioning PSFs (cutting
    held-out `F062` $\chi^2/\mathrm{dof}$ from `10.4 → 4.30` during the Nov 5 thermal bump and
    preserving total AB zero points across all wavelengths).
- **Secondary / cross-check engine: DOLPHOT 2.1 (July 2026 Roman module)**:
  - Valuable independent validation (`0.056–0.060 mag` NIR scatter vs. `CrowdPhot.jl` inside a
    super-crowded spiral arm once `Force1 = 1` is set) and supports built-in artificial-star tests
    (`romanfakelist` / `FakeStars`), **but requires three mandatory commissioning workarounds**
    documented below.
- **Never use Prompt L4 `SourceCatalog` for dense resolved disks**: In NGC 300's spiral arm
  (`1024 × 1024`), L4 recovers only `1,094` point sources (`5,401` total) vs. `75,164` in DOLPHOT
  and `108,216` in `CrowdPhot.jl` (`35–90×` fewer stars).

## Workflow A: `CrowdPhot.jl` (`CrowdPhotCLI`, Recommended)

### 1. Install `CrowdPhotCLI` (Julia >= 1.12)

```bash
git clone https://github.com/crowdphot/CrowdPhot.jl.git "$ROMAN_DATA_DIR/tools/CrowdPhot.jl"
cd "$ROMAN_DATA_DIR/tools/CrowdPhot.jl"
julia -e 'using Pkg; Pkg.Apps.develop(path="CrowdPhotCLI")'
export PATH="$HOME/.julia/bin:$PATH"
crowdphot backends
```

### 2. Configure & Run 6-Stage Joint Pipeline

Copy `templates/crowdphot_config.toml`, list your L2 `_cal.asdf` filenames in `images.txt`, and run:

```bash
crowdphot check config.toml
crowdphot query config.toml
crowdphot photometry image config.toml
crowdphot register config.toml
crowdphot plan config.toml
crowdphot photometry joint config.toml
```

- Outputs live under `run/photometry/joint/cells/<skycell>/catalog.parquet` (`47` columns, ABmag in
  `mag_<band>`, Gaia-tied `ra`/`dec`, `sharpness` centered near **`1.0`**, `spread_model` centered
  near **`0.0`**, `crowding_<band>`) plus `coadd_<band>.fits` (`HDU 0=data, 1=model, 2=residual` in
  `nJy/pixel` at `~0.055"/px`).

## Workflow B: DOLPHOT 2.1 Roman Module (With Mandatory Commissioning Fixes)

### 1. Three Mandatory Fixes for Live `romancal 1.2.0` Data

1. **Patch missing `meta.exposure.mid_time`**: DOLPHOT 2.1's shipped `romanASDF_to_fits.py` crashes
   on live `romancal 1.2.0` `_cal.asdf` files because `mid_time` is absent. Use
   `scripts/roman_asdf_to_dolphot_fits.py` instead (falls back cleanly to
   `0.5 * (start_time + end_time)` and optionally runs `romanmaskfits` + `calcsky`).
2. **ALWAYS set `Force1 = 1` during Roman commissioning**: Under `dolphotRoman.pdf`'s default
   `Force1 = 0`, broadened commissioning PSFs (`med(sharp) = -0.186` in `F062`, `-0.134` in `F158`)
   relative to DOLPHOT's static pre-launch Aug 2025 STPSF tables cause DOLPHOT to misclassify
   `22.7%` of all sources (`92%` of bright `F062`, `49%` of bright `F158`) as `objtype = 4`,
   biasing their magnitudes **`0.65–0.90 mag` too bright**!
3. **Subregion syntax (`photsec`)**: Because `romanmaskfits` writes a single Primary HDU, use group
   `0` — `photsec = 0 1 <xmin> <ymin> <xmax> <ymax>` (using group `1` writes `0` stars!). Also set
   `ROMANvega = 0` for AB magnitudes.

### 2. Preprocess & Run DOLPHOT 2.1

```bash
python scripts/roman_asdf_to_dolphot_fits.py \
  --out-dir ./dolphot_run --run-preprocess --dolphot-bin "$DOLPHOT_HOME/bin" \
  /path/to/r*_cal.asdf
cp ./dolphot_run/<ref_f158>.fits ./dolphot_run/ref_f158.fits
# Copy templates/dolphot_roman_crowded.param -> dolphot.param and edit img*_file entries
"$DOLPHOT_HOME/bin/dolphot" ngc300_dol -pdolphot.param > dolphot.log 2>&1
```

- **Known static-PSF caveat during commissioning**: Even with `Force1 = 1`, static pre-launch STPSF
  libraries plus crowded-field `F062` `ApCor` failure (`0–2` isolated stars under Nov 5 broadening)
  leave a monotonic wavelength-dependent flux deficit vs. `CrowdPhot.jl` (`-0.34 / -0.20 / -0.07
  mag` in `F062 / F158 / F184`, shifting `F062 − F158` RGB `+0.33 mag` redward).

## Detailed References & Templates

- [references/crowdphot_vs_dolphot.md](references/crowdphot_vs_dolphot.md): Quantitative NGC 300
  benchmark table, column-index & quality-cut mapping, and diffuse-background-normalized residual QA.
- `scripts/roman_asdf_to_dolphot_fits.py`: Patched ASDF→FITS converter + `romanmaskfits`/`calcsky`
  runner for DOLPHOT 2.1.
- `templates/crowdphot_config.toml` & `templates/dolphot_roman_crowded.param`: Ready-to-edit configs.
