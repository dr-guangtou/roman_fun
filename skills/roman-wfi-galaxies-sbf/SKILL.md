---
name: roman-wfi-galaxies-sbf
description: Use when analyzing extended galaxies, low-surface-brightness (LSB) halos, compact stellar systems (globular clusters, UCDs), Surface Brightness Fluctuations (SBF), or semi-resolved pixel-CMDs with Nancy Grace Roman Space Telescope WFI data — zero-resampling multi-skycell stitching (4800-px stride, gwcs.bounding_box=None), wide-field SkyMatch vs. raw L2 sky anchoring, isoster 1.7.0 single-band (h=3..8) and 3-band NIR joint + forced optical modeling, residual-map GC extraction with pre-Gaia HST astrometric offset solving, unresampled L2 auto/cross-power SBF (avoiding dumo CR spikes and L3 Drizzle collinearity), pixel-CMD correlated-noise binning, and Roman vs. Euclid DR1 LSB cross-checks.
category: astronomy
tags: [roman, wfi, lsb, galaxies, isoster, sbf, globular-clusters, pixel-cmd, euclid, skycell]
author: Song Huang
date: 2026-12-11
version: 1.0.0
requirements:
  - roman-datamodels
  - astropy>=7.0
  - numpy
  - scipy
  - photutils>=3.0
  - isoster>=1.7.0 (for 1D/2D isophotal galaxy modeling)
---

# Roman WFI Extended Galaxies, LSB Halos, GCs & Semi-Resolved SBF

Verified on live Roman WFI commissioning observations of **NGC 1316 (Fornax A)** (`romancal 1.2.0`,
CRDS `roman_0104.pmap`) and **NGC 300** (`2026-12-09..10`).

## Level-2 vs. Level-3 Decision Tree

| Science goal | Required Roman level | Why |
| --- | --- | --- |
| **Extended / LSB morphology & 2D modeling (`isoster`)** | **Multi-skycell L3 (`_coadd.asdf`)** stitched with zero resampling (`4800`-px stride) | Adjacent skycells share the exact same tangent plane; `romancal 1.2.0` `SkyMatch` preserves giant halos within `0.05 mag` (`R ≤ 7.1'`). Anchor sky strictly off-galaxy (`R ≥ 10'` for giant galaxies). |
| **GCs / UCDs inside bright galaxies** | **Multi-skycell L3** + `isoster` residual-map detection | Recovers `+22%` more real HST-confirmed GCs than Prompt L4 `SourceCatalog` (`+38%` inside `R < 40"`). Always solve 2-D bulk WCS shift (`~0.3"–1.3"`) before cross-matching pre-Gaia HST catalogs. |
| **Surface Brightness Fluctuations (SBF)** | **Unresampled L2 (`_cal.asdf`) ONLY** | L3 `0.055"/px` Drizzle creates collinearity between $E_{\mathrm{L3}}(k)$ and $P_1^{\mathrm{emp}}(k)$ (`-1.23 mag` collapse under free empirical $P_1$). Never add `dumo` (`+1.31 mag` CR spike bias). |
| **Semi-resolved pixel-CMD** | **Native L2** or **binned `≥ 3 × 3` native (`≥ 0.33"`)** after PSF matching | L3 Drizzle inflates variance `4.7–7.5×` on `0.5"–1.0"` scales and native L2 has `~8%` IPC (`1.5×`); never use naive unbinned drizzled pixel errors. |

## Core Verified Rules

1. **Zero-resampling Skycell stitching (`scripts/stitch_skycells.py`)**: Neighboring `5000 × 5000`
   skycells in the same projection region overlap by exactly `200` px (`4800.00000`-px integer
   stride, `0.0000 mas` inter-band shift). Always set `ref_wcs.bounding_box = None` before
   evaluating coordinates across stitched tiles.
2. **Commissioning LSB floor (`~25.3–25.7 AB`)**: Single-zone commissioning L-flats set a
   `~0.003–0.004 MJy/sr` systematic floor (`5001 s` L3 `10" × 10"` $3\sigma$ = `25.66 AB` vs.
   `30.34 AB` naive; `360 s` L2 = `25.29 AB`). Do not anchor blank sky inside a giant galaxy's
   `7'–8.5'` outer loops — confirm flattening against raw outer L2 SCAs (`R ≥ 10'`).
3. **`isoster 1.7.0` recipes (`templates/isoster_config_templates.py`)**:
   - **Smoothest single-band residual** (e.g. for SBF): `astep = 0.05`, `harmonic_orders = [3, 4, 5, 6, 7, 8]`, `interp_kind = "cubic"` (`-37.8%` `1.5"` ripple RMS vs. baseline `h = 3, 4` in `~1 s` on `1800 × 1800` L2).
   - **Multi-band galaxy color profiles**: Fit dust-free NIR jointly (`F146 + F158 + F213`, `loose_validity=True` for saturated `F213` cores), then force optical (`F062`) onto the shared NIR geometry (`3.1×` faster and avoids optical dust lanes pulling inner NIR isophotes).
4. **Unresampled L2 SBF (`scripts/measure_l2_sbf.py`)**:
   - Always run `--validate-planted` first (`27.50 AB` planted SBF test verifies FFT normalization to `≤ 0.015 mag`).
   - Prefer **rigid-dither Fourier cross-power** ($e^{-2\pi i (k_x \Delta x + k_y \Delta y)}$) when two L2 dithers exist on the same SCA (`55%` lower noise floor than single-frame auto-power, zero resampling).
5. **Euclid DR1 LSB cross-check gotchas**: Never mask Euclid MER tiles with `BGMOD > 0` (`BGMOD` is
   zero-centered and negative on many tiles; outside coverage pixels are `NaN`). In Euclid DR1,
   upstream NISP background subtraction removes giant-galaxy halos beyond `R > 3'–4'` even in
   `BGSUB + BGMOD`, while `VIS` `BGSUB + BGMOD` restores `~2 mag` of halo light but reveals
   per-CCD/quadrant seams. (Within Euclid, Nina Hatch's group develops specialized LSB reductions.)

## Bundled Scripts & Templates

- `scripts/stitch_skycells.py`: Zero-resampling multi-skycell mosaic builder + automatic seam-step audit.
- `scripts/measure_l2_sbf.py`: Unresampled L2 auto/cross-power SBF estimator + built-in planted-SBF self-test.
- `templates/isoster_config_templates.py`: Verified `isoster 1.7.0` config builders (`fine_mean_h3to8_cubic`, `nir_joint_3band`, `wide_lsb_mosaic`).

## Detailed References

- [references/lsb_sky_and_isoster.md](references/lsb_sky_and_isoster.md): Multi-skycell stitching,
  `SkyMatch` vs. raw L2 sky audit, `isoster 1.7.0` benchmarks, GC residual extraction, and Euclid DR1 notes.
- [references/sbf_and_pixel_cmd.md](references/sbf_and_pixel_cmd.md): L2 auto/cross-power SBF math,
  L3 Drizzle collinearity diagnosis, `dumo` pitfall, and pixel-CMD correlated-noise rules.
