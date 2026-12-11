# Extended/LSB Galaxies, `isoster 1.7.0` & Compact Stellar Systems on Roman WFI

## 1. Zero-Resampling Skycell Stitching

- Adjacent `5000 × 5000` L3 `_coadd.asdf` tiles in a projection region (e.g. `052m38x62..65 y59..62`)
  share identical tangent-plane orientation with exact **`4800.00000`-pixel stride** (`200`-px overlap).
- Always clear `ref_wcs.bounding_box = None` before mapping sky coordinates across stitched tiles.
- Seam audit benchmark (`4 × 4` NGC 1316 `F158`, `24` overlaps): median `|step| = 0.00312 MJy/sr`
  (`26.74 AB/arcsec²`), max `|step| = 0.01954 MJy/sr` at dither-depth corner edges.

## 2. Sky-Anchoring & Commissioning LSB Limits

- **`romancal 1.2.0` `SkyMatch` preserves giant halos**: Across 5 simultaneous un-SkyMatched raw L2
  SCAs (`0017 WFI02/03/06/11/04`), `med(L3 − L2)` is `-0.0006` to `-0.0058 MJy/sr` (`< 2.5%` of sky),
  and L3 vs. raw L2 SB profiles match within `0.05 mag` to `R = 7.1'`.
- **Do not estimate sky inside `7'–8.5'` on giant nearby galaxies**: NGC 1316's outer loops stay
  above blank sky until `R ≈ 10'–11'` (`0.217–0.222 MJy/sr`).
- **Commissioning L-flat ceiling**: Single-zone commissioning L-flats cap `10" × 10"` $3\sigma$
  depth at `25.66 AB` (`5001 s` L3, vs. `30.34 AB` naive) and `25.29 AB` (`360 s` L2, vs. `28.70 AB`
  naive), with SCA-to-SCA far-sky spread `0.010 MJy/sr` (`25.47 AB`). Wait for multi-zone /
  `SUPERBACK` sky flats before quantitative photometry below `~25.5 AB`.

## 3. `isoster 1.7.0` Modeling Recipes

- **Single-band smooth residual (SBF / shell extraction)**:
  - `astep = 0.05`, `use_eccentric_anomaly = True`, `harmonic_orders = [3, 4, 5, 6, 7, 8]`,
    `integrator = "mean"`, `sclip = 3.0`, `nclip = 2`, `lsb_auto_lock = True`, and
    `build_isoster_model(..., interp_kind="cubic", use_harmonics=True, harmonic_min_snr=1.5)`.
  - Cuts `1.5"` ripple RMS by **`37.8%`** vs. baseline `h = 3, 4` (`1.02 s` fit + `2.30 s` model on
    `1800 × 1800` L2; `3.38 s` + `10.86 s` on `3600 × 3600` L3).
- **Multi-band color profiles**:
  - Run simultaneous **3-band NIR joint fit** (`F146 + F158 + F213`) with `loose_validity=True`
    (handles saturated `F213` nuclei), then force optical `F062` onto the shared NIR geometry. Avoids
    dust lanes in `F062` pulling inner NIR isophotes (`2.01%` vs. `2.82%` inner `F158` fracMAD).

## 4. Residual-Map GC / UCD Extraction & Pre-Gaia Cross-Matching

- Subtract the best `isoster` model, run `DAOStarFinder` + local aperture/PSF photometry on the
  residual map (`+22%` more HST ACSFCS GCs recovered than `romancal` L4, `+38%` inside `R < 40"`).
- **Pre-Gaia astrometric offset check**: Before cross-matching Roman (Gaia-aligned) against older
  HST catalogs (e.g. ACSFCS `J/ApJS/221/13`), compute a 2-D `(ΔRA, ΔDec)` histogram peak within
  `±2"` (e.g. `(+0.221", +1.255")` on NGC 1316) to tighten match residuals to `~12 mas`.
- If `vizier.cds.unistra.fr` times out in `astroquery`, switch `Vizier.VIZIER_SERVER = "vizier.cfa.harvard.edu"`.

## 5. Euclid DR1 LSB Cross-Check Notes

- Never mask Euclid MER tiles on `BGMOD > 0` (`BGMOD` is centered near zero and negative on many
  tiles); use `np.isfinite(d_sub) & np.isfinite(d_mod) & (d_sub != 0.0)`.
- Roman commissioning `F158` and Euclid DR1 `NIR_H` agree to `+0.009 AB mag` (`30"–150"` halo).
- Default Euclid DR1 MER products remove giant-galaxy outer halos (`H_E`: upstream NISP background
  subtraction loses `1.44–1.73 mag` by `7.1'`; `VIS`: MER `BGSUB` loses `2.04 mag` at `3.9'`,
  restored by `BGSUB + BGMOD` with visible per-CCD seams). Specialized LSB Euclid reductions are
  being developed separately (e.g. Nina Hatch's group).
