# NGC 300 (Resolved CMD & Pixel-CMD)

Hands-on resolved and semi-resolved stellar-population demonstration on **NGC 300 (Dataset I,
PID `1089`, `RA = 13.7228°, Dec = -37.6844°`)**, a nearby Sculptor-group spiral ($D \approx
2.0\,\mathrm{Mpc}$, `9.7 pc/arcsec`) observed on **2026-11-05** (`1,720 s` each in `F062`,
`F158`, and `F184`; Skycell `014m38x51y54` at `0.055"/px`).

```{figure} ../../figures/stage2/demo_ngc300_cmd_and_pixelcmd.png
:name: fig_demo_ngc300_cmd_and_pixelcmd
:alt: Three-panel Roman WFI figure of NGC 300 showing a 22 arcsec resolved F158 stellar disk zoom, a 15,247-star resolved F158 vs F062-F158 CMD from L4 Parquet catalogs, and a PSF-matched pixel-CMD comparing inner disk against outer disk/halo.

**Left**: `22" × 22"` (`400 × 400` px at `0.055"/px`, `5" = 48 pc`) `F158` zoom resolving
thousands of individual RGB/AGB and supergiant stars in NGC 300's disk. **Middle**: preliminary
resolved-star CMD (`N = 15,247` cross-matched `F062` + `F158` L4 Parquet detections). **Right**:
PSF-matched pixel-CMD (`F062` convolved to `F158`) showing the inner disk Hess density (`159,802`
pixels, median color `+0.721 AB`) versus the outer disk/halo contour (`4,011` pixels, median color
`+1.679 AB`, **`+0.958 mag` redder**). Script: `scripts/demo_ngc300_cmd_pixelcmd.py`.
```

## Quantitative Summary (`records/stage2_ngc300_demo.csv`)

| Metric | Measured value | Notes |
| --- | --- | --- |
| L4 Parquet detections (`F062` / `F158`) | `20,244` / `35,350` | Single `4.58' × 4.58'` skycell (`014m38x51y54`), `romancal 1.2.0` |
| Cross-matched CMD stars (`< 0.25"`, `image_flags == 0`) | `15,247` | Median `F158 = 21.944 AB`, median `F062 - F158 = +1.518 AB` |
| Pixel-CMD inner disk (`400 × 400` px patch) | `159,802` pixels | Median `(F062 - F158)_px = +0.721 AB` (younger/bluer star-forming disk) |
| Pixel-CMD outer disk/halo (`400 × 400` px patch) | `4,011` pixels | Median `(F062 - F158)_px = +1.679 AB` (**`+0.958 mag` redder** older population) |

## Caveats & Next Steps for Precision CMD / Pixel-CMD Work

1. **Nov 5 AMS thermal bump detected live**: As quantified in {doc}`systematics_qa`, NGC 300's
   `2026-11-05` evening observations exhibit a measurably broader PSF in `F062` (`194 ± 19 mas`
   vs. `157 ± 10 mas` on `NGC 1316` Nov 10) and `F158` (`184 ± 6.5 mas` vs. `174 ± 7.8 mas`) due
   to the tail of the Nov 1–5 `+5 K` Aft Metering Structure thermal test!
2. **Pre-dryout `F062` ice throughput**: Because `2026-11-05` preceded the Nov 20 thermal dryout,
   verify weekly commissioning flat zero points (`F062` ice drift up to `10–15%`) before fitting
   absolute isochrone ages/metallicities.
3. **Crowded-field photometry**: The `romancal` L4 `SourceCatalog` (`15,247` matched stars above)
   is a pipeline aperture/Kron/jitterless-PSF catalog; true crowded-field CMD depth in NGC 300
   requires simultaneous multi-exposure PSF fitting on unresampled L2 `_cal.asdf` exposures (e.g.,
   `crowdphot` / DOLPHOT with empirical per-SCA ePSFs and artificial-star completeness tests).
