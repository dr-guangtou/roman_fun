# Roman WFI Commissioning Systematics & Known Caveats (`romancal 1.2.0`)

Distinguish permanent detector/optical physics from transient commissioning artifacts (`2026-12-10`
live state).

## Active Commissioning Artifacts (Dec 2026)

1. **Single-zone L-flats (`~25.3–25.7 AB` LSB floor)**: Commissioning flat fields use coarse
   single-zone L-flats rather than full multi-zone / `SUPERBACK` sky flats. Empirical `10" × 10"`
   $3\sigma$ LSB depth on clean off-galaxy sky stalls at `~25.3–25.7 AB` (`5001 s` L3 SE = `25.66
   AB` vs. `30.34 AB` naive white noise; `360 s` L2 = `25.29 AB`). Full multi-zone flats in Science
   Operations are expected to unlock `~3–4 mag` of latent LSB depth.
2. **Nov 1–5, 2026 AMS `+5 K` thermal bump**: Observations taken during or at the tail of the Nov
   1–5 thermal event (e.g. NGC 300 on `2026-11-05`) exhibit broadened PSFs, strongest at short
   wavelengths (`+23%` wider `F062` FWHM vs. nominal `stpsf`). Always measure empirical PSF FWHM
   from stars in the same exposure and avoid static pre-launch PSF tables without empirical
   refinement.
3. **Jitterless CRDS / `stpsf` baseline models**: Pre-launch CRDS ePSFs and default `stpsf 2.3.1`
   under-predict real commissioning PSF widths by `~10–25%` (especially in `F062`) due to residual
   `0.1 Hz` heater jitter and thermal focus state.
4. **Never blindly add `dumo` back to `data`**: While `dumo` records unmasked jump/outlier flux,
   adding `data + dumo` re-injects cosmic-ray ramp-jump spikes (inflating NGC 1316 L2 SBF power by
   `3.3×`, a `+1.31 mag` error!).
5. **`WFI18` bottom rows & `ref_pix` banding**: Inspect bottom-row residuals (`y < 128`) and
   horizontal $1/f$ banding on `WFI18` before using it for precision photometry or sky anchoring.
6. **Slitless `G150` grism is L1/L2-only**: No L3/L4 extracted grism products exist during prompt
   commissioning; L2 `G150` sky background is `~2.6–2.9×` higher than broadband `F158` (`~1.0–1.2
   DN/s`).

## Permanent Detector & Resampling Physics

- **H4RG-10 IPC (`~8%`) & L3 Drizzle correlated noise**: Native L2 pixels have gentle IPC
  correlation (`~1.5×` variance inflation on binned scales), whereas L3 `0.055"/px` Drizzle
  introduces a steep low-pass Fourier kernel (`4.7–7.5×` variance inflation on `0.5"–1.0"` scales).
  Use **unresampled L2 `_cal.asdf`** for SBF and account for correlated noise (or bin `≥ 3×3`
  native pixels) for pixel-CMDs.
- **Brighter-fatter effect (BFE) & saturation**: Bright stars saturate early in deep MA tables;
  exclude saturated cores (`dq & 1 != 0` or `F213` bright galaxy nuclei) and use `loose_validity`
  or explicit core masks during 2D modeling.
- **Persistence (`~1/t` decay)**: Check preceding exposure history when studying faint sources or
  LSB shells after bright targets.
