# Systematics & caveats

Which detector, optical, calibration, and grism systematics currently limit Roman WFI science,
and which ones are most dangerous for LSB, compact-source, CMD, and SBF/pixel-CMD work?

:::{note}
**Stage 0 placeholder** — Planned for **Stage 1, Phase 1D** (see {doc}`../todo`), including TikZ
Flowchart 2 (`wfi_systematics_decision`).
:::

## Planned Coverage

- **Sky background**: zodiacal light, thermal background (`F184`, `F213`), sky-matching pedestals,
  and LSB oversubtraction risks.
- **Ghosts & stray light**: optical ghosts, earthshine/sun stray light, and bright-star artifacts.
- **Cosmic rays & snowballs**: up-the-ramp jump detection, multi-accum recovery, and residual flags.
- **Detector physics**: persistence, interpixel capacitance (`IPC`), brighter–fatter effect (`BFE`),
  count-rate nonlinearity (`CRNL`), $1/f$ noise, dark current, warm/hot pixels, and saturation.
- **PSF & resampling**: undersampling across `F062`–`F213`, SCA-dependent and chromatic PSF
  variations, `stpsf` vs. empirical ePSF, and correlated pixel noise introduced by drizzling.
- **Slitless grism**: spectral overlap/contamination, zeroth-order confusion, roll-angle
  combination, and slitless background modeling.
