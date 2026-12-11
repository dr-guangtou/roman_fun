# Unresampled L2 SBF & Semi-Resolved Pixel-CMD Guidelines

## 1. Why SBF Must Run on Unresampled Level-2 (`_cal.asdf`)

- In Fourier space, the galaxy-subtracted, $\sqrt{M}$-normalized residual power spectrum is:
  $$P(k) = P_0 \cdot E(k) + P_1(k)$$
  where $E(k) = \lvert \widehat{\mathrm{PSF}}(k) \otimes \widehat{W}(k) \rvert^2$ is the mask-convolved
  PSF power spectrum and $P_1(k)$ is the sky + detector noise power spectrum.
- **L3 `0.055"/px` Drizzle failure (`-1.23 mag` error)**: Drizzling onto `0.5×` pixels applies a steep
  low-pass kernel to white noise, making the empirical sky noise spectrum $P_1^{\mathrm{emp}}(k)$
  nearly collinear with $E_{\mathrm{L3}}(k)$ across `k = 0.65–4.0 cyc/"`. Fitting a free empirical
  $P_1$ on L3 steals `~70%` of the real SBF signal!
- **Never add `dumo` (`+1.31 mag` error)**: Adding `data + dumo` on L2 re-injects cosmic-ray
  ramp-jump spikes that inflate SBF power by `3.3×`.
- **Clean L2 convergence (NGC 1316 `WFI02` `F158`, `20"–55"`)**:
  - Auto-power (empirical sky $P_1$): `27.562 ± 0.03 AB`
  - Auto-power (flat white $P_1$): `27.528 ± 0.03 AB`
  - Rigid-dither cross-power (`0017 × 0018`, phase shift $e^{-2\pi i (k_x \Delta x + k_y \Delta y)}$):
    `27.518 ± 0.03 AB` with **`55%` lower noise floor** and zero pixel resampling.
- **Always wrap `build_isoster_model(..., fill=np.nan)` with `np.nan_to_num`** before `fft2`, and
  validate the exact mask + FFT normalization via a planted-$\bar{m}$ unit test (`+0.005 / +0.014
  mag` accuracy verified on `27.50 AB`).

## 2. Correlated-Noise Rules for Semi-Resolved Pixel-CMDs

- **Never treat drizzled L3 pixels as independent**: L3 `0.055"/px` Drizzle inflates variance by
  `4.7–7.5×` on `0.5"–1.0"` scales, distorting pixel-CMD variance and color scatter if naive
  `err` arrays are used.
- **Recommended pixel-CMD workflow**:
  1. Start from native L2 (`0.11"/px`, gentle `~8%` IPC -> `~1.5×` correlation) or PSF-matched L3
     binned to **macro-pixels `≥ 3 × 3` native pixels (`≥ 0.33"`)** where Drizzle and IPC
     correlations decay.
  2. Match PSFs across bands before forming per-pixel colors (especially critical for Nov 1–5
     thermal-bump exposures).
  3. Propagate empirical sky-box covariance (measured on blank sky at the exact macro-pixel scale)
     rather than single-pixel `err` alone.
