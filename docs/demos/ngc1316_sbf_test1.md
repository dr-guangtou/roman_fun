# Test 1: NGC 1316 L2 vs. L3 SBF & `isoster` Residual Optimization

Hands-on **Level-2 native (`_cal.asdf`) vs. Level-3 drizzled (`_coadd.asdf`)** Surface Brightness
Fluctuations (**SBF**) experiment on **NGC 1316 (Fornax A, `F158`)**, preceded by a systematic
single-band `isoster 1.7.0` configuration sweep to minimize residual model ripples. All results
were generated reproducibly by `scripts/test1_ngc1316_l2_vs_l3_sbf.py`.

## 1. Centered Unresampled L2 `WFI02` Dither Pair (`0017` & `0018`)

Rather than using `WFI10` (where NGC 1316 sits only `94 px` from the SCA edge), we fetched a
back-to-back **`WFI02` `F158` dither pair** (`r0106001001001003001_0017_wfi02_f158_cal.asdf` and
`_0018_wfi02_f158_cal.asdf`, `360.5 s` each) where NGC 1316 sits cleanly inside the detector
(`(2657.1, 1120.2)`, `> 110"` from every chip edge):

- **Exact local pixel scale & AB zero point** (`dm.meta.photometry`): `conversion_megajanskys =
  0.56593`, `pixel_area = 2.72082 × 10⁻¹³ sr` (`0.10759"/px`), giving exact `ZP_AB = 25.9314` for
  `1 DN/s`.
- **Uniform sub-pixel dither**: Across `1,000 × 1,000` pixels, `0018 - 0017` is a rigid translation
  of **`(+0.2357, +0.7528) ± 0.0033 px`** (`< 0.4 mas` distortion variation), making it an ideal
  pair for **zero-resampling Fourier cross-power SBF** via the exact phase shift
  $e^{-2\pi i (k_x \Delta x + k_y \Delta y)}$.

---

## 2. Single-Band `isoster 1.7.0` Residual Optimization Sweep

To test how far single-band `isoster 1.7.0` can smooth NGC 1316's shells and ripples before SBF
measurement, we benchmarked seven configurations on the `1800 × 1800` (`3.23' × 3.23'`) native L2
`WFI02` `F158` cutout (no sky subtraction, `0.22"–92.5"` SMA, `use_eccentric_anomaly=True`,
`lsb_auto_lock=True`; `records/test1_isoster_l2_sweep.csv`):

| `isoster 1.7.0` config (`1800 × 1800` L2) | `astep` | Harmonics | Interp. | Fit (`s`) | Model (`s`) | `N` iso. | SBF `fracMAD` (`20"–55"`) | `1.5"` ripple RMS (`DN/s`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `baseline_mean_h34_lin` | `0.10` | `3, 4` | `linear` | `0.531` | `1.846` | `63` | `4.31%` | `0.11800` |
| `fine_mean_h34_cubic` | `0.05` | `3, 4` | `cubic` | `1.004` | `2.097` | `124` | `4.30%` | `0.11535` |
| `isofit_simul_h34_cubic` | `0.05` | `3, 4` *(in-loop)* | `cubic` | `1.070` | `2.054` | `124` | `4.30%` | `0.11510` |
| `fine_mean_h3456_cubic` | `0.05` | `3, 4, 5, 6` | `cubic` | `0.992` | `2.189` | `124` | `4.23%` | `0.07765` |
| `fine_median_h3456_cubic` | `0.05` | `3, 4, 5, 6` *(median)* | `cubic` | `1.049` | `2.196` | `124` | `4.23%` | `0.07734` |
| `isofit_simul_h3456_cubic` | `0.05` | `3, 4, 5, 6` *(in-loop)* | `cubic` | `1.173` | `2.238` | `124` | `4.23%` | `0.07932` |
| **`fine_mean_h3to8_cubic`** *(winner)* | **`0.05`** | **`3..8`** | **`cubic`** | **`1.017`** | **`2.295`** | **`124`** | **`4.21%`** | **`0.07334` (`-37.8%`)** |

```{figure} ../../figures/stage2/test1_isoster_l2_optimization.png
:name: fig_test1_isoster_l2_optimization
:alt: Three-panel NGC 1316 L2 WFI02 isoster residual optimization figure comparing baseline h3,4 linear residuals against fine h3-h8 cubic residuals inside the dashed 20 to 55 arcsec SBF annulus alongside a bar chart of 1.5 arcsec ripple RMS across seven configurations.

**Left & Middle**: Central `2.15' × 2.15'` (`1200 × 1200` native L2 pixels) `F158` residuals
comparing baseline (`h = 3, 4`, `astep = 0.10`, linear) against the winning single-band config
(`fine_mean_h3to8_cubic`: `h = 3..8`, `astep = 0.05`, cubic), with the `20"–55"` SBF annulus
marked by dashed circles. **Right**: `1.5"`-smoothed ripple RMS and steady-state fit times across
all seven configurations — adding harmonics `5–8` cuts large-scale ripple RMS by **`37.8%`** in
only `1.02 s` fit time. Script: `scripts/test1_ngc1316_l2_vs_l3_sbf.py`.
```

- **Key single-band lesson**: Increasing radial resolution (`astep = 0.10 → 0.05`) and switching
  `linear → cubic` alone improves ripple RMS by only `~2%`, whereas **adding higher azimuthal
  harmonics (`h = 5, 6, 7, 8`)** captures NGC 1316's merger shells and cuts `1.5"` ripple RMS by
  **`37.8%`** (`0.1180 → 0.0733 DN/s`) at almost zero extra cost (`1.02 s` fit + `2.30 s` model on
  L2; `3.38 s` fit + `10.86 s` model on `3600 × 3600` L3).

---

## 3. L2 Auto/Cross-Power vs. L3 Drizzled SBF Power Spectra

Inside the dust-free **`20" <= R <= 55"`** annulus (masked with our combined Roman residual +
Gaia-tied HST ACSFCS & Goudfrooij 2012 GC catalogs, leaving `95.6%` / `681,269` unmasked L2 pixels
and `96.0%` / `2,619,921` L3 pixels, plus a `7"` large-scale shell filter well below the
`k = 0.65–4.00 cycles/arcsec` SBF fit window):

- **Self-validating synthetic unit test (planted $\bar{m}_{\mathrm{true}} = 27.500$ AB on exact NGC
  1316 geometry & GC mask)**:
  - Single-frame auto-power recovered **`27.505 AB`** (`+0.005 mag` error).
  - Sub-pixel-shifted two-dither cross-power recovered **`27.514 AB`** (`+0.014 mag` error).

### Measured NGC 1316 `F158` SBF Comparison (`records/test1_ngc1316_sbf_comparison.csv`)

| Estimator (`20"–55"`, `k = 0.65–4.00 cyc/"`) | Product | Noise model $P_1(k)$ | $P_0$ (flux units) | $P_1$ scale | $\bar{m}_{F158,\mathrm{raw}}$ (AB) | $\bar{m}_{F158,\mathrm{corr}}$ ($P_r$) |
| --- | --- | --- | --- | --- | --- | --- |
| `L2_auto_whiteP1` | L2 `WFI02` | Flat constant | `0.2300 ± 0.0061` | `0.00332` | `27.527 ± 0.029` | `27.528` |
| **`L2_auto_empP1`** *(recommended L2 auto)* | L2 `WFI02` | Empirical `WFI18` sky $P_1^{\mathrm{emp}}(k)$ | `0.2228 ± 0.0062` | `0.00573` | **`27.562 ± 0.030`** | **`27.562`** |
| **`L2_xpower_0017x0018`** *(recommended L2 pair)* | L2 `WFI02` pair | Cross-power + small $c_0$ | `0.2320 ± 0.0067` | `0.00149` | **`27.518 ± 0.031`** | **`27.518`** |
| `L2_auto_dumo_empP1` *(pitfall!)* | L2 `WFI02 + dumo` | Empirical sky | `0.7437 ± 0.0616` | `0.06251` | **`26.253 ± 0.090`** | `26.253` |
| `L3_auto_whiteP1` | L3 `0.055"` | Flat constant | `0.5455 ± 0.0138` | `0.00234` | `27.429 ± 0.027` | `27.430` |
| `L3_auto_empP1_free` *(collinear failure!)* | L3 `0.055"` | Free empirical drizzled $P_1^{\mathrm{emp}}(k)$ | `0.1563 ± 0.0199` | `0.13104` | **`28.787 ± 0.138`** | `28.789` |

```{figure} ../../figures/stage2/test1_ngc1316_l2_vs_l3_sbf.png
:name: fig_test1_ngc1316_l2_vs_l3_sbf
:alt: Three-panel NGC 1316 F158 SBF comparison showing unresampled L2 auto-power and two-dither cross-power spectra, L3 drizzled power spectrum with collinear drizzled sky template, and a summary comparison of measured fluctuation magnitudes across six estimators against the HST F160W literature range.

**Left**: Unresampled L2 `WFI02` SBF power spectra showing `25×` signal-to-noise at low $k$ (`0.15`
vs. `0.006 DN/s` noise floor) and tight agreement between single-frame auto-power (`27.56 AB`) and
phase-aligned two-dither cross-power (`0017 × 0018`, `27.52 AB`, cutting the high-$k$ noise floor
by `55%`). **Middle**: L3 `0.055"` drizzled power spectrum showing why a free empirical-$P_1$ fit
collapses — the drizzled sky template $P_1^{\mathrm{emp}}(k)$ (grey dotted) has nearly the same
slope as the PSF expectation $E(k)$. **Right**: Measured $\bar{m}_{F158}$ across all six estimators
compared with the published HST WFC3/IR `F160W` expectation range for NGC 1316 (`27.3–27.8 AB`,
Jensen et al. 2015; Blakeslee et al. 2009). Script: `scripts/test1_ngc1316_l2_vs_l3_sbf.py`.
```

:::{important}
**Four decisive hands-on Roman SBF lessons from Test 1**:

1. **Unresampled L2 `F158` delivers textbook SBF on NGC 1316 in a single `360 s` exposure**: All
   three clean L2 estimators converge within `0.044 mag` at **`m_bar_F158 = 27.52–27.56 ± 0.03 AB`**
   — dead center in NGC 1316's published HST WFC3/IR `F160W` expectation (`27.3–27.8 AB`, which
   Jensen et al. 2015 showed is `~0.25 mag` brighter than quiescent ellipticals due to NGC 1316's
   `~3 Gyr` intermediate-age AGB population).
2. **Phase-aligned L2 cross-power (`0017 × 0018`) cuts the noise floor with zero resampling**: Using
   the exact rigid translation phase factor $e^{-2\pi i (k_x \Delta x + k_y \Delta y)}$ cuts the
   high-$k$ noise pedestal by `55%` (`0.00332 → 0.00149 DN/s`) with zero Drizzle correlation, while
   matching `L2_auto_empP1` to `0.04 mag`.
3. **Never blindly apply `data + dumo` to SBF images**: Adding `dumo` re-injects unrejected
   cosmic-ray ramp-jump spikes (`0.4%` of pixels), blowing up SBF power by `3.3×` (`26.25 AB`,
   **`+1.31 mag` bias**)!
4. **Why L3 `0.055"/px` Drizzle fails SBF in BOTH directions**: On L3, the drizzled sky noise
   spectrum $P_1^{\mathrm{emp}}(k)$ is nearly collinear with the PSF expectation $E_{\mathrm{L3}}(k)$.
   Fitting $a P_1^{\mathrm{emp}}(k)$ freely steals `~70%` of the SBF signal (collapsing
   $\bar{m}_{F158}$ by **`1.23 mag`** to `28.79 AB`!), while a naive flat-$P_1$ fit shifts `0.13
   mag` bright even in NGC 1316's high-$S/N$ interior and worsens sharply in fainter/more distant
   galaxies. Always measure Roman SBF on **unresampled L2 `_cal.asdf`** (or IMCOM with controlled
   noise covariance).
:::
