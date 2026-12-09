# Commissioning systematics & PSF QA

Quantitative audit of real `romancal 1.2.0` (`roman_0104.pmap`) Level-2 (`_cal.asdf`) and Level-3
(`_coadd.asdf`) commissioning observations across **NGC 1316** (`2026-11-10`, post-final focus,
post-AMS bump) and **NGC 300** (`2026-11-05` evening, tail of the Nov 1–5 `+5 K` Aft Metering
Structure thermal test). All measurements were generated reproducibly by
`scripts/run_stage2_systematics_qa.py`.

## 1. Live Discovery: L3 Prompt Skycells Are Drizzled at `0.055"/px`

Inspection of live `romancal 1.2.0` L3 `_coadd.asdf` metadata (`meta.wcsinfo.pixel_scale`) reveals
a critical difference between the RDox baseline documentation and current commissioning prompt
products:

- **RDox `Mosaic Pipeline` Table 3 (Nominal software default)**: lists `pixel_scale_ratio = 1.0`
  (`0.11"/px`, so a `5000 × 5000` skycell would span `9.17' × 9.17'`).
- **Live commissioning L3 Skycells (`2026-12-09`, `romancal 1.2.0`)**: drizzled at
  **`pixel_scale_ratio = 0.5036`**, giving `wcsinfo.pixel_scale = 0.05498–0.05500 arcsec/px`. Each
  `5000 × 5000` skycell therefore spans **`4.58' × 4.58'`** — half the linear size and one-quarter
  the sky area of a `0.11"/px` tile.

:::{warning}
**Never hardcode `0.11"/px` on Roman L3 skycells**: Hardcoding the native SCA pixel scale onto
`0.055"/px` L3 mosaics inflates angular PSF FWHMs, aperture radii, and scale bars by **`2.0×`** and
shifts Fourier spatial frequencies $k$ by a factor of two. Always read
`dm.meta.wcsinfo.pixel_scale * 3600.0` dynamically from the ASDF metadata (with fallback to `0.11`
only if `wcsinfo.pixel_scale` is absent on L2).
:::

---

## 2. Detector Banding, `WFI18` Bottom Rows & `dumo` Residual Audit

To test the commissioning known issues documented in {doc}`../systematics/index` (`ref_pix`
horizontal banding, the `WFI18` lower-row transient, and `dumo` jump/jitter residuals), we measured
row/column medians and normalized `dumo / err` distributions on four L2 `_cal.asdf` exposures
(`records/stage2_systematics_qa.csv`):

```{figure} ../../figures/stage2/qa_detector_dumo_banding_lflat.png
:name: fig_qa_detector_dumo_banding_lflat
:alt: Three-panel commissioning detector QA figure showing row-median sky profiles on WFI18 and WFI10, a sky-subtracted zoom of WFI18 bottom rows 0 to 240, and normalized L2 dumo residual tail histograms for NGC 1316 and NGC 300.

**Left**: Row-median profiles relative to mid-chip sky on outer-field `WFI18` (flat to `0.008 DN/s`
peak-to-valley) vs. NGC 1316-centered `WFI10` (dominated by the galaxy halo). **Middle**:
Sky-subtracted bottom rows (`y = 0..240`, `x = 450..1450`) of `WFI18` (`F158`), confirming a flat
lower edge (`+0.00068 DN/s` mean offset). **Right**: L2 ramp-fit `dumo / err` distributions for
`NGC 1316` (Nov 10) and `NGC 300` (Nov 5), exhibiting an asymmetric positive tail (`0.33–0.55%` of
pixels exceed $5\sigma$). Script: `scripts/run_stage2_systematics_qa.py`.
```

| Dataset (`romancal 1.2.0`) | UTC start | Sky med. (`DN/s`) | $\sigma_{\mathrm{clip}}$ (`DN/s`) | Row p95–p05 (`DN/s`) | Col p95–p05 (`DN/s`) | $\lvert\texttt{dumo}\rvert$ p99 | $\texttt{dumo} > 5\sigma$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `NGC1316_L2_WFI10_F158` | `2026-11-10T21:40` | `0.5315` | `0.4751` | `1.0217` (halo) | `0.1703` | `0.0922` | `0.43%` |
| `NGC1316_L2_WFI18_F158` | `2026-11-10T21:40` | `0.4749` | `0.0388` | `0.0080` | `0.0431` | `0.0338` | `0.55%` |
| `NGC1316_L2_WFI10_F062` | `2026-11-10T17:48` | `0.3132` | `0.1956` | `0.4352` (halo) | `0.0545` | `0.0608` | `0.42%` |
| `NGC300_L2_WFI01_F158` | `2026-11-05T18:44` | `0.7080` | `0.4315` | `0.6270` (disk) | `0.6802` | `0.0555` | `0.33%` |

- **Outer-field `WFI18` baseline**: Away from bright galaxy light, `WFI18` shows very low row-to-row
  banding (`0.0080 DN/s` = `0.21 σ`), a flat bottom 120-row offset (`+0.00068 DN/s`, no lower-edge
  transient in this exposure), and a mild `0.043 DN/s` (`9%` of sky) column-wise gradient consistent
  with single-zone commissioning L-flat residuals or smooth zodiacal/stray-light structure.
- **`dumo` residual tails**: In every L2 exposure tested, the `float16` `dumo` array is centered
  tightly on zero (median $\lvert\texttt{dumo}\rvert < 3 \times 10^{-4}\ \mathrm{DN\,s^{-1}}$) but
  has an asymmetric positive tail with `0.33–0.55%` of pixels exceeding $5\sigma_{\mathrm{err}}$
  (primarily cosmic-ray hits and bright-source cores affected by ramp-jump/jitter residuals). Always
  cast `dumo` and `err` to `float32` before arithmetic or masking!

---

## 3. Empirical PSF, Nov 5 AMS Thermal Bump & L3 Drizzle Broadening

We extracted `20–60` isolated, unsaturated stars per image across `14` L2 and L3 images spanning
`F062`, `F146`, `F158`, `F184`, and `F213`, and compared 2D circular Gaussian FWHMs against both
**STPSF 2.3.1** (`DET_SAMP`, detector-sampled) and the **RDox nominal diffraction-limited optical
FWHM** (`records/stage2_psf_qa.csv`):

```{figure} ../../figures/stage2/qa_psf_nov5_and_bfe.png
:name: fig_qa_psf_nov5_and_bfe
:alt: Three-panel PSF QA figure comparing measured L2 and L3 Gaussian FWHMs across wavelength against STPSF 2.3.1 and RDox optical FWHMs, star-by-star FWHM versus peak count rate for NGC 1316 versus NGC 300, and normalized F158 radial PSF profiles.

**Left**: Median empirical stellar FWHM versus filter pivot wavelength for `NGC 1316` (Nov 10,
blue) and `NGC 300` (Nov 5 evening, orange) at L2 (`0.11"/px`) and L3 (`0.055"/px`), compared to
`STPSF 2.3.1` (grey squares) and RDox optical FWHM (dashed line). **Middle**: Star-by-star `F158`
FWHM versus peak count rate (`20–5000 DN/s`), separating Nov 5 (`NGC 300`, `184.4 mas`) from Nov 10
(`NGC 1316`, `174.6 mas`). **Right**: Normalized `F158` radial PSF profiles showing the broader
core and inner wings on Nov 5. Script: `scripts/run_stage2_systematics_qa.py`.
```

| Field & level | Obs. date | Band | Pixel scale (`"/px`) | $N_{\star}$ | Stack FWHM (`mas`) | Star med. $\pm$ MAD (`mas`) | `STPSF 2.3.1` (`mas`) | RDox optical (`mas`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `NGC 1316` L2 (`WFI10`) | `2026-11-10` | `F062` | `0.1100` | `52` | `158.8` | `157.1 ± 10.7` | `128.1` | `58.0` |
| `NGC 1316` L2 (`WFI10`) | `2026-11-10` | `F146` | `0.1100` | `43` | `170.2` | `170.0 ± 8.8` | `130.6` | `105.0` |
| `NGC 1316` L2 (`WFI10`) | `2026-11-10` | `F158` | `0.1100` | `46` | `179.6` | `174.6 ± 7.8` | `144.1` | `128.0` |
| `NGC 1316` L2 (`WFI10`) | `2026-11-10` | `F213` | `0.1100` | `46` | `207.7` | `201.0 ± 3.3` | `183.7` | `169.0` |
| `NGC 1316` L3 (`SKYCELL`) | `2026-11-10` | `F062` | `0.0550` | `37` | `188.9` | `188.6 ± 21.4` | `128.1` | `58.0` |
| `NGC 1316` L3 (`SKYCELL`) | `2026-11-10` | `F146` | `0.0550` | `20` | `189.3` | `190.3 ± 17.3` | `130.6` | `105.0` |
| `NGC 1316` L3 (`SKYCELL`) | `2026-11-10` | `F158` | `0.0550` | `25` | `201.3` | `193.3 ± 15.8` | `144.1` | `128.0` |
| `NGC 1316` L3 (`SKYCELL`) | `2026-11-10` | `F213` | `0.0550` | `21` | `225.7` | `215.6 ± 23.8` | `183.7` | `169.0` |
| `NGC 300` L2 (`WFI01`) | `2026-11-05` | `F062` | `0.1100` | `56` | `188.9` | `193.7 ± 19.0` | `128.1` | `58.0` |
| `NGC 300` L2 (`WFI01`) | `2026-11-05` | `F158` | `0.1100` | `60` | `184.3` | `184.4 ± 6.5` | `144.1` | `128.0` |
| `NGC 300` L2 (`WFI01`) | `2026-11-05` | `F184` | `0.1100` | `60` | `191.1` | `189.1 ± 4.2` | `160.9` | `146.0` |
| `NGC 300` L3 (`SKYCELL`) | `2026-11-05` | `F062` | `0.0550` | `57` | `195.9` | `195.8 ± 17.5` | `128.1` | `58.0` |
| `NGC 300` L3 (`SKYCELL`) | `2026-11-05` | `F158` | `0.0550` | `59` | `195.9` | `196.1 ± 9.8` | `144.1` | `128.0` |
| `NGC 300` L3 (`SKYCELL`) | `2026-11-05` | `F184` | `0.0550` | `59` | `204.2` | `204.0 ± 6.8` | `160.9` | `146.0` |

Three clear physical signatures emerge directly from the live commissioning data:

1. **Nov 5 AMS thermal bump detected directly**: Even at the tail of the Nov 1–5 `+5 K` Aft
   Metering Structure thermal test, `NGC 300` L2 (`2026-11-05`) is **`+23.3%` broader in `F062`**
   (`193.7 ± 19.0 mas` vs. `157.1 ± 10.7 mas` on `NGC 1316` Nov 10) and **`+5.6%` broader in
   `F158`** (`184.4 ± 6.5 mas` vs. `174.6 ± 7.8 mas`) — exactly as expected for a wave-front
   defocus error whose impact scales inversely with wavelength ($\propto \lambda^{-1}$).
2. **Jitter + pixelation excess over `STPSF 2.3.1`**: Even on post-AMS `NGC 1316` L2 (`Nov 10`),
   empirical Gaussian FWHMs exceed detector-sampled `STPSF 2.3.1` by `~17–39 mas` (`157 vs. 128 mas`
   in `F062`; `175 vs. 144 mas` in `F158`; `201 vs. 184 mas` in `F213`), reflecting unmodeled
   pre-December 0.1 Hz heater jitter and finite-pixel sub-sampling. For compact-source half-light
   radii and crowded CMDs, **always build an empirical ePSF from the same epoch and SCA** rather
   than relying solely on default `STPSF` or jitterless CRDS ePSFs.
3. **L3 Drizzle broadening**: Prompt `romancal 1.2.0` Drizzling (`pixfrac = 1.0`,
   `pixel_scale_ratio = 0.5036`) broadens post-AMS `NGC 1316` empirical PSFs by an additional
   `+18–30 mas` (`+9–19%`, e.g., `179.6 → 201.3 mas` in `F158`) and increases star-to-star FWHM
   scatter by `~2×`.

---

## 4. Sky Noise Power Spectrum $P_1(k)$ & Correlated Noise (SBF / LSB Readiness)

To quantify pixel-to-pixel noise correlation for **Surface Brightness Fluctuations (SBF)** and
**LSB surface-brightness error budgets**, we measured the 2D azimuthally averaged sky noise power
spectrum $P_1(k)$ and box-binned covariance inflation factor across `12` clean sky patches per
image (`records/stage2_noise_power_spectrum.csv`):

$$
\text{Covariance inflation}(N) = \frac{\sigma_{\mathrm{emp}}(N)}{\sigma_1 / N}
$$

where $\sigma_1$ is the single-pixel robust RMS and $\sigma_{\mathrm{emp}}(N)$ is the RMS of
non-overlapping $N \times N$ pixel box means (equals `1.0` for uncorrelated white noise).

```{figure} ../../figures/stage2/qa_sbf_noise_power_spectrum.png
:name: fig_qa_sbf_noise_power_spectrum
:alt: Two-panel SBF noise correlation figure comparing normalized 2D sky noise power spectra P_1(k) in physical cycles per arcsec and box-binned covariance inflation factors between L2 0.11 arcsec exposures and L3 0.055 arcsec drizzled skycells.

**Left**: Normalized 2D sky noise power spectra $P_1(k)/P_1(k_{\mathrm{low}})$ plotted on a common
physical spatial-frequency axis ($k$ in $\mathrm{cycles\,arcsec^{-1}}$) for L2 `_cal.asdf`
(`0.11"/px`) and L3 `_coadd.asdf` (`0.055"/px`), compared with an analytic nearest-neighbor IPC
kernel ($\alpha = 0.02$). **Right**: Box-binned covariance inflation $\sigma_{\mathrm{emp}}(N) /
(\sigma_1 / N)$ versus physical box width in arcsec, showing L3 Drizzle correlation reaching
`6.2–7.5×` at `0.88"`. Script: `scripts/run_stage2_systematics_qa.py`.
```

| Dataset | Pixel scale (`"/px`) | $P_1(k \approx 4.5\,\mathrm{cyc\,arcsec^{-1}})$ | Cov. inflation (`4 px`) | Cov. inflation (`8 px`) | Cov. inflation (`16 px`) |
| --- | --- | --- | --- | --- | --- |
| `L2_WFI18_F158` | `0.1100` | `0.431` | `1.425` (`0.44"`) | `1.886` (`0.88"`) | `2.564` (`1.76"`) |
| `L2_WFI10_F062` | `0.1100` | `0.556` | `1.310` (`0.44"`) | `1.693` (`0.88"`) | `2.445` (`1.76"`) |
| `L3_SKYCELL_F158` | `0.0550` | `0.016` | `3.131` (`0.22"`) | `4.660` (`0.44"`) | `6.190` (`0.88"`) |
| `L3_SKYCELL_F062` | `0.0550` | `0.029` | `3.101` (`0.22"`) | `4.757` (`0.44"`) | `7.486` (`0.88"`) |

:::{important}
**Direct quantitative proof of our Stage 1 SBF & LSB recommendations**:

1. **Never assume white noise $P_1(k) = \text{const}$ on Roman L3 skycells**: Drizzling from
   `0.11"/px` onto a `0.055"/px` grid with `pixfrac = 1.0` suppresses high-frequency sky power by a
   factor of **`~35–60×`** at $k = 4.5\,\mathrm{cycles\,arcsec^{-1}}$ (`P_1 = 0.016–0.029`) and
   inflates empirical box-averaged sky noise by **`4.7×` at `0.44"`** and **`6.2–7.5×` at
   `0.88"`** relative to naive $\sigma_1 / N$ scaling!
2. **Even unresampled L2 `_cal.asdf` has non-white $P_1(k)$**: On `WFI18` (`F158`), L2 sky power
   rolls off smoothly to `0.43` at Nyquist (`4.48 cycles/arcsec`) — steeper than pure
   nearest-neighbor IPC ($\alpha = 0.02$, `0.85` at Nyquist) due to the combination of IPC,
   unresolved faint background galaxies, and smooth residual background structure. Precision SBF
   measurements must therefore **measure $P_1(k)$ directly from blank sky fields processed
   identically to the galaxy** (ideally on unresampled L2 frames or IMCOM stacks) rather than
   fitting a flat noise floor.
:::
