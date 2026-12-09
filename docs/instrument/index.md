# WFI instrument

What are the optical, detector, filter, slitless spectroscopic, and readout properties of the
Roman Wide Field Instrument (WFI), and how do they constrain extragalactic, resolved-CMD, and
semi-resolved SBF / pixel-CMD science?

:::{note}
**Epistemic scope**: Hardware parameters and reference sensitivities below reflect **Nominal
Phase-E** specifications from official STScI RDox articles (`Description of the WFI`, `WFI Quick
Reference`, `WFI Optical Elements`, `Grism`, and `MultiAccum Tables`, retrieved `2026-12-09`).
For actual on-sky commissioning performance (e.g., focus evolution from 89 nm to 54 nm RMS WFE,
ice-film throughput variations, and 0.1 Hz heater-driven jitter), see {doc}`../surveys/index` and
{doc}`../systematics/index`.
:::

## Observatory and Focal Plane Architecture

Roman pairs a **2.4 m** primary mirror (**4.5 $\mathrm{m}^2$** collecting area) with the passively
cooled Wide Field Instrument (WFI), delivering Hubble-class angular resolution across an
**effective field of view of 0.281 $\mathrm{deg}^2$** (**0.320 $\mathrm{deg}^2$** total bounding
area including chip gaps) — roughly $100\times$ the field of HST/ACS or JWST/NIRCam and
$200\times$ that of HST/WFC3-IR.

| Subsystem / property | Nominal specification | Notes |
| --- | --- | --- |
| Primary mirror / collecting area | `2.4 m` / `4.5 m²` | Slew-and-settle $< 2.5\,\mathrm{min}$ for slews $< 5^\circ$ |
| Field of regard | `59%` of sky simultaneously | Instantaneous pitch/roll visibility zone |
| Detector complement | `18` Teledyne `H4RG-10` HgCdTe SCAs (`WFI01`–`WFI18`) | $10\,\mu\mathrm{m} \times 10\,\mu\mathrm{m}$ physical pixels |
| Pixels per SCA | `4096 × 4096` total (`4088 × 4088` science-active) | 4-pixel reference border on each side; $\sim 300$ Mpix total |
| Plate scale / single-SCA FoV | `0.11 arcsec/pixel` / `450" × 450"` | $7.5' \times 7.5'$ per detector |
| Wavelength coverage | `0.48–2.30 μm` | Optical $R$ through near-IR $K_s$ |
| Passive thermal zones | Mosaic Plate Assembly $\sim 90\,\mathrm{K}$ (or cooler); SCE $\sim 140\,\mathrm{K}$; FPE $\sim 190\,\mathrm{K}$ | Three radiators; Alignment Compensation Mechanism (ACM) adjusts optical bench |
| Internal calibration | Relative Calibration System (`RCS`) | Internal flat-field and nonlinearity illumination |
| Detector performance (nominal) | Dark current $< 0.1\,\mathrm{e^-\,s^{-1}\,px^{-1}}$; QE $\gtrsim 80\%$ (`0.8–2.1 μm`), $\gtrsim 60\%$ (`0.6–0.8 μm`); correlated noise floor `5 e-`; read noise $\lesssim 20\,\mathrm{e^-}$ | See {doc}`../systematics/index` for IPC, BFE, CRNL, and persistence |

## Imaging Filters and PSF Sampling

The Element Wheel Assembly (EWA) carries **11 slots**: 7 standard broadband imaging filters spaced
by $\sim 40\%$ in central wavelength (`F062` through `F213`), 1 ultra-wide filter (`F146`), 1
medium-resolution grism (`G150`), 1 low-resolution prism (`P127`), and 1 `DARK` calibration slot.

Every imaging value below is transcribed verbatim from `WFI Quick Reference` and `WFI Optical
Elements` (saved in `records/wfi_filters.csv`), together with the derived native PSF sampling
$\mathrm{FWHM} / 0.11''$:

| Filter | Ground analog | $\lambda_{\min}$–$\lambda_{\max}$ ($\mu\mathrm{m}$) | $\lambda_{\mathrm{pivot}}$ ($\mu\mathrm{m}$) | Bandpass FWHM ($\mu\mathrm{m}$) | PSF FWHM (mas) | Pixels / FWHM | $5\sigma$ 1 hr pt. source (AB mag) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `F062` | $R$ | `0.48–0.76` | `0.6291` | `0.1856` | `58` | `0.53` | `27.97` |
| `F087` | $z$ | `0.76–0.977` | `0.8696` | `0.1490` | `73` | `0.66` | `27.63` |
| `F106` | $Y$ | `0.927–1.192` | `1.0567` | `0.1823` | `87` | `0.79` | `27.60` |
| `F129` | $J$ | `1.131–1.454` | `1.2901` | `0.2219` | `106` | `0.96` | `27.60` |
| `F158` | $H$ | `1.380–1.774` | `1.5749` | `0.2712` | `128` | `1.16` | `27.52` |
| `F184` | $H/K$ | `1.683–2.000` | `1.8394` | `0.2210` | `146` | `1.33` | `26.95` |
| `F213` | $K_s$ | `1.95–2.30` | `2.1230` | `0.2443` | `169` | `1.54` | `25.64` |
| `F146` | Wide | `0.927–2.000` | `1.4378` | `0.7188` | `105` | `0.95` | `28.01` |

:::{important}
**Every single WFI imaging band is Nyquist-undersampled on a single exposure** (Nyquist requires
$\ge 2.0$ pixels per FWHM, whereas WFI spans `0.53` pixels/FWHM in `F062` to `1.54` pixels/FWHM in
`F213`). Consequently:

1. **Sub-pixel dithering** (e.g., `SUB2`, `SUB4`) or multi-pass tiling is essential whenever
   reconstructing high-resolution images, measuring compact stellar systems (GCs/UCDs), or fitting
   PSF-convolved galaxy structure.
2. **Resolved CMD photometry** (crowded fields) should fit empirical or `stpsf`-anchored ePSFs
   directly on unresampled **Level-2 (`cal`)** exposures rather than resampled coadds.
3. **SBF and pixel-CMD analysis** must explicitly separate optical undersampling, detector IPC,
   and coaddition noise correlation (Drizzle vs. IMCOM); see {doc}`../science/index`.
:::

Note also the steep sensitivity drop in **`F213`** (`25.64` AB mag vs. `27.52` in `F158` and
`26.95` in `F184`): Roman's warm telescope optics emit thermal background beyond $\sim 1.8\,\mu\mathrm{m}$,
making `F213` strongly thermal-background limited.

## Slitless Spectroscopy: Grism (`G150`) and Prism (`P127`)

WFI provides full-field slitless spectroscopy across all 18 SCAs simultaneously:

| Element | Bandpass ($\mu\mathrm{m}$) | Central $\lambda$ ($\mu\mathrm{m}$) | Resolving power $R$ (2-px) | Continuum $5\sigma$ 1 hr (AB mag/px) | Key notes |
| --- | --- | --- | --- | --- | --- |
| `G150` (Grism) | `1.00–1.93` (`1000–1910 nm` core) | `1.465` | `451`–`461` nominal (`~475–900` across bandpass; $R \approx 481\,\lambda/1\,\mu\mathrm{m}$) | `21.3` at `1.5 μm` | Peak throughput `~65%`, zero beam deviation at `1550 nm`, diffraction-limited across FoV; primary element for HLWAS galaxy redshifts |
| `P127` (Prism) | `0.75–1.80` | `1.275` | `80–180` (strongly wavelength-dependent) | `23.4` at `1.4 μm` | Much higher continuum sensitivity for faint high-$z$ / SN Ia continua (HLTDS), lower spectral resolution |

Because WFI spectroscopy is **slitless**, every source in the $0.281\,\mathrm{deg}^2$ FoV
disperses light across neighboring pixels, raising the sky background and introducing overlapping
spectra and zeroth-order contamination; multi-roll observations (`PA_V3` rotations) are required to
disentangle confused traces (see {doc}`../systematics/index`).

## MultiAccum (MA) Readout Tables and Saturation

The 18 `H4RG-10` detectors read out **nondestructively up the ramp**. Individual detector frames
(reads) are averaged onboard into **resultants** according to predefined **MultiAccum (MA)
tables** (e.g., `IM_66_6_V2`, `IM_193_11`, `IM_294_16` for imaging; `SP_300_16` through
`SP_1000_16` for spectroscopy, where spectroscopy `WSM` science read time is `5.14116 s` per frame).

- **Dynamic range vs. depth trade-off**: Shorter early resultants preserve unsaturated pixels for
  bright stars and bright galaxy nuclei (allowing partial-ramp recovery via `romancal` ramp fitting),
  while longer ramps with more averaged reads in late resultants suppress read noise and reach
  background-limited depth.
- **Saturation**: Pixels saturating after resultant 2 still yield valid count-rate slopes from the
  unsaturated early portion of the ramp; pixels saturating in resultant 1 cannot be recovered from
  that exposure. For Galactic Plane Survey single-frame estimates (RDox `Galactic Plane Survey`),
  resultant-2 saturation occurs around `14.7–15.6` Vega/AB-scale mag depending on band and MA table
  (exact limits depend on the chosen MA table and must be checked in Pandeia / ETC).
- **Dithering**: Gap-filling patterns (`BOXGAP*`, `LINEGAP*`) cover the inter-SCA chip gaps, while
  sub-pixel patterns (`SUB2`, `SUB4`, etc.) recover spatial sampling for the undersampled PSF.

## Sources

- RDox `Description of the WFI`: https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/description-of-the-wfi (retrieved `2026-12-09`)
- RDox `WFI Quick Reference`: https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/wfi-quick-reference (retrieved `2026-12-09`)
- RDox `WFI Optical Elements`: https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/wfi-optical-elements (retrieved `2026-12-09`)
- RDox `Grism`: https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/grism (retrieved `2026-12-09`)
- RDox `Understanding Roman WFI Sensitivity, Saturation, and Exposure Time` & `WFI MultiAccum (MA) Tables`: https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/wfi-multiaccum-ma-tables (retrieved `2026-12-09`)
- Local tabulated record: `records/wfi_filters.csv`
