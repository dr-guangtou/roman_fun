# Systematics & caveats

Which detector physics, optical artifacts, pipeline limitations, and commissioning caveats
currently affect Roman WFI imaging and slitless grism data — and what workarounds exist?

:::{important}
**Epistemic separation**: Every section below distinguishes **intrinsic H4RG-10 / optical
physics** (permanent across the mission) from **current commissioning-release limitations**
documented in STScI's `Known Issues for WFI Exposure Level Data Products` (published
`2026-12-08`) and `Commissioning Data Considerations`.
:::

## 1. Commissioning Known Issues (as of `2026-12-08`)

STScI's live L2 Known Issues registry documents nine active artifacts and calibration limitations
in current commissioning data products:

| Issue | Nature | Impact on science | Current workaround / status (`2026-12-08`) |
| --- | --- | --- | --- |
| **Horizontal Banding in Select Images** | Bright astronomical scenes couple into reference pixels, degrading `IRRC` (`ref_pix`) | Horizontal low-SB bands across rows containing bright stars/galaxies — **critical for LSB & 2D galaxy modeling** | No pipeline workaround yet; `ref_pix` revisions under investigation |
| **Coarse L-Flat Sampling** | Large-scale flat uses a **single-zone correction per SCA** | Large-scale spatial surface-brightness gradients across each `7.5' × 7.5'` detector — **critical for LSB halos & wide-area SBF/CMD** | Multi-zone L-flats pending additional calibration data |
| **Ice Layer Throughput Drift** | Thin water-ice film on focal plane (`< 300 nm`, dryout Nov 20–Dec 1) | Up to **10–15% throughput drift** in `F062` and `F087` (few % in redder bands) over ~1 month | Mitigated via weekly commissioning flats coordinated with zero points |
| **Excess Jump Flagging** | Commissioning 0.1 Hz heater-driven pitch jitter (`~15 mas`) moved star centroids up the ramp | False CR jumps in `ramp_fit`, corrupting bright-source cores and fluxes | **Workaround**: compute `data + dumo` (cast `dumo` from `float16` to `float32`); jitter reduced to negligible by early Dec 2026 |
| **Jitter Not Applied to CRDS ePSFs** | CRDS ePSFs are simulated `STPSF` models with jitter convolution disabled | Biases L2/L4 `SourceCatalog` PSF fluxes and shapes (`psf_<band>_flux`, `psf_gof`) | On-orbit empirical ePSFs from commissioning data are in progress |
| **WFI18 First-Read Transient** | Transient signal in read 1 of every `WFI18` exposure (Brandt 2025) | Residual systematic pattern near bottom of `WFI18` after imperfect `WFI18TransientStep` | Improved correction under investigation |
| **WFI12 Guide Window Ghost** | Ghost artifact (`~18 × 20` px) in the same row as the WFI12 guide window | Localized false source / corrupted pixels | Typically flagged by jump detection and `GW_AFFECTED` |
| **Rare Channel Dropout** | Entire 128-px-wide amplifier channel corrupted (lower background) | Unrecoverable strip (`1` case in commissioning, `~12` in ground tests) | Inspect visually / flag entire channel; RDMT monitor in development |
| **Limited DQ Flags** | Full pixel-level DQ taxonomy still incomplete | Subtle pixel flaws may lack specific bits | `DO_NOT_USE` reliably flags all unrecoverable pixels |

---

## 2. Sky Background, Thermal Emission, Ghosts & Stray Light

### Sky Background & Thermal Self-Emission
- **Three astrophysical/instrumental components** (RDox `Assessing Background Levels for WFI
  Observations`): (1) **Zodiacal dust** (dominant foreground below $\sim 1.8\,\mu\mathrm{m}$;
  standard ETC extrapolates COBE/DIRBE from `1.25 μm` down to `0.4 μm`), (2) **Galactic ISM /
  cirrus / diffuse Galactic light**, and (3) **Thermal self-emission** from the warm telescope
  optics, which rises steeply above `1.8 μm` and causes the `1.9 mag` sensitivity drop in `F213`
  (`25.64` AB vs. `27.52` AB in `F158`).
- **Sky-subtraction hazard**: `romancal`'s L3 `SkyMatch` computes additive frame-to-frame offsets
  (`skymethod="Match"`, `match_down=True`), which can absorb extended galaxy halos or Galactic
  cirrus if a galaxy spans a significant fraction of a `7.5'` SCA.
- **Community background models in development**: **SUPERBACK** (Carleton / ASU; incorporates
  O'Brien et al. 2026 zodiacal models improving `< 2 μm` predictions by up to 30%, Liu et al. 2025
  cirrus, wide-angle bright-star PSFs, and time-variable thermal emission; software release
  targeted end of 2027) and **ROSALIA** (out-of-field stray light + GalSim wide-angle PSF +
  Zodipy).

### Ghosts and Stray Light
- **Optical ghosts & scattered light**: Dedicated commissioning activity `CAR-171` (PID `1023`)
  maps on-sky ghosts and scattered light. For the `P127` prism, RDox (`Prism`) notes two internal
  reflection ghosts (largest located `~70–76 mm` from the parent trace). In imaging, out-of-field
  bright stars and bright in-field stars require wide-angle PSF/stray-light modeling (e.g., via
  `ROSALIA` / `SUPERBACK`).
- **Guide-window ghost**: `WFI12` displays a known `~18 × 20` px ghost in the guide-window row
  (flagged `GW_AFFECTED`).

---

## 3. Cosmic Rays, Snowballs, and Up-the-Ramp Fitting

- Nondestructive **up-the-ramp** sampling allows `romancal` (`Ramp Fitting and Jump Detection`)
  to detect cosmic-ray (CR) hits between resultants and recover clean count-rate slopes from the
  unaffected ramp segments.
- **Snowballs**: High-energy cosmic-ray showers produce extended multi-pixel circular charge
  depositions ("snowballs", analogous to JWST/NIRCam). `romancal` includes an optional snowball
  detection step that clusters jump detections and expands the jump mask spatially, while L3
  `Outlier Detection` rejects residual hits across dithered exposures.
- **Commissioning caution**: Because early pointing jitter (`0.1 Hz`) mimicked ramps jumps on
  steep source gradients, inspect `chisq` and compare `data` vs. `data + dumo` on bright compact
  sources in Sep–Nov 2026 exposures.

---

## 4. H4RG-10 Non-Ideal Detector Physics

Every number below is transcribed verbatim from RDox `Non-Ideal Detector Effects` and
`Instrumental Noise` (retrieved `2026-12-09`):

| Detector effect | Quantitative characterization | Pipeline treatment (`romancal` v1.2.0) | Primary science impact |
| --- | --- | --- | --- |
| **Persistence** | Decays as **$1/t$** (shallower than exponential) from `~20 s` to `30 min` post-saturation; falls to sky background in `1–5 min` and `10%` of sky by `~30 min` | **NOT corrected in standard prompt processing** (requires multi-exposure history) | Fake faint stars in CMDs; artificial faint blobs/trails in LSB halos and SBF fields |
| **Burn-In** | Charge-trap filling suppresses initial count rate after sudden illumination increase | Characterized via RCS; not corrected in prompt pipeline | Transient flux deficit after bright illumination changes |
| **Interpixel Capacitance (`IPC`)** | Central pixel retains **$\sim 92\%$** of charge; each of 4 nearest neighbors couples **$\sim 2\%$** ($\sim 8\%$ total; GSFC IPC gain factor `1.08`, raw `1.8` → `1.67 e-/DN`) | Not linearly deconvolved (deconvolving IPC correlates read noise!) | Broadens ePSF slightly **and introduces nearest-neighbor photon-noise correlation** — directly distorts high-$k$ **SBF** power spectra and narrows **pixel-CMD** scatter |
| **Charge Diffusion** | Electron–hole lateral diffusion before trapping (Givans et al. 2022) | Absorbed into empirical ePSF | Mild wavelength-dependent PSF broadening |
| **Brighter–Fatter Effect (`BFE`)** | Electrostatic charge redistribution from central pixel to 4 nearest + 4 diagonal neighbors as signal accumulates (Paine et al. 2025, 2026) | **Not yet corrected** in standard `romancal` (ongoing research) | PSF width grows with flux and along the ramp; biases bright-star PSF templates used to model faint galaxies, GCs, or SBF |
| **Count-Rate Nonlinearity (`CRNL`)** | **$\lesssim 0.5\%$ over 4 orders of magnitude** of flux (calibrated via RCS combinatorial flux addition, Deustua et al. 2021) | Ongoing characterization (CRNL calibration targets SN cosmology) | Systematic zero-point offset between bright CALSPEC standards / PSF stars and faint RGB stars in CMDs or faint SBF galaxies |
| **Dark Current & Read Noise** | TVAC mean dark = **`0.016 e-/s`** (`< 0.5 e-/s` for `> 99%` pixels); read noise = **`5–6 DN`** (Betti et al. 2025) | Subtracted/modeled via `DARK`, `DARK DECAY`, `READNOISE`, `GAIN` | Very low dark floor; read-noise limited only in short exposures or blue narrow ramps |
| **$1/f$ Noise** | Correlated readout electronics noise along fast/slow scan directions | Mitigated by `ref_pix` (`IRRC`) using border reference pixels + `amp33` | Residual striping / horizontal banding around bright sources degrades LSB backgrounds |

---

## 5. PSF Undersampling, Chromaticity & `STPSF` Caveats

- **Severe undersampling**: Native `0.11"/px` spans **`0.53` px/FWHM (`F062`) to `1.54` px/FWHM
  (`F213`)** — every imaging band is Nyquist-undersampled on single exposures.
- **Spatial and chromatic variation**: Optical aberrations vary across all 18 SCAs (`0.281 deg²`),
  and broad filter widths (especially `F146` with `0.72 μm` FWHM) make the PSF color-dependent
  (see `Roman-HLIS-Cosmology-PIT/RomanChromaticPSF`).
- **Official `STPSF` v2.3.1 limitations** (`Caveats of using STPSF for Roman`, `2026-11-18`):
  1. Models optical diffraction only — **omits geometric distortion, pixel MTF, intrapixel
     sensitivity, IPC, BFE, and detector noise**.
  2. Currently uses **HST's optical path difference (OPD) map** as a proxy for Roman primary mirror
     polishing errors until flight Zernikes are incorporated.
  3. Does **not** compute dispersed grism/prism PSFs natively.
  4. Large FoV simulations (`700–800 px`) can alias; evenly supersampled PSFs center on pixel
     corners rather than pixel centers unless pixel scale is overridden directly.
- **Resampling correlation**: Standard L3 Drizzle (`pixfrac=1.0`, `pixel_scale_ratio=1.0`)
  introduces spatially varying correlated pixel noise across the skycell. For precision shapes,
  compact morphology, or SBF power spectra, either work directly on L2 `_cal.asdf` exposures or
  use **IMCOM** (`pyimcom`) which enforces a uniform target PSF and explicit noise covariance.

---

## 6. Slitless Grism (`G150`) Systematics

- **Spectral overlap & contamination**: Every source in the `0.281 deg²` FoV produces a dispersed
  trace (`1.00–1.93 μm`), causing severe overlapping spectra and zeroth-order contamination in
  crowded fields or around extended galaxies. Mitigation requires **multi-roll (`PA_V3`)
  observations** and **at least two direct imaging filters** so `G2DP` (`ContamIdentify` +
  `Decontamination`) can model contaminating SEDs.
- **Elevated background**: Slitless mode integrates sky background across the entire `0.93 μm`
  bandpass on every pixel, making continuum sensitivity (`21.3` AB mag/px in 1 hr) much shallower
  than direct imaging (`27.5` AB mag).
- **Extended-object self-blending**: Because grism dispersion convolves spatial galaxy morphology
  along the dispersion axis, emission-line velocity/spatial structure is coupled with the 2D
  continuum profile — requiring forward modeling (e.g., `slitlessutils`, `grizli`, or
  `roman_disperser`) anchored by direct imaging.
- **Commissioning status (`2026-12-08`)**: Only L1 and L2 spectroscopic products are currently
  available in MAST; automated L4 GDPS extractions are not yet served for commissioning data.

## Sources

- RDox `Known Issues for WFI Exposure Level Data Products` (published `2026-12-08`, retrieved `2026-12-09`)
- RDox `Non-Ideal Detector Effects`, `Instrumental Noise`, `Assessing Background Levels for WFI Observations`, `Prism`, and `Caveats of using STPSF for Roman` (retrieved `2026-12-09`)
- RDox WFS team pages: `SUPERBACK` and `ROSALIA` (retrieved `2026-12-09`)
