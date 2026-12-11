# Test 3: `CrowdPhot.jl` vs. DOLPHOT 2.1 on NGC 300

Head-to-head **crowded-field PSF photometry benchmark** comparing **`CrowdPhot.jl` (`CrowdPhotCLI`,
Julia Metal GPU)**, **DOLPHOT 2.1 (July 2026 Roman WFI module, C single-threaded CPU)**, and the
baseline **`romancal 1.2.0` Prompt L4 `SourceCatalog`** on the exact same six NGC 300 `WFI01`
Level-2 exposures (`0003` + `0004` sub-pixel dither pairs across `F062`, `F158`, and `F184`;
`294.1 s` each, observed `2026-11-05` during the tail of the Nov 1–5 AMS `+5 K` thermal bump).
All comparison metrics and figures are reproduced by `scripts/test3_crowdphot_vs_dolphot.py`.

---

## 1. Live Setup & Commissioning Compatibility Findings

Both tools were installed from upstream sources outside Git (`$ROMAN_DATA_DIR/tools/`) and executed
directly on the same six commissioning `_cal.asdf` exposures:

- **`CrowdPhot.jl` (`CrowdPhotCLI`, Julia 1.13.4)**: Installed directly from
  `github.com/crowdphot/CrowdPhot.jl`, automatically resolved Apple M1 Max **Metal GPU
  (`51.84 GiB`)**, read commissioning `_cal.asdf` files natively, fetched `1,221` Gaia DR3
  astrometric reference stars (`crowdphot query`), downloaded CRDS `epsf` and `apcorr` files
  (`roman_0093.pmap`), refined a 9-node empirical ePSF from `100,000` stars per exposure
  (`15%` held-out validation reserve), and ran the full 6-exposure, 3-band simultaneous joint fit
  across **all 8 overlapping skycells (`4088 × 4088`, `1,243,420` sources)** in **`18m 43s`**
  (`1,123 s`, `~2–4 s` per detect/fit/subtract pass on GPU).
  - **Empirical PSF refinement vs. Nov 5 thermal bump**: On `F062`, refining the CRDS pre-launch
    ePSF against `100,000` NGC 300 stars reduced held-out validation $\chi^2/\mathrm{dof}$ from
    **`10.4 → 4.30`** (`2.4×` improvement across 8 passes), centering `spread_model` at **`+0.001`**
    and `sharpness` at **`0.984`**.
- **DOLPHOT 2.1 + Roman module (Oct/Jul 2026 sources + Aug 2025 STPSF libraries)**: Compiled cleanly
  with `USEROMAN=1` and executed with official crowded-field parameters (`FitSky = 2`,
  `img_RAper = 2`, `img_RChi = 1.5`, `img_RSky2 = 3 10`, `img_RPSF = 15`, `PSFres = 1`,
  `ApCor = 1`, `SigFinal = 5.0`, `ROMANvega = 0` for ABmag, `UseWCS = 2`, `Align = 2`).
  - **Live `romancal 1.2.0` ASDF compatibility bug**: DOLPHOT's shipped `romanASDF_to_fits.py`
    (written for pre-launch Roman-I-Sim files) raises `AttributeError` because it reads
    `model.meta.exposure.mid_time`, which is absent in live `romancal 1.2.0` L2 `_cal.asdf` files.
    Patching a 3-line fallback to `0.5 * (start_time + end_time)` allowed `romanmaskfits`
    (automatic `GAIN ≈ 1.92–2.10`, `RDNOISE ≈ 5.46–6.00`, SIP pixel-area map, and exact `DOL_C2JY`
    AB zero points matching raw L2 to `0.0001 mag`) and `calcsky` to finish all 6 exposures in
    `19 s`.
  - **Sub-region ablation**: Because single-threaded DOLPHOT 2.1 took **`25m 38s` (`1,538 s`)** on
    a **`1024 × 1024`** crowded NGC 300 spiral-arm patch (`x = 1200..2224, y = 800..1824` on
    `ref_f158`, `1/16`th of the chip) with default `Force1 = 0`, we also ran a nested **`512 × 512`**
    (`x = 1400..1912, y = 1000..1512`, `5m 37s`) ablation with **`Force1 = 1`** to isolate the
    point-source classification pitfall discovered below.

---

## 2. Throughput, Detection Yield & Residual Quality

Across the exact matched **`1024 × 1024` (`1.83' × 1.83'`)** NGC 300 spiral-arm footprint
(`records/test3_crowdphot_vs_dolphot_summary.csv`):

| Pipeline / Mode | Hardware | Area (`Mpx`) | Wall time (`s`) | Throughput (`Mpx/min`) | Total sources (`1024²`) | Quality `F062+F158` CMD stars | RGB `F062−F158` med (MAD) | RGB `F158−F184` med (MAD) | `25"` res. MAD `F158` / `F062` (`MJy/sr`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `romancal 1.2.0` L4 | STScI SOC prompt | `1.05` | — | — | `5,401` | `1,094` *(point)* | — | — | — |
| **DOLPHOT 2.1 (`Force1=0`)** | M1 Max CPU (`1t`) | `1.05` | `1,538.3` | `0.0410` | `75,164` | `38,936` | `+2.112` (`0.400`) | `+0.153` (`0.042`) | — |
| **DOLPHOT 2.1 (`Force1=1`)** | M1 Max CPU (`1t`) | `0.26` | `337.1` | `0.0466` | `18,641` *(`512²`)* | `18,641` *(`objtype=1`)* | — | — | `0.1244` / `0.0761` |
| **`CrowdPhot.jl` (joint)** | **M1 Max Metal GPU** | **`16.71`** | **`1,123.0`** | **`0.8928` (`21.8×`)** | **`108,216`** *(`1.24M` chip)* | **`49,497`** *(`96.1k` `SNR≥5`)* | **`+1.778` (`0.398`)** | **`+0.017` (`0.041`)** | **`0.0420` / `0.0340`** |

- **`35–90×` crowded-field recovery over Prompt L4**: In this dense NGC 300 spiral arm, `romancal`
  L4 `SourceCatalog` detects only `1,094` point sources (`5,401` total), whereas DOLPHOT recovers
  `75,164` (`38,936` quality `F062+F158` stars) and `CrowdPhot.jl` recovers `108,216` (`96,072`
  with `SNR ≥ 5` in both `F062` & `F158`; `49,497` with `crowding < 1.0`).
- **`21.8×` faster end-to-end throughput on Metal GPU**: `CrowdPhot.jl` processed the full
  `16.71 Mpx` chip (`1,243,420` stars across 8 skycells, including empirical PSF refinement, Gaia
  DR3 registration, and joint coadds) faster (`18.7 min`) than single-threaded DOLPHOT 2.1 processed
  `1/16`th of the chip (`25.6 min`).
- **2D PSF-subtracted residual comparison** ({numref}`fig_test3_residuals`): After removing the
  smooth `2.2"` diffuse galaxy disk background from DOLPHOT's single-exposure `.res.fits` so both
  are compared apples-to-apples in `MJy/sr`, `CrowdPhot.jl`'s joint coadd residual achieves
  **`0.0420 MJy/sr` (`F158`)** and **`0.0340 MJy/sr` (`F062`)** MAD vs. DOLPHOT (`Force1=1`)
  **`0.1244`** and **`0.0761 MJy/sr`** (`2.2–3.0×` lower scatter; accounting for $\sqrt{2} = 1.41\times$
  from 2-exposure coadd vs. single exposure leaves a genuine `1.6–2.1×` improvement from empirical
  PSF refinement and deeper simultaneous deblending).

```{figure} ../../figures/stage2/test3_ngc300_crowdphot_vs_dolphot_residuals.png
:name: fig_test3_residuals
:alt: Six-panel 25 by 25 arcsec NGC 300 spiral-arm zoom comparing raw L2 F158 and F062 data, CrowdPhot.jl joint PSF-subtracted residuals, and DOLPHOT 2.1 Force1=1 PSF-subtracted residuals on matched MJy/sr color scales with 5 arcsec scale bars.

Matched **`25" × 25"` (`240 × 240 pc`)** super-crowded NGC 300 spiral-arm cutout (`5" = 48 pc`
scale bars) in `F158` (top) and `F062` (bottom). **Left**: Raw L2 exposure `0003`. **Middle**:
`CrowdPhot.jl` joint residual (`MAD = 0.042` in `F158`, `0.034 MJy/sr` in `F062`) smoothly erases
dense stellar blends across both filters. **Right**: DOLPHOT 2.1 (`Force1 = 1`) residual after
subtracting the smooth `2.2"` diffuse disk background (`MAD = 0.124` in `F158`, `0.076 MJy/sr` in
`F062`), showing stronger unmodeled stellar core/wing residuals from static pre-launch STPSF tables.
Script: `scripts/test3_crowdphot_vs_dolphot.py`.
```

---

## 3. Star-by-Star Photometry: The `Force1 = 0` Pitfall & Wavelength-Dependent PSF Bias

Cross-matching `CrowdPhot.jl` and DOLPHOT 2.1 yields **`73,271` matches (`97.5%`)** with median
astrometric separation **`21.3 mas`** (`16.3 mas` in the `Force1 = 1` patch; `0.15–0.20` native
pixels). Comparing bright well-measured stars (`18 < m < 22 AB`, `SNR > 30`, `flag = 0`,
`sep < 80 mas`; `records/test3_crowdphot_vs_dolphot_photometry.csv`) uncovers **two major
commissioning effects**:

| Comparison subset (`18–22 AB`, `SNR > 30`) | Band | $N$ stars | Median `CrowdPhot − DOLPHOT` (`mag`) | Scatter `1.4826 × MAD` (`mag`) | `[p16, p84]` (`mag`) |
| --- | --- | --- | --- | --- | --- |
| DOLPHOT `Force1 = 0` (`objtype = 1`) | `F062` | `28` | `-0.2928` | `0.1205` | `[-0.483, -0.189]` |
| DOLPHOT `Force1 = 0` (`objtype = 1`) | `F158` | `3,151` | `-0.2153` | `0.0593` | `[-0.264, -0.095]` |
| DOLPHOT `Force1 = 0` (`objtype = 1`) | `F184` | `4,072` | `-0.0952` | `0.0574` | `[-0.143, +0.019]` |
| **DOLPHOT `Force1 = 0` (`objtype = 4`)** | `F062` | **`336`** | **`+0.9031`** | `0.1580` | `[+0.750, +1.071]` |
| **DOLPHOT `Force1 = 0` (`objtype = 4`)** | `F158` | **`2,993`** | **`+0.7896`** | `0.1513` | `[+0.639, +0.960]` |
| **DOLPHOT `Force1 = 0` (`objtype = 4`)** | `F184` | **`2,283`** | **`+0.6520`** | `0.1370` | `[+0.507, +0.783]` |
| **DOLPHOT `Force1 = 1` (all `objtype = 1`)** | `F062` | `18` | **`-0.3375`** | `0.1037` | `[-0.451, -0.265]` |
| **DOLPHOT `Force1 = 1` (all `objtype = 1`)** | `F158` | `1,173` | **`-0.1990`** | **`0.0597`** | `[-0.247, -0.068]` |
| **DOLPHOT `Force1 = 1` (all `objtype = 1`)** | `F184` | `1,495` | **`-0.0705`** | **`0.0559`** | `[-0.115, +0.056]` |

```{figure} ../../figures/stage2/test3_ngc300_crowdphot_vs_dolphot_cmd_and_phot.png
:name: fig_test3_cmd_and_phot
:alt: Four-panel quantitative comparison showing CrowdPhot.jl CMD, DOLPHOT 2.1 CMD with +0.33 mag redward shift, star-by-star CrowdPhot minus DOLPHOT magnitude differences for Force1=1 vs Force1=0 objtype=4, and crowded-field yield and GPU versus CPU throughput bar chart.

**Top Left & Top Right**: Matched `F158` vs. `F062 − F158` CMDs in the exact `1024 × 1024` NGC 300
spiral-arm box (`CrowdPhot.jl` `49,497` quality stars vs. DOLPHOT 2.1 `38,936`), showing virtually
identical intrinsic RGB color widths (`0.398` vs. `0.400 mag` in `F062 − F158`, `0.041` vs.
`0.042 mag` in `F158 − F184`) alongside DOLPHOT's **`+0.33 mag`** redward shift from failed `F062`
aperture corrections. **Bottom Left**: Star-by-star `CrowdPhot − DOLPHOT` differences showing the
dramatic `+0.79 mag` `Force1 = 0` `objtype = 4` failure cloud (gray) vs. razor-tight
`0.056–0.060 mag` NIR agreement under `Force1 = 1` (green/blue) and the monotonic wavelength-dependent
PSF-broadening offset (`-0.34 / -0.20 / -0.07 mag`). **Bottom Right**: Detection yields and
`21.8×` Metal GPU vs. CPU throughput gain. Script: `scripts/test3_crowdphot_vs_dolphot.py`.
```

:::{important}
**Two critical commissioning takeaways for DOLPHOT 2.1 vs. `CrowdPhot.jl`**:

1. **Always set `Force1 = 1` in DOLPHOT 2.1 during Roman commissioning**: Under `dolphotRoman.pdf`'s
   default `Force1 = 0`, the mismatch between real broadened commissioning PSFs (`med(sharp) =
   -0.186` in `F062`, `-0.134` in `F158`) and DOLPHOT's pre-launch Aug 2025 STPSF libraries caused
   DOLPHOT to misclassify **`17,059 / 75,164` (`22.7%`)** sources—including **`92%` (`336/364`)**
   of bright `F062` stars and **`49%` (`2,993/6,144`)** of bright `F158` stars—as `objtype = 4`,
   biasing their magnitudes **`0.65–0.90 mag` too bright**! Setting `Force1 = 1` eliminates all
   `objtype = 4` failures (`18,641 / 18,641` fit as `objtype = 1`) and collapses star-by-star NIR
   scatter against `CrowdPhot.jl` to **`0.056–0.060 mag` MAD** inside a super-crowded spiral arm.
2. **Empirical PSF refinement (`CrowdPhot.jl`) is essential when PSF width drifts**: Even with
   `Force1 = 1`, DOLPHOT's static pre-launch STPSF library + failed `F062` `ApCor` (`0–2` stars
   in a crowded field under the Nov 5 thermal bump) leaves a clean monotonic wavelength-dependent
   flux deficit relative to `CrowdPhot.jl` (**`-0.34 mag` in `F062`**, **`-0.20 mag` in `F158`**,
   **`-0.07 mag` in `F184`**), shifting NGC 300's optical–NIR RGB **`+0.33 mag` redward**
   (`+2.11` vs. `+1.78 mag`). By contrast, `CrowdPhot.jl`'s built-in 9-node empirical PSF
   refinement automatically tracks the real commissioning PSF width across all three filters while
   delivering `21.8×` faster throughput on Apple Silicon GPU.
:::
