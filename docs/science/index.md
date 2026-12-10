# Science workflows

How should we translate Roman WFI's data products, undersampled PSF, and H4RG-10 detector
systematics into rigorous analysis strategies for our four primary science regimes?

:::{note}
**Verification status**: The workflows below synthesize verified **Stage 1** documentation
(`romancal` v1.2.0, RDox systematics, HLIS-PIT / WFS tools) and represent **our practical
guidance** (*Documented — to be tested on live commissioning data in Stage 2*, e.g., Datasets F,
H, I, L, Q, and A).
:::

```{figure} ../../figures/flowcharts/wfi_systematics_decision.png
:name: fig_wfi_systematics_decision
:alt: Decision flowchart mapping five Roman WFI science cases to recommended input data level, PSF strategy, and mandatory systematics checks.

Product selection and systematics-mitigation decision tree across our five Roman WFI science
workflows (LSB/2D modeling, compact stellar systems, resolved CMDs, semi-resolved SBF /
pixel-CMDs, and slitless grism spectroscopy). TikZ source:
`scripts/flowcharts/wfi_systematics_decision.tex`.
```

---

## 1. Extended & Low-Surface-Brightness (LSB) Galaxies and 2D Modeling

**Goal**: Measure faint outer stellar halos, tidal shells/streams, intracluster light (ICL), and
multi-band 2D surface-brightness profiles (e.g., `NGC 1316` and `Abell 3128` in Commissioning
Dataset F, or `NGC 1433` in Dataset H).

- **Input product choice**: Start with **L3 `_coadd.asdf`** for quick inspection, but for
  precision LSB ($\mu \gtrsim 27\text{--}30\,\mathrm{mag\,arcsec^{-2}}$) re-run or audit sky
  subtraction directly from **L2 `_cal.asdf`** exposures! Default L3 `SkyMatch` can subtract part
  of an extended galaxy halo if the target fills a large fraction of a `7.5'` SCA.
- **Mandatory systematics checks**:
  1. **Commissioning coarse L-flat & ice drift**: Current commissioning L-flats apply only a single
     zone per SCA, and water ice causes position/wavelength-dependent throughput changes (up to
     `10–15%` in `F062`/`F087`). Measure large-scale sky flatness across empty SCAs before trusting
     halo colors at $\mu > 27$.
  2. **Horizontal banding (`IRRC` / `ref_pix`)**: Check every row passing through bright stars or
     bright galaxy nuclei for horizontal banding artifacts; mask or model row-by-row sky offsets.
  3. **Persistence & bright-star wings**: Check preceding exposures (within `30 min`) for saturated
     stars falling onto the halo footprint (`1/t` persistence is NOT removed by prompt `romancal`),
     and model wide-angle PSF wings (watching for `STPSF` aliasing on $> 700\,\mathrm{px}$ stamps).
  4. **Variance & weights**: Use L3 `weight`, `context` (exposure-count popcount), and `var_sky`
     to weight 2D fits (`AstroPhot`, `isoster`), remembering that Drizzle correlates adjacent
     pixels so empirical sky-box variance must calibrate formal $\chi^2$.

---

## 2. Compact Stellar Systems (Globular Clusters, UCDs, Dwarf Galaxies)

**Goal**: Separate marginally resolved compact stellar systems ($r_{\mathrm{eff}} \sim
3\text{--}100\,\mathrm{pc}$, e.g., GCs and UCDs around `NGC 1316` at $\sim 20\,\mathrm{Mpc}$,
where $0.11'' \approx 10.7\,\mathrm{pc}$) from foreground stars and compact background galaxies.

- **Input product choice**: Never measure structural radii ($r_{\mathrm{eff}}$) on default
  `pixfrac=1.0`, `pixel_scale_ratio=1.0` L3 Drizzle mosaics alone! Either:
  - Fit **joint multi-exposure L2 `_cal.asdf`** cutouts with SCA-specific empirical ePSFs, **or**
  - Build **oversampled sub-pixel mosaics** (`SUB4` dithers with `pixel_scale_ratio <= 0.5` or
    **IMCOM** via `pyimcom`, which guarantees a spatially uniform target PSF across the field).
- **Mandatory systematics checks**:
  1. **Brighter–Fatter Effect (BFE)**: Bright unsaturated stars used to build empirical PSF
     templates are physically broader than faint GCs/UCDs! Restrict PSF stars to a matched flux
     regime or verify FWHM vs. magnitude trends before claiming marginal spatial resolution.
  2. **Commissioning `SourceCatalog` caveat**: Do NOT rely blindly on L4 `is_extended_<band>` or
     `psf_gof_<band>` in commissioning catalogs because CRDS ePSFs currently omit pointing jitter!
  3. **0.1 Hz jitter / `dumo`**: On pre-December 2026 exposures, check whether bright compact cores
     triggered false CR jumps in `ramp_fit` (compare `data` vs. `data + dumo`).
  4. **Chromatic PSF**: Match PSF star colors roughly to old stellar populations ($R - H$ / $J - H$)
     especially in ultra-wide `F146`.

---

## 3. Spatially Resolved Stellar Populations (CMDs)

**Goal**: Deep, crowded-field stellar photometry in nearby dwarf galaxies and massive-galaxy
stellar halos (e.g., `NGC 300` in Dataset I, `M13` in Dataset L, `LMC` in Datasets M & Q, and
future M31/M33 `APT 2002` + Key Globular Clusters `APT 2000`).

- **Input product choice**: Always perform crowded-field PSF photometry on **unresampled L2
  `_cal.asdf`** exposures simultaneously (using an L3 coadd only as a deep detection reference
  frame, exactly as in HST/JWST DOLPHOT workflows).
- **Tooling landscape (`2026-12-09`)**:
  - The Roman WFS **`crowdphot`** team (`github.com/crowdphot`, Smercina, Schlafly & Williams) is
    building a dedicated parallel Python crowded-field exposure-level PSF photometry + artificial
    star testing suite integrated with the Roman Research Nexus (initial working release Summer
    2027, full public release Spring 2028).
  - Until `crowdphot` or Roman-adapted DOLPHOT releases stabilize, Stage 2 exploratory CMD tests on
    commissioning data (`M13`, `LMC`, `NGC 300`) should combine empirical per-SCA ePSFs built from
    isolated stars on L2 `_cal.asdf` frames with explicit artificial-star injection tests.
- **Mandatory systematics checks**:
  1. **Cast `float16` arrays** (`err`, `var_poisson`, `var_rnoise`, `var_flat`) to `float32`
     before computing photometric weights.
  2. **CRNL ($\lesssim 0.5\%$ over 4 dex)**: Monitor bright-to-faint zero-point drift when tying
     bright CALSPEC standards to faint RGB/TRGB stars.
  3. **Persistence**: Cross-check faint red-excess detections against bright stars from the
     preceding `1–30 min` of exposures to prevent fake AGB/TRGB stars in sparse outer halos.
  4. **Commissioning ice & Nov 5 thermal bump**: For `NGC 300` (Dataset I, observed Nov 5 in `F062`,
     `F158`, `F184`), explicitly inspect PSF FWHM and `F062` zero-point stability against the Nov
     1–5 AMS `+5 K` thermal bump and pre-dryout ice thickness!

---

## 4. Semi-Resolved Stellar Populations: SBF and Pixel-CMD Analysis

**Goal**: Probe unresolved/semi-resolved stellar populations (distances, ages, metallicities,
gradients) via **Surface Brightness Fluctuations (SBF)** and **pixel-by-pixel Color–Magnitude
Diagrams (pixel-CMDs)** in nearby dwarfs and massive elliptical/S0 halos (e.g., `NGC 1316` in
Dataset F, `NGC 1433` in Dataset H).

### Why Detector Physics and Resampling Dominate Roman SBF

In Fourier space, the azimuthally averaged 2D spatial power spectrum $P(k)$ of a galaxy's
background-subtracted, mask-cleaned residual image normalized by the mean galaxy surface
brightness $\bar{g}$ follows the standard SBF decomposition modified by H4RG-10 detector
coupling:

$$
P(k) = P_0 \,\lvert \tilde{W}_{\mathrm{PSF}}(k) \rvert^2 \,\lvert \tilde{W}_{\mathrm{IPC}}(k) \rvert^2 + P_1(k)
$$

where $P_0$ is the astrophysical fluctuation power (stars + residual unmasked globular clusters
and background galaxies), $\tilde{W}_{\mathrm{PSF}}(k)$ is the Fourier transform of the optical
plus pixel-response PSF, $\tilde{W}_{\mathrm{IPC}}(k)$ is the Fourier transform of the
interpixel capacitance kernel ($\sim 92\%$ central, $\sim 2\%$ on each of 4 nearest neighbors),
and $P_1(k)$ is the noise power spectrum.

:::{important}
**Three decisive pitfalls for Roman SBF & pixel-CMDs**:

1. **IPC shapes BOTH the signal and the photon-noise floor**: Unlike CCDs (HST/ACS, Euclid VIS)
   where photon noise is white ($P_1(k) = \mathrm{const}$), Roman H4RG-10 **IPC correlates
   neighboring photon noise**, making $P_1(k)$ **fall toward high spatial frequency $k$** rather
   than staying flat! Treating $P_1(k)$ as a constant white-noise floor will systematically bias
   the fitted $P_0$ (and hence the SBF distance/fluctuation magnitude $\bar{m}$).
2. **Drizzle resampling corrupts pixel-to-pixel covariance**: Standard L3 Drizzle (`pixfrac=1.0`)
   introduces an additional spatially varying sinc-like kernel across $P(k)$ and artificially
   compresses pixel-to-pixel color scatter in **pixel-CMDs**. For SBF and pixel-CMDs, either:
   - Measure power spectra / pixel-color distributions on **single unresampled L2 `_cal.asdf`**
     exposures (or cross-power spectra between independent L2 exposures, which eliminate
     uncorrelated read noise and single-frame CRs!), **or**
   - Use **IMCOM** (`pyimcom`) / small-`pixfrac` sub-pixel stacks with the exact measured
     empty-sky noise power spectrum $P_{\mathrm{sky}}(k)$ explicitly forward-modeled.
3. **Optimal WFI filter baselines**: Combining Roman optical **`F062` / `F087`** with NIR
   **`F106` / `F129` / `F158`** (plus Euclid `VIS` where overlapping!) gives wide color leverage
   for SBF color–fluctuation calibrations ($\bar{M}_{\mathrm{NIR}}$ vs. optical–NIR color) and
   breaks age–metallicity degeneracy in pixel-CMDs, while avoiding the high thermal background of
   `F213`.
:::

- **Additional mandatory SBF / pixel-CMD checks**:
  - **GC & background-galaxy masking**: Use Roman's `0.11"` high-resolution imaging (especially
    deep `F106`/`F158` or `F146`) to detect and mask faint GCs and background galaxies cleanly,
    then compute the residual variance correction $P_r$ from the completeness-corrected luminosity
    function.
  - **BFE & CRNL**: Verify that the empirical PSF template (measured on bright stars) matches the
    fainter galaxy fluctuation PSF (checking BFE broadening), and propagate the $\lesssim 0.5\%$
    CRNL floor into the absolute SBF zero-point budget.
  - **Pixel-CMD multi-band alignment & correlated noise (Drizzle + IPC)**: Unlike single-band SBF
    (which can operate directly on unresampled L2 `_cal.asdf` exposures), a **pixel-CMD** requires
    pixel-by-pixel registration across two bands (e.g., `F062` and `F158`) with matched PSFs.
    Because `F062` and `F158` have slightly different optical distortions (`gwcs`) and dither
    offsets on L2, you cannot subtract raw L2 pixels directly without resampling onto a common grid
    — yet default L3 `0.055"/px` Drizzle oversamples the `~0.20"` PSF by `~3.5×` and inflates
    pixel-to-pixel sky noise correlation by `3.1–7.5×` ({doc}`../demos/systematics_qa`). Three
    practical rules govern Roman pixel-CMDs:
    1. **Do not treat native `0.055"/px` L3 pixel values and `err` arrays as independent**:
       Oversampling smears both stars and sky noise across `~3–4` pixels, making naive likelihoods
       and error bars overly optimistic and distorting the apparent stellar-fluctuation width unless
       the Drizzle + IPC kernel is forward-modeled.
    2. **Target the optimal pixel scale (`0.11"/px` to `~0.165"–0.22"/px` ≈ 1 PSF FWHM)**: Either
       bin aligned, PSF-matched L3 skycells `2 × 2` (`0.11"/px`) to `3 × 3` / `4 × 4`
       (`0.165"–0.22"/px`), or coadd directly onto a `0.11"/px` grid with small `pixfrac` / IMCOM.
       Binning suppresses Drizzle oversampling correlation and lifts outer-halo pixel $S/N$ above
       the sky-noise floor, while stopping near `~1` PSF FWHM preserves the bright-star Poisson
       fluctuations (RGB/AGB shot noise) that would wash out under heavier binning ($N_{\mathrm{stars}}
       \propto \text{area}$).
    3. **Forward-model the exact empirical PSF, correlation kernel, and blank-sky noise**: Compare
       observed pixel-CMDs against synthetic `pCMD` simulations (Conroy & van Dokkum 2016; Cook et
       al. 2019) convolved with the measured multi-band PSF + IPC/Drizzle correlation kernel and
       added to real empty-sky control patches from the same skycell/SCA.

## Sources

- RDox `Non-Ideal Detector Effects`, `Known Issues for WFI Exposure Level Data Products`, `Mosaic Pipeline`, `crowdphot`, and `SUPERBACK` (retrieved `2026-12-09`)
- HLIS Cosmology PIT `pyimcom` (Rowe et al. 2011; Hirata et al. 2024) and `solid-waffle` (`records/github_ecosystem.csv`)
