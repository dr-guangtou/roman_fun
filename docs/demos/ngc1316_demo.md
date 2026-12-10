# NGC 1316 (LSB, GCs) & Abell 3128 (G150 grism)

Hands-on extragalactic demonstration of Roman WFI commissioning **Dataset F**: multi-band LSB
imaging and globular cluster (GC) catalog cross-matching on **NGC 1316 (Fornax A, PID `1060`)**,
paired with matched L2 direct imaging and **slitless `G150` grism** inspection on **Abell 3128
(PID `1061`)**.

## 1. NGC 1316 Multi-Band Structure, Dust & Compact Sources

NGC 1316 (`RA = 50.6738°, Dec = -37.2082°`, $D \approx 20\,\mathrm{Mpc}$, `0.097 kpc/arcsec`;
overlaps Euclid DR1) was observed on **2026-11-10..11** (guided, post-final focus, post-AMS
thermal bump) in `F062` (`10,002 s`), `F146` (`5,001 s`), `F158` (`5,001 s`), and `F213`
(`5,660 s`) under `romancal 1.2.0`.

```{figure} ../../figures/stage2/demo_ngc1316_lsb_and_gc.png
:name: fig_demo_ngc1316_lsb_and_gc
:alt: Multi-band Roman WFI L3 skycell cutouts of NGC 1316 in F062, F158, and F213 showing optical dust lanes turning transparent in the NIR, together with R^1/4 surface-brightness profiles and a cross-matched L4 Parquet FWHM-magnitude-color diagram.

**Top**: `2.6' × 2.6'` (`0.055"/px` L3 Skycell `052m38x64y60`) cutouts of NGC 1316 in `F062`
($R$), `F158` ($H$), and `F213` ($K_s$); wispy optical dust lanes become nearly transparent in
`F158`/`F213`. **Bottom left**: azimuthal surface-brightness profiles ($\mu_{\mathrm{AB}}$ vs.
$R^{1/4}$). **Bottom right**: cross-matched L4 Parquet (`F062` + `F158`, $R \le 3.5'$, `N = 591`)
compact-source diagnostic showing GC/star candidates near the `0.18"` stellar locus. Script:
`scripts/demo_ngc1316_lsb_gc_grism.py`.
```

### Measured L3 Skycell Surface-Brightness Benchmarks (`records/stage2_ngc1316_demo.csv`)

| Band | L3 pixel scale (`"/px`) | Outer-corner $\sigma_{\mathrm{sky}}$ ($\mathrm{MJy\,sr^{-1}}$) | $1\sigma$/px ($\mathrm{mag\,arcsec^{-2}}$) | $\mu(10'')$ (AB) | $\mu(60'')$ (AB) | $\mu(100'')$ (AB) |
| --- | --- | --- | --- | --- | --- | --- |
| `F062` | `0.05498` | `0.05754` | `23.57` | `17.67` | `20.58` | `21.58` |
| `F146` | `0.05498` | `0.14034` | `22.60` | `16.58` | `19.60` | `20.63` |
| `F158` | `0.05498` | `0.16740` | `22.41` | `16.39` | `19.42` | `20.44` |
| `F213` | `0.05498` | `0.14099` | `22.60` | `16.53` | `19.59` | `20.62` |

:::{important}
**Practical LSB lesson from NGC 1316**: Because live L3 Skycells are sampled at **`0.055"/px`**,
each `5000 × 5000` tile spans only **`4.58' × 4.58'`**. NGC 1316's extended halo fills the entire
skycell ($\mu_{F158} \approx 20.4$ AB mag/arcsec² even at $R = 100''$!). True LSB halo and shell
modeling of large nearby galaxies therefore requires **stitching adjacent skycells** (e.g.,
`052m38x64y60` + `x64y61` + `x63y60`) or rebuilding a wide mosaic directly from L2 `_cal.asdf`
exposures with an off-galaxy sky anchor.
:::

### Science-Ready Cutout Bundle Verification (`make_roman_cutout_bundle.py`)

Running `scripts/make_roman_cutout_bundle.py` on `NGC 1316` L3 `F158` (`800 × 800` px,
`--with-stpsf`, `--parquet`) completed in **`17.13 s`**, producing native `cutout.asdf`
(`lite=False`), `float32`-cast `cutout_science.fits` (`data`, `err`, `weight`, `var_poisson`,
`var_rnoise`, 2-plane `context`), `empirical_psf.fits` (`25` isolated stars, `201.3 mas` L3 FWHM),
`stpsf_model.fits` (`144.4 mas`), and `catalog_cutout.csv` (`239` matched Parquet sources).

---

## 2. `isoster 1.7.0` Single- vs. Multi-Band Modeling & 2-D Residual QA

Because NGC 1316's nucleus sits near the corner of `052m38x64y60` (`(435.8, 4582.6)`), we stitched
all four adjacent `052m38` corner skycells (`x64y60`, `x63y60`, `x64y61`, `x63y61`) across `F062`,
`F146`, `F158`, and `F213`. Because Roman skycells within the same projection region share a single
tangent plane (`4800.00000`-px integer stride, `0.0000 mas` inter-band WCS difference), this builds
a centered **`3600 × 3600` (`3.30' × 3.30'`, `0.05498"/px`)** multi-band mosaic with **zero
resampling** and **no sky subtraction** (`scripts/demo_ngc1316_isoster_and_gcs.py`).

We benchmarked **`isoster 1.7.0`** (`numba 0.68.1`, `64` isophotes from `0.22"` to `90.3"`,
`astep = 0.10`, `use_eccentric_anomaly = True`, `harmonic_orders = [3, 4]`, `integrator = "mean"`,
`sclip = 3.0`, `nclip = 2`, `lsb_auto_lock = True`, `loose_validity = True`, `0.50%` compact-source
mask) in three modes (steady-state timings after Numba JIT warm-up):

| `isoster 1.7.0` mode (`3600 × 3600` px) | Band | Fit time (`s`) | 2-D model (`s`) | Inner MAD (`2"–15"`) | Mid MAD (`15"–45"`) | Outer MAD (`45"–90"`) |
| --- | --- | --- | --- | --- | --- | --- |
| Single-band free (`fit_image`) | `F062` | `2.290` | `9.987` | `4.84%` | `2.62%` | `2.48%` |
| Single-band free (`fit_image`) | `F146` | `2.311` | `9.002` | `2.35%` | `3.18%` | `5.07%` |
| Single-band free (`fit_image`) | `F158` | `2.064` | `9.119` | `2.01%` | `3.37%` | `5.47%` |
| Single-band free (`fit_image`) | `F213` | `2.061` | `9.108` | `1.68%` | `2.89%` | `3.95%` |
| Simultaneous 4-band joint (`fit_image_multiband`) | `F062` | `2.787` *(all 4)* | `9.423` | `4.72%` | `2.51%` | `2.49%` |
| Simultaneous 4-band joint (`fit_image_multiband`) | `F146` | `2.787` *(all 4)* | `9.214` | `3.00%` | `3.32%` | `5.09%` |
| Simultaneous 4-band joint (`fit_image_multiband`) | `F158` | `2.787` *(all 4)* | `9.298` | `2.82%` | `3.53%` | `5.49%` |
| Simultaneous 4-band joint (`fit_image_multiband`) | `F213` | `2.787` *(all 4)* | `9.257` | `2.65%` | `3.11%` | `3.98%` |
| **3-band NIR joint + forced `F062`** *(best)* | `F062` *(forced)* | `0.645` | `9.220` | `4.87%` | `2.64%` | `2.53%` |
| **3-band NIR joint + forced `F062`** *(best)* | `F146` | `5.772` *(3 NIR)* | `9.096` | `2.32%` | `3.17%` | `5.07%` |
| **3-band NIR joint + forced `F062`** *(best)* | `F158` | `5.772` *(3 NIR)* | `9.909` | `2.01%` | `3.37%` | `5.47%` |
| **3-band NIR joint + forced `F062`** *(best)* | `F213` | `5.772` *(3 NIR)* | `9.068` | `1.72%` | `2.90%` | `3.95%` |

```{figure} ../../figures/stage2/demo_ngc1316_isoster_multiband.png
:name: fig_demo_ngc1316_isoster_multiband
:alt: Six-panel isoster 1.7.0 multi-band modeling figure of NGC 1316 showing F062, F158, and F213 2D residual maps, raw multi-band surface-brightness profiles, ellipticity stability comparing single-band F062 against 4-band and 3-band NIR joint fits, and fractional residual accuracy across radius.

**Top**: `3.3' × 3.3'` 2-D harmonic residual maps (`image - model`) from the dust-free 3-band NIR
joint `isoster 1.7.0` fit + forced `F062`, revealing NGC 1316's optical dust spiderweb in `F062`
and clean stellar-light subtraction exposing hundreds of compact GCs in `F158` and `F213`. **Bottom
left**: Multi-band $\mu_{\mathrm{AB}}$ vs. $R^{1/4}$ profiles (no sky subtraction). **Bottom
middle**: Ellipticity stability showing optical dust pulling single-band `F062` (`R = 0.5"–2"`)
while the 3-band NIR joint geometry stays smooth. **Bottom right**: Radial fractional residual MAD
showing 3-band NIR joint matching `1.7–2.2%` inner accuracy. Script:
`scripts/demo_ngc1316_isoster_and_gcs.py`.
```

---

## 3. Residual-Map GC Extraction & Gaia-Tied VizieR Cross-Match

On the best (`3-band NIR joint + forced F062`) residual maps, we removed residual tidal ripples with
a `64 × 64` px (`3.5"`) `Background2D` mesh, ran `DAOStarFinder` (`threshold = 4.0`, `fwhm = 3.6`
px) on the `F158` S/N map (`860` compact detections), and measured both matched aperture-corrected
(`r = 3.0` px) and empirical-ePSF (`40` isolated residual stars) AB magnitudes across all 4 bands
(bright-star `ePSF` vs. `apcor` agreement: `+0.022 ± 0.050 mag`).

Cross-matching against four published VizieR catalogs revealed substantial **pre-Gaia bulk
astrometric offsets** relative to Gaia-aligned Roman WFI (up to **`1.27"`** for pre-Gaia HST
ACSFCS!), which collapsed to **`12.4–19.6 mas`** once tied (`records/stage2_ngc1316_residual_gc_xmatch.csv`):

| Published catalog (VizieR) | Bulk shift $(\Delta\alpha\cos\delta, \Delta\delta)$ | In fitted ellipse | Matched (post-tie) | Med. sep (`mas`) | `x64y60` quad: Residual vs. L4 cat. |
| --- | --- | --- | --- | --- | --- |
| **ACSFCS** — Jordán et al. 2015 (`J/ApJS/221/13`) | `(+0.221", +1.255")` | `508` (`365` $p_{\mathrm{GC}} \ge 0.5$) | `323` (`63.6%`; `72.3%` $p_{\mathrm{GC}} \ge 0.5$) | `12.4` | **`67.3%`** vs. `48.1%` (**`73.0%`** vs. `51.0%` high-$p_{\mathrm{GC}}$) |
| **Goudfrooij 2012** (`J/ApJ/750/140`) | `(-0.291", -0.179")` | `257` | `165` (`64.2%`; `74.0%` $R < 45''$) | `19.6` | **`66.9%`** vs. `52.5%` |
| **Sesto et al. 2016** (`J/MNRAS/461/4260`) | `(+0.195", -0.242")` | `185` | `142` (`76.8%`; `100%` $R < 45''$) | `93.0` | **`78.3%`** vs. `69.8%` |
| **Richtler et al. 2012** (`J/A+A/543/A131`) | `(+0.397", 0.000")` | `23` | `20` (`87.0%`) | `57.8` | `100.0%` vs. `100.0%` |

```{figure} ../../figures/stage2/demo_ngc1316_residual_gcs_vs_hst.png
:name: fig_demo_ngc1316_residual_gcs_vs_hst
:alt: Three-panel NGC 1316 residual-map GC cross-match figure showing HST ACSFCS GCs and red NIR-only candidates overlaid on the F062 dust residual, the F158 versus F062-F158 GC color-magnitude diagram, and the tight 6-magnitude photometric correlation between HST z850 and Roman residual F158 ePSF magnitudes.

**Left**: Central `1.8' × 1.8'` `F062` residual highlighting `180` matched HST ACSFCS GCs (blue) and
`10` red NIR-only compact candidates (orange diamonds) near NGC 1316's dust lanes. **Middle**:
Residual-map `F158` vs. `F062 - F158` CMD showing the tight HST GC sequence (`F062 - F158 ~
0.5–1.5`) cleanly separated from `19` red NIR-only compact candidates (`F062 - F158 >= 1.8`).
**Right**: `264` matched high-probability HST ACSFCS GCs showing a tight 6-magnitude correlation
between HST $z_{850}$ and Roman `F158` ePSF magnitudes ($\langle z_{850} - F158 \rangle = +0.24
\pm 0.27$, colored by HST $g_{475} - z_{850}$). Script: `scripts/demo_ngc1316_isoster_and_gcs.py`.
```

:::{tip}
**Registered Fast-Turnaround Science Idea**: Residual-map NIR extraction boosts high-probability
HST GC recovery by **`+22` percentage points** over `romancal`'s L4 `SourceCatalog` (`73.0%` vs.
`51.0%` on `x64y60`) and surfaces **`19` bright, compact red NIR-only candidates** (`F158 <= 23.0`,
`S/N >= 10`, absent from HST optical catalogs) within $R \le 85''$. A focused follow-up combining
Roman `F062/F146/F158/F213` with existing HST catalogs (and eventually full-field multi-skycell
mosaics) can cleanly separate **dust-obscured inner GCs** from red background galaxies/AGNs and map
NGC 1316's merger-formed cluster system far outside HST's `3.4'` field.
:::

---

## 4. Abell 3128: Matched Direct `F158` vs. Slitless `G150` Grism (L2)

Because commissioning spectroscopic observations currently provide **L1 and L2 products only**
(verified live in MAST: `148` `WFI_SPECTRAL` `GRISM` datasets in PID `1061`, `productLevel =
"1, 2"`), we inspected a matched pair of `WFI10` L2 `_cal.asdf` exposures on **Abell 3128**
(`r0106101001001006001_0001_wfi10_f158_cal.asdf`, `192.9 s`, vs.
`r0106101001001001001_0001_wfi10_grism_cal.asdf`, `190.2 s`):

```{figure} ../../figures/stage2/demo_abell3128_g150_grism.png
:name: fig_demo_abell3128_g150_grism
:alt: Side-by-side WFI10 L2 F158 direct image and matched G150 slitless grism image of Abell 3128 showing 2.9x brighter slitless background, overlapping vertical dispersed traces, and a 1D vertical trace profile.

Matched `55" × 55"` (`500 × 500` px at `0.11"/px`) crop on `WFI10` in Abell 3128 comparing direct
`F158` (**left**, sky `0.30 DN/s`) against slitless `G150` grism (**middle**, sky `0.86 DN/s`,
**`2.9×` higher background**; full-SCA median `0.703` vs. `0.269 DN/s` = `2.6×`), with a 1D
dispersed continuum slice along the vertical dispersion axis (**right**). Script:
`scripts/demo_ngc1316_lsb_gc_grism.py`.
```

Notice directly in the middle panel how bright cluster galaxies produce extended vertical
dispersed bands (`~1.00–1.93 μm`) that overlap neighboring faint galaxies, while a bright star
creates a sharp zeroth-order image plus faint scattered-light wings — visually confirming why
multi-roll `PA_V3` observations and $\ge 2$-band direct-image decontamination are essential for
slitless grism science.
