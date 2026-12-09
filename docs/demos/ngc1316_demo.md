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

## 2. Abell 3128: Matched Direct `F158` vs. Slitless `G150` Grism (L2)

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
