# Test 2: Wide-Field (`16'`) NGC 1316 LSB Sky-Anchoring & Euclid DR1 Cross-Check

Hands-on **wide-field low-surface-brightness (LSB) sky-anchoring audit** on **NGC 1316 (Fornax A)**
comparing a `4 × 4` Roman commissioning Level-3 `F158` skycell mosaic (`16.13' × 16.13'`), **six
un-SkyMatched raw Level-2 SCAs** extending out to $R = 24.7'$ (`~144 kpc`), and **three Euclid DR1
Wide MER tiles** (`NIR_H` and `VIS`, both `BGSUB` and `BGSUB + BGMOD`) reprojected onto the exact
same tangent plane. All figures and tables were generated reproducibly by
`scripts/test2_ngc1316_lsb_and_euclid.py`.

---

## 1. Wide `4 × 4` Roman L3 Mosaic & Seam Audit

Streaming all **16 adjacent `052m38` `F158` skycells** (`x62..x65, y59..y62`, each `5000 × 5000`
pixels at `0.05498"/px` with exact `4800.00000`-pixel stride) into a `10 × 10` block-averaged
(`0.5498"/px`) `1760 × 1760` mosaic spans **`16.13' × 16.13'`** (`94 × 94 kpc` at $D = 20.0$ Mpc)
with **`100.00%`** valid coverage:

- **Skycell-to-skycell seam stability**: Across all `24` adjacent `200`-pixel (`11"`) skycell
  overlap strips, the median absolute seam step is **`0.00312 MJy/sr`**
  (`26.74 AB mag/arcsec²` equivalent) and the worst seam step is **`0.01954 MJy/sr`** (located in
  the extreme SW corner skycell `x65y59`, visibly lighter in the bottom-left corner of
  {numref}`fig_test2_wide_lsb_gallery`, where commissioning dither coverage drops).
- **Wide-field `isoster 1.7.0` shell extraction**: Fitting `isoster 1.7.0` on the `1760 × 1760`
  mosaic (`astep = 0.08`, harmonics `3, 4`, `lsb_auto_lock=True`, companion NGC 1317 masked at
  `105"` radius) out to $R = 456''$ (`7.6'`, `79` isophotes) completes in **`0.847 s`** fit +
  **`2.115 s`** model, cleanly revealing NGC 1316's concentric merger shells and tidal loops
  (`L1`, `L2`, `L3`) in Panel 2 of {numref}`fig_test2_wide_lsb_gallery`.

```{figure} ../../figures/stage2/test2_ngc1316_wide_lsb_roman_vs_euclid.png
:name: fig_test2_wide_lsb_gallery
:alt: Four-panel 16 by 16 arcmin wide LSB comparison of NGC 1316 showing Roman F158 4x4 mosaic, Roman isoster shell residual map, Euclid DR1 H_E BGSUB plus BGMOD, and Euclid DR1 VIS I_E BGSUB plus BGMOD with 3 arcmin scale bars.

Matched **`16.13' × 16.13'`** (`94 × 94 kpc`) LSB gallery centered on NGC 1316 (with companion
NGC 1317 at top, $3' = 17.5\,\mathrm{kpc}$ scale bars). **Panel 1**: Roman L3 `F158` `4 × 4`
mosaic (`romancal 1.2.0` `SkyMatch`) preserves NGC 1316's entire extended halo smoothly, with only
a faint dither-edge corner step in the extreme SW (`x65y59`). **Panel 2**: Wide `isoster 1.7.0`
residual revealing concentric merger shells and outer loops. **Panel 3**: Euclid DR1 Wide $H_E$
(`BGSUB+BGMOD`, `99.9%` coverage) exposes diagonal NISP detector-gap/dither-step strips, two curved
core-mask arcs, and truncated outer-halo light. **Panel 4**: Euclid DR1 Wide $I_E$ (`VIS`,
`BGSUB+BGMOD`, `100.0%` coverage) restores optical halo flux removed by MER `BGSUB`, simultaneously
exposing rectangular per-CCD/quadrant upstream background seams across the bright halo. Script:
`scripts/test2_ngc1316_lsb_and_euclid.py`.
```

---

## 2. Does `romancal 1.2.0` `SkyMatch` Oversubtract Giant Galaxies?

To test whether `romancal 1.2.0` `SkyMatch` erodes NGC 1316's extended halo, we compared the L3
`4 × 4` mosaic directly against **five simultaneous un-SkyMatched Level-2 SCAs** from exposure
`0017` (`WFI02`, `WFI03`, `WFI06`, `WFI11`, `WFI04`) plus an outer reference frame (`0001 WFI18`),
converting raw `DN/s` directly to `MJy/sr` via `dm.meta.photometry.conversion_megajanskys` with
zero background subtraction (`records/test2_ngc1316_lsb_sky_audit.csv`):

| Product / SCA | `conversion` (`MJy/sr` per `DN/s`) | Radial span $R$ (`arcmin`) | Far-sky ($R > 7.5'$) median (`MJy/sr`) | Far-sky `p90–p10` (`MJy/sr`) | Overlap `med(L3 − L2)` (`MJy/sr`) |
| --- | --- | --- | --- | --- | --- |
| `WFI02_0017` (raw L2, centered) | `0.56593` | `0.08'–6.81'` | — *(inside halo)* | — | `-0.00442` |
| `WFI03_0017` (raw L2) | `0.58649` | `3.00'–10.70'` | `0.22847` | `0.01943` | `-0.00582` |
| `WFI06_0017` (raw L2) | `0.51235` | `3.75'–13.02'` | `0.22289` | `0.03678` | `-0.00058` |
| `WFI11_0017` (raw L2) | `0.57583` | `5.86'–13.80'` | `0.21842` | `0.06600` | `-0.00163` |
| `WFI04_0017` (raw L2) | `0.55221` | `9.05'–18.60'` | `0.22104` | `0.03818` | — *(outside `4 × 4`)* |
| `WFI18_0001` (raw L2, far sky) | `0.46979` | `16.07'–24.71'` | `0.22226` | `0.01779` | — *(outside `4 × 4`)* |
| **Roman L3 `4 × 4` (`SkyMatch`)** | `1.00000` | `0.00'–8.07'` | **`0.21698`** *(SE `x62y59`)* | `0.01954` *(max seam)* | **`-0.00498`** *(vs. `0017` L2 med)* |

Key findings from the multi-SCA audit (Panel 2 of {numref}`fig_test2_lsb_profiles_and_sky_audit`):

1. **Prompt `romancal 1.2.0` `SkyMatch` preserves NGC 1316's extended halo**: Across all four
   overlapping `0017` SCAs ($R = 2'\text{–}7.5'$), `med(L3 − L2)` ranges from **`-0.00058`** to
   **`-0.00582 MJy/sr`** (`< 2.5%` of sky). The L3 `4 × 4` and raw 5-SCA L2 surface-brightness
   profiles agree within **`0.05 mag`** all the way out to $R = 426''$ (`7.1'`, `24.10` vs.
   `24.15 AB mag/arcsec²`).
2. **True blank sky is not reached until $R \approx 10'\text{–}11'$ (`~60 kpc`)**: Because
   NGC 1316's outer merger loops still contribute `~0.02 MJy/sr` at $R = 7'\text{–}8.5'$, estimating
   the sky pedestal inside a `16' × 16'` mosaic annulus (`430"–520"`) overestimates sky by
   `+0.019 MJy/sr` (`0.2410` vs. true blank-sky `0.2170–0.2220 MJy/sr`). Beyond $R = 11'$, all
   outer L2 SCAs converge onto a flat sky floor with median **`0.2220 MJy/sr`**.
3. **Commissioning single-zone L-flat SCA-to-SCA scatter**: Across the four simultaneous `0017`
   outer SCAs (`WFI03, WFI06, WFI11, WFI04`), the peak-to-valley sky spread is **`0.01005 MJy/sr`**
   (`~4.5%` of sky), corresponding to a surface brightness of **`25.47 AB mag/arcsec²`**.

---

## 3. Roman `F158` vs. Euclid DR1 Wide (`H_E` & `I_E`) & `10" × 10"` LSB Depths

Reprojecting three Euclid DR1 Wide MER tiles (`102032639`, `102033215`, `102033216`; ESA Range-GET
cutouts, `99.9%` coverage in `NIR_H` and `100.0%` in `VIS`) onto the exact same tangent plane
yields a direct head-to-head LSB benchmark (`records/test2_ngc1316_wide_profiles.csv`,
`records/test2_ngc1316_lsb_sky_audit.csv`):

| Dataset / Band | Effective exposure | Empirical $3\sigma$ `10" × 10"` depth (`AB`) | Naive white-noise extrap. (`AB`) | Systematic gap (`mag`) | Outer-halo $R = 426''$ (`7.1'`) $\mu_{\mathrm{AB}}$ |
| --- | --- | --- | --- | --- | --- |
| **Roman L3 `F158` (SE `x62y59`)** | `5001 s` | **`25.66`** | `30.34` | **`4.68`** | **`24.10`** *(matches raw L2 `24.15`)* |
| **Roman L2 `F158` (`WFI18_0001`)** | `360 s` | **`25.29`** | `28.70` | **`3.41`** | `24.15` *(5-SCA `0017` stack)* |
| **Euclid DR1 Wide `H_E` (`BGSUB+BGMOD`)** | `~500 s` | **`24.77`** | `26.17` | `1.40` | `25.83` *(`25.53` in raw `BGSUB`)* |
| **Euclid DR1 Wide `I_E` (`BGSUB+BGMOD`)** | `~1800 s` | **`26.31`** | `28.08` | `1.77` | `27.36` *(`28.24` in raw `BGSUB`)* |

```{figure} ../../figures/stage2/test2_ngc1316_lsb_profiles_and_sky_audit.png
:name: fig_test2_lsb_profiles_and_sky_audit
:alt: Three-panel quantitative LSB benchmark showing matched Roman vs Euclid elliptical surface brightness profiles to 460 arcsec, raw multi-SCA L2 vs L3 SkyMatch intensity to 17.5 arcmin, and empirical versus naive 10 by 10 arcsec 3-sigma LSB depths.

**Left**: Matched elliptical surface-brightness profiles of NGC 1316 from $R = 4''$ to $460''$
(`7.7'`). Roman L3 `F158` and raw 5-SCA L2 `F158` agree to `0.05 mag` out to `426"`, and match
Euclid DR1 $H_E$ to **`+0.009 AB mag`** across `30"–150"`, before Euclid $H_E$ drops `1.44–1.73 mag`
fainter beyond `220"` due to upstream NISP background subtraction. In Euclid `VIS` ($I_E$), adding
`BGMOD` restores **`+2.04 mag`** at `231"` (`26.47 → 24.43 AB`). **Middle**: Raw un-SkyMatched
multi-SCA L2 (`0017` + `WFI18`) out to `17.5'` vs. L3 `4 × 4` (black curve), confirming blank sky
is reached only at $R \ge 10'\text{–}11'$ (`0.217–0.222 MJy/sr`). **Right**: Empirical vs. naive
white-noise $3\sigma$ `10" × 10"` LSB depths across Roman L3 (`5001 s`), Roman L2 (`360 s`),
Euclid $H_E$, and Euclid $I_E$. Script: `scripts/test2_ngc1316_lsb_and_euclid.py`.
```

### Four Practical Takeaways for Roman & Euclid LSB Science

1. **Photometric zero-point agreement (`0.009 mag`)**: Across NGC 1316's intermediate halo
   (`30"–150"`), Roman commissioning `F158` and Euclid DR1 `NIR_H` agree to **`+0.009 AB mag`**
   (`0.8%`), validating Roman's commissioning `conversion_megajanskys` calibration independently
   against ESA's Euclid DR1 photometric scale.
2. **Commissioning single-zone L-flats currently cap Roman's `10" × 10"` LSB depth at
   `~25.3–25.7 AB`**: Comparing the `5001 s` L3 SE skycell (`25.66 AB` empirical vs. `30.34 AB`
   naive white-noise) against a single `360 s` L2 frame (`25.29 AB` empirical vs. `28.70 AB`
   naive) proves that **`14×` more integration time currently gains only `0.37 mag`** on `10"`
   scales. *Synthesis*: Once Science Operations delivers full multi-zone flats and `SUPERBACK`
   sky-flats, removing this `~0.003–0.004 MJy/sr` (`~1.5–2%` of sky) large-scale flat-field floor
   will unlock **`~3–4 mag`** of Roman's latent LSB sensitivity.
3. **Why Euclid DR1 `NIR_H` and `VIS` behave differently on giant galaxies**:
   - In **Euclid `VIS` (`I_E`)**, MER `BGSUB` aggressively oversubtracts NGC 1316's halo (`26.47`
     vs. `24.43 AB` at $R = 231''$, a **`2.04 mag`** loss). Adding `BGSUB + BGMOD` restores those
     `2.04 mag`, but reveals rectangular upstream per-CCD/quadrant background seams across the halo
     ({numref}`fig_test2_wide_lsb_gallery`, Panel 4).
   - In **Euclid `NIR_H` (`H_E`)**, the upstream NISP (`NIR`) calibration pipeline already performs
     spatial background subtraction prior to MER coaddition; MER `BGMOD` is therefore a small
     zero-centered residual (`-0.21` to `+0.20 ADU` across the three tiles — **never mask Euclid
     pixels with `BGMOD > 0`!**). Consequently, **even `BGSUB + BGMOD` in Euclid `H_E` has lost
     `1.44–1.73 mag` of NGC 1316's outer halo by $R = 7'$**, and diagonal NISP detector-gap dither
     steps limit its outer `10" × 10"` empirical depth to `24.77 AB`.
   - :::{note}
     **Specialized Euclid LSB pipelines**: The removal of extended LSB features by the default
     Euclid reduction is a known pipeline effect. Within the Euclid Consortium, Nina Hatch's group
     is developing a dedicated LSB-preserving Euclid data reduction and analysis pipeline to recover
     intracluster light and faint galaxy halos without default MER/NISP oversubtraction. Our
     comparison here strictly benchmarks the **public default Euclid DR1 MER products** as
     delivered by ESA.
     :::
4. **Recommended Roman commissioning LSB recipe**: Stitch a `≥ 15'–20'` multi-skycell mosaic (or
   pair with an outer L2 SCA at $R > 10'$ for giant nearby galaxies), anchor the scalar sky
   pedestal strictly on off-galaxy sky beyond `10'`, and wait for multi-zone L-flats / custom
   super-sky flats before pushing quantitative surface photometry fainter than
   **`~25.5 AB mag/arcsec²`** during commissioning.
