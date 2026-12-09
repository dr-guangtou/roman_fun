# Roman vs. Euclid & multi-wavelength synergy

How does **Roman WFI** compare quantitatively with **Euclid (VIS + NISP)** — and complement
**Subaru/HSC**, **Rubin/LSST**, **HST**, and **JWST** — for extragalactic LSB structure, compact
stellar systems, resolved CMDs, and semi-resolved SBF / pixel-CMD science?

:::{note}
**Source grounding**: Roman WFI values are taken from RDox (`2026-12-09`) and Chun-Hao To's L1
commissioning footprint (`2026-12-09`). Euclid DR1-Foundation (`2026-11-12`) values are taken from
our verified `euclid_fun` knowledge base (Aussel+26, McCracken+26, Polenta+26, Kuemmel+26,
Explanatory Supplement 15.2.2). Machine-readable summary saved in `records/roman_vs_euclid.csv`.
:::

## 1. Side-by-Side: Roman WFI vs. Euclid (VIS + NISP)

| Property | Roman WFI | Euclid (VIS + NISP) | Practical implication |
| --- | --- | --- | --- |
| **Primary mirror** | `2.4 m` (`4.5 m²`) | `1.2 m` | Roman collects $\sim 4\times$ the photon area and delivers $\sim 2\times$ sharper diffraction limit at matched wavelength |
| **Instantaneous FoV** | `0.281 deg²` effective (`0.320` total) | `~0.53 deg²` | Euclid maps sky faster per pointing ($\sim 1.9\times$ FoV) |
| **Detectors** | `18 × H4RG-10` HgCdTe (`4088²` active, `0.48–2.30 μm`) | `36` VIS CCDs (`I_E`) + `16 × H2RG` NISP (`Y_E, J_E, H_E`) | Roman has H4RG IPC/persistence/BFE/CRNL in **all** bands (including optical `F062`/`F087`); Euclid `VIS` has white CCD photon noise (no IPC/persistence) |
| **Native pixel scale** | `0.11"/px` (all bands) | `0.10"/px` (`VIS`), `0.30"/px` (`NISP`) | Roman samples the NIR **$2.7\times$ finer** than Euclid NISP |
| **PSF FWHM** | `0.058"` (`F062`) to `0.169"` (`F213`) nominal | `0.16–0.21"` (`VIS` MER), `0.45–0.56"` (`NISP`) | Roman's NIR PSF is **$3\text{--}4\times$ sharper** than Euclid NISP — transformative for GCs, UCDs, crowded CMDs, and NIR SBF |
| **Imaging filters** | 7 broadband (`F062, F087, F106, F129, F158, F184, F213`) + wide `F146` | 1 broad optical (`I_E`) + 3 NIR (`Y_E, J_E, H_E`) + external ground `ugriz` | Roman delivers native space-based $R, z, Y, J, H, H/K, K_s$ SEDs without ground-seeing matching |
| **Nominal wide depth ($5\sigma$ pt.)** | HLWAS Medium: `26.4–26.5` AB (`YJH`); Deep: `27.5–28.3` AB; 1 hr: `27.5–28.0` AB | EWS single visit: `~25.7` (`I_E`), `~24.2–24.3` (`Y_E, J_E, H_E`) AB | Roman HLWAS Medium goes **$\sim 2.1\text{--}2.2\,\mathrm{mag}$ deeper in the NIR** than Euclid Wide |
| **Survey area & current release** | Nominal HLWAS `~4,500 deg²`; Commissioning L1 **`258.2 deg²`** (`2026-12-09`) | Nominal EWS `~14,000 deg²`; DR1-Foundation **`~1,900 deg²` EWS + `77 deg²` Deep** (`2026-11-12`) | Euclid gives $\sim 3\times$ wider statistical sky volume; **`22.51 deg²` of Roman commissioning already overlaps Euclid DR1** |
| **Slitless spectroscopy** | `G150` (`1.00–1.93 μm`, $R \sim 460\text{--}890$) + `P127` (`0.75–1.80 μm`, $R \sim 80\text{--}180$) | `RGS` (`1.206–1.892 μm`, $R > 480$) + Deep-field `BGS` (`0.926–1.366 μm`) | Comparable NIR grism resolution; Roman `G150` covers `1.00–1.93 μm` in one element and adds deep continuum `P127` |
| **Data format & archive** | **ASDF** (`gwcs`) + **Parquet**; MAST `MastMissions` + AWS S3 (`s3://stpubdata/roman/`) + `ASDFCutout` | **FITS**; ESA Euclid Archive TAP / DataLink / Datalabs | Roman cloud S3 + `ASDFCutout` avoids full-tile downloads; requires `roman_datamodels`/`asdf`/`pyarrow` |
| **Early-mission water ice** | Thin focal-plane ice (`10–15%` in `F062`/`F087`); major dryout Nov 20–Dec 1, 2026 | VIS "ice age" (Mar–Jun 2024 decontaminations) and BGS `5–15%` ice drift | Both L2 wide-field space telescopes required early thermal dryouts and time-dependent zero-point tracking |

---

## 2. Complementary Strengths for Our Science Lens

### LSB Galaxies & Stellar Halos
- **Shared lesson from Euclid DR1 (`euclid_fun/kb/10_low_surface_brightness.md`)**: In Euclid DR1,
  standard MER mosaics apply both per-exposure NoiseChisel subtraction and a `25.6"` / `76.8"`
  tile mesh (`BGMOD`) that removes diffuse halos larger than $\sim 1'$, forcing LSB work back to
  single calibrated frames. Roman's `romancal` L3 `SkyMatch` is less destructive than a small-mesh
  background filter, yet extended galaxies filling a `7.5'` SCA (plus commissioning's single-zone
  L-flat and `ref_pix` horizontal banding) still require L2 sky auditing.
- **Cross-telescope systematics check**: Where Roman overlaps Euclid DR1 (`22.51 deg²` already in
  commissioning, expanding massively in HLWAS and HLTDS `EDFS`), independent optical/NIR LSB
  profiles across two different telescopes, focal-plane geometries, and detector technologies
  (Euclid VIS CCD vs. Roman H4RG-10) decisively separate real stellar halos/ICL from scattered
  light, persistence, and horizontal banding!

### Compact Stellar Systems, Resolved CMDs & SBF / Pixel-CMDs
- **NIR resolution & crowding**: Euclid NISP's `0.30"/px` (`~0.5"` FWHM) limits crowded-field CMD
  photometry and NIR SBF to very nearby or uncrowded regions, whereas Roman WFI's `0.11"/px`
  (`0.087"–0.146"` FWHM in `F106`–`F184`) resolves RGB/AGB stars and GCs at $3\text{--}4\times$
  higher linear resolution and $\sim 2\,\mathrm{mag}$ deeper flux limits.
- **Multi-wavelength synergy with Rubin/LSST & Subaru/HSC**: Roman lacks $u, g$ (and narrow $r, i$)
  optical bands (`F062` is a broad $R$ filter spanning `0.48–0.76 μm`). Pairing **Rubin DP2/LSST**
  (`30.60 deg²` already overlapping Roman commissioning, e.g., the 313,208-source `SLIMFARMER`
  catalog in EDFS, arXiv:2607.09849) or **Subaru/HSC** (`g, r, i, z, y`) with Roman's sharp NIR
  (`F106, F129, F158, F184`) breaks dust–age–metallicity degeneracies for pixel-CMDs, SBF color
  calibrations, and GC/UCD selection.
- **Synergy with HST & JWST**: Roman delivers HST-like angular resolution at $100\text{--}200\times$
  the field of view, bridging wide-field discovery (Rubin/HSC/Euclid) and targeted deep/mid-IR
  follow-up (JWST/NIRCam & MIRI).

## Sources

- RDox `WFI Quick Reference`, `WFI Optical Elements`, `High-Latitude Wide-Area Survey`, and `Commissioning Data Considerations` (retrieved `2026-12-09`)
- `records/commissioning_l1_summary.csv` (from Chun-Hao To L1 footprint snapshot, `2026-12-09`)
- `euclid_fun` verified DR1-Foundation knowledge base (`01_dr1_overview.md`, `05_psf.md`, `08_spectroscopy.md`, `10_low_surface_brightness.md`, `2026-11-12`)
- `records/roman_vs_euclid.csv`
