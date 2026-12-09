# Surveys & commissioning

What baseline surveys is Roman designed to carry out, and what WFI observations have **actually
been taken and released** during commissioning through December 2026?

:::{important}
**Two distinct regimes**: Section 1 documents **Nominal Phase-E** survey designs (planned to begin
science operations on **January 1, 2027**). Section 2 documents **actual commissioning reality as
of 2026-12-09**, verified directly from STScI's December 8, 2026 Commissioning Datasets release
and Chun-Hao To's live Level-1 footprint snapshot (`2026-12-09T05:28:31Z`).
:::

## 1. Nominal Phase-E Surveys (Planned Science Operations)

Roman's primary 5-year mission allocates the bulk of observing time to **Core Community Surveys**
defined by the ROTAC (2025) report, complemented by **General Astrophysics Surveys (GAS)** and
Calibration Touchstone Fields:

### High-Latitude Wide-Area Survey (HLWAS, APT 1400)

Maps **$\sim 4,500\,\mathrm{deg}^2$** ($\sim 12\%$ of the sky) across four nested tiers (RDox
`High-Latitude Wide-Area Survey`, retrieved `2026-12-09`):

| Tier | Area ($\mathrm{deg}^2$) | Optical elements | Dithers $\times$ passes | Nominal $5\sigma$ point-source depth / line limit |
| --- | --- | --- | --- | --- |
| Wide | `2,199` | `F158` | `3 × 2` (`107 s`/dither) | `26.2` AB mag |
| Medium | `2,283` | `F106, F129, F158` + `G150` | `3 × 2` (`107 s` img); `2 × 4` (`190 s` grism) | `26.5 / 26.4 / 26.4` AB mag; grism `1.5 × 10⁻¹⁶ erg cm⁻² s⁻¹` |
| Deep | `19.2` | `F087, F106, F129, F146, F158, F184, F213` + `G150` | `3 × 5` (`294 s`, `6` passes in `F146`); `2 × 36` (`190 s` grism) | `27.7 / 27.7 / 27.6 / 28.3 / 27.5 / 27.0 / 25.9` AB mag; grism `6.2 × 10⁻¹⁷ erg cm⁻² s⁻¹` |
| Ultra-Deep | `5` | `F106, F129, F158` | `3 × 10` (`294 s`/dither) | `28.2 / 28.2 / 28.1` AB mag |

### Other Core & General Astrophysics Surveys (First Two Years: 2027–2028)

- **High-Latitude Time-Domain Survey (HLTDS, APT 1410)**: 5-day/10-day cadence SN Ia survey across
  **ELAIS-N1** (North) and **Euclid Deep Field South** (`EDFS_a` and `EDFS_b`, South), with Wide
  (`F062, F087, F106, F129, F158`) and Deep (`F087, F106, F129, F158, F184`) imaging tiers plus
  South `P127` prism spectroscopy (`5.5 deg²` Wide, `0.8 deg²` Deep per epoch). Pilot epochs begin
  Jan–Aug 2027; core 5-day cadence starts June 2028.
- **Galactic Bulge Time-Domain Survey (GBTDS, APT 1420)**: 6 high-cadence seasons (`F146` every
  `12.1 min`, `F087` and `F213` every `6 hr`, `66 s` exposures with `IM_66_6_V2`), first three
  high-cadence seasons scheduled Feb–Apr 2027, Aug–Oct 2027, and Feb–Apr 2028.
- **Galactic Plane Survey (GPS, APT 1430)**: Wide-field, deep-field, and time-domain Galactic
  Plane imaging and spectroscopy (1st wide epoch Apr–Nov 2027; 2nd epoch Jun–Nov 2028).
- **Selected Early General Astrophysics Surveys (2027–2028)** directly relevant to resolved stellar
  populations and extragalactic systems:
  - **Key Globular Clusters (`APT 2000`)** — planned completion by August 2028.
  - **Roman Extreme Deep Field (`APT 2001`)** — 6 of 9 passes in years 1–2.
  - **Survey of Andromeda and Triangulum (`APT 2002`)** — partial observations in years 1–2 (prime
    resolved-CMD & stellar-halo benchmark).
  - **Grism Cosmological Survey (`APT 2003`)** — planned completion by October 2028.
  - **Roman–Kepler Legacy Survey (`APT 2004`)**.

---

## 2. Current Commissioning Reality (as of 2026-12-09)

### Commissioning Timeline

Roman launched on **August 30, 2026** (RDox `Roman Commissioning Datasets`, published
`2026-12-08`):

1. **Sep 14, 2026**: First WFI sky images (Dataset R, PFAC deep field, defocused $\sim 12.5\,\mathrm{mm}$
   with ACM stowed, unguided).
2. **Sep 22, 2026**: First successful closed-loop fine guiding.
3. **Oct 1–23, 2026**: Payload Focus and Alignment Campaign (PFAC); focus adjusted on **Oct 3,
   Oct 8, and Oct 12** (mean RMS wavefront error improved from **89 nm** pre-Oct-3 to **54 nm**
   post-adjustment).
4. **Oct 23 – Dec 2026**: Science Commissioning, including a 10-day thermal dryout starting
   **Nov 20, 2026** (concluding ~Dec 1) to mitigate detector water-ice accumulation.
5. **Jan 1, 2027 (planned)**: Start of nominal science operations.

### Live Level-1 Commissioning Footprint (`2026-12-09`)

Measured directly from Chun-Hao To's Level-1 WFI footprint snapshot
(`https://chunhaoto.com/Roman_commissioning/roman_comm_footprint_L1.html`, `queried_utc =
2026-12-09T05:28:31Z`, `3.0'` cells, `2026-09-14` through `2026-12-09`, 50 commissioning programs;
saved in `records/commissioning_l1_summary.csv` and `records/commissioning_l1_programs.csv`):

- **Total union sky coverage**: **`258.195 deg²`** across `103,278` sky cells.
- **Multi-survey overlap already available in commissioning**:
  - **Rubin DP2**: **`30.600 deg²`**
  - **Euclid DR1**: **`22.510 deg²`**
  - **DESI DR1**: **`20.777 deg²`**

| Mode & element | Area ($\mathrm{deg}^2$) | Programs | Max cell exp. time (s) | Rubin DP2 overlap ($\mathrm{deg}^2$) | Euclid DR1 overlap ($\mathrm{deg}^2$) | DESI DR1 overlap ($\mathrm{deg}^2$) |
| --- | --- | --- | --- | --- | --- | --- |
| `WFI_IMAGE` `F146` | `196.822` | `25` | `97,492.6` | `2.715` | `15.495` | `7.925` |
| `WFI_IMAGE` `F106` | `63.663` | `25` | `14,117.2` | `27.670` | `5.853` | `11.690` |
| `WFI_IMAGE` `F158` | `58.150` | `30` | `68,242.9` | `16.297` | `7.197` | `15.235` |
| `WFI_IMAGE` `F184` | `54.445` | `23` | `30,293.2` | `17.305` | `5.418` | `14.325` |
| `WFI_IMAGE` `F062` | `54.155` | `24` | `12,978.8` | `18.233` | `5.817` | `9.880` |
| `WFI_IMAGE` `F129` | `49.400` | `22` | `43,262.6` | `15.760` | `5.545` | `10.270` |
| `WFI_IMAGE` `F213` | `45.815` | `19` | `17,760.5` | `15.263` | `5.590` | `8.488` |
| `WFI_IMAGE` `F087` | `37.782` | `20` | `11,176.2` | `7.225` | `5.940` | `9.470` |
| `WFI_SPECTRAL` `GRISM` | `19.738` | `13` | `96,612.6` | `0.000` | `5.258` | `7.480` |
| `WFI_SPECTRAL` `PRISM` | `31.460` | `15` | `48,306.3` | `1.465` | `7.710` | `10.010` |

### Curated Commissioning Datasets Recommended for Science Exploration

STScI's December 8, 2026 release curates **18 commissioning datasets (Datasets A–R)** in MAST
(complete table in `records/commissioning_datasets.csv`). The datasets most directly aligned with
our extragalactic, LSB/SBF, and resolved-CMD science goals are:

| ID | Target / field | PID(s) | Dates (2026) | Exp. time | Spectral elements | Focus / guiding quality | Why notable for `roman_fun` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **F** | **NGC 1316 (Fornax A)**, Abell 3128, Gum 31 | `1059, 1060, 1061` | Oct 23–Nov 11 | `25.1 h` | All 8 imaging + `GRISM` | Guided, **post-final focus** | Prime **LSB shell/merger, GC, and SBF** elliptical (`NGC 1316`) + galaxy cluster (`Abell 3128`) + full-filter grism |
| **H** | **NGC 1433** (+ SN 2026ahvu) | `1089` | Nov 5–17 | `5.8 h` | `F062`–`F213` + `PRISM` | Guided, **post-final focus** | Nearby barred spiral for multi-band 2D structure, pixel-CMD, and SBF/clump tests |
| **I** | **NGC 300** | `1089` | Nov 5 | `2.0 h` | `F062, F158, F184` | Guided, **post-final focus** | Nearby ($\sim 2\,\mathrm{Mpc}$) Sculptor spiral — direct **resolved-star CMD & halo** testbed (check Nov 5 AMS thermal bump!) |
| **A** | **Euclid Deep Field South (`EDFS_a`)** | `1062` | Sep 29–Oct 11 | `10.7 h` | `F062`–`F184` + `PRISM` | **Before final focus**, some unguided | Direct **Roman + Euclid + Rubin** overlap (also basis of SLIMFARMER 313,208-source catalog, arXiv:2607.09849) |
| **L** | **M13** globular cluster | `1055` | Oct 2–Nov 5 | `29.5 h` | All 8 imaging | Guided, mixed focus | Crowded-field **resolved CMD / ePSF** benchmark across all bands |
| **Q** | **LMC** (CAR-138) | `1006` | Nov 9–10 | `13.6 h` | All 8 imaging | Guided, **post-final focus** | High-density **photometric & astrometric performance** benchmark across all 18 SCAs |
| **O** | **PFAC Deep Field** | `1084, 1088` | Oct 1–Dec 1 | `39.0 h` | `F087`–`F184`, `GRISM`, `PRISM` | Mixed focus/guiding | Deepest multi-band commissioning imaging + spectroscopy |
| **G** | **COSMOS Field** | `1049` | Oct 24–Nov 12 | `0.5 h` | `F062, F158` | Guided, **post-final focus** | Overlap with HSC/HST/JWST/Euclid COSMOS reference catalogs |

:::{warning}
**Five mandatory commissioning caveats before analyzing any 2026 data** (from RDox
`Commissioning Data Considerations`, published `2026-12-08`):

1. **Water-ice film on WFI detectors**: All commissioning observations are affected by thin ice on
   the focal plane (periodically warmed to keep thickness $< 300\,\mathrm{nm}$, plus a major
   10-day dryout starting Nov 20, 2026). Ice induces wavelength- and position-dependent throughput
   changes of a few percent in most bands and up to **10–15% in `F062` and `F087`** over ~1 month.
2. **0.1 Hz attitude oscillation**: Reaction-wheel heater cycling drove up to $\sim 15\,\mathrm{mas}$
   pitch oscillations from launch through November (reduced to negligible by early December). This
   can trigger overly aggressive cosmic-ray jump flags in `romancal`; STScI notes summing `data`
   and `dumo` arrays in Level-2 files as a possible mitigation.
3. **Focus evolution**: Focus was adjusted on Oct 3, Oct 8, and Oct 12 (RMS WFE improved from
   `89 nm` pre-Oct-3 to `54 nm` afterward). Always check whether a dataset was taken *before final
   focus*.
4. **Thermal bump tests**: A +5 K Aft Metering Structure (AMS) test on **Nov 1–5** degraded
   wavefront quality until the evening of Nov 5 (prism PSFs were $\sim 2\times$ wider on Nov 5,
   recovering by Nov 6). Check exact timestamps for Dataset I (`NGC 300`, Nov 5) and Dataset H!
5. **Alignment / SIAF updates & spectroscopic L3 availability**: A mirror-shift sign error around
   **Oct 9, 2026** degraded fine guiding. Also, as of **December 8, 2026**, **only Level-1 and
   Level-2 products are available for spectroscopic (`GRISM`/`PRISM`) commissioning observations**
   in MAST.
:::

## Sources

- RDox `High-Latitude Wide-Area Survey`, `High-Latitude Time-Domain Survey`, `Galactic Bulge Time-Domain Survey`, `Galactic Plane Survey`, and `Roman Observations in the First Two Years of Science Operations` (retrieved `2026-12-09`)
- RDox `Roman Commissioning Datasets` & `Commissioning Data Considerations` (published `2026-12-08`, retrieved `2026-12-09`)
- Chun-Hao To, *Roman Commissioning* (`https://chunhaoto.com/Roman_commissioning/` and `roman_comm_footprint_L1.html`, `queried_utc = 2026-12-09T05:28:31Z`)
- Local tabulated records: `records/commissioning_datasets.csv`, `records/commissioning_l1_summary.csv`, `records/commissioning_l1_programs.csv`
