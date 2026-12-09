# References, source catalog & community tools

Complete inventory of the authoritative STScI documentation, MAST manuals, commissioning tools,
active GitHub ecosystem, and peer-reviewed literature underpinning `roman_fun`.

## 1. Official Documentation & Mirrored Local Archive

All primary pages below were archived on **`2026-12-09`** under `/Users/shuang/data/roman/sources/`
(`140` documents indexed in `/Users/shuang/data/roman/index/roman_sources.sqlite`, with SHA-256
checksums in `/Users/shuang/data/roman/manifests/sources_manifest.csv`):

| Resource | URL | Local archiving & freshness note (`2026-12-09`) |
| --- | --- | --- |
| **Roman User Documentation (RDox)** | https://roman-docs.stsci.edu/ | `124+` WFI-relevant live HTML pages mirrored (excluding Coronagraph, Proposals, APT), capturing late-2026 commissioning articles published `2026-12-08` |
| **RDox Official PDF Archive** | https://roman-docs.stsci.edu/download-an-rdox-pdf | Latest SOC PDF (`2026F`) is dated **`2026-08-24`** (`stsci.box.com/s/lqjt6t511yiekx3jemj3k26lkopfkciv`); latest SSC PDF (`2025 CfP Cycle 1`) is dated `2025-12-10` — **live RDox HTML is significantly newer** |
| **MAST Roman Archive Manual** | https://outerspace.stsci.edu/spaces/Roman/pages/428055996/Roman+Archive+Manual | All `11` WFI-relevant manual pages mirrored (`Quick Start`, `Data Access`, `Web Search Forms`, `APIs`, `Roman Research Nexus`, `Subscriptions`, `Data Products`, `WFI Science Data Products`, `Engineering`, `File Formats: ASDF and Parquet`) |
| **Chun-Hao To Roman Commissioning Tools** | https://chunhaoto.com/Roman_commissioning/ | Archived index + `roman_comm_footprint_L1.html` (`queried_utc = 2026-12-09T05:28:31Z`); hosts 5 commissioning modules: **01 Footprint (L1)**, **02 Deep NIR Mosaic Preview**, **03 Survey Comparisons (DES/Rubin/Euclid)**, **04 IMCOM vs. Drizzle**, and **05 SLIMFARMER** (`313,208` Rubin+Roman EDFS sources, arXiv:2607.09849) |
| **STScI `roman_notebooks`** | https://github.com/spacetelescope/roman_notebooks | Key tutorials archived (`data_discovery_and_access.ipynb`, `catalog_database_access.ipynb`, `roman_cutouts.ipynb`, `working_with_asdf.ipynb`, `grism_spectral_extraction.ipynb`, `footprint_visualization.ipynb`) |

Search the local archived text anytime via:

```sh
uv run --locked python scripts/search_sources.py "persistence OR IPC" --limit 10
```

## 2. Active Public GitHub Ecosystem (`2026-12-09`)

Full machine-readable table with push dates and star counts in `records/github_ecosystem.csv`:

| Group | Key repositories | Role for WFI science |
| --- | --- | --- |
| **Official STScI** | `spacetelescope/romancal` (`1.2.0`), `roman_datamodels` (`1.2.0`), `rad` (`1.2.0`), `stpsf` (`2.3.1`), `romanisim` (`v0.16.1`), `roman_notebooks`, `slitlessutils` (`2.0.0`), `astrocut`, `crds`, `roman-wfi-reference-pipeline`, `roman-technical-information` | Core calibration pipeline, ASDF schemas, PSF modeling, S3 cutouts, slitless extraction, and official notebooks |
| **HLIS Cosmology PIT** | `Roman-HLIS-Cosmology-PIT/pyimcom`, `solid-waffle`, `romanimpreprocess`, `psf-fomo`, `PSFSim`, `sub_pixel_response`, `RomanChromaticPSF` | **IMCOM** oversampled coaddition (uniform PSF & controlled noise covariance), HxRG flat correlation (`IPC`/`BFE`), and chromatic PSF modeling |
| **GRS & Supernova PITs** | `roman-grs-pit/roman_disperser`, `roman_disperser_tutorials_2026`; `Roman-Supernova-PIT/phrosty`, `snappl` | Slitless grism dispersion/simulation and time-domain difference-imaging photometry |
| **WFS & Community** | `github.com/crowdphot` (crowded-field exposure-level PSF photometry), `SUPERBACK` (background/cirrus/thermal modeling), `ROSALIA` (out-of-field stray light), `gbrammer/grizli` (slitless grism analysis) | Crowded-field CMDs, LSB foreground modeling, stray light, and grism extraction |

## 3. Selected Peer-Reviewed & Technical Citations

Full BibTeX entries are maintained in `references/roman_wfi.bib`:

- **Anderson & King (2000)**, *PASP* 112, 1360 — Effective PSF (ePSF) formulation for undersampled space detectors.
- **Betti et al. (2025)** — Thermal vacuum (TVAC) characterization of Roman WFI dark current (`0.016 e-/s` mean), read noise (`5–6 DN`), and dark decay (cited in RDox `Instrumental Noise`).
- **Brandt (2025)** — Characterization of the `WFI18` first-read transient (cited in RDox `WFI Detectors` / `Known Issues`).
- **Calabretta & Roukema (2007)**, *MNRAS* 381, 865 — Double-pixelization HEALPix extension adopted for Roman's `4,058`-region Skycell tessellation.
- **Deustua et al. (2021)** — Roman Relative Calibration System (`RCS`) and combinatorial flux addition for CRNL calibration.
- **Givans et al. (2022)** — Quantum yield and charge diffusion in Roman H4RG-10 infrared detectors.
- **Hirata et al. (2024)** (arXiv:2303.08749) & **Rowe, Hirata & Rhodes (2011)** (arXiv:1105.2852) — IMCOM linear image combination algorithm (`pyimcom`) for undersampled space imaging.
- **Lu et al. (2026)**, *Nature* 651, 914–919 — 7-mode scientific integrity taxonomy adapted in {doc}`../integrity_checklist`.
- **Paine et al. (2025, 2026)** — Laboratory Talbot-effect characterization of the Brighter–Fatter Effect (BFE) in Roman H4RG-10 detectors.
- **ROTAC (2025)** — Roman Observations Time Allocation Committee Final Report defining Core Community Surveys.
- **SLIMFARMER (2026)** (arXiv:2607.09849) — Joint Rubin + Roman first-look catalog of `313,208` sources in EDFS (linked from Chun-Hao To's commissioning portal).
