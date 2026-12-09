# To-do & Research Plan

Living task tracker and staged execution plan for `roman_fun`.

## Stage 0 — Repository Initialization & Stage 1 Planning (In Progress)

- [x] Interview user on science lens, external storage/search, Stage 1 archive boundary, and public/skills layout.
- [x] Create feature branch `task/init_repo_and_stage1_plan` and external storage tree under `/Users/shuang/data/roman/`.
- [x] Scaffold `pyproject.toml`, `uv.lock`, `.pre-commit-config.yaml` (Ruff + 100 MB guard), `note-style` v0.6 assets, TikZ builder, and HTML audit script.
- [x] Mark `.venv/` with `com.dropbox.ignored`.
- [x] Write `GEMINI.md`, `CLAUDE.md`, `AGENTS.md`, `README.md`, `docs/SPEC.md`, `docs/lessons.md`, and `docs/integrity_checklist.md`.
- [x] Draft detailed Stage 1 research plan (below) and initial navigable documentation skeleton.
- [x] Run Stage 0 build gates (`sphinx-build -E -W --keep-going`, `audit_docs_html.py`, `ruff`) and review Stage 1 plan with user.

---

## Stage 1 — Careful Documentation, Commissioning & Ecosystem Research (Planned)

**Goal**: Build a rigorous, verified, source-grounded knowledge base for Roman WFI imaging and
slitless grism science (excluding the Coronagraph Instrument), separating *nominal Phase-E
specifications* from *current commissioning-release reality*. No large ASDF downloads in Stage 1.

### Phase 1A — Source Acquisition, Archiving & Local FTS Index

- [ ] Inspect `https://roman-docs.stsci.edu/` and `https://roman-docs.stsci.edu/download-an-rdox-pdf`; catalog all WFI, Data Handbook, Pipeline, Archive, and Simulation PDFs/sections.
- [ ] Download official RDox PDFs cleanly (paced, with retries/timeouts) to `/Users/shuang/data/roman/sources/rdox/`, recording URLs, version/update dates, and SHA-256 hashes in `/Users/shuang/data/roman/manifests/sources_manifest.csv`.
- [ ] Mirror/archive the **MAST Roman Archive Manual** (`https://outerspace.stsci.edu/spaces/Roman/pages/428055996/Roman+Archive+Manual`) and commissioning status/release-notes pages under `/Users/shuang/data/roman/sources/mast/`.
- [ ] Inspect and bookmark **Chun-Hao To's Roman Commissioning Tools** (`https://chunhaoto.com/Roman_commissioning/`, `roman_comm_footprint_L1.html`) and search for related public commissioning/footprint viewers.
- [ ] Build `scripts/build_source_index.py` and `scripts/search_sources.py` to extract text from archived PDFs/HTML into a local SQLite FTS5 index at `/Users/shuang/data/roman/index/roman_sources.sqlite`.
- [ ] Survey official STScI repos (`romancal`, `roman_datamodels`, `rad`, `stpsf`, `romanisim`, `roman-notebooks`) and active public astronomer GitHub repos for Roman commissioning/imaging/grism analysis; tabulate in `records/github_ecosystem.csv`.

### Phase 1B — WFI Instrumentation, Surveys & Commissioning Status

- [ ] Document WFI optical design, 18 H4RG-10 SCA focal-plane layout (`WFI01`–`WFI18`), pixel scale, FoV, chip gaps, MULTIACCUM (MA) readout tables, saturation, and roll/observability constraints (`docs/instrument/`).
- [ ] Tabulate exact WFI imaging filters (`F062`–`F213`, `F146`) and slitless grism/prism passbands, pivot wavelengths, throughput, and PSF sampling in `records/wfi_filters.csv`.
- [ ] Document the Core Community Surveys (HLWAS, HLTDS, GBTDS) alongside the **current commissioning and early-science observations** (what has been observed, footprint, depth, public availability, and commissioning caveats) (`docs/surveys/`).

### Phase 1C — Data Products, ASDF Models & `romancal` Pipeline

- [ ] Document Roman's native **ASDF** format (`roman_datamodels`, `rad`), Level-1 (`uncal`), Level-2 (`cal`), Level-3 (`coadd`/skycell mosaic), and Level-4 (source catalog / segmentation / forced photometry) schemas, flux units, `err`/`var_*` arrays, `dq` bitmask definitions, `weight`/`context`/exposure maps, `gwcs` astrometry, and grism products (`docs/reduction/`).
- [ ] Document the `romancal` imaging and grism reduction pipelines, CRDS reference files, and current commissioning software/calibration version status.
- [ ] Create **TikZ Flowchart 1** (`scripts/flowcharts/wfi_data_reduction_pipeline.tex` -> `figures/flowcharts/wfi_data_reduction_pipeline.png`): Level-1 to Level-4 WFI reduction pipeline highlighting sky, PSF, and correlated-noise touchpoints.

### Phase 1D — Systematics, Pitfalls & Science-Readiness Deep Dive

- [ ] Document core WFI systematics with nominal vs. commissioning status (`docs/systematics/`):
  - Sky background (zodiacal, thermal in F184/F213, sky-matching & LSB oversubtraction).
  - Optical ghosts, stray light, earthshine, and bright-star artifacts.
  - Cosmic rays, snowballs, and up-the-ramp jump detection.
  - Detector physics: **persistence**, **IPC** (interpixel capacitance), **BFE** (brighter-fatter effect), **CRNL** (count-rate nonlinearity), **$1/f$ noise**, dark current, warm/hot pixels, and saturation/nonlinearity.
  - **PSF**: undersampling across F062–F213, spatial/chromatic variation across 18 SCAs, `stpsf` vs. empirical ePSF, and drizzling/resampling noise correlation.
  - Slitless **grism** systematics: spectral overlap/contamination, zeroth-order confusion, roll-angle combination, and background subtraction.
- [ ] Write targeted science-readiness guides (`docs/science/`) for our primary lens:
  - Extended / LSB galaxy structure and 2D surface-brightness modeling.
  - Compact stellar systems (GCs, UCDs, dwarf galaxies).
  - Spatially resolved CMDs (crowded-field PSF photometry / DOLPHOT status, CRNL, persistence).
  - Semi-resolved **SBF** and **pixel-CMD** analysis (IPC power-spectrum impact, Level-2 `cal` vs. Level-3 `coadd` noise correlation, sky flatness, filter baselines).
- [ ] Create **TikZ Flowchart 2** (`scripts/flowcharts/wfi_systematics_decision.tex` -> `figures/flowcharts/wfi_systematics_decision.png`): choosing Level-2 vs. Level-3 products and systematics checks by science case.

### Phase 1E — Archive Navigation, Cutouts, Cross-Matching & Euclid Comparison

- [ ] Document MAST Roman Archive navigation: MAST Portal, `astroquery.mast`, TAP/VO, **AWS S3 cloud direct access** (critical fallback under heavy MAST traffic/timeouts), and STScI cloud/notebook platforms (`docs/archive/`).
- [ ] Write documented recipes (explicitly tagged for Stage 2 live execution) for:
  - Checking whether an `(RA, Dec)` coordinate is covered by Roman, and querying footprint & depth.
  - Basic catalog cross-matching with Roman photometric/source catalogs.
  - Retrieving imaging cutouts / postage stamps together with variance/error, DQ mask, exposure/weight map, PSF model, and photometric catalog.
- [ ] Run a lightweight, timeout-tolerant read-only probe of footprint/archive metadata endpoints (no large ASDF downloads) and record live status and latency/timeout behavior.
- [ ] Create **TikZ Flowchart 3** (`scripts/flowcharts/roman_archive_access_workflow.tex` -> `figures/flowcharts/roman_archive_access_workflow.png`): target coordinate -> footprint/coverage check -> resilient MAST/S3 retrieval -> science-ready cutout bundle.
- [ ] Write a quantitative **Roman WFI vs. Euclid (VIS + NISP)** comparison (`docs/comparison/`), plus context against HST, JWST, Subaru/HSC, and Rubin/LSST, emphasizing LSB halos, compact sources, resolved CMDs, and SBF color baselines.

### Phase 1F — Claim–Evidence Audit, Bibliography & Stage 1 Review Gate

- [ ] Populate `docs/evidence/index.md`, `references/roman_wfi.bib`, `docs/references/index.md`, and `docs/glossary.md`.
- [ ] Run the 7-mode integrity checklist (`docs/integrity_checklist.md`).
- [ ] Pass all gates (`build_flowcharts.py`, `sphinx-build -E -W --keep-going`, `audit_docs_html.py`, `ruff`).
- [ ] Present Stage 1 HTML site and findings for user review before moving to Stage 2.

---

## Stage 2 — Hands-On Archive, ASDF & Cutout Demos (Future)

- [ ] Add `roman_datamodels` / `asdf` / `astroquery` / `astropy` / `stpsf` (as needed) to `pyproject.toml` via `uv`.
- [ ] Execute resilient footprint lookup, catalog cross-match, and single-target WFI Level-2/Level-3 retrieval on real commissioning/early-science fields (saving data under `/Users/shuang/data/roman/downloads/`).
- [ ] Build and validate a reproducible postage-stamp bundle (image, variance, DQ mask, exposure/weight, PSF model, catalog) and empirically measure background, noise correlation, and PSF properties.

## Stage 3 — Reusable Roman Agent Skills (Future)

- [ ] Package verified Stage 1–2 workflows into portable skills under `skills/` for future Roman science projects.
