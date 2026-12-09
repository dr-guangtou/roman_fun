# To-do & Research Plan

Living task tracker and staged execution plan for `roman_fun`.

## Stage 0 — Repository Initialization & Stage 1 Planning (Completed `2026-12-09`)

- [x] Interview user on science lens, external storage/search, Stage 1 archive boundary, and public/skills layout.
- [x] Create feature branch `task/init_repo_and_stage1_plan` and external storage tree under `/Users/shuang/data/roman/`.
- [x] Scaffold `pyproject.toml`, `uv.lock`, `.pre-commit-config.yaml` (Ruff + 100 MB guard), `note-style` v0.6 assets, TikZ builder, and HTML audit script.
- [x] Mark `.venv/` with `com.dropbox.ignored`.
- [x] Write `GEMINI.md`, `CLAUDE.md`, `AGENTS.md`, `README.md`, `docs/SPEC.md`, `docs/lessons.md`, and `docs/integrity_checklist.md`.
- [x] Draft detailed Stage 1 research plan and initial navigable documentation skeleton.
- [x] Run Stage 0 build gates (`sphinx-build -E -W --keep-going`, `audit_docs_html.py`, `ruff`) and obtain user approval for Stage 1.

---

## Stage 1 — Careful Documentation, Commissioning & Ecosystem Research (Completed `2026-12-09`)

**Goal**: Build a rigorous, verified, source-grounded knowledge base for Roman WFI imaging and
slitless grism science (excluding the Coronagraph Instrument), separating *nominal Phase-E
specifications* from *current commissioning-release reality*. No large ASDF downloads in Stage 1.

### Phase 1A — Source Acquisition, Archiving & Local FTS Index

- [x] Inspect `https://roman-docs.stsci.edu/` and `https://roman-docs.stsci.edu/download-an-rdox-pdf`; note that live HTML (`2026-12-08`) is significantly fresher than the `2026-08-24` SOC Box PDF.
- [x] Mirror `124+` WFI-relevant live RDox HTML pages and all `11` WFI-relevant MAST Roman Archive Manual pages into `/Users/shuang/data/roman/sources/` with SHA-256 manifest (`/Users/shuang/data/roman/manifests/sources_manifest.csv`).
- [x] Archive Chun-Hao To's Roman Commissioning Tools (`chunhaoto_index.html` and `chunhaoto_footprint_L1.html`, `queried_utc = 2026-12-09T05:28:31Z`) and extract `records/commissioning_l1_summary.csv` and `records/commissioning_l1_programs.csv`.
- [x] Build `scripts/build_source_index.py` and `scripts/search_sources.py` indexing `140` archived documents into `/Users/shuang/data/roman/index/roman_sources.sqlite`.
- [x] Survey official STScI repos, HLIS/GRS/SN PIT repos, and community repos via GitHub API (`records/github_ecosystem.csv`) and archive 6 key `spacetelescope/roman_notebooks` tutorials.

### Phase 1B — WFI Instrumentation, Surveys & Commissioning Status

- [x] Document WFI optics, 18 H4RG-10 SCAs, filter suite (`F062`–`F213`, `F146`), `G150` grism, `P127` prism, MA tables, saturation, and dithering (`docs/instrument/index.md`, `records/wfi_filters.csv`).
- [x] Document Core Community Surveys (HLWAS, HLTDS, GBTDS, GPS) and First-Two-Year GAS programs alongside live commissioning reality (timeline, Datasets A–R in `records/commissioning_datasets.csv`, `258.195 deg²` L1 footprint, and 5 mandatory commissioning caveats) (`docs/surveys/index.md`).

### Phase 1C — Data Products, ASDF Models & `romancal` Pipeline

- [x] Document L0–L5 data levels, ASDF array schemas (`float16` L2 `err`/`var_*`/`dumo` gotcha), Parquet L4 catalogs, `romancal` v1.2.0 Exposure & Mosaic pipelines, Calabretta & Roukema (2007) Skycell tessellation, and SSC GDPS spectroscopy pipelines (`docs/reduction/index.md`).
- [x] Compile and visually inspect **TikZ Flowchart 1** (`figures/flowcharts/wfi_data_reduction_pipeline.png`).

### Phase 1D — Systematics, Pitfalls & Science-Readiness Deep Dive

- [x] Document all 9 live `2026-12-08` L2 Known Issues, sky/thermal/ghost/stray-light physics (`SUPERBACK`, `ROSALIA`), CRs/snowballs, H4RG-10 non-ideal detector physics (persistence `1/t`, IPC `~8%`, BFE, CRNL `≲ 0.5%`, dark/read/$1/f$), `STPSF` v2.3.1 caveats, and slitless grism systematics (`docs/systematics/index.md`).
- [x] Author science-readiness playbooks for LSB/2D modeling, compact stellar systems, resolved CMDs (`crowdphot`), and semi-resolved SBF / pixel-CMDs (`docs/science/index.md`).
- [x] Compile and visually inspect **TikZ Flowchart 2** (`figures/flowcharts/wfi_systematics_decision.png`).

### Phase 1E — Archive Navigation, Cutouts, Cross-Matching & Euclid Comparison

- [x] Document MAST WFI Search, `MastMissions(mission='roman_wfi')` (`program_category="COM"`), AWS S3 (`s3://stpubdata/roman/`), `ASDFCutout(..., lite=False)`, Parquet `pyarrow` streaming, and 3 Dec 8 access caveats (`docs/archive/index.md`).
- [x] Run lightweight read-only probe of S3 `stpubdata/roman/`, MAST VO-TAP, and Roman WFI Search (`HTTP 200` in `1.43–1.74 s`, zero ASDF downloads).
- [x] Compile and visually inspect **TikZ Flowchart 3** (`figures/flowcharts/roman_archive_access_workflow.png`).
- [x] Write quantitative Roman WFI vs. Euclid DR1-Foundation comparison grounded against `euclid_fun` (`docs/comparison/index.md`, `records/roman_vs_euclid.csv`).

### Phase 1F — Claim–Evidence Audit, Bibliography & Stage 1 Review Gate

- [x] Populate `docs/evidence/index.md` (`R001`–`R016`), `docs/references/index.md`, `references/roman_wfi.bib`, `docs/glossary.md`, and updated `docs/index.md`.
- [x] Complete the 7-mode integrity review below and pass all build/audit gates (`build_flowcharts.py`, `sphinx-build -E -W --keep-going`, `audit_docs_html.py`, `ruff`).

### Stage 1 Completion Review & 7-Mode Integrity Gate (`2026-12-09`)

| Mode | Status | Verification summary |
| --- | --- | --- |
| 1. Implementation bug | `CLEAR` | All 6 Python scripts pass `ruff check` and `ruff format --check`; Sphinx `-E -W --keep-going` builds 16 pages with 0 warnings; `audit_docs_html.py` passes (0 stray `$`, 0 raw LaTeX leaks, bundled WOFF2 & MathJax verified); all 3 TikZ PNGs visually verified (Flowchart 1 overlap fixed and re-verified). |
| 2. Hallucinated citation | `CLEAR` | Every RDox URL, MAST Archive Manual URL, GitHub tag/push date, and paper link verified directly against archived files in `/Users/shuang/data/roman/sources/` or live GitHub API (`2026-12-09`). |
| 3. Hallucinated result | `CLEAR` | Every numerical spec (`wfi_filters.csv`, `commissioning_datasets.csv`, `commissioning_l1_summary.csv`, `roman_vs_euclid.csv`) extracted verbatim from archived STScI/Euclid docs or computed directly from Chun-Hao To's live L1 footprint grid (`R001`–`R016`). |
| 4. Shortcut reliance | `CLEAR` | Cross-checked RDox live HTML against MAST Archive Manual, STScI `roman_notebooks` code, GitHub release tags, Chun-Hao To's L1 data, and `euclid_fun` verified DR1-Foundation notes. |
| 5. Bug-as-insight reframing | `CLEAR` | Explicitly separated permanent hardware physics (IPC, BFE, CRNL, `1/t` persistence, undersampling) from Dec 2026 commissioning artifacts (water ice, 0.1 Hz heater jitter, coarse single-zone L-flat, `ref_pix` banding, Nov 1–5 AMS thermal bump). |
| 6. Methodology fabrication | `CLEAR` | All `MastMissions`, VO-TAP, and `ASDFCutout` snippets are verbatim from STScI `roman_notebooks` / Archive Manual and explicitly tagged *Documented — Stage 2 Live Verification* until executed on real ASDF data. |
| 7. Frame-lock | `CLEAR` | Explicitly flagged commissioning limits (missing L3/L4 spectroscopy, jitterless CRDS ePSFs, single-zone L-flats, Nov 5 `NGC 300` AMS bump) before committing to Stage 2 target selection. |

---

## Stage 2 — Hands-On Archive, ASDF, Systematics QA & Science Demos (In Progress)

**Targets**: **NGC 1316 (Fornax A, Dataset F, PIDs `1059–1061`)** + **NGC 300 (Dataset I, PID `1089`, Nov 5)**.
**Cache policy**: Full multi-band L2 + L3 + L4 local cache under `/Users/shuang/data/roman/downloads/`
(validated on a single file first, S3-backed, SHA-256 manifest in `/Users/shuang/data/roman/manifests/`).

### Phase 2A — Environment & Branch Setup
- [x] Merge `task/stage1_knowledge_base` into `main` (`457f162`) and branch `task/stage2_archive_and_asdf_demos`.
- [ ] Verify free disk space (`700 GiB` free) and install `roman-datamodels`, `astroquery>=0.4.12`, `astrocut`, `pyarrow`, `astropy`, `numpy`, `scipy`, `matplotlib`, `cmcrameri`, `photutils`, `s3fs`, `stpsf` via `uv`.

### Phase 2B — Coverage Checker & Live Target Discovery
- [ ] Build `scripts/check_roman_coverage.py` (instant offline L1 grid + timeout-resilient `MastMissions(mission='roman_wfi')` with `program_category='COM'`).
- [ ] Discover and catalog all available L2 (`_cal.asdf` imaging + `G150` grism), L3 (`_coadd.asdf`), and L4 (`_cat.parquet`, `_segm.asdf`) products for `NGC 1316` and `NGC 300` into `records/stage2_ngc1316_products.csv` and `records/stage2_ngc300_products.csv`.

### Phase 2C — Single-File Validation & Multi-Band AWS S3 Cache
- [ ] Sub-minute single-file validation: inspect live `_cal.asdf`, `_coadd.asdf`, and `_cat.parquet` schemas/dtypes (`float16` check, `pyarrow` vs. `astroquery` Parquet metadata, and `ASDFCutout(..., lite=False)`).
- [ ] Build `scripts/fetch_stage2_targets.py` and cache multi-band L2 + L3 + L4 products for `NGC 1316` and `NGC 300` under `/Users/shuang/data/roman/downloads/` with SHA-256 manifest.

### Phase 2D — Cutout Bundler & Commissioning Systematics QA
- [ ] Build `scripts/make_roman_cutout_bundle.py` (science + `float32`-cast variance/err + DQ/weight/context + empirical ePSF + `stpsf` baseline + cross-matched Parquet catalog).
- [ ] Run `scripts/run_stage2_systematics_qa.py` measuring `data` vs. `data + dumo`, full-SCA sky flatness & `ref_pix` horizontal banding, empirical PSF FWHM & BFE width-vs-flux (including Nov 5 AMS thermal bump check on `NGC 300`), and 2D sky noise power spectrum $P_1(k)$ (L2 IPC tilt vs. L3 Drizzle correlation). Save `records/stage2_systematics_qa.csv` and PNG QA figures in `figures/stage2/`.

### Phase 2E — Exploratory Science Demos
- [ ] `NGC 1316` demo (`scripts/demo_ngc1316_lsb_gc_grism.py`): multi-band LSB shell/dust gallery & radial surface-brightness profiles, GC/UCD candidate size–color diagnostic, and L2 `G150` grism 2D dispersed stamp inspection.
- [ ] `NGC 300` demo (`scripts/demo_ngc300_cmd_pixelcmd.py`): multi-band (`F062, F158, F184`) resolved-star gallery, preliminary resolved CMD, and PSF-matched pixel-CMD comparing disk, halo, and empty-sky noise scatter.

### Phase 2F — Stage 2 Documentation, Evidence Upgrade & Review Gate
- [ ] Author `docs/demos/` pages embedding visually verified PNG figures, update `docs/archive/`, `docs/systematics/`, `docs/science/`, `docs/index.md`, and upgrade `docs/evidence/index.md` with live measured claims.
- [ ] Complete 7-mode integrity review and pass `ruff`, `build_flowcharts.py`, `sphinx-build -E -W --keep-going`, and `audit_docs_html.py`.

## Stage 3 — Reusable Roman Agent Skills (Future)

- [ ] Package verified Stage 1–2 workflows into portable skills under `skills/` for future Roman science projects.
