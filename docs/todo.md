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

## Stage 2 — Hands-On Archive, ASDF, Systematics QA & Science Demos (Completed `2026-12-09`)

**Targets**: **NGC 1316 (Fornax A, Dataset F, PID `1060`)** + **NGC 300 (Dataset I, PID `1089`, Nov 5)** + **Abell 3128 (Dataset F, PID `1061`, `G150` grism)**.
**Cache policy**: Full multi-band L2 + L3 + L4 local cache (`26` files, `6.05 GB`, SHA-256 verified)
under `/Users/shuang/data/roman/downloads/` (manifest: `/Users/shuang/data/roman/manifests/stage2_downloads_manifest.csv`).

### Phase 2A — Environment & Branch Setup
- [x] Merge `task/stage1_knowledge_base` into `main` (`457f162`) and branch `task/stage2_archive_and_asdf_demos`.
- [x] Verify free disk space (`700 GiB` free), install `roman-datamodels`, `astroquery==0.4.12`, `astrocut==1.5.1`, `pyarrow`, `astropy`, `numpy`, `scipy`, `matplotlib`, `cmcrameri`, `photutils==3.1.1`, `s3fs`, `stpsf==2.3.1` via `uv`, mark `.venv` `com.dropbox.ignored`, and download STPSF reference files to `/Users/shuang/data/stpsf-data`.

### Phase 2B — Coverage Checker & Live Target Discovery
- [x] Build `scripts/check_roman_coverage.py` (instant offline L1 grid + timeout-resilient `MastMissions(mission='roman_wfi')` with `program_category='COM'`).
- [x] Discover and catalog all available L1/L2/L3/L4 products for `NGC 1316` (`880` datasets), `NGC 300` (`276` datasets), and `Abell 3128` (`1,265` datasets incl. `148` `GRISM` datasets) into `/Users/shuang/data/roman/manifests/mast_*_datasets.csv` and `records/stage2_target_inventory.csv`.

### Phase 2C — Single-File Validation & Multi-Band AWS S3 Cache
- [x] Sub-minute single-file validation: inspected live `_cal.asdf`, `_coadd.asdf`, and `_cat.parquet` schemas/dtypes (discovering `0.055"/px` L3 pixel scale, L2 `dq2` / absent `var_rnoise`, L3 absent `var_sky`, un-suffixed Prompt L4 Parquet schema, and local vs. remote `ASDFCutout(lite=False)` speed).
- [x] Build `scripts/fetch_stage2_targets.py` and cache `26` multi-band L2 + L3 + L4 products (`6.05 GB`, SHA-256 verified) directly from `s3://stpubdata/roman/public/` in `5m 18s` (`12–29 MB/s`).

### Phase 2D — Cutout Bundler & Commissioning Systematics QA
- [x] Build and validate `scripts/make_roman_cutout_bundle.py` (native `cutout.asdf`, `float32`-cast `cutout_science.fits`, empirical ePSF, `stpsf` baseline, and cross-matched Parquet catalog; `17.13 s` end-to-end on `NGC 1316` L3 `F158`).
- [x] Run `scripts/run_stage2_systematics_qa.py` measuring `WFI18` bottom rows & banding, `dumo` tails, empirical PSF FWHM across `14` L2/L3 images (directly detecting the Nov 5 AMS thermal bump on `NGC 300` and L3 Drizzle broadening), and matched-sky-$k$ 2D noise power spectra $P_1(k)$ + covariance inflation (`records/stage2_systematics_qa.csv`, `records/stage2_psf_qa.csv`, `records/stage2_noise_power_spectrum.csv`, `figures/stage2/qa_*.png`).

### Phase 2E — Exploratory Science Demos
- [x] `NGC 1316` & `Abell 3128` demo (`scripts/demo_ngc1316_lsb_gc_grism.py`): multi-band dust-to-NIR cutouts, $R^{1/4}$ SB profiles, `591`-source L4 Parquet GC/UCD diagnostic, and matched L2 `F158` vs. `G150` grism inspection (`records/stage2_ngc1316_demo.csv`, `figures/stage2/demo_ngc1316_lsb_and_gc.png`, `figures/stage2/demo_abell3128_g150_grism.png`).
- [x] `NGC 300` demo (`scripts/demo_ngc300_cmd_pixelcmd.py`): `22"` resolved disk zoom (`5" = 48 pc`), `15,247`-star resolved CMD, and PSF-matched inner-disk vs. outer-disk/halo pixel-CMD (`+0.958 mag` color shift; `records/stage2_ngc300_demo.csv`, `figures/stage2/demo_ngc300_cmd_and_pixelcmd.png`).

### Phase 2F — Stage 2 Documentation, Evidence Upgrade & Review Gate
- [x] Author `docs/demos/` (`index.md`, `systematics_qa.md`, `ngc1316_demo.md`, `ngc300_demo.md`), sync `docs/index.md`, `docs/reduction/index.md`, `docs/archive/index.md`, `docs/lessons.md`, and upgrade `docs/evidence/index.md` (`R017`–`R024`).
- [x] Complete 7-mode integrity review below and pass `ruff`, `build_flowcharts.py`, `sphinx-build -E -W --keep-going`, and `audit_docs_html.py`.

### Stage 2 Completion Review & 7-Mode Integrity Gate (`2026-12-09`)

| Mode | Status | Verification summary |
| --- | --- | --- |
| 1. Implementation bug | `CLEAR` | Dynamic `meta.wcsinfo.pixel_scale` fixed `0.11"` vs. `0.055"` L3 bug across all 4 scripts; `photutils 3.1.1` `x_centroid` and un-suffixed L4 Parquet columns fixed; every PNG visually inspected via `read_file`; `ruff`, `sphinx-build -E -W --keep-going`, and `audit_docs_html.py` pass cleanly. |
| 2. Hallucinated citation | `CLEAR` | Every MAST dataset ID, S3 URI, CRDS context (`roman_0104.pmap`), `romancal 1.2.0` metadata value, and SHA-256 hash recorded directly from live files in `/Users/shuang/data/roman/manifests/stage2_downloads_manifest.csv`. |
| 3. Hallucinated result | `CLEAR` | Every Stage 2 table and claim (`R017`–`R024`) transcribed verbatim from script-generated CSVs (`records/stage2_*.csv`) produced directly from the 26 cached ASDF/Parquet files. |
| 4. Shortcut reliance | `CLEAR` | Tested full end-to-end execution (MAST discovery → S3 fetch → `ASDFCutout(lite=False)` → `roman_datamodels` → `stpsf` → `pyarrow` Parquet cross-match) rather than relying on documentation examples. |
| 5. Bug-as-insight reframing | `CLEAR` | Caught our own hardcoded-`0.11"/px` L3 bug when L3 PSFs appeared `~350 mas` and verified `wcsinfo.pixel_scale = 0.055"/px` directly in ASDF metadata instead of misinterpreting the bug as anomalous Drizzle broadening. |
| 6. Methodology fabrication | `CLEAR` | Clearly distinguished quick-look L4 `SourceCatalog` CMD (`15,247` stars) and single-skycell `NGC 1316` profiles from publication crowded-field PSF photometry (`crowdphot`/DOLPHOT) and multi-skycell LSB background mosaics. |
| 7. Frame-lock | `CLEAR` | Flagged live commissioning limits directly from our data: single `4.58'` skycells cannot reach blank sky on `NGC 1316`, Nov 5 `NGC 300` has `+23%` wider `F062` PSF, L3 Drizzle inflates correlated sky noise `4.7–7.5×`, and `G150` is L1/L2-only with `2.6–2.9×` higher background. |

## Deep-Dive Validation Tests (Post-Stage 2)

- [x] **Test 1 — NGC 1316 L2 vs. L3 SBF & `isoster` residual optimization (`2026-12-10`)**:
  Swept 7 single-band `isoster 1.7.0` configs on centered unresampled L2 `WFI02` `F158` (`0017`/`0018`, `-37.8%` ripple RMS with `h = 3..8`, `astep = 0.05`, cubic in `1.02 s`), validated SBF normalization to `0.005 mag` via planted-SBF test, and measured NGC 1316 $\bar{m}_{F158} = 27.52\text{–}27.56 \pm 0.03$ AB on L2 auto & phase-aligned cross-power while quantifying the `+1.31 mag` `dumo` CR catastrophe and `-1.23 mag` L3 Drizzle collinearity failure (`docs/demos/ngc1316_sbf_test1.md`, `R027`–`R028`).
- [x] **Test 2 — Wide-field (`> 10'`) NGC 1316 LSB sky-anchoring & Euclid DR1 cross-check (`2026-12-10`)**:
  Stitched a `4 × 4` Roman L3 `F158` mosaic (`16.13' × 16.13'`, `24` seams med `0.00312 MJy/sr`), audited 6 raw un-SkyMatched L2 SCAs out to `24.7'`, and reprojected 3 Euclid DR1 Wide MER tiles (`NIR_H` & `VIS`, `99.9%–100%` coverage). Proved `romancal 1.2.0` `SkyMatch` preserves NGC 1316's halo within `0.05 mag` to `7.1'`, measured `0.009 AB mag` Roman–Euclid `F158`/`H_E` zero-point agreement (`30"–150"`), quantified Euclid's `H_E` (`-1.44..1.73 mag` upstream NISP) and `VIS` (`-2.04 mag` MER `BGSUB`) halo losses, and exposed Roman's commissioning single-zone L-flat `10" × 10"` floor (`25.66 AB` empirical vs. `30.34 AB` naive in `5001 s` L3; `docs/demos/ngc1316_lsb_test2.md`, `R029`–`R030`). Merged to `main` (`ccdc9f4`).
- [x] **Test 3 — `CrowdPhot.jl` vs. DOLPHOT 2.1 on NGC 300 (`2026-12-10`)**:
  Installed and benchmarked `CrowdPhot.jl` (`CrowdPhotCLI` Metal GPU, full `4088 × 4088` chip, `1,243,420` 3-band stars in `18m 43s`, `21.8×` faster/Mpx) against DOLPHOT 2.1 Roman (`1024 × 1024` `Force1=0` + `512 × 512` `Force1=1` ablation) and `romancal` L4 across 6 NGC 300 `WFI01` exposures (`0003/0004`, `F062/F158/F184`). Caught and documented DOLPHOT's `mid_time` ASDF bug, the `Force1 = 0` `objtype = 4` catastrophe (`92%` bright `F062` / `49%` bright `F158`, `+0.79–0.90 mag` bias), `Force1 = 1` rescue to `0.056–0.060 mag` NIR MAD, and `CrowdPhot`'s empirical PSF refinement advantage during the Nov 5 thermal bump (`docs/demos/ngc300_crowdphot_vs_dolphot_test3.md`, `R031`–`R032`). Merged to `main` (`7c2ed64`).

---

## Stage 3 — Reusable Roman WFI Agent Skills (Completed `2026-12-11`)

- [x] Interview user and lock modular 3-skill architecture (`roman-wfi-archive`, `roman-wfi-galaxies-sbf`, `roman-wfi-crowded-photometry`), public self-contained packaging (zero hardcoded local paths), and `~/.agents/skills/` symlinks.
- [x] Author `skills/roman-wfi-archive/` (`SKILL.md`, `references/asdf_and_parquet_schemas.md`, `references/commissioning_caveats.md`, `scripts/check_coverage.py`, `scripts/fetch_roman_s3.py`, `scripts/make_cutout_bundle.py`).
- [x] Author `skills/roman-wfi-galaxies-sbf/` (`SKILL.md`, `references/lsb_sky_and_isoster.md`, `references/sbf_and_pixel_cmd.md`, `scripts/stitch_skycells.py`, `scripts/measure_l2_sbf.py`, `templates/isoster_config_templates.py`).
- [x] Author `skills/roman-wfi-crowded-photometry/` (`SKILL.md`, `references/crowdphot_vs_dolphot.md`, `scripts/roman_asdf_to_dolphot_fits.py`, `templates/crowdphot_config.toml`, `templates/dolphot_roman_crowded.param`).
- [x] Live smoke-test every bundled script & template against real cached NGC 1316 / NGC 300 data (catching and fixing `asdf.open` on `ASDFCutout` output, `IsosterConfigMB` import, and `lsb_auto_lock_integrator="mean"`), verify zero `/Users/shuang` paths in `skills/`, and install symlinks into `~/.agents/skills/`.
- [x] Document Stage 3 in `skills/README.md`, `docs/skills/index.md`, `docs/index.md`, `docs/SPEC.md`, and `docs/evidence/index.md` (`R033`); pass `ruff`, `sphinx-build -E -W --keep-going`, and `audit_docs_html.py`.

### Stage 3 Completion Review & 7-Mode Integrity Gate (`2026-12-11`)

| Mode | Status | Verification summary |
| --- | --- | --- |
| 1. Implementation bug | `CLEAR` | Live smoke-testing caught and fixed `asdf.open` vs. `rdm.open` on `ASDFCutout` output in `make_cutout_bundle.py` and `IsosterConfigMB` + `lsb_auto_lock_integrator="mean"` in `isoster_config_templates.py`; all 6 scripts & templates pass live execution and Ruff checks; Sphinx builds 24 pages with 0 warnings and `audit_docs_html.py` passes. |
| 2. Hallucinated citation | `CLEAR` | All numerical benchmarks, CRDS contexts (`roman_0104.pmap`, `roman_0093.pmap`), S3 URIs, and tool behaviors are traced verbatim to `R001`–`R033` in `docs/evidence/index.md`. |
| 3. Hallucinated result | `CLEAR` | Every live smoke-test number (`183.27 mas`, `0.00026 MJy/sr`, `-0.0003/-0.0004 mag`, `507.3 MB`, `2.61 s`) was measured directly on execution (`2026-12-11`). |
| 4. Shortcut reliance | `CLEAR` | Executed every bundled script and template end-to-end on real cached Roman ASDF data rather than shipping untested snippets. |
| 5. Bug-as-insight reframing | `CLEAR` | Fixed real API errors in our own skill scripts immediately and clearly separated permanent WFI physics from Dec 2026 commissioning artifacts in every `SKILL.md`. |
| 6. Methodology fabrication | `CLEAR` | Documented exact software dependencies (`romancal 1.2.0`, `isoster 1.7.0`, `CrowdPhot.jl`, `DOLPHOT 2.1`) and retrieval/test dates explicitly in every skill header. |
| 7. Frame-lock | `CLEAR` | Explicitly flagged evolving commissioning limits (single-zone L-flats, static DOLPHOT STPSFs, L1/L2-only `G150` grism) so downstream agents re-check live headers rather than freezing Dec 2026 assumptions. |

## Fast-Turnaround Science Ideas

- [ ] **NGC 1316 (Fornax A) dust-obscured inner GCs & wide-halo compact stellar systems (Roman WFI + HST ACSFCS / Goudfrooij 2012)**:
  Combine Roman WFI's dust-penetrating NIR imaging (`F146`, `F158`, `F213`) and wide `0.281 deg²` FoV with published optical HST/ACS catalogs (`J/ApJS/221/13` Jordán et al. 2015; `J/ApJ/750/140` Goudfrooij 2012) and ground-based Gemini/GMOS + Washington catalogs (`J/MNRAS/461/4260` Sesto et al. 2016; `J/A+A/543/A131` Richtler et al. 2012) to (1) recover dust-obscured inner star clusters behind NGC 1316's prominent optical dust lanes using `isoster` multi-band residual maps, (2) measure optical-to-NIR GC SEDs and age/metallicity subpopulations (including the ~3 Gyr merger-formed clusters), and (3) map the wide-field GC/UCD spatial distribution well beyond the `3.4'` HST/ACS field (note: no HST image reprocessing in `roman_fun` Stage 2; catalog-level comparison only).

## Stage 3 — Reusable Roman Agent Skills (Future)

- [ ] Package verified Stage 1–2 workflows into portable skills under `skills/` for future Roman science projects.
