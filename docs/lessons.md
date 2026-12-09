# Lessons Learned

This log records repository mistakes, archive pitfalls, tooling quirks, and architectural
decisions together with their rationale. Review this file at the start of every session.

## 2026-12-09 — Stage 0 Initialization & Inherited Guardrails

- **Separate nominal Phase-E specs from commissioning reality**: During early Roman commissioning
  and initial science releases, RDox documents often describe nominal Phase-E performance and
  survey architectures alongside evolving commissioning calibrations. Every numerical specification,
  footprint summary, and calibration status must carry an explicit tag (*Nominal Phase-E* vs.
  *Commissioning state as of YYYY-MM-DD*) and source URL/PDF page.
- **Expect heavy MAST traffic and timeouts**: Early Roman archive traffic frequently causes
  `astroquery.mast` and HTTP requests to time out or return transient errors. All Stage 1–2 fetch
  and query utilities must use explicit timeouts, bounded retries with exponential backoff, polite
  request pacing, and local caching under `/Users/shuang/data/roman/`.
- **Keep Dropbox and Git free of large data and virtual environments**: Roman ASDF files and
  complete RDox PDF archives are large. Store all downloaded PDFs, mirrored docs, SQLite search
  indexes, and ASDF/FITS products under `/Users/shuang/data/roman/`, enforce a 100 MB pre-commit
  hook, and apply `xattr -w com.dropbox.ignored 1 .venv` whenever `.venv` is recreated.
- **Guard MyST math rendering explicitly**: Missing blank lines around `$$ ... $$` blocks inside
  lists or callouts, or raw `|` pipes inside Markdown table math, silently break MyST `dollarmath`
  with zero Sphinx warnings. Always run `scripts/audit_docs_html.py _build/html` alongside the
  `-E -W --keep-going` Sphinx build gate.
- **Avoid shell `cp`/`rm` aliases**: Local shells may alias `cp` or `rm` to interactive or trash
  wrappers; use `/bin/cp` in scripts and setup commands.

## 2026-12-09 — Stage 1 Documentation & Commissioning Research Lessons

- **Live RDox HTML beats archived Box PDFs during commissioning**: The latest downloadable SOC
  RDox PDF (`2026F`) is dated `2026-08-24` (pre-launch), whereas live HTML pages on
  `roman-docs.stsci.edu` include critical `2026-12-08` Commissioning Datasets, Commissioning Data
  Considerations, and Known Issues pages. Mirroring live RDox HTML into
  `/Users/shuang/data/roman/sources/rdox_html/` and indexing it in SQLite FTS5 captures current
  reality cleanly.
- **Chun-Hao To's `roman_comm_footprint_L1.html` embeds the full machine-readable L1 sky grid**:
  Parsing its embedded `META`, `COMBOS`, `TBINS`, `PROG_TITLES`, `CELLS`, and `SURVEYS` arrays
  directly yields exact commissioning sky areas (`258.195 deg²`), per-filter exposure depths, and
  Rubin DP2 / Euclid DR1 / DESI DR1 overlap areas without hammering MAST.
- **Never trust default MAST queries for commissioning data**: MAST omits commissioning programs
  unless `program_category="COM"` or explicit Program IDs are supplied. Always use
  `MastMissions(mission='roman_wfi')` (`astroquery >= 0.4.12`) and resolve AWS S3 URIs
  (`s3://stpubdata/roman/`) for resilient streaming and `ASDFCutout(..., lite=False)`.
- **Always visually inspect compiled TikZ PNGs and use relative `positioning` anchors**: Hardcoded
  `y`-coordinates in the first draft of `wfi_data_reduction_pipeline.tex` caused subtle bus/box
  overlaps caught immediately on PNG inspection; switching to relative `below=... of ...` anchors
  eliminated overlaps across all three flowcharts.
