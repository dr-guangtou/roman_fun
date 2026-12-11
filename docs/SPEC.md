# Specification

This document is the source of truth for the architecture, scope, evidence standards, and
publishing profile of `roman_fun`. Update this page before changing the repository layout or
documentation conventions, and record the rationale in [Lessons](lessons.md) or the
[To-do list](todo.md).

## Purpose and Scope

`roman_fun` builds a rigorous, source-grounded knowledge base and practical toolkit for scientific
use of **Nancy Grace Roman Space Telescope (Roman) Wide Field Instrument (WFI)** imaging and
slitless grism data. The Coronagraph Instrument (CGI) is explicitly out of scope.

The knowledge base covers general WFI fundamentals and prioritizes two interconnected science
regimes:

1. **Extragalactic galaxies and stellar systems**: extended and low-surface-brightness (LSB)
   galaxy morphology, 2D surface-brightness modeling, compact stellar systems (globular clusters,
   ultra-compact dwarfs, dwarf galaxies), and direct comparison/synergy with **Euclid** (VIS +
   NISP), **Subaru/HSC**, and **Rubin/LSST**.
2. **Resolved and semi-resolved stellar populations**: spatially resolved color–magnitude diagrams
   (**CMD**), surface brightness fluctuations (**SBF**), and **pixel-CMD** analysis of nearby dwarf
   galaxies and the stellar halos of massive galaxies.

This science lens directly guides which WFI detector and pipeline systematics receive deep
treatment: undersampled PSF modeling across 18 SCAs, interpixel capacitance (IPC) and resampling
noise correlation (critical for SBF and pixel-CMD variance), count-rate nonlinearity (CRNL),
brighter-fatter effect (BFE), persistence, $1/f$ noise, ramp fitting and cosmic-ray jump detection,
sky background/zodiacal/stray-light flatness, ghosts, and slitless grism spectral contamination.

## Authoritative Sources & Epistemic Tagging

| Source tier | Resource | How stored & cited |
| --- | --- | --- |
| Primary official docs | Roman User Documentation (RDox), `https://roman-docs.stsci.edu/` and official PDF exports (`download-an-rdox-pdf`) | Archived locally in `/Users/shuang/data/roman/sources/rdox/`; cited with document title, section/page, URL, and retrieval date |
| Primary archive manual | MAST Roman Archive Manual, `https://outerspace.stsci.edu/spaces/Roman/pages/428055996/Roman+Archive+Manual` | Mirrored/archived in `/Users/shuang/data/roman/sources/mast/`; cited with page title, URL, and retrieval date |
| Commissioning & footprint tools | Chun-Hao To's Roman Commissioning Tools (`https://chunhaoto.com/Roman_commissioning/`, `roman_comm_footprint_L1.html`) and related mission status pages | Recorded with snapshot date and URL; small metadata tables saved to `records/` |
| Active software & community repos | Official STScI repos (`romancal`, `roman_datamodels`, `stpsf`, `romanisim`, `rad`) and vetted public astronomer repos on GitHub | Cited by repository URL, tag/commit hash, and date inspected |
| Peer-reviewed / Euclid comparison | Published Roman WFI instrumentation/survey papers and verified `euclid_fun` / Euclid DR1 documentation | Listed in `references/roman_wfi.bib` and `docs/references/index.md` with DOI/arXiv/URL |

Because Roman is actively transitioning through commissioning and early science data releases,
every page and table MUST distinguish four statement types:

1. **Nominal Phase-E specification**: planned baseline performance or survey design.
2. **Current commissioning / early-release state**: measured performance, active calibration
   status, software (`romancal`/CRDS) version, and live archive coverage as of a recorded date.
3. **Our synthesis and practical advice**: explicitly placed in `note`/`tip` callouts or labeled
   as guidance, never attributed to STScI or NASA.
4. **Open questions**: unresolved commissioning caveats or unverified workflows tracked openly.

## Staged Roadmap

- **Stage 0 (Repository initialization & planning)**: Establish feature branch, `uv` + `Ruff` +
  size-guard pre-commit, `note-style` v0.6 Sphinx skeleton, TikZ flowchart pipeline, external
  storage under `/Users/shuang/data/roman/`, context documents, and locked Stage 1 research plan.
- **Stage 1 (Knowledge base & documentation research)**: Patiently fetch, archive, index (local
  SQLite FTS), and study RDox PDFs/docs, the MAST Roman Archive Manual, Chun-Hao To's
  commissioning tools, and active public GitHub repositories; run lightweight, timeout-tolerant
  read-only checks of archive/footprint endpoints (no large downloads); publish full topic chapters,
  TikZ pipeline/decision flowcharts, Euclid comparison tables, bibliography, and claim–evidence
  ledger.
- **Stage 2 (Hands-on archive, ASDF & cutout demos)**: Validate live MAST / AWS S3 / `astroquery`
  queries with timeout/retry resilience, inspect real WFI Level-2 (`cal`) and Level-3 (`coadd`)
  ASDF products, build reproducible cutout + variance + mask + weight + PSF + catalog workflows on
  real commissioning/early-science fields, and verify detector/PSF/background systematics directly.
- **Stage 3 (Reusable Roman agent skills)**: Package the verified Stage 1–2 and Tests 1–3 workflows
  into three portable, self-contained, public-ready agent skills under `skills/`
  (`roman-wfi-archive`, `roman-wfi-galaxies-sbf`, and `roman-wfi-crowded-photometry`), each with
  `SKILL.md`, focused `references/`, standalone CLI `scripts/` / `templates/`, zero hardcoded local
  paths, and live smoke-test verification (optionally symlinked into `~/.agents/skills/`).

## Repository Layout

```text
roman_fun/
  README.md, GEMINI.md, CLAUDE.md, AGENTS.md, LICENSE
  pyproject.toml, uv.lock              uv environment (docs, dev; later data/roman groups)
  .pre-commit-config.yaml              Ruff check/format + 100 MB file-size guard
  references/roman_wfi.bib             BibTeX of official docs, commissioning papers, and references
  records/                             Small curated CSV/JSON tables (< 5 MB) with provenance headers
  scripts/
    build_flowcharts.py                Compiles scripts/flowcharts/*.tex -> figures/flowcharts/*.png
    audit_docs_html.py                 Post-build HTML math hygiene & bundled asset audit
    flowcharts/                        TikZ sources + shared flowchart_style.tex
  figures/flowcharts/                  Rendered 300 dpi PNG flowcharts
  skills/                              Reserved for Stage 3 reusable Roman agent skills
  docs/                                Sphinx + MyST + customized Furo knowledge base (note-style v0.6)
    conf.py, mathjax_config.js, _static/, _templates/, html_documentation_guide.md
    index.md, start_here.md, glossary.md
    instrument/                        WFI optics, 18 H4RG-10 SCAs, filters, grism, sensitivity
    surveys/                           Core Community Surveys, commissioning & early-science status
    reduction/                         romancal L1->L2->L3 pipeline, ASDF data models, calibration
    systematics/                       Background, ghosts/stray light, CRs, persistence, IPC/BFE/CRNL, PSF
    archive/                           MAST archive, AWS S3, footprint/depth checks, cutouts, cross-match
    science/                           LSB/2D modeling, compact sources, resolved CMD, SBF & pixel-CMD
    comparison/                        Roman WFI vs. Euclid (VIS/NISP), HST, JWST, Rubin/LSST
    references/                        Source inventory, RDox PDF catalog, GitHub ecosystem, bibliography
    evidence/                          Claim-evidence traceability ledger
    SPEC.md, lessons.md, todo.md, integrity_checklist.md
```

## External Storage Layout (Outside Git & Dropbox)

All large files and mirrored documentation live under `/Users/shuang/data/roman/`:

```text
/Users/shuang/data/roman/
  sources/                             Downloaded RDox PDFs, mirrored Archive Manual & docs
  index/                               Local SQLite FTS5 index over extracted source text
  downloads/                           Stage 2+ Roman ASDF/FITS imaging, grism, and catalog files
  manifests/                           Retrieval logs, URLs, timestamps, and SHA-256 checksums
```

## Documentation Profile (`note-style` v0.6)

- **Standard**: `note-style` v0.6 (`docs/html_documentation_guide.md`, excluded from build).
- **Stack**: Sphinx `9.1.1`, MyST parser `5.2.0`, Furo `2025.12.19`, Sphinx Design `0.8.0`,
  bundled Source Sans 3 + Source Code Pro (`docs/_static/fonts/`), bundled MathJax 4.1.3
  (`docs/_static/vendor/`). Dark-first theme with saved light/dark toggle; English only.
- **Build & audit gates**:
  - `uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html`
  - `uv run --locked python scripts/audit_docs_html.py _build/html`
  - Entry point: `_build/html/index.html`.
- **Search scope**: Sphinx search covers this HTML book; local source-document search (Stage 1)
  uses a dedicated SQLite FTS5 CLI script over `/Users/shuang/data/roman/sources/`.
- **Public readiness**: Written for a public audience from day 1; GitHub Pages deployment can be
  added cleanly once Stage 1 content is reviewed.

## Figures & Flowcharts

- TikZ flowcharts use `scripts/flowcharts/flowchart_style.tex` (Okabe–Ito colorblind-safe palette)
  and compile to 300 dpi PNG in `figures/flowcharts/` via `scripts/build_flowcharts.py`.
- Data figures (Stage 2+) use `text.usetex=True`, Crameri `cmcrameri` colormaps, and PNG output.
