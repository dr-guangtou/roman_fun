# Project Agent Manual: `roman_fun`

Scientific knowledge base, working tools, and reusable skills for **Nancy Grace Roman Space
Telescope (Roman) Wide Field Instrument (WFI)** imaging and grism data (excluding the Coronagraph
Instrument).

At the start of every session, read `docs/SPEC.md`, `docs/lessons.md`, and `docs/todo.md`.

## Inherited Core Mandates

- **English only**: All code, documentation, commits, and logs must be in English.
- **Branch strategy**: Never work on `main`. Every task gets a feature branch (`task/<slug>`), and
  never merges into `main` without explicit user permission.
- **Spec-driven architecture**: Maintain `docs/SPEC.md` as the source of truth for scope, layout,
  and conventions. Update `docs/SPEC.md` before changing repository architecture.
- **Small-scale validation and measurement**: Validate queries, parsers, and data scripts at small
  scale (sub-minute) before full execution. Never estimate numbers that can be measured or read
  directly from official documentation or archive records.
- **Constraint persistence**: Persist every new standing rule ("always X", "never Y") to
  `GEMINI.md` immediately.
- **Code style**: Strict `snake_case` everywhere (never `camelCase`); use specific, complete words;
  avoid redundant comments that restate names.
- **Workflow discipline**: Track plans, progress, and completion reviews in `docs/todo.md`. Log
  mistakes and rationale in `docs/lessons.md`. Review 3–5 similar files before writing new code and
  perform an elegance check on non-trivial changes.
- **Python tooling**: Manage dependencies exclusively with `uv` (`uv sync --locked`, `uv add`,
  `uv run --locked ...`; never `pip`, `poetry`, or `conda`). Enforce linting and formatting with
  `pre-commit` + `Ruff`.

## Project-Specific Ground Rules

### 1. Scientific Scope & Primary Lens

- Focus strictly on **Roman WFI imaging and grism spectroscopy** (no Coronagraph Instrument).
- Primary science lens:
  - **Extragalactic galaxies and stellar systems**: extended and low-surface-brightness (LSB)
    galaxy structure, 2D surface-brightness modeling, compact stellar systems (globular clusters,
    ultra-compact dwarfs, dwarf galaxies), and synergy/comparison with **Euclid**, **Subaru/HSC**,
    and **Rubin/LSST**.
  - **Resolved and semi-resolved stellar populations**: spatially resolved color–magnitude diagrams
    (**CMD**), surface brightness fluctuations (**SBF**), and **pixel-CMD** analysis of nearby
    dwarf galaxies and stellar halos of massive galaxies.
  - **Core WFI imaging and slitless grism basics**: instrument parameters, survey definitions,
    `romancal` data reduction, ASDF data models, archive navigation, footprint checks, catalog
    cross-matching, and science-ready cutout/PSF/mask/variance retrieval.

### 2. Sources, Epistemology & Commissioning Discipline

- Primary authoritative sources:
  1. **Roman User Documentation (RDox)**: `https://roman-docs.stsci.edu/` (and official PDF exports
     from `https://roman-docs.stsci.edu/download-an-rdox-pdf`).
  2. **MAST Roman Archive Manual**:
     `https://outerspace.stsci.edu/spaces/Roman/pages/428055996/Roman+Archive+Manual`.
  3. **Roman Commissioning Tools** (Chun-Hao To):
     `https://chunhaoto.com/Roman_commissioning/` (including `roman_comm_footprint_L1.html`) and
     other vetted public community repositories (e.g., `spacetelescope/romancal`,
     `spacetelescope/roman_datamodels`, `spacetelescope/stpsf`, active astronomer tools on GitHub).
- **Separate four classes of statements explicitly in prose and tables**:
  1. **Nominal Phase-E / design specifications** (planned mission performance or baseline survey).
  2. **Current commissioning / early-release reality** (what is actually observed, calibrated, and
     released as of the stated retrieval date — always tag with retrieval date and `romancal`/CRDS
     version where available).
  3. **Our inferences, synthesis, and practical advice** (marked in a `note` or `tip` callout,
     never attributed to STScI or NASA).
  4. **Open questions and unverified gaps** (tracked explicitly rather than glossed over).
- Copy numbers, ASDF schema paths, column names, filter names, and query syntax verbatim from
  verified sources. When an external document contains an obvious error, record the corrected form
  and note what was fixed.
- Record every factual claim and quantitative benchmark in the claim–evidence ledger
  (`docs/evidence/index.md`) and apply the 7-mode integrity checklist
  (`docs/integrity_checklist.md`) at every stage gate.

### 3. Storage, Public Audience & External Data

- **Public-facing from day 1**: Write all prose in `docs/` cleanly for a public audience (ready for
  GitHub Pages later). Never commit personal tokens, credentials, local-only secrets, or private
  paths in prose.
- **No large files or archived source documents in Git**:
  - Never commit files larger than **100 MB** (enforced by `.pre-commit-config.yaml`), and never
    commit PDFs, ASDF/FITS data products, raw archive downloads, or SQLite full-text indexes.
  - Store all large external files under `/Users/shuang/data/roman/`:
    - `/Users/shuang/data/roman/sources/` — downloaded RDox PDFs, mirrored HTML/Markdown docs,
      commissioning papers, and retrieval manifests.
    - `/Users/shuang/data/roman/downloads/` — future Roman ASDF/FITS imaging, grism, and catalog
      downloads (Stage 2+).
    - `/Users/shuang/data/roman/index/` — local SQLite FTS search index over downloaded sources.
    - `/Users/shuang/data/roman/manifests/` — retrieval logs, SHA-256 checksums, and source
      provenance tables.
  - Small curated tables (below 5 MB) needed by documentation pages live in `records/` (CSV with a
    comment/metadata header or accompanying manifest recording source URL and retrieval date).
  - Mark `.venv/` with `xattr -w com.dropbox.ignored 1 .venv` whenever recreated so Dropbox never
    syncs virtual environment files.
- **Shell safety**: The shell may alias `cp` or `rm` to interactive/trash wrappers; use `/bin/cp`
  when copying files programmatically.

### 4. HTML Documentation (`note-style` v0.6)

- For science and technical HTML documentation, use `note-style` as defined in
  `docs/html_documentation_guide.md`. Its implementation uses Sphinx 9.1.1, MyST Markdown 5.2.0,
  customized Furo 2025.12.19, `sphinx-design` 0.8.0, bundled Source Sans 3 / Source Code Pro fonts
  (`docs/_static/fonts/`), and bundled MathJax 4.1.3 (`docs/_static/vendor/`).
- Content language is **English only**. Project context pages (`SPEC`, `lessons`, `todo`,
  `integrity_checklist`, `evidence/index`) appear in a dedicated **Project** sidebar group so
  knowledge-base pages stay clean.
- **Build & audit gates** (required before commits and stage deliveries):
  1. `uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html`
  2. `uv run --locked python scripts/audit_docs_html.py _build/html`
  3. `uv run --locked ruff check` and `uv run --locked ruff format --check`
- **LaTeX math hygiene**: Reserve inline math (`$...$`) for short symbols and scalar values. Place
  multi-term equations in display blocks (`$$ ... $$` or ```` ```{math} ````) with a blank line
  before and after (especially inside lists and callouts). Never use raw `|` inside Markdown table
  math (use `\lvert ... \rvert`). Use `postgresql` Pygments lexer for SQL/ADQL blocks containing
  `{placeholder}` braces.
- When presenting updated documentation to the user, serve `_build/html` cleanly and open
  `index.html` (or report the verified build and entry point clearly).

### 5. Flowcharts & Figures

- **Method & pipeline flowcharts**: TikZ sources in `scripts/flowcharts/` sharing
  `scripts/flowcharts/flowchart_style.tex` (Okabe–Ito colorblind-safe palette), compiled via
  `uv run --locked python scripts/build_flowcharts.py` to 300 dpi **PNG** in
  `figures/flowcharts/`. Never commit intermediate `.pdf`/`.aux`/`.log` build files. Every text
  element starts with a capital letter and never touches borders or arrows.
- **Data figures (Stage 2+)**: Publication-ready PNG only (`text.usetex=True`, Crameri `cmcrameri`
  scientific colormaps, explicit scale bars and units, no overlapping labels).

### 6. Interactive Interview, Staged Execution & Git Status

- **Interview before planning**: Before drafting any new stage plan, implementation architecture,
  or analysis pipeline, interview the user interactively (one question at a time) and proactively
  surface scientific, detector-physics, archive, and engineering pitfalls.
- **Reusable skills (`skills/`)**: Reserve `skills/` for portable Roman agent skills (e.g., archive
  query, footprint lookup, ASDF/cutout workflow), authored in Stage 3 only after Stage 1–2 verify
  real documentation and live archive/data behavior.
- **Always report Git branch status**: End every response with the current Git branch name,
  commits ahead/behind `main`, working-tree cleanliness, and remote sync status when relevant.
