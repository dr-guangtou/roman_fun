# roman_fun

A structured scientific knowledge base, reproducible utility scripts, and (future) reusable agent
skills for using **Nancy Grace Roman Space Telescope (Roman) Wide Field Instrument (WFI)** imaging
and slitless grism data.

## Focus

- **Instrument & data**: Roman WFI imaging (18 H4RG-10 SCAs, F062–F213 + F146) and grism
  spectroscopy (excluding the Coronagraph Instrument).
- **Primary science lens**:
  - Extragalactic galaxies and stellar systems (extended/low-surface-brightness structure, 2D
    modeling, compact sources such as globular clusters, UCDs, and dwarf galaxies, and synergy
    with Euclid, Subaru/HSC, and Rubin/LSST).
  - Spatially resolved stellar populations (CMDs) and semi-resolved stellar populations (surface
    brightness fluctuations / SBF and pixel-CMD analysis) in nearby dwarfs and massive-galaxy
    stellar halos.
- **Archive & workflows**: Footprint and depth tracking during commissioning and early science,
  coordinate coverage checks, catalog cross-matching, and science-ready cutout/PSF/variance/mask
  workflows in native ASDF format.

## Building the Documentation

This repository uses the `note-style` v0.6 standard (Sphinx + MyST Markdown + customized Furo).

```sh
uv sync --locked
uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html
uv run --locked python scripts/audit_docs_html.py _build/html
uv run python -m http.server 8765 --directory _build/html --bind 127.0.0.1
```

Open `http://127.0.0.1:8765/index.html` to browse the site locally.

## External Storage

Large files (downloaded RDox PDFs, mirrored official docs, SQLite search index, and future Roman
ASDF/FITS data products) are stored outside Git under `/Users/shuang/data/roman/`. Only concise
structured notes, curated small tables (`records/`), TikZ flowchart sources, and code live in this
repository.
