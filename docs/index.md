# Roman WFI knowledge base

How do we navigate, understand, and rigorously analyze imaging and slitless grism data from the
**Nancy Grace Roman Space Telescope (Roman) Wide Field Instrument (WFI)**? This knowledge base
organizes official STScI documentation, MAST archive manuals, commissioning tools, and vetted
community software with every quantitative claim traced to its primary source.

:::{note}
**Project status (Stage 0 — Initialized 2026-12-09)**: The repository structure, `note-style` v0.6
documentation build, external storage layout, and Stage 1 research plan are in place. Section
pages below are currently Stage 0 placeholders ready to be populated during Stage 1. See
{doc}`todo` for the phased Stage 1 research plan.
:::

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Start here
:link: start_here
:link-type: doc

Purpose, science emphasis, epistemic tagging (nominal vs. commissioning), and navigation routes.
:::

:::{grid-item-card} WFI instrument
:link: instrument/index
:link-type: doc

Optical design, 18 H4RG-10 SCAs, imaging filters, slitless grism, and readout modes.
:::

:::{grid-item-card} Surveys & commissioning
:link: surveys/index
:link-type: doc

Core Community Surveys, current commissioning observations, footprint, and depth status.
:::

:::{grid-item-card} Data & reduction
:link: reduction/index
:link-type: doc

Native ASDF data models (Level-1 to Level-4), `romancal` pipelines, and calibration products.
:::

:::{grid-item-card} Systematics & caveats
:link: systematics/index
:link-type: doc

Background, ghosts, stray light, cosmic rays, persistence, IPC, BFE, CRNL, PSF, and grism limits.
:::

:::{grid-item-card} Archive & access
:link: archive/index
:link-type: doc

MAST, AWS S3, coordinate coverage checks, catalog cross-matching, and science-ready cutouts.
:::

:::{grid-item-card} Science workflows
:link: science/index
:link-type: doc

LSB & 2D galaxy modeling, compact sources, resolved CMDs, semi-resolved SBF, and pixel-CMDs.
:::

:::{grid-item-card} Euclid comparison
:link: comparison/index
:link-type: doc

Side-by-side comparison of Roman WFI with Euclid (VIS/NISP), HST, JWST, HSC, and Rubin/LSST.
:::

:::{grid-item-card} References & tools
:link: references/index
:link-type: doc

RDox PDF catalog, MAST Archive Manual, Chun-Hao To's commissioning tools, and GitHub ecosystem.
:::

:::{grid-item-card} Glossary
:link: glossary
:link-type: doc

Roman WFI, ASDF, `romancal`, and MAST acronyms and definitions.
:::
::::

```{toctree}
:hidden:
:caption: Guide

start_here
instrument/index
surveys/index
reduction/index
systematics/index
archive/index
science/index
comparison/index
```

```{toctree}
:hidden:
:caption: Reference

references/index
glossary
```

```{toctree}
:hidden:
:caption: Project

SPEC
todo
lessons
integrity_checklist
evidence/index
```
