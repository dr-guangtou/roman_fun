# Scientific Integrity & Review Checklist

Verification gates for `roman_fun`, adapted from the 7-mode AI research failure taxonomy
(Lu et al. 2026, *Nature* 651, 914–919) and carried forward from `muse_fun` and
`star_forming_clusters`.

:::{note}
Run this checklist at the close of every stage (Stage 1 documentation synthesis, Stage 2 live
archive/ASDF validation, Stage 3 reusable skill packaging) before promoting claims into
{doc}`evidence/index` or requesting merge approval. Every mode must be marked `CLEAR`, `FIXED`,
or `OVERRIDDEN` with written rationale.
:::

## The 7-Mode Blocking Integrity Gate

| # | Failure mode | Manifestation in Roman WFI knowledge-base & data work | Mandatory check in `roman_fun` |
| --- | --- | --- | --- |
| 1 | **Implementation bug passing self-review** | Wrong WCS/SCA indexing (1-indexed `WFI01`–`WFI18` vs. 0-indexed), wrong ASDF schema path, unit mismatch (DN/s vs. MJy/sr vs. e-/s), or silent math-rendering failure in Sphinx HTML | Verify all code/query snippets against live schemas or official docs; pass `ruff`, `sphinx-build -E -W --keep-going`, and `scripts/audit_docs_html.py` |
| 2 | **Hallucinated citation** | Non-existent RDox page, broken STScI URL, wrong paper year/DOI, or misattributed STScI policy | Verify every RDox section/PDF page, MAST Archive Manual URL, GitHub commit/tag, and paper DOI directly from archived local copies before citing |
| 3 | **Hallucinated experimental or numerical result** | Guessing filter pivot wavelengths, PSF FWHM, pixel scale, read noise, survey areas, or commissioning depth/footprint counts from memory | Every reported number must trace verbatim to an archived source in `/Users/shuang/data/roman/sources/` or a curated table in `records/`, recorded in {doc}`evidence/index` |
| 4 | **Shortcut reliance** | Relying on one outdated pre-launch summary or blog post instead of primary RDox + Archive Manual + `romancal` source, or assuming HST/JWST FITS habits transfer directly to Roman ASDF | Cross-check critical claims across at least two independent primary sources (e.g., RDox + `romancal`/`roman_datamodels` code + MAST Archive Manual) |
| 5 | **Bug-as-insight reframing** | Mistaking a commissioning artifact (uncalibrated flat, persistence ghost, transient MAST timeout, provisional zero point, or resampling correlation) for permanent telescope performance | Check commissioning release notes, CRDS context, and `romancal` version first; explicitly separate commissioning issues from intrinsic hardware physics |
| 6 | **Methodology fabrication** | Documenting cutout, PSF, sky-subtraction, or cross-match recipes that were never verified against actual API signatures, ASDF tree structures, or live MAST endpoints | Tag every Stage 1 recipe as *Documented (untested live)* until Stage 2 executes and verifies it on real commissioning/early-science data |
| 7 | **Frame-lock at early stage** | Treating pre-launch Phase-E survey designs or Euclid analogies as guaranteed Roman commissioning behavior, or over-promising SBF/LSB/CMD precision before measuring IPC/sky/CRNL | Run an explicit caveat audit at each stage comparing nominal specs against actual commissioning limits and Euclid/JWST lessons |

## Claim–Evidence Traceability

Before promoting any quantitative specification, pipeline behavior, or archive fact into a chapter
summary or skill, record four items in {doc}`evidence/index`:

1. **Claim ID & statement**: Exact number, unit, and epistemic tag (*Nominal Phase-E* vs.
   *Commissioning state as of YYYY-MM-DD*).
2. **Primary source**: Archived RDox PDF (document + page), official URL + retrieval date, or
   GitHub repository + commit/tag.
3. **Local record**: Path in `records/` (if tabulated) or `/Users/shuang/data/roman/manifests/`.
4. **Verification status**: `Documented (Stage 1)` vs. `Verified live on data (Stage 2)`.
