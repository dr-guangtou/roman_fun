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
