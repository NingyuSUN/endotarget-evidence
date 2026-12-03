# Source and execution provenance

The published repository retains the original scientific results and the evidence
needed to distinguish recorded analyses from later documentation changes. This page
records every change made to the published history and what each change means for
the verification records.

## Commit identifiers

The published history has been rewritten more than once. Every rewrite kept the
commit sequence, timestamps and scientific content. The complete original history
is kept by the maintainer as a verified local Git bundle.

- **14 October 2026.** The descriptions of 45 commits were standardized in English.
  Only commit messages and parent identifiers changed; every Git tree was preserved.
- **15 October 2026.** Content not intended for publication was removed from every
  commit (see below). Git trees therefore changed, and every commit identifier
  changed again.
- **15 October 2026, later.** The author and committer identity of every commit was
  set to the maintainer's GitHub-linked address. Trees, messages and timestamps were
  unchanged; commit identifiers changed, and the commit map was updated.

The [commit map](../receipts/publication_commit_map.tsv) links each identifier in
historical execution records to its corresponding published commit. The
`original_tree` column is the Git tree of the original, unpublished version. A
mapped commit is the published counterpart of that version, not evidence that a new
analysis was run under its new identifier. Older published commit URLs no longer
resolve. Use the mapped identifier to inspect a historical file at
`https://github.com/NingyuSUN/endotarget-evidence/blob/<published_commit>/<path>`.

## 15 October 2026 history revision

Applied identically to every commit:

- Internal planning, progress, working-state and server-access documents, and three
  host permission probe receipts, were removed. Earlier versions of the research-brief
  PDF were removed; the current PDF was rendered again from the current brief.
- The analysis host name, account name and project root were replaced with the
  neutral placeholders `SRV01`, `analyst` and `/home/analyst/te` in every file,
  file name and commit message.
- Links to removed documents were unwrapped, and two figure files were renamed to
  `scripts/render_summary_figures_v1.py` and `receipts/summary_figures_v1.json`.

**Consequence for hash verification.** SHA-256 values in receipts were not edited.
For files whose published bytes changed in this revision — including scripts and
method documents referenced by the scientific freezes — the recorded hashes refer to
the original bytes and cannot be checked against this public history. The original
bytes are retained in the maintainer's local bundle. The
[revision verification record](../receipts/publication_history_revision_2026-10-15.json)
lists, per commit, which files changed, and confirms that each frozen file differs
from its original only by the placeholder substitution and that no other file was
altered. Scientific numbers, candidate lists and figures were not changed.

## Current documentation

The repository homepages, method card, reproduction guide, evidence index and
research brief present the completed study.

- Learning-status annotations were rewritten as neutral interpretation notes in
  editable documentation. The nine documents recorded by the scientific freezes or
  the M0 gate decision, and the generated reports, keep their original wording.
- [results_summary_en.md](../reports/results_summary_en.md) adds an English summary
  of the generated bilingual replication report, including two interpretation notes
  derived from the reported numbers. It contains no new analysis.
- The generated replication reports list a removed working-state note as a build
  input; their receipts keep its recorded hash.
- **27 October 2026.** The method card, research brief and results summary were
  extended with the four prespecified follow-on analyses completed on 26–27 October
  2026: the phase positive control, the minimum detectable effect analysis, the
  secretory program disease contrast and the cohort extension metadata audit. Every
  number is copied from those analyses' results reports and receipts. The brief PDF
  was rendered again from the updated source under a new
  [rendering record](../receipts/publication_brief_pdf_2026-10-27.json); the
  15 October record is retained unchanged. No v1 number, candidate list or figure
  changed.
- **28 October 2026.** A [citation file](../CITATION.cff) and a
  [GitHub Actions workflow](../.github/workflows/ci.yml) were added. The workflow
  runs the synthetic unit tests through `scripts/run_unit_tests.py` with the
  checkout bind-mounted at the documented project path, skipping by name, with the
  reason printed, the delivery-boundary tests that read the original delivery
  commit `4cc7580` (pre-revision history; published counterpart `4c18c08`) and
  the one test that calls a host-specific interpreter; no test was modified and
  no check was relaxed. A Markdown link check (`scripts/check_markdown_links.py`)
  covers the current documents and skips the historical copies under
  `docs/archive/`.
- **30 October 2026.** A summary figure of the follow-on analyses
  (`reports/figures/follow_on_summary_v1.svg`) was rendered from the published
  summaries and receipts by a standard-library script with its own
  [receipt](../receipts/summary_figure_follow_on_v1.json); a changelog and a
  citation section were added to both README homepages, and the evidence index
  gained rows for the follow-on analyses. The figure renderer and the link
  checker take a `--root` argument so that boundary tests
  (`tests/test_render_summary_figure_follow_on.py`,
  `tests/test_check_markdown_links.py`) can exercise them on temporary copies;
  the renderer refuses inputs that disagree with each other or with the frozen
  results. No scientific value changed.
- **2 November 2026.** The two-cohort combined bound was added as a fifth follow-on
  analysis: protocol, configuration, code and tests committed first (51f35a5),
  freeze receipt second, then one local run on the pinned per-gene MDE tables with
  the v1 runtime's NumPy and SciPy versions, with results receipt, report and
  documentation updates. No v1 or earlier follow-on artifact changed; the research
  brief keeps its 27 October wording and date.
- **2 November 2026, later.** Two further prespecified analyses: the stromal-state
  composition test and the genetic set-level test. Order: protocols, configurations,
  code, tests and the published gene sets committed (3b6f84f; the composition
  configuration's design-matrix pins corrected to line-ending-normalized hashes in
  aae7faf), freeze receipts committed (c8eb0db), one local run each, then results
  receipts, reports and documentation. Hashes of text inputs in these analyses are
  computed with CRLF normalized to LF (`scripts/followon_freeze.py`) so that pins agree
  between Windows and Linux checkouts.
- **2 November 2026, literature.** `reports/literature_context.md` positions the results
  among published eutopic endometrium studies. Full texts were downloaded through Europe PMC
  and NCBI PMC into the git-ignored `reference/papers/` folders with per-attempt receipts in
  `manifests/literature_receipts.tsv`; claims are marked as read from a local full text or
  from a PubMed abstract only. Third-party copies are not committed.
- **2 November 2026, bulk replication.** The frozen single-cell programs and lists were taken
  into public bulk eutopic cohorts (GSE51981, GSE6364; GSE141549 downloaded, not analyzed).
  Order: metadata audit and sample manifests, protocol, configuration, code and tests
  committed (fabaa25), freeze receipt (6ec376d), expression matrices downloaded on the
  analysis host with a data receipt, one run (ba9af24). Two defects found afterwards were
  each handled by a separately frozen correction run rather than by altering the published
  run: the variance-moderation sign error (freeze dd640c5, outputs 68a6ded) and the GSE6364
  phase regular expression that had dropped 17 mid-secretory samples (code a606ade, freeze
  020b48a, outputs cd81934). All three runs' outputs and receipts are published; the
  results report states which numbers come from which run.
- **2 November 2026, published signatures.** The reverse test: four whole-tissue disease
  signatures from publisher supplements (downloaded on the analysis host through Europe PMC
  with receipts in `manifests/literature_receipts.tsv`, built into Ensembl gene sets with the
  pinned HGNC set) tested in the single-cell stromal results. Order: supplement receipts, built
  sets, protocol, configuration, code and tests committed (a185b41), freeze receipt (fb82ac3),
  one run on the analysis host against the receipted pseudobulk counts, outputs and results
  receipt (92cade0), report and documentation.
- **Public hygiene & script hardening addendum.** Two residual workstation strings in
  `reports/mde_analysis/v1_discovery_provenance.json` were replaced with the `/home/analyst/te`
  placeholder (leaving historical `receipts/mde_analysis_results.json` hashes as the original
  execution record, matching the 15 October convention above). In `v2/scripts/`, hardcoded
  local GTEx CLI / `uv` paths in `evaluate_locked.py` were replaced with `shutil.which("uv")`,
  `ENDOTARGET_GTEX_CLI`, and a public GTEx v10 REST fallback; `test_genetic_set_enrichment`
  explicitly distinguishes `expr_matched_perm_p` vs `unmatched_perm_p`; and `endotarget_lib.py`
  fixes the `rho <= 1e-6` multi-sample diagonal whitening identity (`W_half[idxs, idxs] = 1.0`).
  All original Stage 1–3 receipts (`v2/receipts/protocol_freeze.json`,
  `v2/receipts/prediction_seal.json`, `v2/receipts/external_cohorts_data.json`, and
  `v2/receipts/locked_evaluation_v2.json`), candidate tables, evaluation summaries, and figures
  are preserved byte-identical; post-seal script SHA-256s are recorded in
  [v2/receipts/public_sanitization_addendum.json](../v2/receipts/public_sanitization_addendum.json).

Some frozen documents include status statements and relative links appropriate to
their original version; they are not current execution instructions. The
[documentation index](README.md) links to the current research and reproduction
entry points.

## Verification scope

Historical receipts retain their original source identifiers and hashes. In
particular, `local_delivery_verification.json` and the prior PDF receipt describe
the files present at their recorded time; they do not verify the edited current
homepages or research brief. The 15 October 2026 PDF has its own
[rendering record](../receipts/publication_brief_pdf.json); the current PDF,
rendered on 27 October 2026, has a
[separate record](../receipts/publication_brief_pdf_2026-10-27.json).

The original `verify_local_delivery.py` also checks original Git ancestry and file
hashes. Neither is preserved in the published history, so running that checker on
a published clone is not a supported validation. Its original checks have not been
relaxed or represented as passing. Reproducing the historical check requires the
original Git lineage and its complete artifact set, which the maintainer retains
locally.

None of these revisions refit statistical models, altered candidate lists,
regenerated scientific figures or added biological evidence. The scientific
limitations remain as reported.
