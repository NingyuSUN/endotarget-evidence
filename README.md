<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="EndoTarget Evidence ranks endometriosis lesion signals. All 13 naive bulk hits failed matched host control, and the integrated ranking gained 31.4 percentage points in cross-cohort direction agreement." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/endotarget-evidence/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/endotarget-evidence/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="Repository checks" /></a>
  <a href="docs/LOCAL_EXECUTION.md"><img src="https://img.shields.io/badge/Nextflow-25.10.2-197A56?labelColor=03522D&amp;style=flat-square" alt="Nextflow 25.10.2" /></a>
  <a href="receipts/local_primary_container_replay.json"><img src="https://img.shields.io/badge/Docker-primary_replay-03522D?labelColor=03522D&amp;style=flat-square" alt="Docker primary replay" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center"><strong>English</strong> | <a href="README.zh-CN.md">简体中文</a></p>

EndoTarget aggregates single-cell counts by donor and tissue site, then freezes endometriosis candidate rankings
before testing them in external cohorts.
With unaffected peritoneum as the control, **all 13 naive bulk hits failed the host-control criterion**,
and **RUNX1** was the only gene to pass all four prespecified evidence gates.

## Key Findings

| Question | Reported result | Comparison |
|---|---|---|
| Does a disease signal replicate in uterine stroma? | **0 genes** at BH q < 0.05 | Pooled proliferative-phase eutopic stroma, 22 discovery and 22 external donors |
| Does lesion expression reflect the biopsy site? | **13/13** naive bulk hits failed the host-control criterion | Peritoneal lesion vs patient endometrium, then lesion vs matched unaffected peritoneum |
| Which ranking transfers under host control? | **+31.4 percentage points** [95% CI +8.2, +46.5] | Paired-subject bootstrap difference in top-20 direction agreement, integrated ranking vs naive expression |
| Does the integrated program separate tissues? | **AUC 0.684**, p = 0.00449 | Peritoneal lesions vs unaffected patient and control peritoneum in GSE141549 |
| Which gene meets the tissue and genetics criteria? | **RUNX1**, locus-to-gene score **0.653** | Genetic support, concordant discovery contrasts, external stromal and host-controlled bulk evidence |

These are observational associations for experimental follow-up. The integrated shortlist had
**0/20** same-direction hits at BH q < 0.05 in the external single-cell lesion–endometrium comparison.
[Lesion results](v2/reports/RESULTS.md) · [Eutopic results](reports/results_summary_en.md) · [Limitations](docs/LIMITATIONS.md)

<details>
<summary>View how changing the reference tissue changes the ranking in GSE141549</summary>

![Paired bulk comparisons of peritoneal and deep infiltrating lesions against endometrium and unaffected peritoneum](v2/reports/figures/fig3_bulk_double_difference_and_subtypes_GSE141549.png)

</details>

## 30-Second Reproduction Quickstart

From a fresh checkout, run the public integrity checks for the lesion analysis.
They check the published prediction seals, donor pairing and estimator behavior on synthetic data.

```bash
git clone https://github.com/NingyuSUN/endotarget-evidence.git
cd endotarget-evidence
python -m pip install numpy pandas scipy pyyaml pytest
python3 scripts/check_markdown_links.py
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 pytest v2/tests -q
```

The full scientific replay also requires the recorded count matrices, bulk workbooks and runtime artifacts.
[Nextflow and Docker replay](docs/LOCAL_EXECUTION.md) · [Lesion analysis protocol](v2/docs/PROTOCOL.md)

## How the Targets Were Ranked

- **Count donors once.** Aggregate stromal counts within donor and anatomical site. Paired
  comparisons distinguish tissue differences within a patient from differences between patients.
  [Clinical eligibility and cohort boundaries](docs/INPUT_PROVENANCE.md)
- **Test two tissue contrasts.** A lesion signal must point in the same direction relative to both
  endometrium and adjacent peritoneum. A mesothelial-expression penalty discounts host background.
  [Lesion method card](v2/docs/METHOD_CARD.md)
- **Compare ranking rules.** Naive expression and a fixed STRING random walk provide baselines.
  The integrated score combines the host-controlled contrast with vascular and myeloid
  ligand–receptor activity and human genetics. [Frozen candidate lists](v2/manifests/frozen_candidates_v2.tsv)
- **Check each source of evidence.** The target dossiers record expression direction, uncertainty,
  locus-to-gene support and tractability for individual genes. [Target dossiers](v2/reports/target_dossiers.md)

## Reading the Two Studies

**Eutopic endometrium** is the uterine lining. In proliferative-phase stromal fibroblasts,
pooling the two cohorts yielded no gene at the prespecified disease threshold.
The same pipeline recovered a strong menstrual-phase program. [Phase positive control](reports/phase_positive_control_results.md)

**Ectopic lesions** occur outside the uterus. Comparing lesions with patient endometrium can
rank ordinary host-tissue differences highly. Matched unaffected peritoneum provides a second
reference for testing which lesion signals persist. [External evaluation](v2/reports/RESULTS.md)

## Documentation & Artifacts

| Resource | Entry point |
|---|---|
| Method cards for the ranking models | [Eutopic benchmark](docs/METHOD_CARD.md) · [Host-controlled lesions](v2/docs/METHOD_CARD.md) |
| Full results reports | [Ectopic lesion and genetics report](v2/reports/RESULTS.md) · [Eutopic results](reports/results_summary_en.md) |
| Evidence for individual genes | [Target dossiers](v2/reports/target_dossiers.md) · [Extended panel (TSV)](v2/reports/target_dossiers_extended_panel.tsv) |
| Reproduction | [Local execution](docs/LOCAL_EXECUTION.md) · [Primary replay receipt](receipts/local_primary_container_replay.json) |
| Limitations | [Tissue controls, donor counts and genetic interpretation](docs/LIMITATIONS.md) |
| Chinese README | [简体中文](README.zh-CN.md) |
| Citation | [Ningyu Sun · CITATION.cff](CITATION.cff) |

Project code uses the [MIT license](LICENSE). Original documentation, reports and figures use
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source cohorts and databases retain
their own terms. [Data sources](docs/DATA_SOURCES.md)

Ningyu Sun maintains this repository. Development and review included AI assistance. [Publication history](docs/PUBLICATION_HISTORY.md)
