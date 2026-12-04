<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="EndoTarget Evidence benchmarks endometriosis target prioritization across 357,832 lesion single cells and 408 multi-site microarrays: 13/13 naive bulk hits fail matched host-peritoneum control, integrated host-decontaminated + genetics scoring gains +31.4 percentage points in cross-cohort agreement (AUC 0.684), and RUNX1 passes all four evidence gates." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/endotarget-evidence/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/endotarget-evidence/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="Repository checks" /></a>
  <a href="docs/LOCAL_EXECUTION.md"><img src="https://img.shields.io/badge/Nextflow-25.10.2-197A56?labelColor=03522D&amp;style=flat-square" alt="Nextflow 25.10.2" /></a>
  <a href="v2/receipts/prediction_seal.json"><img src="https://img.shields.io/badge/predictions-SHA--256-03522D?labelColor=03522D&amp;style=flat-square" alt="SHA-256 prediction seal" /></a>
  <a href="receipts/local_primary_container_replay.json"><img src="https://img.shields.io/badge/Docker-primary_replay-197A56?labelColor=03522D&amp;style=flat-square" alt="Docker primary replay" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-212427?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center">
  <strong>English</strong> | <a href="README.zh-CN.md">简体中文</a> · <a href="#headline-findings">Findings</a> · <a href="#30-second-quickstart">Quickstart</a> · <a href="#how-it-works">How It Works</a> · <a href="v2/reports/RESULTS.md">Lesion Report (`v2`)</a> · <a href="docs/LIMITATIONS.md">Limitations</a>
</p>

Across **357,832** QC-passed lesion single cells (`115,402` discovery `GSE179640` + `242,430` external `GSE213216`) and **408** multi-lesion/peritoneum microarrays (`162` subjects in `GSE141549`), naive lesion-vs-endometrium differential expression (`B0`) creates a cross-study replication illusion: **13/13 (`100%`)** bulk `PeL vs PE` hits and **8/9 (`88.9%`)** external single-cell hits fail or invert sign against matched unaffected peritoneum from the same patient. Pre-sealing dual-contrast host decontamination (`M1`) and vascular/myeloid crosstalk + human genetics (`M2`) boosts host-controlled agreement by **+31.4 percentage points** (`72.2%` in `PeL vs PP`, `88.9%` in `DIE vs PP`, program `AUC = 0.684`, `p = 0.00449`), leaving **`RUNX1` (`ENSG00000159216`, L2G `0.653`)** as the sole gene passing all four prespecified gates.

## Headline Findings

| Audit question &amp; pre-locked arm (`K = 20`) | Verified result | Cohort &amp; comparator contract |
|---|---|---|
| **Host-peritoneum replication illusion (`B0`)** | **13/13 (`100%`)** bulk `PE` hits fail host control (`0/20` joint; `10/13` flip sign) | `GSE179640` (`569` `EcP vs EuE` hits) appears to replicate `13/20` in `GSE141549` `PeL vs PE` (`n = 41`) and `9/20` in `GSE213216` scRNA, but **8/9 (`88.9%`)** invert in `PeL vs PP` because `B0` ranks resident peritoneal/mesothelial genes (`SFRP2`, `GPC3`, `S100A10`) |
| **Host-controlled lesion transfer (`M2` vs `B0` / `G1`)** | **+31.4 pp** `[+8.2, +46.5]` (**72.2%** `13/18` `PeL vs PP`; **88.9%** `16/18` `DIE vs PP`) | Sealed across `10,972` shared genes (`GSE141549`, `n = 20` paired subjects); `M1` reaches `63.2%` / `68.4%`, whereas global STRING RWR (`G1`) drops to `38.9%` (`90%` host FPs) |
| **Peritoneal lesion program separation (`M2`)** | **AUC 0.684**, `p = 0.00449` (`M1` `0.651`, `B0` `0.430`, `G1` `0.437`) | All peritoneal lesions (`n = 54`) vs unaffected patient + control peritoneum (`n = 61`) in `GSE141549`; human endometriosis genetics enriches specifically in host-controlled lesions (`p = 2.9e-5`) |
| **Four-gate multi-evidence target (`Tier 1`)** | **`RUNX1`** (`ENSG00000159216`), Open Targets L2G **0.653** | Sole gene across `10,972` passing human genetics, discovery dual-contrast (`+2.51 / +0.45`), external scRNA (`+1.61`, `q = 0.00824`), and host-controlled bulk (`+0.84`, `q = 0.0492`) |
| **Hormonal-regimen sensitivity (`GSE213216`)** | **0/20** `M1`/`M2` hits at `BH q < 0.05` in uncontrolled `EcP vs EuE` (`63.2%` same-sign in `EcO vs EuE`) | `7/8` discovery `GSE179640` pairs received `norethindrone/estradiol` suppression vs untreated cycling `EuE` in `GSE213216` expressing high baseline `CXCL8`/`IL1B`/`SPHK1` |
| **Eutopic stroma null &amp; phase positive control (`v1`)** | **0 genes** at `BH q < 0.05` (`< 1.5–1.8`-fold median MDE) vs **20/20** menstrual-phase hits | Pooled proliferative eutopic stroma (`22 + 22` donors, `203,532` cells/nuclei); same donor-level pipeline recovers `7,367` &amp; `3,986` cycling genes while `G1` trails `B0` by `−38.4` pp |

Observational associations for experimental follow-up, not causal or clinical efficacy claims; see [v2/reports/RESULTS.md](v2/reports/RESULTS.md), [reports/results_summary_en.md](reports/results_summary_en.md), and [docs/LIMITATIONS.md](docs/LIMITATIONS.md).

<details>
<summary>View pre-sealed K = 20 model comparison (B0, G1, M1, M2) &amp; GSE141549 / genetics figures</summary>

| Sealed method (`K = 20`) | Discovery dual-concordant / mesothelial soup | `GSE213216` scRNA `EcP vs EuE` `BH q < 0.05` (same sign) | `GSE141549` paired `PeL vs PE` (`n = 41`) `BH q < 0.05` | `GSE141549` host-ctrl `PeL vs PP` (`n = 20`) same sign (`Host FP%`) | `GSE141549` paired `DIE vs PP` (`n = 20`) same sign | `GSE141549` all `PeL vs PP+CP` program `AUC` (`p`) |
|---|---:|---:|---:|---:|---:|---:|
| **`B0` (Naive `EcP vs EuE`)** | `8/20` / `6/20` (`30%`) | **`9/20` (`68.4%`)** | **`13/20`** | `8/19` (`42.1%`, **`100%` FP**) | `7/19` (`36.8%`) | `0.430` (`0.115`) |
| **`G1` (Global STRING RWR)** | `13/20` / `0/20` (`0%`) | `4/20` (`47.4%`) | `10/20` | `7/18` (`38.9%`, **`90%` FP**) | `10/18` (`55.6%`) | `0.437` (`0.127`) |
| **`M1` (Dual-contrast host-decontam)** | **`20/20` / `0/20`** | `0/20` (`36.8%`) | `6/20` | **`12/19` (`63.2%`)** | **`13/19` (`68.4%`)** | **`0.651` (`0.0348`)** |
| **`M2` (Genetics + niche L–R)** | **`20/20` / `0/20`** | `0/20` (`31.6%`) | `3/20` | **`13/18` (`72.2%`)** | **`16/18` (`88.9%`)** | **`0.684` (`0.00449`)** |

![Paired bulk comparisons of peritoneal and deep infiltrating lesions against endometrium and unaffected peritoneum](v2/reports/figures/fig3_bulk_double_difference_and_subtypes_GSE141549.png)
![Compartment-resolved human genetic enrichment and graded multi-evidence target dossiers](v2/reports/figures/fig4_genetics_enrichment_and_target_dossiers.png)

</details>

## 30-Second Quickstart

Verify every relative Markdown link across the repository, the 4-stage `v2` SHA-256 prediction-seal chain, exact integer UMI conservation, donor deduplication, and synthetic estimator contracts:

```bash
git clone https://github.com/NingyuSUN/endotarget-evidence.git && cd endotarget-evidence
python -m pip install numpy pandas scipy pyyaml pytest
python3 scripts/check_markdown_links.py
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 pytest v2/tests -q
```

Expected output:

```text
checked 665 relative links; broken: 0
8 passed
```

<details>
<summary>Full Nextflow + Docker primary container replay (<code>v1</code>) &amp; raw cohort execution (<code>v2</code>)</summary>

Raw single-cell matrices and microarray workbooks are excluded via `.gitignore` and pinned by SHA-256 digests under `receipts/` and `v2/receipts/`:
- **Eutopic Nextflow `25.10.2` + Docker replay** (`max |Δ| = 1.10e-13` across 34 primary scientific TSVs): follow [docs/LOCAL_EXECUTION.md](docs/LOCAL_EXECUTION.md) and [receipts/local_primary_container_replay.json](receipts/local_primary_container_replay.json).
- **Ectopic lesion &amp; genetics 4-stage pipeline (`v2/scripts/`)**: follow [v2/docs/PROTOCOL.md](v2/docs/PROTOCOL.md) and [v2/README.md](v2/README.md).

</details>

## How It Works

| Stage | Scripts &amp; Configs | Leak-Free &amp; Statistical Guarantee |
|---|---|---|
| **1. Donor Pseudobulk &amp; De Novo Lineages** | [`v2/scripts/run_discovery_v2.py`](v2/scripts/run_discovery_v2.py), [`docs/INPUT_PROVENANCE.md`](docs/INPUT_PROVENANCE.md) | Aggregates exact integer UMIs within `donor × anatomical site` across 7 canonical lineages (zero HECA label transfer) and fits within-patient paired (`~ donor + site`) or donor-blocked GLS (`limma-voom`) models. |
| **2. Pre-Locked `B0 / G1 / M1 / M2` Models** | [`v2/configs/protocol_v2.yaml`](v2/configs/protocol_v2.yaml), [`v2/scripts/endotarget_lib.py`](v2/scripts/endotarget_lib.py) | Contrasts naive `EcP vs EuE` (`B0`) and global STRING v12.5 RWR (`G1`, `97,462` edges) against dual-contrast host decontamination (`M1`: concordant `EcP vs EuE` &amp; `EcP vs AdjP` + mesothelial penalty) and vascular/myeloid L–R (`168` pairs) + genetics (`404` Open Targets / Rahmioglu 2023 genes) integration (`M2`). |
| **3. Pre-External Cryptographic Seal** | [`v2/receipts/protocol_freeze.json`](v2/receipts/protocol_freeze.json), [`v2/receipts/prediction_seal.json`](v2/receipts/prediction_seal.json) | Seals candidate shortlists ([`v2/manifests/frozen_candidates_v2.tsv`](v2/manifests/frozen_candidates_v2.tsv)), signs, weights, and gate rules via SHA-256 **before** downloading or reading external `GSE213216` or `GSE141549` expression data. |
| **4. Multi-Cohort &amp; Container Audit** | [`v2/scripts/evaluate_locked.py`](v2/scripts/evaluate_locked.py), [`main.nf`](main.nf), [`scripts/verify_local_delivery.py`](scripts/verify_local_delivery.py) | Runs 2,000-draw paired-subject bootstraps across peritoneal/DIE/OMA subtypes, enforces 4-gate target dossiers ([`v2/reports/target_dossiers.md`](v2/reports/target_dossiers.md)), and verifies byte/numerical Nextflow + Docker reproducibility. |

**Compartment synthesis (`v1` eutopic vs `v2` ectopic):** Unpaired proliferative **eutopic endometrium** (`v1`) showed neither significant stromal disease genes nor GWAS enrichment, focusing target discovery on host-controlled **ectopic lesions** (`v2`) where germline risk concentrates (`p = 2.9e-5`), **`RUNX1`** clears all four Tier-1 gates, and `CXCR4`, `ESR1`, `PDLIM5`, and `F5` provide secondary niche/GWAS context.

## Documentation &amp; Artifacts

| Resource | Entry point |
|---|---|
| Ectopic lesion &amp; genetics reports (`v2`) | [v2 overview](v2/README.md) · [English results](v2/reports/RESULTS.md) · [中文报告](v2/reports/RESULTS.zh-CN.md) · [Locked summary JSON](v2/reports/locked_evaluation_summary_v2.json) |
| Eutopic stroma &amp; boundary reports (`v1`) | [Eutopic summary](reports/results_summary_en.md) · [2-page brief (PDF)](reports/executive_brief_en.pdf) · [Phase positive control](reports/phase_positive_control_results.md) |
| Target dossiers &amp; candidate shortlists | [Target dossiers](v2/reports/target_dossiers.md) · [Extended panel TSV](v2/reports/target_dossiers_extended_panel.tsv) · [Frozen candidates TSV](v2/manifests/frozen_candidates_v2.tsv) |
| Method cards, protocol &amp; execution | [Lesion method card](v2/docs/METHOD_CARD.md) · [Eutopic method card](docs/METHOD_CARD.md) · [v2 protocol](v2/docs/PROTOCOL.md) · [Local Nextflow/Docker guide](docs/LOCAL_EXECUTION.md) |
| Limitations, data terms &amp; citation | [Limitations](docs/LIMITATIONS.md) · [Data sources](docs/DATA_SOURCES.md) · [简体中文 README](README.zh-CN.md) · [Publication history](docs/PUBLICATION_HISTORY.md) · [CITATION.cff](CITATION.cff) |

Project code uses the [MIT License](LICENSE); original documentation, reports, and figures use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); source cohorts and databases (GEO, ArrayExpress, Open Targets, GTEx v10, STRING) retain their own terms ([docs/DATA_SOURCES.md](docs/DATA_SOURCES.md)). Maintained by Ningyu Sun (development and review included AI assistance; [docs/PUBLICATION_HISTORY.md](docs/PUBLICATION_HISTORY.md)).
