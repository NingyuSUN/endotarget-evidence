# Limitations

## Tissue controls change the scientific question

A peritoneal lesion differs from uterine endometrium in both disease context and anatomical site. In discovery, 569 stromal genes passed BH q < 0.05 in eight paired lesion–endometrium comparisons. In the six matched lesion–adjacent-peritoneum triplets, no individual gene passed that threshold. Of the top 20 naive expression candidates, 12 reversed direction under the adjacent-peritoneum comparison and six were more than fourfold enriched in mesothelium. The dual-contrast score downweights this host background. The adjacent sample is itself a biological tissue comparator. [Lesion protocol](../v2/docs/PROTOCOL.md) · [Discovery results](../v2/reports/RESULTS.md)

In external bulk tissue, all 13 of the naive shortlist hits that replicated against patient endometrium failed the matched-peritoneum replication criterion. Ten inverted sign. The 13/13 denominator is specific to that list and criterion. It does not estimate an assay-wide false-positive rate. For the integrated method, 13/18 evaluable genes agreed in direction under the host control, while only one passed the individual significance criterion. The reported +31.4 percentage points is the paired-subject bootstrap contrast. [Host-controlled comparisons](../v2/reports/RESULTS.md)

## Regimen, sampling and external transfer

Seven of eight paired discovery donors received hormonal suppression. The external single-cell cohort sampled untreated cycling eutopic endometrium. Regimen, tissue composition and cohort can all change expression, and the discovery host contrast has only six matched triplets. In the external lesion–endometrium comparison, the integrated method had 0/20 same-direction hits at BH q < 0.05, compared with 9/20 for naive expression. The relative contribution of regimen to that difference remains uncertain. [External single-cell and bulk evidence](../v2/reports/RESULTS.md)

## What the eutopic null can resolve

The proliferative-phase eutopic analysis used 22 discovery and 22 external donors. Controls were surgical non-endometriosis donors with heterogeneous pelvic conditions. Discovery used author-provided secondary estimated counts. An 8,248-count component of the external HECA raw/H5 discrepancy remains unresolved. Platform, phase ascertainment and cell-state composition limit cross-cohort comparability. [Eutopic method card](METHOD_CARD.md) · [Clinical sensitivities](../reports/clinical_sensitivity_report.md)

The pooled analysis found zero genes at BH q < 0.05. Median detectable effects were 1.52× at the 100-discovery BH boundary and 1.79× at the single-discovery boundary, conditional on the observed variances. Smaller changes remain plausible. As a positive control, the expression-ranked cycle-phase program transferred 20/20 genes at external q < 0.05. Relative to expression ranking, global network propagation had lower directional agreement in the phase control and selected highly connected genes. [Combined detectable effects](../reports/combined_bound_results.md) · [Phase positive control](../reports/phase_positive_control_results.md)

Bulk eutopic results also depend on the control group. In GSE51981, 9,593 genes passed the disease threshold against all non-endometriosis controls and zero passed against the other-pelvic-pathology controls. The bulk analysis and published signature tests measure whole-tissue or projected program effects at their recorded sampling depth. [Bulk replication](../reports/bulk_replication_results.md) · [Signature test](../reports/published_signature_test_results.md)

## Target interpretation and reproducibility

RUNX1 met the prespecified combination of genetic support, dual-contrast discovery remodeling, external stromal expression and host-controlled bulk expression. Locus-to-gene mapping and ligand–receptor expression support hypotheses about target biology. Intervention direction, therapeutic efficacy and functional cell-to-cell signaling still require independent evidence. The integrated score already uses genetics as an input. [Target dossiers](../v2/reports/target_dossiers.md) · [Genetic evidence method](GENETIC_EVIDENCE_METHOD.md)

The study reanalyzes public observational cohorts. Freezing gene lists, signs and evaluation rules limits adaptation to external results. The contract suite checks software and published artifacts, and the recorded Nextflow/Docker replay checks reproducibility on the original inputs. Full reruns require the hashed raw matrices, checkpoints and runtime resources listed in the execution guide. [Execution scope](LOCAL_EXECUTION.md)
