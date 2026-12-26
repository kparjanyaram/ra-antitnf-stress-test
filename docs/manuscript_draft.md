# Blood pathway and cell-composition scores do not reliably predict anti-TNF response in rheumatoid arthritis: a four-cohort, cross-tissue evaluation

<!-- DRAFT v0.5, 2026-12-26. Before submission: add the Zenodo DOI; author to read the whole draft; check the
     journal's word limits and AI policy. Build the Word version with scripts/build_manuscript.py. -->

**Author:** K Parjanya Ram

**Affiliation:** Undergraduate student (7th semester), Department of Biotechnology, Dayananda Sagar College of Engineering, Bengaluru, Karnataka, India

**Correspondence:** parjanya14@gmail.com

**ORCID:** https://orcid.org/0009-0004-2133-7793

---

## Abstract

**Objective.** Blood transcriptomic models have been reported to predict response to tumour necrosis factor
inhibitors (TNFi) in rheumatoid arthritis (RA) with 79-89% accuracy, yet none is in routine use. We tested whether blood
pathway and cell-composition scores predict response under leakage-free evaluation and transfer across tissue and
platform.

**Methods.** We analysed four public baseline cohorts (214 patients, 100 responders): PBMC RNA-seq (GSE138746), whole-blood
RNA-seq (GSE129705) and two blood microarray cohorts (GSE15258, GSE33377). Pathway and cell-marker scores were computed one
sample at a time. Elastic net, random forest and XGBoost models were evaluated with repeated nested cross-validation and a
permutation test, then transferred across cohorts. Fixed-direction tests without training, chosen after the
initial results, examined serostatus, a neutrophil-to-lymphocyte ratio (NLR) proxy, and two published
signatures compared with random gene sets. We also tested how choosing genes outside cross-validation
inflates accuracy, and estimated sample sizes.

**Results.** In PBMC, the best nested-CV AUC was 0.61; in the permutation test it
scored 0.48 (p = 0.58). Pathway scores added nothing beyond cell composition. The PBMC-trained model reversed direction in
whole blood (AUC 0.33, 95% CI 0.20-0.47). Leave-one-cohort-out AUCs were 0.28-0.63, with no interval above 0.5. Transfer
between two whole-blood sub-cohorts (AUC 0.72-0.77) was 0.30-0.50 within anti-CCP-positive patients, consistent with a
serostatus effect. The NLR proxy was weak and non-significant in blood (pooled AUC 0.58, 0.49-0.67). In cohorts not
used to derive them, a 39-gene signature scored 0.62 and 0.49, and the genes of a 7-gene signature 0.54 and 0.41 (0.90 in its
discovery cohort), no better than random gene sets. A close replication of a published gene-level method,
which chose genes on all patients, reached 88% (adalimumab) and 81% (etanercept) accuracy, but shuffled labels reached
85% and 74%; choosing genes within training folds gave 36% and 55%. Detecting a true AUC of 0.65 with 80% power requires about 120 patients.

**Conclusions.** In these small cohorts, no score we tested reliably predicted TNFi response across tissue or platform.
High cross-validated accuracy can arise from gene selection alone. Future studies need matched tissue and platform, serostatus-adjusted analyses, random-gene-set baselines and larger
samples.

---

## Introduction

Around 30-40% of patients with RA do not achieve a good response to their first TNF inhibitor, and the choice of
biologic is still made largely by trial and error [5]. Baseline blood gene expression is an attractive source of
predictive biomarkers because it is minimally invasive and reflects the circulating immune state. Several studies
have reported transcriptomic predictors of TNFi response, including random-forest models with cross-validated accuracies of 85.9% (adalimumab, PBMC genes) and 79.0% (etanercept, CD4+ T-cell genes) [1], other models built on PBMC [12] or whole blood [11], an 8-transcript whole-blood predictor with 89% accuracy [8], and, most recently, an eight-cohort meta-analysis of blood datasets
that derived a 39-gene interferon-rich signature [3]. A 7-gene signature developed from two of the public cohorts used here was reported to reach an AUC of 0.85 or higher in external patients [10]. Earlier comparisons across GEO datasets found little overlap between published gene lists [6]; when eight published signatures were tested in an independent cohort, only one validated [7]; and a 2026 systematic review judged most models to be at high risk of bias, with internally validated models reporting the highest performance [5].

Several problems can inflate or distort performance in studies of this kind. First, normalisation, feature selection or tuning on
the full dataset before cross-validation leaks information from test to training folds, a bias described for gene-expression data more than two decades ago [9]. Second, tissue and platform
differ between studies (PBMC vs whole blood; RNA-seq vs microarray), and whole blood contains neutrophils that PBMC
preparations remove, so a signal learned in one tissue may not transfer, or may reverse. Third, clinical covariates
that differ between cohorts, notably anti-citrullinated protein antibody (anti-CCP) status, can masquerade as
transcriptomic signal. Finally, gene-set scores in blood are strongly correlated with each other through cell
composition, so a signature's AUC should be compared with random gene sets of the same size rather than with 0.5.

We therefore built a leakage-free, fully scripted pipeline over four public cohorts spanning two tissues and two
platforms and asked: (i) do pathway and composition scores predict response in a published PBMC cohort without leakage; (ii) do pathway scores add to cell
composition; (iii) do models transfer across tissue, platform and cohort; (iv) do untrained, fixed-direction
hypotheses, including a published signature, beat chance and random gene sets on cohorts they were not derived from; and (v) how much accuracy can gene-level models gain
in the same PBMC cohort when genes are chosen outside cross-validation.

## Methods

### Cohorts

All data were public, de-identified NCBI GEO series (Table 1). GSE138746 [1]: PBMC RNA-seq before adalimumab or
etanercept; 6-month EULAR response. GSE129705 [2]: whole-blood RNA-seq at baseline (two sub-cohorts, 34 and 29
patients) before infliximab or adalimumab; 3-month EULAR response. GSE15258 [8]: whole-blood Affymetrix GPL570 before anti-TNF; 14-week EULAR response. GSE33377 [7]: Affymetrix GPL5175 exon array before infliximab or adalimumab; 14-week EULAR response (the publication describes whole blood, the GEO record white blood cells). Labels were mapped
as good response = responder and no response = non-responder; moderate responders were excluded in the main analysis
and treated as responders in a sensitivity analysis. Purified monocyte and CD4+ T-cell data from GSE138746 were
used only in the gene-selection experiments. The study used only publicly available de-identified data and required no ethics approval.

**Table 1. Cohorts.**

| Cohort | Tissue / platform | Drugs | Endpoint | n (responders) |
|---|---|---|---|---|
| GSE138746 | PBMC, RNA-seq | adalimumab, etanercept | EULAR, 6 months | 63 (22) |
| GSE129705 | whole blood, RNA-seq | infliximab, adalimumab | EULAR, 3 months | 63 (36) |
| GSE15258 | whole blood, Affymetrix GPL570 | anti-TNF | EULAR, 14 weeks | 46 (24) |
| GSE33377 | white blood cells, Affymetrix GPL5175 | infliximab, adalimumab | EULAR, 14 weeks | 42 (18) |

### Processing and features

A single XML configuration file defined every cohort, label mapping and analysis parameter. Files were downloaded
with SHA-256 checksums pinned on first download. Metadata were parsed from GEO MINiML XML and series matrices;
microarray probes were mapped to gene symbols with the platform annotation, and probes mapping to more than one gene
were dropped. Ensembl identifiers were mapped to symbols with MyGene. Analyses used the 10,581 genes measured in all
four cohorts after a low-count filter fitted on the discovery cohort only.

To avoid cross-sample leakage, every feature was computed within a single sample: counts were converted to
log-CPM (arrays used their log values), z-scored across genes within the sample, and scored with univariate linear
models (decoupler 2.1) against PROGENy pathway footprints (top 500 genes per pathway), six MSigDB Hallmark sets and
PanglaoDB markers for monocytes, neutrophils, T, B and NK cells. Clinical features were rheumatoid factor and anti-CCP
status where available. Differential expression in the discovery cohort (PyDESeq2) was exploratory only.

### Models and validation

Feature sets were clinical (serostatus), composition (clinical + cell markers) and full (composition + pathways).
Elastic-net logistic regression, random forest (500 trees) and XGBoost were each wrapped in one scikit-learn pipeline
(median imputation, scaling, model) and tuned by grid search in an inner 3-fold loop nested within a 5-fold, 10-repeat
outer loop, so every preprocessing and tuning step was refit inside each training fold. Analyses were run pooled and
per drug. The best pooled model was tested against 200 label permutations. Paired fold-wise AUC differences compared
feature sets. Final discovery models were applied to GSE129705 with and without label-blind per-cohort feature
alignment; 95% CIs used 1,000 bootstrap resamples.

Additional experiments: (E1) moderate responders counted as responders; (E2) leukocyte and haemoglobin counts added;
(E3) transfer between the two GSE129705 sub-cohorts; (E4) leave-one-cohort-out across the three blood cohorts, with
and without PBMC training data.

### Fixed-direction hypothesis tests (no training)

These three tests were added after the results of the model experiments (including E1-E4) were known, so they are post hoc.
Directions were taken from the literature and no parameter was fitted; the marker-based NLR proxy is our own definition.

H1: the published 39-gene recurrent signature and its 7-gene top-ranked subset [3] were scored per sample as the
mean within-sample z of their genes; cohorts used in the signature's derivation (GSE129705, GSE33377) were flagged as
circular. Each score was compared with 1,000 random gene sets of equal size (two-sided empirical p). The seven genes of a second signature [10] were scored in the same way. Their directions are not
stated in the text we could read (the preprint version), so we took them from GSE138746, one of its two development cohorts; GSE138746 and GSE33377 were therefore flagged as
circular. This equal-weight score is not the published logistic model, which includes interaction terms, age and sex. H2: an NLR proxy,
neutrophil marker score minus the mean of T, B and NK scores, with a fixed direction (higher NLR, better
response [4]). H3: E3 repeated within anti-CCP-positive patients only. Calibration and decision-curve analysis of the
NLR proxy used leave-one-cohort-out logistic recalibration.

### Gene selection inside versus outside cross-validation

These experiments were also post hoc. The supplementary methods of [1] describe choosing genes by differential expression in each
whole drug cohort (nominal P < 0.05, mean count > 50) and then using that fixed list as features while random forests were evaluated by
5-fold cross-validation repeated 100 times. No re-selection of genes within training folds is described.

**Close replication.** For the two models reported as best for RNA (adalimumab PBMC and etanercept CD4+ T cells) we followed those methods:
the listed outlier samples were removed, genes with a mean count > 5 were kept, counts were upper-quartile normalised, genes were
chosen with DESeq2, good and moderate EULAR responders were combined, and forests used mtry = 3. Differences were a Wald
instead of a likelihood-ratio test (PyDESeq2), 1,001 instead of 10,001 trees, gene symbols instead of Ensembl identifiers, and 5 instead of
100 repeats. We compared four settings: (a) as published; (b) genes chosen again within each training fold; (c) labels shuffled
50 times and the whole published procedure repeated, scored against the shuffled labels; and (d) genes chosen with shuffled labels but
the forest trained and scored on the true labels.

**Simplified version.** To cover all six drug and cell-type combinations, we repeated settings (a) and (b) with an
ANOVA F-test on log2 CPM (P < 0.05), 500 trees and 10 repeats, and ran 200 label shuffles for the two models above.

### Power analysis

We simulated binormal cohorts with an assumed 45% responders (observed: 47%) at true AUCs of 0.60-0.80 (2,000 replicates per size) and tested
AUC > 0.5 with a two-sided Mann-Whitney test at alpha 0.05. The sample size needed to estimate AUC within +-0.05 used
the Hanley-McNeil standard error.

### Software and reproducibility

Python 3.10 with pandas, scikit-learn 1.7, XGBoost 3.2, PyDESeq2 0.5, decoupler 2.1 and SHAP 0.49 (exact versions in
requirements.lock). The analysis is scripted end to end (Figure 1); data files are checksum-verified.

## Results

### Pathway and composition scores do not predict response in PBMC

No differentially expressed gene reached significance in the pooled or etanercept analyses; one gene (IFIT1B) did in
adalimumab-treated patients, and responders did not separate in a principal component analysis (Figure 2). Across 27 configurations, the best nested-CV AUC was 0.61 (pooled composition, random
forest; 2.5-97.5th percentile of folds 0.28-0.85). On a single 5-fold split the same model scored 0.48 against a
permutation null mean of 0.49 (p = 0.58). Drug-specific models were no better; etanercept-only models scored
0.30-0.45, consistent with overfitting with 11 responders. Counting moderate responders as responders (E1) or adding
blood counts (E2, 0.56-0.62) did not change this. Feature contributions in the pooled full model are shown in Supplementary Figure S1 for completeness.

These results are not a replication of the published models for this cohort [1], which used differentially expressed
genes rather than pathway and composition scores, modelled each drug separately, and counted moderate responders as
responders. Those models are examined below.

### Pathways add nothing beyond composition

Adding cell-marker scores to serostatus raised pooled tree-model AUC by 0.17-0.19 (positive in 72-82% of paired
folds); adding pathway scores on top lowered it by 0.09-0.14.

### Signals do not transfer across tissue or cohort

The discovery composition model scored AUC 0.33 (95% CI 0.20-0.47) in whole-blood GSE129705: the direction of the
composition-response association reversed between PBMC and whole blood.
Label-blind alignment moved this to 0.41
(0.27-0.55). Leave-one-cohort-out across the three blood cohorts gave AUCs of 0.44-0.63 when training on blood only, every
interval including 0.5. Adding PBMC training data gave 0.28-0.60 and lowered the AUC in 19 of 24 comparisons (higher in
3, unchanged in 2); one of these models was significantly worse than chance (0.28, 95% CI 0.16-0.42). Some elastic-net
models shrank to a constant prediction (AUC 0.50).

### Apparent within-tissue transfer is consistent with a serostatus effect

Transfer between the two GSE129705 sub-cohorts looked promising for models using serostatus alone (AUC 0.72-0.75) or serostatus plus composition (0.72-0.77, except one elastic net that was constant); adding pathways gave 0.50-0.65. In
GSE129705, 74% of anti-CCP-positive and 24% of anti-CCP-negative patients responded; in GSE138746 both groups had a
35% response rate. Restricted to anti-CCP-positive patients (H3; 21 per sub-cohort), transfer of composition and pathway models gave 0.30-0.50, with wide intervals.

### Fixed-direction hypotheses: weak signals, no clinical value

The NLR proxy (H2) scored AUC 0.63, 0.51 and 0.59 in the three blood cohorts (pooled 0.58, 95% CI 0.49-0.67) and 0.43 in
PBMC, where neutrophils are largely removed. No interval excluded 0.5. Out of cohort its predicted probabilities stayed close to the base rate and were uninformative: AUC 0.53, Brier score 0.253
vs 0.250 for the base rate, and a maximum net-benefit gain of 0.036 over the better of treating all or no patients (Figure 4).

The published 39-gene signature (H1) scored 0.62 (0.44-0.78) in clean whole blood (GSE15258) and 0.49 in clean PBMC
(GSE138746), and 0.59-0.68 in the cohorts used to derive it. However, random gene sets of the same size reached AUC
0.62-0.66 at their 95th percentile in each cohort, and the signature did not beat them in any cohort (clean whole blood
p = 0.15, PBMC p = 0.87, circular cohorts p = 0.07-0.26). The 7-gene subset of [3] behaved similarly.

The genes of the second signature [10] scored 0.90 (0.80-0.97) in GSE138746, where they were discovered and where we set their directions, but 0.51 (0.32-0.70)
in GSE33377, its other development cohort, and 0.54 (0.40-0.70) and 0.41 (0.25-0.59) in the two whole-blood cohorts it did not use (GSE129705 and GSE15258; p = 0.61 and 0.25 against random
gene sets).

### Choosing genes outside cross-validation is enough to produce high accuracy

The replication closely matched the published results (Table 2): accuracy was 0.88 for adalimumab PBMC (published 0.859) and 0.81 for etanercept
CD4+ T cells (published 0.790), with 451 and 679 genes selected (published 461 and 555). However, running the same procedure on shuffled
labels gave a mean accuracy of 0.85 (5th-95th percentile 0.76-0.97) and 0.74 (0.66-0.83), so the real labels did not do significantly better than random
ones (p = 0.25 and 0.18). When genes were chosen within each training fold, accuracy fell to 0.36 and 0.55, against 0.51 and 0.56 for
always predicting the larger class.

**Table 2. Close replication of the published gene-level models [1]: accuracy (AUC).**

| Setting | Adalimumab, PBMC (n = 37) | Etanercept, CD4+ T cells (n = 41) |
|---|---|---|
| Published accuracy [1] | 0.859 | 0.790 |
| (a) As published: genes chosen on all patients | 0.88 (0.94) | 0.81 (0.91) |
| (b) Genes chosen within training folds | 0.36 (0.34) | 0.55 (0.58) |
| (c) Whole procedure on shuffled labels | 0.85 (0.94) | 0.74 (0.84) |
| (d) Genes from shuffled labels, scored on true labels | 0.44 (0.44) | 0.52 (0.49) |
| Always predicting the larger class | 0.51 | 0.56 |

The original study also reported a label-shuffling control in which accuracy fell to roughly 0.40 and 0.47 (read from its
Supplementary Figure S6B). Setting (d) gave a similar drop (0.44 and 0.52), whereas setting (c) did not.

The simplified version showed the same gap in all six drug and cell-type combinations (Table 3): 0.75-0.88 with genes chosen on all patients
and 0.38-0.54 within folds. Neither differed from shuffled labels in the two models tested (p = 0.77 and 0.25 outside; 0.79 and 0.45 inside).

**Table 3. Simplified version: accuracy (AUC) by where genes were chosen.** Values are means over 10 repeats of
5-fold cross-validation; shuffled values are means over 200 label shuffles on one split.

| Drug, cell type (n, responders) | Genes chosen on all patients | Same, shuffled labels | Genes chosen within training folds | Same, shuffled labels |
|---|---|---|---|---|
| Adalimumab, PBMC (38, 20) | 0.84 (0.95) | 0.85 (0.92) | 0.38 (0.30) | 0.51 (0.50) |
| Adalimumab, CD4+ T cells (38, 20) | 0.75 (0.84) | - | 0.54 (0.50) | - |
| Adalimumab, monocytes (38, 20) | 0.88 (0.94) | - | 0.43 (0.39) | - |
| Etanercept, PBMC (42, 19) | 0.86 (0.92) | - | 0.43 (0.36) | - |
| Etanercept, CD4+ T cells (42, 19) | 0.82 (0.90) | 0.76 (0.86) | 0.54 (0.51) | 0.52 (0.51) |
| Etanercept, monocytes (42, 19) | 0.75 (0.77) | - | 0.51 (0.45) | - |

### Current cohorts are underpowered for modest effects

Detecting a true AUC of 0.60, 0.65 or 0.70 with 80% power requires about 260, 120 and 70 patients respectively (Figure 3).
The discovery cohort (63 patients) had 24%, 51% and 74% power for these effects; the pooled blood cohorts (151) had
57% power for AUC 0.60. These figures apply to testing one fixed score; models trained and
tuned on the same small cohort have less power, so the null nested-CV result does not exclude a learnable predictor. Estimating any AUC to within +-0.05 requires 320-500 patients, more than any cohort analysed here.

**Table 4. Summary of tests.**

| Test | Result |
|---|---|
| Nested CV, PBMC discovery | best AUC 0.61; permutation p = 0.58 |
| PBMC model on whole blood | 0.33 (0.20-0.47) |
| Leave-one-cohort-out, blood | 0.28-0.63, no CI above 0.5 |
| Sub-cohort transfer, all / anti-CCP+ only | 0.72-0.77 (serostatus +/- composition) / 0.30-0.50 |
| NLR proxy, pooled blood | 0.58 (0.49-0.67); little net benefit |
| 39-gene signature, clean whole blood / PBMC | 0.62 / 0.49; not better than random gene sets |
| Genes of the 7-gene signature [10], discovery PBMC / two unused whole-blood cohorts | 0.90 / 0.54 and 0.41; not better than random gene sets in the unused cohorts |
| Replication of [1], adalimumab / etanercept | accuracy 0.88 / 0.81 as published; 0.85 / 0.74 with shuffled labels; 0.36 / 0.55 with genes chosen within folds |
| Patients for 80% power at AUC 0.65 | about 120 |

## Discussion

Under leakage-free evaluation, none of the models trained here, nor the genes of the two published signatures we tested, clearly beat chance on data it had not seen. Five observations may help explain why reported accuracies do not always generalise.

First, tissue matters. Whole blood contains neutrophils that PBMC preparations largely remove,
and the composition-response association learned in PBMC reversed in whole blood. A neutrophil contribution is a plausible explanation, which we did not test directly. Pooling tissues usually made predictions worse. Validation should match the tissue and platform intended for clinical use.

Second, clinical covariates can masquerade as transcriptomic signal. The most convincing within-tissue transfer was consistent with an effect of anti-CCP status, whose association with response differed sharply between cohorts. Serostatus-stratified
or -adjusted analyses should be standard.

Third, AUCs of 0.6-0.65 for a gene signature in a single cohort are not evidence of specific biology. In every cohort, the top 5% of random gene sets of the same size reached 0.62-0.66 or more.
Reporting a random-gene-set baseline is a simple safeguard; our pipeline does this for any signature.

Fourth, where genes are chosen can decide the result. Following the published description of [1] reproduced its cross-validated
accuracy, but the same procedure did about as well on shuffled labels, and choosing genes within the training folds removed the
apparent signal. In our replication, therefore, the cross-validated accuracy of these two RNA models is not evidence that they predict response. The
label-shuffling control in [1] appeared to rule this out. Its caption does not say which labels the forests were scored on, but the reported drop resembles
our setting (d), where only the gene choice uses shuffled labels. Such a control cannot reveal selection leakage, because the
advantage exists only when genes are scored on the same labels that chose them. This bias is well known [9]; our contribution is to show its likely size in
a public RA dataset. A label-shuffling control should
repeat the whole procedure, scoring included. Three points limit this conclusion: we did not test the DNA-methylation models of [1]; their follow-up in 9
patients is separate evidence that we could not assess; and we inferred their procedure from its written description, not from code.

Fifth, these cohorts are underpowered. The weak NLR signal in blood (pooled AUC 0.58) points in the same direction as a recent clinical report that high baseline NLR is associated with better adalimumab response [4], but showing an effect
of this size needs several hundred patients. Collaborative cohorts with matched
tissue and platform are needed before blood transcriptomics can guide TNFi choice.

**Limitations.** Cohorts were small and heterogeneous in drug, platform and response horizon (3 vs 6 months);
heterogeneity is the subject of the test but limits any single estimate. Moderate responders were excluded from the
main analysis. The NLR proxy is marker-based and could not be checked against measured differential counts. Many
configurations were explored in E1-E4; H1-H3 involved no training or model
selection but were chosen post hoc, after those results were known, and none was preregistered. The two GSE129705 sub-cohorts come from one
registry. Our score for the genes of [10] tests
whether their direction of effect carries over, not the published model, whose reported external validation we could not repeat because those cohorts were not among our data. Our replication of [1] differed in
the details listed in Methods, used 50 label shuffles, and selected more genes than published for etanercept (679 vs 555). With 37-41 patients per
model it cannot exclude a modest gene-level signal. A single author carried out the work with AI-written code, and
the code has not been independently reviewed.

## Data availability

All data are public in NCBI GEO (GSE138746, GSE129705, GSE15258, GSE33377).

## Code availability

Pipeline, results and the signature stress-test tool: https://github.com/kparjanyaram/ra-antitnf-stress-test
(MIT license). TODO: Zenodo DOI.

## Declarations

Funding: none. Competing interests: none. Ethics: analysis of public de-identified data; no approval required.


**Author contributions.** K.P.R. chose the research topic and the workflow, directed the analysis, and takes
responsibility for the work.

**Use of AI tools.** Claude (Anthropic; Opus 5.5 and 5.6, used through Claude Code) wrote all of the analysis code, ran the
pipeline, searched the literature, and drafted the interpretation and text of this manuscript, under the author's
direction. Claude is not an author.

## References

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and machine learning accurately predict clinical response to adalimumab and etanercept therapy in patients with rheumatoid arthritis. Arthritis Rheumatol. 2021;73(2):212-222. doi:10.1002/art.41516
2. Farutin V, Prod'homme T, McConnell K, et al. Molecular profiling of rheumatoid arthritis patients reveals an association between innate and adaptive cell populations and response to anti-tumor necrosis factor. Arthritis Res Ther. 2019;21(1):216. doi:10.1186/s13075-019-1999-3
3. Choi Y, Kim T, Kim HJ, Lee D, Lee KE. Blood-based gene signatures associated with therapeutic response to anti-TNF therapy in rheumatoid arthritis: a combined meta-analytical and machine learning approach. EULAR Rheumatol Open. 2026;2(1):69-78. doi:10.1016/j.ero.2025.11.022
4. Zhu J, Hu J, Dai S, et al. High baseline neutrophil-to-lymphocyte ratio is associated with better adalimumab response in patients with rheumatoid arthritis. J Int Med Res. 2026;54(6):3000605261457287. doi:10.1177/03000605261457287
5. Boumechache M, Dilekh T, Malki I, Slimani S. Machine learning and artificial intelligence for predicting anti-TNF treatment response in rheumatoid arthritis: a systematic review. Clin Rheumatol. 2026 (online ahead of print). doi:10.1007/s10067-026-08525-w
6. Kim TH, Choi SJ, Lee YH, Song GG, Ji JD. Gene expression profile predicting the response to anti-TNF treatment in patients with rheumatoid arthritis; analysis of GEO datasets. Joint Bone Spine. 2014;81(4):325-330. doi:10.1016/j.jbspin.2014.01.013
7. Toonen EJ, Gilissen C, Franke B, et al. Validation study of existing gene expression signatures for anti-TNF treatment in patients with rheumatoid arthritis. PLoS One. 2012;7(3):e33199. doi:10.1371/journal.pone.0033199
8. Bienkowska JR, Dalgin GS, Batliwalla F, et al. Convergent Random Forest predictor: methodology for predicting drug response from genome-scale data applied to anti-TNF response. Genomics. 2009;94(6):423-432. doi:10.1016/j.ygeno.2009.08.008
9. Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray gene-expression data. Proc Natl Acad Sci U S A. 2002;99(10):6562-6566. doi:10.1073/pnas.102102699
10. Santiago-Lamelas L, Castro-Santos P, deAndrés-Galiana EJ, et al. Identification of a novel transcriptome signature for predicting the response to anti-TNF-α treatment in patients with rheumatoid arthritis. Ann Rheum Dis. 2026;85(1):128-137. doi:10.1016/j.ard.2025.08.003
11. Yap CF, Nair N, Morgan AW, et al. Identifying predictive biomarkers of response in patients with rheumatoid arthritis treated with adalimumab using machine learning analysis of whole-blood transcriptomics data. Arthritis Rheumatol. 2025;77(12):1663-1672. doi:10.1002/art.43255
12. Yoosuf N, Maciejewski M, Ziemek D, et al. Early prediction of clinical response to anti-TNF treatment using multi-omics and machine learning in rheumatoid arthritis. Rheumatology (Oxford). 2022;61(4):1680-1689. doi:10.1093/rheumatology/keab521

## Figure legends

**Figure 1.** Pipeline and leakage controls (`results/figure1_pipeline.png`).
**Figure 2.** PCA of variance-stabilised PBMC expression by drug and response (`results/qc_pca.png`).
**Figure 3.** Power to detect a predictor by sample size and true AUC (`results/power_curves.png`).
**Figure 4.** Out-of-cohort calibration and decision curve for the NLR proxy (`results/calibration_dca.png`).
**Supplementary Figure S1.** SHAP summary for the pooled full-feature model (`results/shap_summary.png`).
