# RA anti-TNF response: a leakage-free stress test of blood transcriptomic predictors

**Question.** 30-40% of rheumatoid arthritis (RA) patients do not respond to anti-TNF biologics. Published blood
transcriptomic models report 76-86% accuracy. Do blood pathway and cell-composition scores, and a published gene signature, hold up under leakage-free evaluation, a
second tissue, a second platform, and data they were never trained on?

**Answer (4 public cohorts, 2 tissues, 2 platforms).** None of our models, nor the genes of the two published signatures we tested, clearly beats chance on unseen data. The weak signals that exist (a neutrophil-to-lymphocyte proxy and
interferon genes) appear only in whole blood. The strongest within-cohort predictor, anti-CCP serostatus, is a
cohort-selection effect that does not replicate.

> Transcriptomic response prediction only; no genotypes are used (local folder and config keep the old name `ra-pgx-ml`).
> **Research use only.** Nothing here is fit for treatment decisions.

## Data

| Cohort | Role | Tissue / platform | Drugs | Labels used |
|---|---|---|---|---|
| [GSE138746](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138746) | discovery | PBMC, RNA-seq | adalimumab, etanercept | 22 good / 41 none (6-mo EULAR) |
| [GSE129705](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129705) | validation | whole blood, RNA-seq | infliximab / adalimumab | 36 good / 27 none (3-mo EULAR) |
| [GSE15258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15258) | validation | whole blood, Affymetrix | anti-TNF | 24 good / 22 none |
| [GSE33377](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33377) | validation | white blood cells, Affymetrix exon | infliximab / adalimumab | 18 R / 24 NR |

## Pipeline

```mermaid
flowchart LR
  X[config/pipeline_config.xml] --> F[fetch_geo.sh<br/>curl + SHA-256 pins]
  F --> P[parse_geo_xml.py<br/>MINiML + series matrix]
  P --> Q[qc_de.py<br/>QC, VST, PyDESeq2]
  Q --> S[features.py<br/>per-sample PROGENy,<br/>Hallmark, cell markers]
  S --> T[train.py<br/>repeated nested CV,<br/>permutation null]
  S --> I[improve.py E1-E4<br/>hypotheses.py H1-H3]
  T --> V[validate_explain.py<br/>external AUC, SHAP]
  I --> C[calibration.py<br/>calibration + decision curve]
  S --> ST[stress_test.py<br/>any gene signature]
  P --> SL[tao_replication.py, selection_leakage.py<br/>gene choice inside vs outside CV]
  SL --> R
  S --> PW[power.py<br/>sample size]
  V --> R[build_report.py<br/>Word report]
  C --> R
  S --> A[app/streamlit_app.py]
```

**Leakage controls.** Features are computed one sample at a time (within-sample z-scores), so no statistic crosses
the train/test boundary. Imputation, scaling and tuning live in one scikit-learn Pipeline refit inside each outer
fold. The gene filter is fitted on discovery only. Hypothesis tests H1-H3 (chosen after E1-E4) use fixed directions and no
training at all.

## Key results

| Test | Result |
|---|---|
| Pathway/composition models on GSE138746 PBMC (nested CV 5x10; not a replication of the published gene-level models) | best AUC 0.61; same model on one split 0.48, permutation p = 0.58 |
| Drug-specific vs pooled | no better; etanercept-only models below chance (11 responders) |
| Pathways beyond composition (paired folds) | composition +0.17-0.19 over serostatus; pathways then -0.09 to -0.14 |
| PBMC model on whole blood | AUC 0.33 (95% CI 0.20-0.47): direction reverses across tissue |
| Leave-one-cohort-out, 3 blood cohorts | 0.28-0.63, no CI above 0.5; adding PBMC training data lowers AUC in 19 of 24 comparisons |
| GSE129705 sub-cohort transfer | 0.72-0.77 with serostatus +/- composition, but 0.30-0.50 within anti-CCP+ only (n = 21 each): consistent with a serostatus effect |
| Serostatus | anti-CCP+ 74% vs 24% response in GSE129705; 35% vs 35% in GSE138746 |
| NLR proxy, fixed direction, no training | 0.63 / 0.51 / 0.59 in the 3 blood cohorts, pooled 0.58 (0.49-0.67) |
| Out-of-cohort calibration of NLR proxy | AUC 0.53, Brier 0.253 vs 0.250 base rate: no net clinical benefit |
| Published 39-gene IFN signature (PMID 42370093), clean cohorts | 0.62 (0.44-0.78) whole blood, 0.49 PBMC |
| Same signature vs 1,000 random gene sets of equal size | random sets reach 0.62-0.66 (95th pct); p = 0.15 in clean whole blood |
| Genes of a published 7-gene signature (PMID 40908203), simple directional score, not the published model | 0.90 in its discovery cohort; 0.54 and 0.41 in 2 whole-blood cohorts it did not use |
| Close replication of Tao 2021 (adalimumab PBMC / etanercept CD4+), genes chosen on all patients as described | accuracy 0.88 / 0.81 (published 0.859 / 0.790), but **shuffled labels score 0.85 / 0.74** |
| Same models, genes chosen inside each training fold | accuracy 0.36 / 0.55: no better than guessing the larger class (0.51 / 0.56) |
| Power: patients needed for 80% power to show AUC > 0.5 | AUC 0.60: 260; 0.65: 120; 0.70: 70 (discovery cohort had 24% power for 0.60) |

Full tables and figures: `results/`, and the generated report `docs/RA-PGx-ML_Project_Report.docx`.

## Run it

```bash
pip install -r requirements.txt          # exact versions: requirements.lock
bash scripts/run_pipeline.sh             # Day-1 pipeline (~3 h, mostly the permutation test)
bash scripts/run_day2.sh                 # 4-cohort experiments E1-E4 + H1-H3 (~1 h)
python src/tao_replication.py            # close replication of Tao 2021 (~40 min; interrupted runs resume)
python src/selection_leakage.py          # gene selection inside vs outside CV, simplified (~10 min)
python src/calibration.py                # calibration + decision curve
python src/power.py                      # sample-size / power curves
streamlit run app/streamlit_app.py       # explorer: scores vs reference cohorts, no prediction
```

All data are public GEO downloads. Raw, processed and model files are committed (largest 87 MB) so a clone works
offline; `data/raw/SHA256SUMS` verifies them.

## Stress-test your own signature

Any blood gene signature can be scored on the 4 cohorts with no training, against 1,000 random gene sets of the same
size:

```bash
# .txt: one gene symbol per line (all 'up'); or .csv with columns gene,direction (up/down)
PYTHONPATH=src python src/stress_test.py --genes my_signature.csv --discovery "GSE129705;GSE33377"
```

Output (`results/stress_test/<name>.csv`): per-cohort AUC with bootstrap 95% CI, the 95th percentile of random-set
AUCs, an empirical p-value against random sets, and a `circular` flag for cohorts used to build the signature.
Examples: `config/signatures/`.

## Limitations

- Small cohorts: 63 discovery patients (22 responders); drug-specific arms have 11 responders each.
- Validation cohorts differ in tissue, platform, drug and response horizon (3 vs 6 months); this is the point of the
  test, but it also limits what any single number means.
- Moderate EULAR responders are excluded in the main analysis (sensitivity analysis E1 includes them).
- The NLR proxy is marker-gene based and is not checked against measured blood counts (no cohort reports them).
- Many configurations were compared in E1-E4; H1-H3 involve no training or model selection, but were
  chosen after those results were known (post hoc, not preregistered).
- GSE129705 sub-cohorts come from one registry, so E3 is not fully independent.

## Related work and references

Tao et al. 2021 [1] published GSE138746 with gene-level, per-drug models (85.9% and 79.0% accuracy). Its supplementary methods describe choosing genes on each whole drug cohort before cross-validation; `src/tao_replication.py` follows them closely and `src/selection_leakage.py` is a simplified version for all six drug and cell-type pairs. The paper's DNA-methylation models and 9-patient follow-up were not tested here. GSE33377 comes from Toonen et al. 2012 [7] and GSE15258 from Bienkowska et al. 2009 [8]; GSE129705 comes from Farutin et al. 2019 [2]. Choi et al. 2026 [3] is an 8-cohort blood meta-analysis whose 39-gene signature is benchmarked here on cohorts it did not use. Zhu et al. 2026 [4] report high baseline NLR with better adalimumab response.

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and machine learning accurately predict clinical response to adalimumab and etanercept therapy in patients with rheumatoid arthritis. Arthritis Rheumatol. 2021. doi:10.1002/art.41516. PMID [32909363](https://pubmed.ncbi.nlm.nih.gov/32909363/).
2. Farutin V, Prod'homme T, McConnell K, et al. Molecular profiling of rheumatoid arthritis patients reveals an association between innate and adaptive cell populations and response to anti-tumor necrosis factor. Arthritis Res Ther. 2019. doi:10.1186/s13075-019-1999-3. PMID [31647025](https://pubmed.ncbi.nlm.nih.gov/31647025/).
3. Choi Y, Kim T, Kim HJ, Lee D, Lee KE. Blood-based gene signatures associated with therapeutic response to anti-TNF therapy in rheumatoid arthritis: a combined meta-analytical and machine learning approach. EULAR Rheumatol Open. 2026. doi:10.1016/j.ero.2025.11.022. PMID [42370093](https://pubmed.ncbi.nlm.nih.gov/42370093/).
4. Zhu J, Hu J, Dai S, et al. High baseline neutrophil-to-lymphocyte ratio is associated with better adalimumab response in patients with rheumatoid arthritis. J Int Med Res. 2026. doi:10.1177/03000605261457287. PMID [42315332](https://pubmed.ncbi.nlm.nih.gov/42315332/).
5. Boumechache M, Dilekh T, Malki I, Slimani S. Machine learning and artificial intelligence for predicting anti-TNF treatment response in rheumatoid arthritis: a systematic review. Clin Rheumatol. 2026. doi:10.1007/s10067-026-08525-w. PMID [43058391](https://pubmed.ncbi.nlm.nih.gov/43058391/).
6. Kim TH, Choi SJ, Lee YH, Song GG, Ji JD. Gene expression profile predicting the response to anti-TNF treatment in patients with rheumatoid arthritis; analysis of GEO datasets. Joint Bone Spine. 2014. doi:10.1016/j.jbspin.2014.01.013. PMID [24561023](https://pubmed.ncbi.nlm.nih.gov/24561023/).
7. Toonen EJ, Gilissen C, Franke B, et al. Validation study of existing gene expression signatures for anti-TNF treatment in patients with rheumatoid arthritis. PLoS One. 2012. doi:10.1371/journal.pone.0033199. PMID [22457743](https://pubmed.ncbi.nlm.nih.gov/22457743/).
8. Bienkowska JR, Dalgin GS, Batliwalla F, et al. Convergent Random Forest predictor: methodology for predicting drug response from genome-scale data applied to anti-TNF response. Genomics. 2009. doi:10.1016/j.ygeno.2009.08.008. PMID [19699293](https://pubmed.ncbi.nlm.nih.gov/19699293/).

## Cite

See `CITATION.cff` (GitHub's "Cite this repository" button). Code: MIT license. Data: public NCBI GEO series listed above.
