"""Close replication of the two best RNA models of Tao et al. 2021, following their Supplementary Methods.

Same as the paper: listed outlier samples removed, genes with mean count > 5, upper-quartile normalisation, DESeq2 nominal
P < 0.05 and baseMean > 50, normalised counts as features, random forest with mtry = 3, repeated 5-fold CV.
Different: PyDESeq2 has no likelihood-ratio test, so its Wald test is used; 1,001 trees (a value in their grid) instead of
10,001; gene symbols instead of Ensembl IDs; 5 CV repeats instead of 100.

Four settings, same forest throughout:
  published        genes chosen once on all patients, then the forest is cross-validated
  inside           genes chosen again on each training fold
  shuffled         labels shuffled, then the whole 'published' procedure, scored against the shuffled labels
  shuffled_genes   genes chosen with shuffled labels, but forest trained and scored on the TRUE labels: this looks like a
                   control but cannot reveal selection leakage

DESeq2 fits are cached in data/processed/tao_de/, so an interrupted run continues where it stopped.
Writes results/tao_replication.csv. Run from repo root: python src/tao_replication.py   (about 30 min the first time)
"""
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import recall_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

from train import P, R, SEED

GSE, REPEATS, N_SHUFFLE, WORKERS = "GSE138746", 5, 50, 8
OUTLIERS = {"PBMC_A_g_09", "CD14_E_g_32", "CD14_E_g_39", "CD4_E_g_32", "CD4_A_m_63"}
ARMS = {"ada_pbmc": ("Adalimumab", "PBMC", 0.859), "etn_cd4": ("Etanercept", "CD4+ T cells", 0.790)}
CACHE = P / "tao_de"


def load_arm(drug, cell):
    meta = pd.read_csv(P / f"{GSE}_meta.csv").query("cell_type == @cell")
    assert OUTLIERS & set(meta["title"]), "outlier names not found"
    c = pd.read_parquet(P / f"{GSE}_counts.parquet")[meta["title"]]
    c = c[c.mean(axis=1) > 5]
    uq = c.apply(lambda s: np.quantile(s[s > 0], .75))
    m = meta[(meta["drug"] == drug) & ~meta["title"].isin(OUTLIERS)]
    return (c / uq * uq.mean()).round().astype(int)[m["title"]].T, (m["label"] != "non_responder").astype(int).to_numpy()


def de_genes(X, y, name):
    """Genes with nominal P < 0.05 and baseMean > 50, from the given patients only."""
    f = CACHE / f"{name}.csv"
    if not f.exists():
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.default_inference import DefaultInference
        from pydeseq2.ds import DeseqStats
        warnings.filterwarnings("ignore")
        inf = DefaultInference(n_cpus=1)
        meta = pd.DataFrame({"resp": np.where(y == 1, "r", "n")}, index=X.index)
        d = DeseqDataSet(counts=X, metadata=meta, design="~resp", quiet=True, inference=inf, refit_cooks=False)
        d.deseq2()
        s = DeseqStats(d, contrast=["resp", "r", "n"], quiet=True, inference=inf, cooks_filter=False, independent_filter=False)
        s.summary()
        tmp = f.with_suffix(".tmp")
        s.results_df[["baseMean", "pvalue"]].to_csv(tmp)
        tmp.replace(f)  # a killed run never leaves a half-written file behind
    r = pd.read_csv(f, index_col=0)
    return r.index[(r["pvalue"] < .05) & (r["baseMean"] > 50)]


def forest_cv(X, y, splits, genes_for_fold):
    """Mean test-fold accuracy, AUC, TPR, TNR; genes_for_fold(i) gives the genes used in fold i."""
    out = []
    for i, (tr, te) in enumerate(splits):
        Z = X[genes_for_fold(i)].to_numpy()
        p = RandomForestClassifier(1001, max_features=3, random_state=SEED).fit(Z[tr], y[tr]).predict_proba(Z[te])[:, 1]
        hit = (p > .5).astype(int)
        out.append(((hit == y[te]).mean(), roc_auc_score(y[te], p), recall_score(y[te], hit), recall_score(y[te], hit, pos_label=0)))
    return dict(zip(("accuracy", "auc", "tpr", "tnr"), np.mean(out, axis=0)))


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    rows = []
    with Parallel(n_jobs=WORKERS, verbose=5) as pool:
        data, jobs = {}, []
        for arm, (drug, cell, _) in ARMS.items():
            X, y = load_arm(drug, cell)
            splits = list(RepeatedStratifiedKFold(n_splits=5, n_repeats=REPEATS, random_state=SEED).split(X, y))
            rng = np.random.default_rng(SEED)
            shuffles = [rng.permutation(y) for _ in range(N_SHUFFLE)]
            data[arm] = X, y, splits, shuffles
            jobs += [delayed(de_genes)(X, y, f"{arm}_all")]
            jobs += [delayed(de_genes)(X.iloc[tr], y[tr], f"{arm}_fold{i}") for i, (tr, _) in enumerate(splits)]
            jobs += [delayed(de_genes)(X, s, f"{arm}_shuffle{i}") for i, s in enumerate(shuffles)]
        pool(jobs)

        for arm, (drug, cell, reported) in ARMS.items():
            X, y, splits, shuffles = data[arm]
            genes = de_genes(X, y, f"{arm}_all")
            fold = [de_genes(None, None, f"{arm}_fold{i}") for i in range(len(splits))]
            sh = [de_genes(None, None, f"{arm}_shuffle{i}") for i in range(N_SHUFFLE)]
            real = pool([delayed(forest_cv)(X, y, splits, lambda i: genes), delayed(forest_cv)(X, y, splits, lambda i: fold[i])])
            # Each shuffle uses 5 folds; the real 'published' accuracy is also computed on 5 folds for its p-value.
            cv = lambda t, k: list(RepeatedStratifiedKFold(n_splits=5, n_repeats=1, random_state=k).split(X, t))
            single = pd.DataFrame(pool(delayed(forest_cv)(X, y, cv(y, k), lambda i: genes) for k in range(REPEATS)))
            null = pd.DataFrame(pool(delayed(forest_cv)(X, s, cv(s, k), lambda i, g=g: g) for k, (s, g) in enumerate(zip(shuffles, sh))))
            fake = pd.DataFrame(pool(delayed(forest_cv)(X, y, cv(y, k), lambda i, g=g: g) for k, g in enumerate(sh)))
            base = dict(arm=arm, drug=drug, cell_type=cell, n=len(y), responders=int(y.sum()),
                        majority_class=max(y.mean(), 1 - y.mean()), reported_accuracy=reported)
            obs = single["accuracy"].mean()
            for setting, s, g in [("published", real[0], [genes]), ("inside", real[1], fold),
                                  ("shuffled", null.mean(), sh), ("shuffled_genes", fake.mean(), sh)]:
                rows.append(base | dict(setting=setting, genes=np.mean([len(v) for v in g])) | dict(s))
            rows[-2] |= dict(acc_p5=null["accuracy"].quantile(.05), acc_p95=null["accuracy"].quantile(.95),
                             p_published_vs_shuffled=(1 + (null["accuracy"] >= obs).sum()) / (1 + N_SHUFFLE))
    out = pd.DataFrame(rows).round(3)
    out.to_csv(R / "tao_replication.csv", index=False)
    print(out.to_string(index=False))
