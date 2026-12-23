"""How much does choosing genes outside cross-validation inflate accuracy? A Tao-2021-style gene-level test on GSE138746.

Follows Tao et al. where the main text is explicit: one model per drug and cell type, EULAR good + moderate = responder,
genes with nominal P < 0.05, random forest. The only difference between the two modes is where genes are chosen:
  outside  genes chosen once on all patients, then the forest is cross-validated (test patients influenced the choice)
  inside   genes chosen again within every training fold (test patients never seen)
Shuffled labels show what each mode scores when there is nothing to find.
shortcut: ANOVA F-test on log2 CPM instead of DESeq2, fast enough to repeat per fold and per shuffle; use DESeq2 for an
exact replication, together with Tao's supplementary methods.

Writes results/selection_leakage.csv and results/selection_leakage_null.csv. Run from repo root: python src/selection_leakage.py
"""
import sys
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectFpr
from sklearn.metrics import make_scorer, recall_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, cross_validate
from sklearn.pipeline import make_pipeline

from train import CFG, CV, ML, P, R, SEED

GSE = CFG.find("cohorts/cohort[@role='discovery']").get("id")
FOLDS, REPEATS = int(CV.get("outer_folds")), int(CV.get("outer_repeats"))
N_PERM = int(ML.find("permutation_test").get("n"))
BEST = {("Adalimumab", "PBMC"), ("Etanercept", "CD4+ T cells")}  # Tao's best RNA model per drug: these get the null
SCORES = {"accuracy": "accuracy", "roc_auc": "roc_auc", "tpr": "recall",
          "tnr": make_scorer(recall_score, pos_label=0)}


def evaluate(X, y, mode, cv):
    """Mean CV scores; the two modes share folds, forest and gene rule, and differ only in where genes are chosen."""
    warnings.filterwarnings("ignore")  # genes constant within a training fold get P = NaN and are not selected
    rf = RandomForestClassifier(n_estimators=500, random_state=SEED)
    select = SelectFpr(alpha=0.05)
    if mode == "outside":
        X, model = select.fit_transform(X, y), rf
    else:
        model = make_pipeline(select, rf)
    res = cross_validate(model, X, y, cv=cv, scoring=SCORES, error_score="raise")
    return {k: res[f"test_{k}"].mean() for k in SCORES}


def load_arm(meta, counts, drug, cell):
    m = meta[(meta["drug"] == drug) & (meta["cell_type"] == cell)]
    assert set(m["label"]) == {"responder", "non_responder", "exclude"}, set(m["label"])  # "exclude" is moderate here
    c = counts[m["title"]]
    c = c[(c >= 10).mean(axis=1) >= 0.2]  # label-blind expression filter
    return np.log2(c / c.sum() * 1e6 + 1).T.to_numpy(), (m["label"] != "non_responder").astype(int).to_numpy()


def self_check():
    """Pure noise: choosing genes outside CV must look predictive, inside must not."""
    rng = np.random.default_rng(0)
    y = np.tile([0, 1], 20)
    cv = StratifiedKFold(5, shuffle=True, random_state=0)
    noise = [rng.normal(size=(40, 3000)) for _ in range(5)]
    auc = {m: np.mean([r["roc_auc"] for r in Parallel(n_jobs=-2)(delayed(evaluate)(X, y, m, cv) for X in noise)])
           for m in ("outside", "inside")}
    assert auc["outside"] > 0.9 and 0.3 < auc["inside"] < 0.7, auc
    print("self-check on pure noise, AUC:", {k: round(float(v), 2) for k, v in auc.items()}, flush=True)


if __name__ == "__main__":
    self_check()
    if "--check" in sys.argv:
        sys.exit()
    meta = pd.read_csv(P / f"{GSE}_meta.csv")
    counts = pd.read_parquet(P / f"{GSE}_counts.parquet")
    arms = {(d, c): load_arm(meta, counts, d, c) for d in ("Adalimumab", "Etanercept") for c in sorted(meta["cell_type"].unique())}
    single = StratifiedKFold(FOLDS, shuffle=True, random_state=SEED)
    rows, nulls = [], []
    with Parallel(n_jobs=-2) as pool:
        for (drug, cell), (X, y) in arms.items():
            splits = list(RepeatedStratifiedKFold(n_splits=FOLDS, n_repeats=REPEATS, random_state=SEED).split(X, y))
            for mode in ("outside", "inside"):
                reps = pd.DataFrame(pool(delayed(evaluate)(X, y, mode, splits[i:i + FOLDS])
                                         for i in range(0, len(splits), FOLDS)))
                row = dict(drug=drug, cell_type=cell, selection=mode, n=len(y), responders=int(y.sum()),
                           majority_class=max(y.mean(), 1 - y.mean()), genes=X.shape[1], **reps.mean(),
                           acc_rep_min=reps["accuracy"].min(), acc_rep_max=reps["accuracy"].max())
                if (drug, cell) in BEST:
                    rng = np.random.default_rng(SEED)
                    obs = evaluate(X, y, mode, single)
                    null = pd.DataFrame(pool(delayed(evaluate)(X, rng.permutation(y), mode, single) for _ in range(N_PERM)))
                    for k in ("accuracy", "roc_auc"):
                        row |= {f"{k}_single": obs[k], f"{k}_null_mean": null[k].mean(),
                                f"{k}_p": (1 + (null[k] >= obs[k]).sum()) / (1 + N_PERM)}
                    nulls.append(null.assign(drug=drug, cell_type=cell, selection=mode))
                rows.append(row)
                print({k: round(float(v), 3) if isinstance(v, (float, np.floating)) else v for k, v in row.items()}, flush=True)
    pd.DataFrame(rows).round(3).to_csv(R / "selection_leakage.csv", index=False)
    pd.concat(nulls).round(3).to_csv(R / "selection_leakage_null.csv", index=False)
