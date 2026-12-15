#!/usr/bin/env python3
"""DCGS training and evaluation pipeline (TNBC, EFS / OS).

    python metasig_pipeline.py --config config_EFS.yaml --stage all --n-jobs 30
    python metasig_pipeline.py --config config_EFS.yaml --stage evaluate

Stages (in order):
    data       clinical table + per-cohort z-scored expression
    select     DCGS from the univariate tables; LASSO / forward refinements in every LOCO fold
    freeze     final DCGS, DCGS_LS, DCGS_FS gene sets
    fit        CoxPH and DeepSurv on all discovery cohorts (CV hyperparameter search)
    fitpub     the same models refitted on each published signature's genes
    nested     LOCO models for held-out performance
    predict    risk scores for every cohort + Q3 cutoff of the training scores
    scoreprep  inputs for ssGSEA / singscore of the frozen sets
    rscore     runs score_frozen_sets.R
    evaluate   C-index, AUC (3y, 5y), IBS for our models
    benchmark  same metrics for the published scores; unified table
    report     REPORT.md
"""
import argparse
import datetime
import glob
import json
import logging
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import warnings
from collections import Counter
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import yaml
from joblib import Parallel, delayed
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.metrics import concordance_index_censored, cumulative_dynamic_auc, integrated_brier_score
from sksurv.util import Surv

from metasig_models import SELU_A, SELU_L, DeepSurvNP, LinearCox, activation, breslow

warnings.filterwarnings("ignore")



# ============================================================================
# Utilities
# ============================================================================

def log(*args):
    logging.info(" ".join(str(x) for x in args))


def need(*paths, stage=""):
    """Stop with a clear message if an earlier stage has not been run."""
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        sys.exit(f"stage '{stage}' needs outputs that do not exist yet: {missing}")


def first_present(df, names):
    for n in names:
        if n in df.columns:
            return n
    return None


def to_event(s):
    """0/1 event column; also accepts labels such as '1:Recurred'."""
    x = pd.to_numeric(s, errors="coerce")
    if x.isna().mean() > 0.5:
        x = s.astype(str).str.extract(r"^\s*([01])")[0].astype(float)
    return x


def read_matrix(path, ids):
    """Read an expression csv in either orientation and return samples x genes for the given ids."""
    m = pd.read_csv(path, index_col=0)
    m.index, m.columns = m.index.astype(str).str.strip(), m.columns.astype(str).str.strip()
    ids = set(ids)
    if len(ids & set(m.index)) < len(ids & set(m.columns)):
        m = m.T
    m = m.loc[m.index.isin(ids)]
    m = m.loc[~m.index.duplicated()]
    m = m.loc[:, ~m.columns.duplicated()]
    return m.apply(pd.to_numeric, errors="coerce")


def read_score_table(path, ids):
    """Published score matrix (samples x signatures, either orientation)."""
    m = pd.read_csv(path, index_col=0)
    m.index, m.columns = m.index.astype(str).str.strip(), m.columns.astype(str).str.strip()
    ids = set(ids)
    if len(ids & set(m.index)) < len(ids & set(m.columns)):
        m = m.T
    return m.apply(pd.to_numeric, errors="coerce")


def zscore(m):
    """Gene-wise z-score within one cohort (ddof=0)."""
    sd = m.std(axis=0, ddof=0)
    return (m - m.mean(axis=0)) / sd.replace(0, np.nan)


def read_gmt(path):
    sets = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[0].strip():
            sets[p[0].strip()] = [g.strip() for g in p[2:] if g.strip() and g.strip() != "NA"]
    return sets


# ============================================================================
# Metrics: C-index, AUC (3y, 5y), integrated Brier score
# ============================================================================

HORIZONS = (3.0, 5.0)
# time grid (years) on which survival probabilities are stored for the IBS
IBS_GRID = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0)


def surv_col(x):
    return f"surv_{float(x):.1f}y"


def cindex(t, e, r):
    try:
        return float(concordance_index_censored(np.asarray(e).astype(bool), np.asarray(t, float), np.asarray(r, float))[0])
    except Exception:
        return np.nan


def auc_at(t, e, r, horizons=HORIZONS):
    y = Surv.from_arrays(np.asarray(e).astype(bool), np.asarray(t, float))
    out = []
    for h in horizons:
        try:
            out.append(float(cumulative_dynamic_auc(y, y, np.asarray(r, float), [h])[0][0]))
        except Exception:
            out.append(np.nan)
    return out


def ibs(y_train, t, e, S, grid=IBS_GRID):
    """Integrated Brier score. S = n x len(grid) survival probabilities.

    Grid points outside the follow-up of the evaluated cohort, or beyond the training
    follow-up, are dropped. The censoring distribution comes from y_train.
    """
    try:
        t, grid = np.asarray(t, float), np.asarray(grid, float)
        y_test = Surv.from_arrays(np.asarray(e).astype(bool), t)
        ok = (grid >= t.min()) & (grid < t.max()) & (grid < y_train["time"].max())
        if ok.sum() < 2:
            return np.nan
        return float(integrated_brier_score(y_train, y_test, np.asarray(S, float)[:, ok], grid[ok]))
    except Exception:
        return np.nan


def bootstrap_ci(t, e, r, n_boot, seed):
    """95% percentile intervals for C-index and AUC; resampling is stratified on the event."""
    rng = np.random.default_rng(seed)
    ie, ic = np.where(e == 1)[0], np.where(e == 0)[0]
    vals = {"c": [], "auc3": [], "auc5": []}
    fails = {"c": 0, "auc3": 0, "auc5": 0}
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(ie, len(ie)), rng.choice(ic, len(ic))]) if len(ic) else rng.choice(ie, len(ie))
        tt, ee, rr = t[idx], e[idx], r[idx]
        c = cindex(tt, ee, rr)
        a3, a5 = auc_at(tt, ee, rr)
        for k, v in (("c", c), ("auc3", a3), ("auc5", a5)):
            if np.isfinite(v):
                vals[k].append(v)
            else:
                fails[k] += 1
    res = {}
    for k, v in vals.items():
        v = np.array(v)
        res[f"{k}_lo"] = float(np.quantile(v, .025)) if len(v) >= 20 else np.nan
        res[f"{k}_hi"] = float(np.quantile(v, .975)) if len(v) >= 20 else np.nan
        res[f"{k}_boot_ok"], res[f"{k}_boot_fail"] = len(v), fails[k]
    return res


def evaluate_scores(label, t, e, r, n_boot, seed, y_train=None, S=None):
    """One metrics row for one score in one cohort."""
    row = dict(label, n=int(len(t)), events=int(e.sum()), c_index=cindex(t, e, r))
    row["auc3"], row["auc5"] = auc_at(t, e, r)
    row["ibs"] = ibs(y_train, t, e, S) if (y_train is not None and S is not None) else np.nan
    if n_boot > 0 and e.sum() >= 5:
        row.update(bootstrap_ci(t, e, r, n_boot, seed))
    row["n_boot"], row["boot_seed"] = n_boot, seed
    return row


# ============================================================================
# CoxPH / DeepSurv fitting, CV hyperparameter search
# ============================================================================

MODELS = ["CoxPH", "DeepSurv"]
DEFAULT_WEIGHTS = ["none"]
MIN_MODEL_GENES = 3   # gene sets with fewer modelable genes are not fitted


# ---------------------------------------------------------------- patient weights
def make_weights(cohort, event, scheme="none"):
    """Unweighted fitting: every patient gets weight 1."""
    if scheme != "none":
        raise ValueError(f"unknown weighting '{scheme}' (only 'none' is supported)")
    return np.ones(len(np.asarray(cohort)))


# ---------------------------------------------------------------- Cox loss and DeepSurv
def cox_loss_grad(eta, w, event, order, last):
    """Weighted Cox negative partial log-likelihood (Breslow ties) per weighted event, and its gradient."""
    es, ws, ds = eta[order], w[order], event[order]
    m = es.max()
    ex = ws * np.exp(es - m)
    S = np.cumsum(ex)[last]
    evw = ws * ds
    norm = evw.sum()
    loss = -np.sum(evw * (es - m - np.log(S)))
    T = np.zeros(len(ex))
    np.add.at(T, last, evw / S)
    A = np.cumsum(T[::-1])[::-1]
    g = np.empty(len(ex))
    g[order] = (-evw + ex * A) / norm
    return loss / norm, g


def _act_grad(z, kind):
    if kind == "selu":
        return SELU_L * np.where(z > 0, 1.0, SELU_A * np.exp(np.minimum(z, 0)))
    return (z > 0).astype(float)


def train_mlp(X, t, e, w, hp, seed, val_frac=0.2, patience=50):
    """One DeepSurv network: MLP with dropout and L2, full-batch Adam with lr decay.

    20% of the patients (stratified by event) are held back for early stopping on
    the C-index; the weights of the best epoch are returned as a list of (W, b).
    """
    rng = np.random.default_rng(seed)
    act, dropout, lr0, decay, wd = hp["act"], hp["dropout"], hp["lr"], hp["lr_decay"], hp["wd"]

    va = np.zeros(len(t), bool)
    for ev in (0, 1):
        ii = rng.permutation(np.where(e == ev)[0])
        va[ii[:int(round(val_frac * len(ii)))]] = True
    use_val = e[va].sum() >= 3 and e[~va].sum() >= 3
    tr = ~va if use_val else np.ones(len(t), bool)
    Xtr, ttr, etr, wtr = X[tr], t[tr], e[tr], w[tr]

    sizes = [X.shape[1]] + list(hp["hidden"]) + [1]
    gain = 1.0 if act == "selu" else 2.0   # LeCun init for SELU, He init for ReLU
    W = [rng.normal(0, np.sqrt(gain / sizes[i]), (sizes[i], sizes[i + 1])) for i in range(len(sizes) - 1)]
    b = [np.zeros(sizes[i + 1]) for i in range(len(sizes) - 1)]
    mW, vW = [np.zeros_like(x) for x in W], [np.zeros_like(x) for x in W]
    mb, vb = [np.zeros_like(x) for x in b], [np.zeros_like(x) for x in b]
    order = np.argsort(-ttr, kind="stable")
    last = np.searchsorted(-ttr[order], -ttr[order], side="right") - 1
    b1, b2, eps, L = 0.9, 0.999, 1e-8, len(W)
    best, best_c, bad = None, -np.inf, 0

    for ep in range(1, int(hp["epochs"]) + 1):
        lr = lr0 / (1.0 + decay * ep)
        # forward pass with dropout
        h, zs, hs, ms = Xtr, [], [Xtr], []
        for i in range(L - 1):
            z = h @ W[i] + b[i]
            h = activation(z, act)
            m = (rng.random(h.shape) > dropout) / (1 - dropout) if dropout > 0 else np.ones_like(h)
            h = h * m
            zs.append(z)
            ms.append(m)
            hs.append(h)
        eta = (h @ W[-1] + b[-1]).ravel()
        _, g = cox_loss_grad(eta, wtr, etr, order, last)

        # backward pass
        d = g[:, None]
        gW, gb = [None] * L, [None] * L
        gW[-1], gb[-1] = hs[-1].T @ d + wd * W[-1], d.sum(0)
        d = d @ W[-1].T
        for i in range(L - 2, -1, -1):
            d = d * ms[i] * _act_grad(zs[i], act)
            gW[i], gb[i] = hs[i].T @ d + wd * W[i], d.sum(0)
            if i > 0:
                d = d @ W[i].T

        # Adam
        for i in range(L):
            for p, gr, mm, vv in ((W, gW, mW, vW), (b, gb, mb, vb)):
                mm[i] = b1 * mm[i] + (1 - b1) * gr[i]
                vv[i] = b2 * vv[i] + (1 - b2) * gr[i] ** 2
                p[i] = p[i] - lr * (mm[i] / (1 - b1 ** ep)) / (np.sqrt(vv[i] / (1 - b2 ** ep)) + eps)

        if use_val:
            c_val = cindex(t[va], e[va], DeepSurvNP.forward(list(zip(W, b)), X[va], act))
            if np.isfinite(c_val) and c_val > best_c:
                best_c, bad = c_val, 0
                best = [(w_.copy(), b_.copy()) for w_, b_ in zip(W, b)]
            else:
                bad += 1
                if bad >= patience:
                    break
    return best if best is not None else list(zip(W, b))


def fit_cox_coef(X, t, e, w, penalizer):
    """Penalised (L2) weighted Cox model; robust SEs are used when the weights are not all 1."""
    cols = [f"g{i}" for i in range(X.shape[1])]
    df = pd.DataFrame(X, columns=cols)
    df["_t"], df["_e"], df["_w"] = t, e, w
    w_ = df["_w"].to_numpy(float)
    cph = CoxPHFitter(penalizer=penalizer).fit(df, "_t", "_e", weights_col="_w", strata=None,
                                               robust=not np.allclose(w_, 1))
    return cph.params_.reindex(cols).to_numpy(float)


# ---------------------------------------------------------------- CV folds and score
def cv_label(cohort, event, n_splits):
    """Stratification label cohort x event; rare labels fall back to cohort, then to 'rare'."""
    lab = pd.Series(cohort).astype(str) + "_" + pd.Series(event).astype(str)
    small = lab.map(lab.value_counts()) < n_splits
    lab[small] = pd.Series(cohort).astype(str)[small]
    small = lab.map(lab.value_counts()) < n_splits
    lab[small] = "rare"
    return lab.to_numpy()


def make_folds(cohort, event, n_splits, seed):
    lab = cv_label(cohort, event, n_splits)
    f = np.zeros(len(lab), int)
    skf = StratifiedKFold(n_splits, shuffle=True, random_state=seed)
    for i, (_, va) in enumerate(skf.split(np.zeros(len(lab)), lab)):
        f[va] = i
    return f


def cv_score(fit_predict, X, t, e, w, cohort, folds, min_n, min_ev):
    """Mean over folds of the mean within-cohort C-index in the validation fold.

    Cohorts with fewer than min_n patients or min_ev events in a fold are skipped.
    """
    per_fold, by_cohort = [], {}
    for f in np.unique(folds):
        tr, va = folds != f, folds == f
        try:
            r = fit_predict(X[tr], t[tr], e[tr], w[tr], X[va])
        except Exception:
            continue
        cs = []
        for c in np.unique(cohort[va]):
            mk = va & (cohort == c)
            m_ = mk[va]
            if m_.sum() >= min_n and e[mk].sum() >= min_ev:
                v = cindex(t[mk], e[mk], r[m_])
                if np.isfinite(v):
                    cs.append(v)
                    by_cohort.setdefault(c, []).append(v)
        if cs:
            per_fold.append(float(np.mean(cs)))
    if not per_fold:
        return np.nan, {}
    return float(np.mean(per_fold)), {c: round(float(np.mean(v)), 4) for c, v in by_cohort.items()}


# ---------------------------------------------------------------- one fit = HPO + final model
def _deepsurv_space(trial):
    n_layers = trial.suggest_int("n_layers", 1, 3)
    return {"hidden": [trial.suggest_categorical("units", [8, 16, 32, 64, 128])] * n_layers,
            "act": trial.suggest_categorical("act", ["relu", "selu"]),
            "dropout": trial.suggest_float("dropout", 0.0, 0.5),
            "lr": trial.suggest_float("lr", 1e-3, 3e-2, log=True),
            "lr_decay": trial.suggest_float("lr_decay", 1e-4, 1e-2, log=True),
            "wd": trial.suggest_float("wd", 1e-5, 1e-2, log=True),
            "epochs": trial.suggest_categorical("epochs", [100, 200, 500])}


def fit_one(task):
    """Hyperparameter search by CV on the training data, then the final fit on all of it."""
    import optuna
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    mdir, hdir, name = Path(task["model_dir"]), Path(task["hpo_dir"]), task["name"]
    if (mdir / "model.joblib").exists() and (mdir / "model.json").exists() and not task["force"]:
        return {"name": name, "status": "ok (reused)"}
    X, t, e, w, coh, folds = task["X"], task["t"], task["e"], task["w"], task["cohort"], task["folds"]
    mcfg, seed = task["models_cfg"], task["seed"]
    mn, me = task["min_n"], task["min_ev"]
    hdir.mkdir(parents=True, exist_ok=True)
    mdir.mkdir(parents=True, exist_ok=True)

    if task["model"] == "CoxPH":
        trials = []
        for pen in mcfg["coxph_penalizers"]:
            sc, bc = cv_score(lambda Xt, tt, et, wt, Xv, pen=pen: Xv @ fit_cox_coef(Xt, tt, et, wt, pen),
                              X, t, e, w, coh, folds, mn, me)
            trials.append({"penalizer": pen, "cv_c": sc, "cohort_c": json.dumps(bc)})
        trials = pd.DataFrame(trials)
        trials.to_csv(hdir / "trials.csv", index=False)
        ok = trials.dropna(subset=["cv_c"])
        if ok.empty:
            return {"name": name, "status": "failed: no valid CV score"}
        best = ok.sort_values(["cv_c", "penalizer"], ascending=[False, False]).iloc[0]   # ties -> stronger penalty
        hp = {"penalizer": float(best["penalizer"])}
        cv_best = float(best["cv_c"])
        model = LinearCox(task["genes"], fit_cox_coef(X, t, e, w, hp["penalizer"]))
    else:
        def objective(trial):
            hp_ = _deepsurv_space(trial)
            sc, bc = cv_score(lambda Xt, tt, et, wt, Xv: DeepSurvNP.forward(train_mlp(Xt, tt, et, wt, hp_, seed), Xv, hp_["act"]),
                              X, t, e, w, coh, folds, mn, me)
            trial.set_user_attr("cohort_c", json.dumps(bc))
            return -1.0 if not np.isfinite(sc) else sc

        study = optuna.create_study(direction="maximize", sampler=optuna.samplers.TPESampler(seed=seed))
        study.optimize(objective, n_trials=int(mcfg["optuna_trials"]), show_progress_bar=False)
        study.trials_dataframe().to_csv(hdir / "trials.csv", index=False)
        if study.best_value < 0:
            return {"name": name, "status": "failed: no valid CV score"}
        bp = study.best_trial.params
        hp = {"hidden": [bp["units"]] * bp["n_layers"], "act": bp["act"], "dropout": bp["dropout"], "lr": bp["lr"],
              "lr_decay": bp["lr_decay"], "wd": bp["wd"], "epochs": bp["epochs"]}
        cv_best = float(study.best_value)
        nets = [train_mlp(X, t, e, w, hp, seed + s) for s in range(int(mcfg["ens_full"]))]
        model = DeepSurvNP(task["genes"], nets, act=hp["act"])

    eta = model._eta(X)
    model.base_t, model.base_H = breslow(eta, t, e, w)
    model.meta = {"name": name, "gene_set": task["set"], "model": task["model"], "weighting": task["weighting"],
                  "normalization": "zscore_within_cohort", "endpoint": task["endpoint"],
                  "training_cohorts": task["train_cohorts"], "n_train": int(len(t)), "n_events": int(e.sum()),
                  "genes": task["genes"], "hyperparameters": hp, "cv_mean_per_cohort_c": cv_best, "seed": seed,
                  "design": task["design"], "family": task["family"], "n_genes_requested": task["n_requested"]}
    joblib.dump(model, mdir / "model.joblib")

    import lifelines, optuna as _optuna, scipy, sklearn, sksurv
    info = dict(model.meta, python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                scipy=scipy.__version__, sklearn=sklearn.__version__, lifelines=lifelines.__version__,
                sksurv=sksurv.__version__, optuna=_optuna.__version__)
    json.dump(info, open(mdir / "model.json", "w"), indent=1, default=str)
    json.dump({"selected": hp, "cv_mean_per_cohort_c": cv_best, "n_folds": int(len(np.unique(folds)))},
              open(hdir / "selected.json", "w"), indent=1)

    # the saved model must give back the same scores
    back = joblib.load(mdir / "model.joblib")
    diff = float(np.max(np.abs(back.predict_risk(pd.DataFrame(X, columns=task["genes"])) - eta)))
    if diff >= 1e-8:
        return {"name": name, "status": f"failed: reload mismatch {diff:.2e}"}
    return {"name": name, "status": "ok", "cv_c": cv_best, "n_genes_used": len(task["genes"]),
            "n_genes_requested": task["n_requested"]}


def build_tasks(cfg, a, clin, expr, sets, train_cohorts, design, root, tag="", family="DCGS_family", weights=None):
    """One task per gene set x model x weighting, all on the same pooled training data and CV folds."""
    weights = weights or cfg.get("weights") or DEFAULT_WEIGHTS
    root = Path(root)
    tr = clin[clin.cohort.isin(train_cohorts)]
    parts = []
    for c in train_cohorts:
        g = tr[tr.cohort == c].set_index("pid")
        m = expr[c].loc[g.index.intersection(expr[c].index)]
        parts.append(pd.concat([g.loc[m.index, ["cohort", "time", "event"]], m], axis=1))
    df = pd.concat(parts)
    cv = cfg["cv"]
    folds = make_folds(df["cohort"].to_numpy(), df["event"].to_numpy(), int(cv["n_splits"]), int(cfg["seed"]))
    root.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"pid": df.index, "cohort": df["cohort"].values, "event": df["event"].values, "fold": folds}).to_csv(
        root / f"hpo_folds{tag}.csv", index=False)

    tasks, skipped, small = [], [], []
    for s, genes_req in sets.items():
        genes_req = list(genes_req)
        genes = [g for g in genes_req if g in df.columns]
        if len(genes) < MIN_MODEL_GENES:
            for mo in MODELS:
                for wt in weights:
                    skipped.append({"name": f"{s}__{mo}__w-{wt}{tag}",
                                    "status": f"skipped: fewer than {MIN_MODEL_GENES} modelable genes "
                                              f"({len(genes)} of {len(genes_req)} requested)"})
            small.append({"design": design, "family": family, "gene_set": s, "n_genes_requested": len(genes_req),
                          "n_genes_modelable": len(genes), "genes_modelable": ";".join(genes),
                          "genes_missing": ";".join(x for x in genes_req if x not in genes)})
            continue
        X = df[genes].to_numpy(float)
        for mo in MODELS:
            for wt in weights:
                tasks.append({"name": f"{s}__{mo}__w-{wt}{tag}", "set": s, "model": mo, "weighting": wt, "genes": genes,
                              "X": X, "t": df["time"].to_numpy(float), "e": df["event"].to_numpy(int),
                              "w": make_weights(df["cohort"], df["event"], wt), "cohort": df["cohort"].to_numpy(),
                              "folds": folds, "models_cfg": cfg["models"], "min_n": int(cv["min_cohort_n"]),
                              "min_ev": int(cv["min_cohort_events"]), "seed": int(cfg["seed"]),
                              "endpoint": cfg["endpoint"], "train_cohorts": list(train_cohorts), "design": design,
                              "force": a.force, "family": family, "n_requested": len(genes_req),
                              "model_dir": str(root / "models" / s / mo / f"zscore_w-{wt}"),
                              "hpo_dir": str(root / "hpo" / s / mo / f"zscore_w-{wt}")})
    pd.DataFrame(small, columns=["design", "family", "gene_set", "n_genes_requested", "n_genes_modelable",
                                 "genes_modelable", "genes_missing"]).to_csv(root / "gene_sets_not_modelled.csv", index=False)
    if small:
        log(f"{len(small)} gene set(s) with < {MIN_MODEL_GENES} genes not modelled:", [r["gene_set"] for r in small])
    return tasks, skipped


def run_tasks(tasks, skipped, n_jobs, path):
    log(f"{len(tasks)} fits, {len(skipped)} skipped")
    res = Parallel(n_jobs=n_jobs)(delayed(fit_one)(t) for t in tasks)
    st = pd.DataFrame(res + skipped)
    st.to_csv(path, index=False)
    log("fit status:\n" + st["status"].str.split(":").str[0].value_counts().to_string())
    bad = st[~st["status"].str.startswith(("ok", "skipped"))]
    if len(bad):
        log("FAILED fits:\n" + bad.to_string(index=False))
    return st


# ============================================================================
# Within-cohort LASSO and forward selection
# ============================================================================

FS_SEED = 42
FORWARD_MIN_GAIN = 0.005


def _cindex(risk, t, e):
    try:
        return float(concordance_index(t, -risk, e))
    except Exception:
        return np.nan


def _too_small(g, n_genes, min_genes):
    return len(g) < 20 or g["event"].sum() < 5 or n_genes < min_genes


def select_lasso(df_fs, genes):
    """Cox-LASSO per cohort; alpha chosen by 3-fold CV over the data-driven alpha path."""
    rec = {}
    for c, g in df_fs.groupby("cohort"):
        av = [x for x in genes if x in g.columns]
        row = dict(cohort=c, status="ok", n=len(g), n_events=int(g["event"].sum()),
                   alpha=np.nan, cv_c_index=np.nan, selected=[])
        if _too_small(g, len(av), 2):
            row["status"] = "skipped_too_small"
            rec[c] = row
            continue
        X = g[av].values.astype(np.float64)
        y = Surv.from_arrays(event=g["event"].astype(bool).values, time=g["survival_time"].values)
        try:
            pipe = make_pipeline(CoxnetSurvivalAnalysis(l1_ratio=1.0, alpha_min_ratio=0.01, max_iter=10000,
                                                        fit_baseline_model=True))
            pipe.fit(X, y)
            alphas = pipe.named_steps["coxnetsurvivalanalysis"].alphas_
            if len(alphas) == 0:
                row["status"] = "empty_alpha_path"
                rec[c] = row
                continue
            skf = StratifiedKFold(n_splits=3, shuffle=True, random_state=FS_SEED)
            splits = list(skf.split(X, g["event"].astype(int).values))
            gs = GridSearchCV(pipe, param_grid={"coxnetsurvivalanalysis__alphas": [[a] for a in alphas]},
                              cv=splits, refit=True, n_jobs=1, error_score=0.5)
            gs.fit(X, y)
            best = gs.best_estimator_.named_steps["coxnetsurvivalanalysis"]
            sel = [gn for gn, co in zip(av, best.coef_[:, 0]) if co != 0]
            best_alpha = gs.best_params_["coxnetsurvivalanalysis__alphas"][0]
            row.update(alpha=best_alpha, cv_c_index=gs.best_score_, selected=sel)
            if not sel:
                row["status"] = "no_gene_selected"
            logging.info("    LASSO   %-12s CV C=%.4f  alpha=%.5f  %d genes", c, gs.best_score_, best_alpha, len(sel))
        except Exception as ex:
            row["status"] = f"error: {ex}"
            logging.error("select_lasso [%s]: %s", c, ex)
        rec[c] = row
    return rec


def select_forward(df_fs, genes):
    """Greedy forward selection per cohort (penalised Cox, 3-fold CV C-index); stops when the gain is < 0.005."""
    rec = {}
    for c, g in df_fs.groupby("cohort"):
        av = [x for x in genes if x in g.columns]
        row = dict(cohort=c, status="ok", n=len(g), n_events=int(g["event"].sum()), cv_c_index=np.nan, selected=[])
        if _too_small(g, len(av), 1):
            row["status"] = "skipped_too_small"
            rec[c] = row
            continue
        X_all = g[av]
        t_all, e_all = g["survival_time"].values, g["event"].values
        strata = g["event"].astype(int).values
        skf = StratifiedKFold(n_splits=3, shuffle=True, random_state=FS_SEED)

        def cv_score(cand):
            scores = []
            for tri, vai in skf.split(X_all, strata):
                if e_all[vai].sum() < 2:
                    continue
                try:
                    fit_df = X_all.iloc[tri][cand].copy()
                    fit_df["survival_time"] = t_all[tri]
                    fit_df["event"] = e_all[tri]
                    cph = CoxPHFitter(penalizer=0.1)
                    cph.fit(fit_df, duration_col="survival_time", event_col="event", show_progress=False)
                    risk = cph.predict_partial_hazard(X_all.iloc[vai][cand].copy()).values
                    s = _cindex(risk, t_all[vai], e_all[vai])
                    if not np.isnan(s):
                        scores.append(s)
                except Exception:
                    continue
            return np.mean(scores) if scores else np.nan

        selected, remaining, best_score = [], list(av), 0.0
        while remaining:
            best_cand, best_gene = -np.inf, None
            for gn in remaining:
                s = cv_score(selected + [gn])
                if not np.isnan(s) and s > best_cand:
                    best_cand, best_gene = s, gn
            if best_gene is None or (best_cand - best_score) < FORWARD_MIN_GAIN:
                break
            selected.append(best_gene)
            remaining.remove(best_gene)
            best_score = best_cand
        row.update(cv_c_index=best_score if selected else np.nan, selected=selected)
        if selected:
            logging.info("    Forward %-12s CV C=%.4f  %d genes: %s", c, best_score, len(selected), selected)
        else:
            row["status"] = "no_gene_selected"
        rec[c] = row
    return rec


def consensus(rec, min_cohorts):
    """Genes selected in >= min_cohorts cohorts (no relaxation). Returns (sorted genes, count table)."""
    counts = Counter(g for r in rec.values() for g in r["selected"])
    genes = sorted(g for g, n in counts.items() if n >= min_cohorts)
    tab = pd.DataFrame({"gene": list(counts), "n_cohorts_selected": list(counts.values())})
    tab["selected"] = tab["gene"].isin(genes)
    tab = tab.sort_values(["n_cohorts_selected", "gene"], ascending=[False, True])
    return genes, tab


# ============================================================================
# Stage: data
# ============================================================================

def load_univariate_table(cfg, cohort):
    """Precomputed univariate Cox table of one discovery cohort."""
    pattern = cfg["selection"].get("univariate_pattern", "Univariate_*_genes_{endpoint}_{cohort}.csv")
    pattern = pattern.format(endpoint=cfg["endpoint"], cohort=cohort)
    hits = sorted(glob.glob(os.path.join(cfg["data_dir"], pattern)))
    if len(hits) != 1:
        sys.exit(f"expected one univariate file for {cfg['endpoint']}/{cohort}; pattern={pattern!r}, found {hits}")
    return pd.read_csv(hits[0]), hits[0]


def load_data(out):
    d = Path(out) / "data"
    need(d / "clinical.csv", d / "expr_zscore.joblib", stage="load_data")
    return pd.read_csv(d / "clinical.csv", dtype={"pid": str}), joblib.load(d / "expr_zscore.joblib")


def _common_genes(expr, cohorts):
    common = None
    for c in cohorts:
        gs = set(expr[c].columns[expr[c].notna().all(axis=0)])
        common = gs if common is None else common & gs
    return common


def _read_clinical(cfg):
    ep, tr = cfg["endpoint"], cfg["training"]
    meta = pd.read_csv(os.path.join(cfg["data_dir"], tr["metadata"]), index_col=0).reset_index()
    pid = first_present(meta, ["PATIENT_ID", "patient_id", "SampleID", "ID"])
    coh = first_present(meta, ["Dataset", "dataset", "Cohort", "cohort"])
    tcol = first_present(meta, cfg["survival"]["time_candidates"])
    ecol = first_present(meta, cfg["survival"]["event_candidates"])
    if None in (pid, coh, tcol, ecol):
        sys.exit(f"training metadata is missing a column: id={pid} cohort={coh} time={tcol} event={ecol}")
    log("training metadata columns:", pid, coh, tcol, ecol)
    clin = pd.DataFrame({"pid": meta[pid].astype(str).str.strip(), "cohort": meta[coh].astype(str).str.strip(),
                         "time": pd.to_numeric(meta[tcol], errors="coerce") / float(cfg["survival"]["time_divisor"]),
                         "event": to_event(meta[ecol]), "split": "Discovery"})
    clin = clin[~clin["cohort"].isin(cfg.get("exclude_cohorts") or [])]

    parts = [clin]
    k = "efs" if ep == "EFS" else "os"
    for name, v in cfg["validation"].items():
        if ep == "OS" and not v.get("has_os", False):
            log("validation cohort", name, "has no OS, skipped")
            continue
        vm = pd.read_csv(os.path.join(cfg["validation_dir"], v["meta"]), sep=v.get("sep", "\t"))
        months = bool(v.get(f"{k}_months", False))
        parts.append(pd.DataFrame({"pid": vm[v.get("pid", "PATIENT_ID")].astype(str).str.strip(), "cohort": name,
                                   "time": pd.to_numeric(vm[v[f"{k}_time"]], errors="coerce") / (12.0 if months else 1.0),
                                   "event": to_event(vm[v[f"{k}_event"]]), "split": "External"}))
    clin = pd.concat(parts, ignore_index=True)
    n0 = len(clin)
    clin = clin[(clin["time"] > 0) & clin["event"].isin([0, 1])].copy()
    clin["event"] = clin["event"].astype(int)
    log(f"patients with usable {ep}: {len(clin)} of {n0}")

    dup = clin[clin.duplicated(["cohort", "pid"], keep=False)]
    if len(dup):
        log("WARNING duplicated (cohort, patient) rows, keeping the first:", len(dup))
        clin = clin.drop_duplicates(["cohort", "pid"])
    shared = clin.groupby("pid")["cohort"].nunique()
    if (shared > 1).any():
        log("WARNING patient ids found in several cohorts:", int((shared > 1).sum()))

    mn, me = int(cfg["cv"]["min_cohort_n"]), int(cfg["cv"]["min_cohort_events"])
    stats = clin.groupby(["split", "cohort"]).agg(n=("pid", "size"), events=("event", "sum")).reset_index()
    drop = stats[(stats["n"] < mn) | (stats["events"] < me)]["cohort"].tolist()
    if drop:
        log("cohorts dropped for", ep, "(too few patients or events):", drop)
        clin = clin[~clin["cohort"].isin(drop)]
    return clin


def _restrict_to_univariate_universe(cfg, clin, expr, common, d):
    """Keep only genes present in every precomputed univariate table (the universe DCGS was derived on).

    Matrix symbols that differ from the table symbols only by case/punctuation can be
    renamed to the table symbol (rename_matrix_symbols_to_tables: true).
    """
    disc = sorted(clin.loc[clin.split == "Discovery", "cohort"].unique())
    tables = []
    for c in disc:
        raw, path = load_univariate_table(cfg, c)
        if "Genes" not in raw.columns:
            sys.exit(f"{path} has no 'Genes' column")
        tables.append(set(raw["Genes"].astype(str).str.strip()))
        log("univariate table", c, "genes =", len(tables[-1]))
    universe = set.intersection(*tables)
    log("genes in all univariate tables:", len(universe), "| also in matrix:", len(set(common) & universe))

    only_tab, only_mat = sorted(universe - set(common)), sorted(set(common) - universe)
    norm = lambda s: re.sub(r"[^A-Z0-9]", "", s.upper())
    nt, nm = {norm(g): g for g in only_tab}, {norm(g): g for g in only_mat}
    rec = sorted(set(nt) & set(nm))
    pd.DataFrame({"table_symbol": [nt[k] for k in rec], "matrix_symbol": [nm[k] for k in rec]}).to_csv(
        d / "gene_symbol_recoverable.csv", index=False)
    pd.DataFrame({"gene": only_tab}).to_csv(d / "genes_in_tables_not_in_matrix.csv", index=False)
    pd.DataFrame({"gene": only_mat}).to_csv(d / "genes_in_matrix_not_in_tables.csv", index=False)
    log("table-only genes:", len(only_tab), "| matrix-only:", len(only_mat), "| recoverable by symbol:", len(rec))

    if cfg.get("rename_matrix_symbols_to_tables") and rec:
        if len(nt) != len(only_tab) or len(nm) != len(only_mat):
            sys.exit(f"symbol rename aborted: normalised symbols are not unique; see {d / 'gene_symbol_recoverable.csv'}")
        ren = {nm[k]: nt[k] for k in rec}
        disc_set = set(disc)
        clash = set(ren.values()) & set().union(*[set(expr[c].columns) for c in disc_set])
        if clash:
            sys.exit(f"symbol rename aborted: target symbols already in a discovery matrix: {sorted(clash)[:10]}")
        log("renaming", len(ren), "matrix symbols to the table symbols, e.g.", list(ren.items())[:8])
        for c in expr:
            r = ren if c in disc_set else {a: b for a, b in ren.items() if b not in expr[c].columns}
            expr[c] = expr[c].rename(columns=r)
        common = _common_genes(expr, clin.loc[clin.split == "Discovery", "cohort"].unique())
        log("genes common to all discovery cohorts after rename:", len(common))
    common = sorted(set(common) & universe)
    log("genes after restricting to the univariate-table universe:", len(common))
    return common


def stage_data(cfg, a, out):
    d = Path(out) / "data"
    d.mkdir(parents=True, exist_ok=True)
    tr = cfg["training"]
    clin = _read_clinical(cfg)

    # Discovery: the common-gene matrix that is already z-scored within cohort (do not scale it again).
    # Validation: z-scored here, within each cohort.
    expr = {}
    disc_ids = set(clin.loc[clin.split == "Discovery", "pid"])
    big = read_matrix(os.path.join(cfg["data_dir"], tr["expression"]), disc_ids)
    already_z = bool(tr.get("already_zscored", False))
    log("training expression:", tr["expression"], "| already z-scored:", already_z, "| shape:", big.shape)
    for c, g in clin[clin.split == "Discovery"].groupby("cohort"):
        sub = big.loc[big.index.isin(set(g["pid"]))]
        sub = sub.loc[:, sub.notna().all(axis=0)]
        expr[c] = sub if already_z else zscore(sub)
    for name, v in cfg["validation"].items():
        g = clin[clin.cohort == name]
        if len(g) == 0:
            continue
        sub = read_matrix(os.path.join(cfg["validation_dir"], v["unscaled_expr"]), set(g["pid"]))
        sub = sub.loc[:, sub.notna().all(axis=0)]
        expr[name] = zscore(sub)

    common = sorted(_common_genes(expr, clin.loc[clin.split == "Discovery", "cohort"].unique()))
    log("genes common to all discovery cohorts:", len(common))
    # all shared genes, used for the published-signature refits (the DCGS universe can be narrower)
    expr_full = {c: m.reindex(columns=common).astype("float32") for c, m in expr.items()}

    if cfg.get("gene_universe_from_univariate"):
        common = _restrict_to_univariate_universe(cfg, clin, expr, common, d)

    expected = cfg.get("expected_common_genes")
    if expected is not None and len(common) != int(expected):
        sys.exit(f"expected {expected} common discovery genes, found {len(common)}. "
                 "Check the training expression file, its orientation and the sample ids.")

    rows = []
    for c, m in expr.items():
        absent = [g for g in common if g not in m.columns]
        m = m.reindex(columns=common)
        m = m.loc[m.index.isin(set(clin[clin.cohort == c]["pid"]))]
        expr[c] = m.astype("float32")
        rows.append({"cohort": c, "split": clin[clin.cohort == c]["split"].iloc[0], "n_expr": len(m),
                     "n_clinical": int((clin.cohort == c).sum()), "genes_absent_from_cohort": len(absent)})
    clin = clin[clin.apply(lambda r: r["pid"] in expr[r["cohort"]].index, axis=1)]
    audit = pd.DataFrame(rows).merge(
        clin.groupby("cohort").agg(events=("event", "sum"), median_followup_y=("time", "median")).reset_index(), on="cohort")
    audit.to_csv(d / "data_audit.csv", index=False)
    clin.to_csv(d / "clinical.csv", index=False)
    joblib.dump(expr, d / "expr_zscore.joblib")
    joblib.dump(expr_full, d / "expr_zscore_all_common_genes.joblib")
    json.dump(common, open(d / "common_genes.json", "w"))
    log("data audit\n" + audit.to_string(index=False))


# ============================================================================
# Stages: select, freeze
# ============================================================================

SETS = ["DCGS", "DCGS_LS", "DCGS_FS"]


def dcgs_genes(uni, cohorts, k, p_cut):
    """Genes with p < p_cut and the same direction in >= k cohorts (genes reaching k in both directions are dropped).

    All tables must share the same gene index in the same order.
    """
    ref = uni[cohorts[0]].index
    for c in cohorts[1:]:
        if not uni[c].index.equals(ref):
            sys.exit(f"univariate table for {c} is not aligned to {cohorts[0]}")
    up = sum(((uni[c]["p"] < p_cut) & (uni[c]["beta"] > 0)).astype(int) for c in cohorts)
    dn = sum(((uni[c]["p"] < p_cut) & (uni[c]["beta"] < 0)).astype(int) for c in cohorts)
    keep = ((up >= k) & (dn < k)) | ((dn >= k) & (up < k))
    z = sum(uni[c]["beta"] / uni[c]["se"] for c in cohorts)
    res = pd.DataFrame({"gene": ref[keep.values], "direction": np.where(up[keep] >= k, "poor", "favorable"),
                        "n_cohorts_sig": np.maximum(up, dn)[keep].values, "sum_z": z[keep].values})
    res["absz"] = res["sum_z"].abs()
    return res.sort_values(["absz", "gene"], ascending=[False, True]).drop(columns="absz").reset_index(drop=True)


def _read_univariate(cfg, cohort):
    """Established maxstat-dichotomised univariate Cox results -> beta, se, p indexed by gene."""
    raw, path = load_univariate_table(cfg, cohort)
    missing = {"Genes", "cox_p_value", "hazard_ratios", "standard_errors"} - set(raw.columns)
    if missing:
        sys.exit(f"{path} is missing columns: {sorted(missing)}")
    raw["gene"] = raw["Genes"].astype(str).str.strip()
    raw["p"] = pd.to_numeric(raw["cox_p_value"], errors="coerce")
    raw["hr"] = pd.to_numeric(raw["hazard_ratios"], errors="coerce")
    raw["se"] = pd.to_numeric(raw["standard_errors"], errors="coerce")
    raw["beta"] = np.log(raw["hr"].where(raw["hr"] > 0))
    raw = raw.replace([np.inf, -np.inf], np.nan).dropna(subset=["gene", "p", "hr", "se", "beta"])
    raw = raw[(raw["se"] > 0) & (raw["p"] >= 0) & (raw["p"] <= 1)]
    log("univariate table", cohort, ":", path, "genes =", raw["gene"].nunique())
    return raw.drop_duplicates("gene").set_index("gene")[["beta", "se", "p"]]


def selection_frame(clin, expr, cohorts, genes):
    """Long table (patients x [genes, cohort, survival_time, event]) for the within-cohort selectors."""
    parts = []
    for cohort in cohorts:
        if cohort not in expr:
            continue
        g = clin[clin["cohort"] == cohort].set_index("pid")
        m = expr[cohort].loc[expr[cohort].index.intersection(g.index)]
        use = [x for x in genes if x in m.columns]
        if not use or m.empty:
            continue
        block = m[use].copy()
        block["PATIENT_ID"] = m.index.astype(str)
        block["cohort"] = cohort
        block["survival_time"] = g.loc[m.index, "time"].to_numpy(float)
        block["event"] = g.loc[m.index, "event"].to_numpy(int)
        parts.append(block)
    if not parts:
        return pd.DataFrame(columns=["PATIENT_ID", "cohort", "survival_time", "event", *genes])
    df = pd.concat(parts, ignore_index=True)
    return df.sort_values(["cohort", "PATIENT_ID"], kind="stable").reset_index(drop=True)


def stage_select(cfg, a, out):
    clin, expr = load_data(out)
    sel, p_cut = cfg["selection"], float(cfg["selection"]["p_cut"])
    disc = sorted(clin.loc[clin.split == "Discovery", "cohort"].unique())
    d = Path(out) / "gene_selection"
    (d / "univariate").mkdir(parents=True, exist_ok=True)

    uni = {c: _read_univariate(cfg, c) for c in disc}
    # one shared, sorted gene list, restricted to genes that are in the expression matrix
    in_all = sorted(set.intersection(*[set(uni[c].index) for c in disc]))
    genes_u = sorted(set(in_all) & set(expr[disc[0]].columns))
    lost = sorted(set(in_all) - set(genes_u))
    log("genes in all univariate tables:", len(in_all), "| in matrix:", len(genes_u), "| not in matrix:", len(lost))
    if lost:
        pd.DataFrame({"gene": lost}).to_csv(d / "table_genes_not_in_matrix.csv", index=False)
    uni = {c: uni[c].loc[genes_u] for c in disc}
    for c in disc:
        uni[c].to_csv(d / "univariate" / f"{c}.csv.gz", compression="gzip")

    # fixed DCGS on all discovery cohorts
    k_fixed = len(disc) if str(sel["dcgs_k_fixed"]) == "all" else int(sel["dcgs_k_fixed"])
    fixed = dcgs_genes(uni, disc, k_fixed, p_cut)
    fixed.to_csv(d / f"dcgs_fixed_k{k_fixed}_of_{len(disc)}.csv", index=False)
    log(f"fixed DCGS: {len(fixed)} genes at k={k_fixed} of {len(disc)} cohorts")
    expected = sel.get("expect_dcgs")
    if expected is not None and len(fixed) != int(expected):
        msg = f"fixed DCGS has {len(fixed)} genes, expected {expected}"
        if sel.get("on_mismatch", "stop") == "stop":
            sys.exit(msg)
        log("WARNING", msg, "- continuing")

    # LOCO: DCGS and the LASSO / forward refinements are re-derived without the held-out cohort
    k_var = None if str(sel["k_var"]) == "all" else int(sel["k_var"])
    min_coh = max(3, int(sel.get("min_cohorts_ls_fs", 3)))
    log("LASSO / forward: a gene is kept in a fold if selected in >=", min_coh, "training cohorts")
    rows, fold_sizes, per_cohort = [], {}, {}
    for h in disc:
        T = [c for c in disc if c != h]
        k = len(T) if k_var is None else k_var
        candidates = dcgs_genes(uni, T, k, p_cut)["gene"].astype(str).tolist()
        fold_sizes[h] = len(candidates)
        log(f"fold {h}: DCGS from {len(T)} training cohorts (k={k}): {len(candidates)} genes")

        df_fs = selection_frame(clin, expr, T, candidates)
        if len(candidates) < 2 or df_fs.empty:
            raw = {"LASSO": {}, "Forward": {}}
            chosen = {"LASSO": [], "Forward": []}
            tables = {}
        else:
            raw = {"LASSO": select_lasso(df_fs, candidates), "Forward": select_forward(df_fs, candidates)}
            chosen, tables = {}, {}
            for method in ("LASSO", "Forward"):
                chosen[method], tables[method] = consensus(raw[method], min_coh)

        rows += [{"held_out": h, "set": "DCGS", "gene": g} for g in candidates]
        for method, tag in (("LASSO", "DCGS_LS"), ("Forward", "DCGS_FS")):
            rows += [{"held_out": h, "set": tag, "gene": g} for g in chosen[method]]
            log(f"fold {h} {tag}: {len(chosen[method])} genes")
        for method, tab in tables.items():
            tab.to_csv(d / f"consensus_{method.lower()}_heldout_{h}.csv", index=False)

        details = [{"held_out": h, "method": method, "cohort": c, "status": r.get("status", ""),
                    "n": r.get("n", np.nan), "n_events": r.get("n_events", np.nan),
                    "cv_c_index": r.get("cv_c_index", np.nan), "alpha": r.get("alpha", np.nan),
                    "n_selected": len(r.get("selected", [])), "selected_genes": ";".join(r.get("selected", []))}
                   for method in ("LASSO", "Forward") for c, r in raw[method].items()]
        if details:
            pd.DataFrame(details).to_csv(d / f"selection_details_heldout_{h}.csv", index=False)
        per_cohort[h] = {m: {c: r.get("selected", []) for c, r in raw[m].items()} for m in raw}

    pd.DataFrame(rows, columns=["held_out", "set", "gene"]).to_csv(d / "per_fold_gene_sets_long.csv", index=False)
    json.dump(per_cohort, open(d / "per_cohort_selection.json", "w"), indent=1)
    json.dump(fold_sizes, open(d / "fold_dcgs_sizes.json", "w"))


def stage_freeze(cfg, a, out):
    """Final DCGS_LS / DCGS_FS = genes selected in >= min_folds LOCO folds (union of folds if none qualifies)."""
    d = Path(out) / "gene_selection"
    need(d / "per_fold_gene_sets_long.csv", d / "fold_dcgs_sizes.json", stage="freeze")
    long = pd.read_csv(d / "per_fold_gene_sets_long.csv")
    folds = sorted(json.load(open(d / "fold_dcgs_sizes.json")))
    fixed_f = glob.glob(str(d / "dcgs_fixed_k*_of_*.csv"))
    if len(fixed_f) != 1:
        sys.exit(f"expected one dcgs_fixed file in {d}, found {fixed_f}")
    fixed = pd.read_csv(fixed_f[0])
    g = Path(out) / "gene_sets"
    min_folds = int(cfg["selection"]["min_folds"])

    final, freqs, rules, problems = {"DCGS": fixed[["gene", "direction"]].copy()}, {}, {}, []
    rules["DCGS"] = "significant with the same direction in all discovery cohorts"
    for tag in ("DCGS_LS", "DCGS_FS"):
        sub = long[long["set"] == tag]
        hits = sub.groupby("gene")["held_out"].apply(lambda s: ";".join(sorted(s)))
        fr = pd.DataFrame({"gene": hits.index, "n_folds_selected": [len(x.split(";")) for x in hits.values],
                           "n_folds": len(folds), "folds": hits.values})
        if fr.empty:
            fr = pd.DataFrame(columns=["gene", "n_folds_selected", "n_folds", "folds"])
        else:
            fr = fr.sort_values(["n_folds_selected", "gene"], ascending=[False, True])
        fr["kept"] = fr["n_folds_selected"] >= min_folds
        fr["used_in_final"] = fr["kept"]
        chosen = fr[fr["kept"]][["gene", "n_folds_selected", "folds"]].copy()
        rules[tag] = f"genes selected in >= {min_folds}/{len(folds)} LOCO folds"
        if chosen.empty and not fr.empty:
            chosen = fr[["gene", "n_folds_selected", "folds"]].copy()
            fr["used_in_final"] = True
            rules[tag] = f"union across LOCO folds (no gene met >= {min_folds}/{len(folds)})"
            log("WARNING", tag, "no gene passed the fold threshold; using the union across folds")
        elif chosen.empty:
            log("WARNING", tag, "no gene selected in any fold")
        freqs[tag] = fr
        final[tag] = chosen.reset_index(drop=True)
        if sub.duplicated(["held_out", "gene"]).any():
            problems.append(f"{tag}: duplicate genes inside a fold")

    names = {"DCGS": f"DCGS_fixed{len(fixed)}.csv",
             "DCGS_LS": f"DCGS_LS_consensus_ge{min_folds}of{len(folds)}.csv",
             "DCGS_FS": f"DCGS_FS_consensus_ge{min_folds}of{len(folds)}.csv"}
    man = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "folds": folds,
           "min_folds": min_folds, "sets": {}}
    for tag, df in final.items():
        genes = df["gene"].astype(str).str.strip().tolist()
        if len(genes) != len(set(genes)) or any(x == "" or x.lower() == "nan" for x in genes):
            problems.append(f"{tag}: duplicates or empty identifiers")
        if not genes:
            log("WARNING", tag, "has no genes; its fits will be skipped")
        man["sets"][tag] = {"file": str((g / names[tag]).resolve()), "n_genes": len(genes), "genes": genes,
                            "selection_rule": rules[tag]}
    log("folds:", folds, "| sizes:", {t: v["n_genes"] for t, v in man["sets"].items()})
    if problems:
        sys.exit("freeze problems, nothing written: " + "; ".join(problems))

    (g / "selection_frequency_tables").mkdir(parents=True, exist_ok=True)
    for tag, fr in freqs.items():
        fr.to_csv(g / "selection_frequency_tables" / f"{tag}_frequency.csv", index=False)
    for tag, df in final.items():
        p = g / names[tag]
        df = df.copy()
        df.insert(0, "order", range(1, len(df) + 1))
        if p.exists():
            if p.read_text() != df.to_csv(index=False):
                sys.exit(f"{p} exists with different content, not overwriting")
            continue
        df.to_csv(p, index=False)
        os.chmod(p, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)   # frozen sets are read-only
    json.dump(man, open(g / "freeze_manifest.json", "w"), indent=1)


def frozen_sets(out):
    p = Path(out) / "gene_sets" / "freeze_manifest.json"
    need(p, stage="frozen_sets")
    return {k: v["genes"] for k, v in json.load(open(p))["sets"].items()}


# ============================================================================
# Stages: fit, fitpub, nested
# ============================================================================

def stage_fit(cfg, a, out):
    """Final models: frozen gene sets, all discovery cohorts pooled."""
    clin, expr = load_data(out)
    disc = sorted(clin.loc[clin.split == "Discovery", "cohort"].unique())
    tasks, skipped = build_tasks(cfg, a, clin, expr, frozen_sets(out), disc, "final_all_discovery", Path(out) / "final")
    run_tasks(tasks, skipped, a.n_jobs, Path(out) / "final" / "fit_status.csv")


def stage_fitpub(cfg, a, out):
    """CoxPH and DeepSurv refitted on the genes (up + down) of every published signature.

    Uses the matrix with all genes shared by the discovery cohorts, so signature genes
    outside the DCGS gene universe are not lost.
    """
    pg = cfg.get("published_gene_sets") or {}
    if not pg.get("enabled", False):
        log("published_gene_sets.enabled is not true, nothing to do")
        return
    clin, _ = load_data(out)
    full = Path(out) / "data" / "expr_zscore_all_common_genes.joblib"
    need(full, stage="fitpub")
    expr = joblib.load(full)

    up = read_gmt(os.path.join(cfg["data_dir"], pg["up_gmt"]))
    dn = read_gmt(os.path.join(cfg["data_dir"], pg["down_gmt"]))
    excl = set(pg.get("exclude_signatures") or [])
    names = [n for n in sorted(set(up) | set(dn)) if n not in excl]
    clash = set(names) & set(SETS)
    if clash:
        sys.exit(f"signature names clash with the DCGS set names: {sorted(clash)}")
    sets = {n: sorted(set(up.get(n, [])) | set(dn.get(n, []))) for n in names}

    disc = sorted(clin.loc[clin.split == "Discovery", "cohort"].unique())
    cols = set(expr[disc[0]].columns)
    root = Path(out) / "final_published"
    root.mkdir(parents=True, exist_ok=True)
    cov = pd.DataFrame([{"signature": n, "n_requested": len(g), "n_in_matrix": sum(x in cols for x in g),
                         "genes_not_in_matrix": ";".join(x for x in g if x not in cols)} for n, g in sets.items()])
    cov.to_csv(root / "signature_gene_coverage.csv", index=False)
    log(f"{len(sets)} published signatures; {(cov.n_in_matrix < cov.n_requested).sum()} with genes missing from the matrix")

    tasks, skipped = build_tasks(cfg, a, clin, expr, sets, disc, "final_published_refit", root,
                                 family="Published_gene_set_refit", weights=pg.get("weights"))
    if pg.get("optuna_trials"):
        for t in tasks:
            t["models_cfg"] = dict(cfg["models"], optuna_trials=int(pg["optuna_trials"]))
    st = run_tasks(tasks, skipped, a.n_jobs, root / "fit_status.csv")

    status = dict(zip(st["name"], st["status"]))
    rows = [{"signature": t["set"], "model": t["model"], "weighting": t["weighting"], "status": status.get(t["name"], ""),
             "n_genes_requested": len(sets[t["set"]]), "n_genes_trained": len(t["genes"]),
             "genes_trained": ";".join(t["genes"]),
             "genes_not_in_training_cohorts": ";".join(x for x in sets[t["set"]] if x not in t["genes"])} for t in tasks]
    for sk in skipped:
        sig, mo, wt = sk["name"].split("__")
        rows.append({"signature": sig, "model": mo, "weighting": wt.replace("w-", ""), "status": sk["status"],
                     "n_genes_requested": len(sets[sig]), "n_genes_trained": 0, "genes_trained": "",
                     "genes_not_in_training_cohorts": ";".join(sets[sig])})
    pd.DataFrame(rows).sort_values(["signature", "model", "weighting"]).to_csv(root / "genes_trained_on.csv", index=False)


def stage_nested(cfg, a, out):
    """Leave-one-cohort-out models: gene sets and hyperparameters come from the training cohorts of each fold only."""
    clin, expr = load_data(out)
    p = Path(out) / "gene_selection" / "per_fold_gene_sets_long.csv"
    need(p, stage="nested")
    long = pd.read_csv(p)
    disc = sorted(clin.loc[clin.split == "Discovery", "cohort"].unique())
    nested_models = dict(cfg["models"], optuna_trials=int(cfg["nested"]["optuna_trials"]),
                         ens_full=int(cfg["nested"]["ens_full"]))
    all_status = []
    for h in disc:
        sets = {s: long[(long.held_out == h) & (long["set"] == s)]["gene"].tolist() for s in SETS}
        T = [c for c in disc if c != h]
        root = Path(out) / "nested" / f"heldout_{h}"
        tasks, skipped = build_tasks(cfg, a, clin, expr, sets, T, f"nested_heldout_{h}", root)
        for t in tasks:
            t["models_cfg"] = nested_models
        st = run_tasks(tasks, skipped, a.n_jobs, root / "fit_status.csv")
        st["held_out"] = h
        all_status.append(st)
    pd.concat(all_status).to_csv(Path(out) / "nested" / "fit_status_all.csv", index=False)


# ============================================================================
# Stage: predict
# ============================================================================

def _model_for_cohort(model, m):
    """Handle model genes missing in a cohort (nothing is imputed).

    CoxPH keeps its own coefficients for the genes that are present; DeepSurv needs every gene.
    Returns (model to use or None, missing genes, action text).
    """
    absent = [x for x in model.genes if x not in m.columns or m[x].isna().any()]
    if not absent:
        return model, [], ""
    avail = [x for x in model.genes if x not in absent]
    if isinstance(model, LinearCox) and avail:
        sub = LinearCox(avail, model.coef[[model.genes.index(x) for x in avail]])
        sub.base_t, sub.base_H, sub.meta = model.base_t, model.base_H, model.meta
        return sub, absent, f"CoxPH scored on the {len(avail)} of {len(model.genes)} genes available"
    if not isinstance(model, LinearCox):
        return None, absent, "skipped: DeepSurv needs every model gene"
    return None, absent, "skipped: none of the model genes is available"


def predict_design(out, clin, expr, design_dirs, cfg, kind):
    """kind = 'final' (every cohort) or 'nested' (held-out cohort only; training cohorts give the cutoffs).

    Writes one csv per cohort x model and returns the Q3 of the pooled training scores (high-risk cutoff).
    """
    ep = cfg["endpoint"]
    cut_rows, skipped = [], []
    for held, root in design_dirs:
        for mp in sorted(glob.glob(str(Path(root) / "models" / "*" / "*" / "*" / "model.joblib"))):
            model = joblib.load(mp)
            meta = model.meta
            nm = f"{meta['gene_set']}__{meta['model']}__w-{meta['weighting']}"
            train_scores = []
            cohorts = list(expr) if kind == "final" else [held] + list(meta["training_cohorts"])
            for c in cohorts:
                g = clin[clin.cohort == c].set_index("pid")
                m = expr[c].loc[g.index.intersection(expr[c].index)]
                pm, missing, action = _model_for_cohort(model, m)
                if missing:
                    skipped.append({"design": kind, "held_out": held if kind == "nested" else "", "config": nm,
                                    "cohort": c, "model": meta["model"], "n_model_genes": len(model.genes),
                                    "n_missing": len(missing), "n_used": len(pm.genes) if pm is not None else 0,
                                    "action": action, "missing_genes": ";".join(missing)})
                    log(f"{nm} in {c}: {len(missing)} model gene(s) missing -> {action}")
                if pm is None:
                    continue
                risk = pm.predict_risk(m)
                is_train = c in meta["training_cohorts"]
                if is_train:
                    train_scores.append(risk)
                if kind == "nested" and is_train:
                    continue
                if kind == "final":
                    split = "Discovery_apparent" if is_train else "External_validation"
                    designation = "internal_apparent" if is_train else "external"
                else:
                    split, designation = "Nested_heldout", "nested_heldout"
                dfp = pd.DataFrame({
                    "patient_id": m.index, "cohort": c, "endpoint": ep, "time_years": g.loc[m.index, "time"].values,
                    "event": g.loc[m.index, "event"].values, "gene_set": meta["gene_set"], "model": meta["model"],
                    "normalization": "zscore", "weighting": meta["weighting"], "risk_score": risk,
                    "pred_event_prob_3y": pm.event_prob(m, 3.0), "pred_event_prob_5y": pm.event_prob(m, 5.0),
                    "split": split, "validation_designation": designation, "n_model_genes": len(model.genes),
                    "n_genes_missing_in_cohort": len(missing), "n_genes_used": len(pm.genes),
                    "missing_genes": ";".join(missing), "held_out_cohort": held if kind == "nested" else "",
                    "family": meta.get("family", "DCGS_family")})
                for x in IBS_GRID:   # survival probabilities for the IBS
                    dfp[surv_col(x)] = np.exp(-pm.cum_hazard(x) * np.exp(risk))
                pdir = Path(out) / "predictions" / kind / c
                pdir.mkdir(parents=True, exist_ok=True)
                dfp.to_csv(pdir / f"{nm}{'__heldout-' + held if kind == 'nested' else ''}.csv", index=False)
            pooled = np.concatenate(train_scores)
            cut_rows.append({"design": kind, "held_out": held if kind == "nested" else "", "config": nm,
                             "gene_set": meta["gene_set"], "model": meta["model"], "weighting": meta["weighting"],
                             "Q3": np.quantile(pooled, .75),
                             "n_train_scores": len(pooled)})
    if skipped:
        (Path(out) / "predictions").mkdir(parents=True, exist_ok=True)
        pd.DataFrame(skipped).to_csv(
            Path(out) / "predictions" / f"skipped_predictions_{kind}_{Path(design_dirs[0][1]).name}.csv", index=False)
    return pd.DataFrame(cut_rows)


def stage_predict(cfg, a, out):
    clin, expr = load_data(out)
    need(Path(out) / "final" / "fit_status.csv", stage="predict")
    cuts = [predict_design(out, clin, expr, [("", Path(out) / "final")], cfg, "final")]

    pub_root = Path(out) / "final_published"
    if (pub_root / "fit_status.csv").exists():
        expr_full = joblib.load(Path(out) / "data" / "expr_zscore_all_common_genes.joblib")
        cuts.append(predict_design(out, clin, expr_full, [("", pub_root)], cfg, "final"))
        del expr_full
    else:
        log("no published-signature refits found (stage fitpub not run)")

    nested = sorted(glob.glob(str(Path(out) / "nested" / "heldout_*")))
    if nested:
        dirs = [(Path(p).name.replace("heldout_", ""), p) for p in nested]
        cuts.append(predict_design(out, clin, expr, dirs, cfg, "nested"))
    else:
        log("no nested models found (stage nested not run)")

    # high / low risk cutoff = Q3 of the training-cohort scores
    (Path(out) / "metrics").mkdir(exist_ok=True)
    pd.concat(cuts).to_csv(Path(out) / "metrics" / "q3_cutoffs_from_training_scores.csv", index=False)
    log("prediction files written:", len(glob.glob(str(Path(out) / "predictions" / "*" / "*" / "*.csv"))))


# ============================================================================
# Stages: scoreprep, rscore
# ============================================================================

R_SCRIPT = Path(__file__).resolve().parent / "score_frozen_sets.R"


def _direction_check(sets, uni, disc):
    """A set is scored only if each of its genes has the same HR direction in every discovery cohort."""
    rows, ok = [], {}
    for s, genes in sets.items():
        if not genes:
            rows.append({"set": s, "gene": "", "n_cohorts": len(disc), "n_hr_gt1": 0, "n_hr_lt1": 0,
                         "same_direction_all_cohorts": False, "set_scored": False, "reason": "set has no genes"})
            ok[s] = False
            continue
        rs = []
        for gn in genes:
            b = [float(uni[c].loc[gn, "beta"]) if gn in uni[c].index else np.nan for c in disc]
            npos, nneg = int(sum(x > 0 for x in b)), int(sum(x < 0 for x in b))
            rs.append({"set": s, "gene": gn, "n_cohorts": len(disc), "n_hr_gt1": npos, "n_hr_lt1": nneg,
                       "same_direction_all_cohorts": npos == len(disc) or nneg == len(disc)})
        ok[s] = all(r["same_direction_all_cohorts"] for r in rs)
        for r in rs:
            r["set_scored"] = ok[s]
            r["reason"] = "" if ok[s] else "not every gene has the same direction in all discovery cohorts"
        rows += rs
    return pd.DataFrame(rows), ok


def stage_scoreprep(cfg, a, out):
    """Write the up / down GMT files and the UNSCALED expression per cohort for the R scoring step."""
    clin, _ = load_data(out)
    sets = frozen_sets(out)
    disc = sorted(clin.loc[clin.split == "Discovery", "cohort"].unique())
    uni = {c: pd.read_csv(Path(out) / "gene_selection" / "univariate" / f"{c}.csv.gz", index_col=0) for c in disc}
    z = sum(uni[c]["beta"] / uni[c]["se"] for c in disc)
    base = Path(out) / "scoring"
    (base / "expr").mkdir(parents=True, exist_ok=True)

    chk, ok = _direction_check(sets, uni, disc)
    chk.to_csv(base / "direction_check.csv", index=False)
    up, dn = [], []
    for s, genes in sets.items():
        if not ok[s]:
            log("not scored with ssGSEA / singscore:", s)
            continue
        u = [g for g in genes if g in z.index and z[g] > 0]
        d = [g for g in genes if g in z.index and z[g] <= 0]
        if u:
            up.append("\t".join([s, "NA"] + u))
        if d:
            dn.append("\t".join([s, "NA"] + d))
        log(f"{s}: up {len(u)} down {len(d)}")
    (base / "gene_sets_up.gmt").write_text("\n".join(up) + "\n")
    (base / "gene_sets_down.gmt").write_text("\n".join(dn) + "\n")

    # unscaled expression, with the same symbol renames as the data stage
    rp = Path(out) / "data" / "gene_symbol_recoverable.csv"
    ren = {}
    if rp.exists() and rp.stat().st_size:
        r = pd.read_csv(rp)
        ren = dict(zip(r["matrix_symbol"], r["table_symbol"]))
    key = cfg["training"].get("scoring_expression")
    if not key:
        sys.exit("training.scoring_expression (unscaled discovery expression) is not set in the config")
    src = {}
    dpid = clin[clin.split == "Discovery"]
    big = read_matrix(os.path.join(cfg["data_dir"], key), set(dpid["pid"]))
    for c in disc:
        src[c] = (big.loc[big.index.isin(set(dpid.loc[dpid.cohort == c, "pid"]))], key)
    for name, v in cfg["validation"].items():
        g = clin[clin.cohort == name]
        if len(g) == 0:
            continue
        if not v.get("scoring_expr"):
            sys.exit(f"validation.{name}.scoring_expr is not set in the config")
        src[name] = (read_matrix(os.path.join(cfg["validation_dir"], v["scoring_expr"]), set(g["pid"])), v["scoring_expr"])

    manifest = []
    for c, (m, f) in src.items():
        m = m.rename(columns={k: v for k, v in ren.items() if v not in m.columns})
        n_clin = int((clin.cohort == c).sum())
        if len(m) < n_clin:
            log(f"WARNING {f}: {len(m)} of {n_clin} {c} patients found")
        m.T.to_csv(base / "expr" / f"{c}.csv.gz")
        manifest.append({"cohort": c, "split": clin[clin.cohort == c]["split"].iloc[0], "file": f"{c}.csv.gz", "source": f})
    pd.DataFrame(manifest).to_csv(base / "manifest.csv", index=False)


def stage_rscore(cfg, a, out):
    base = Path(out) / "scoring"
    need(base / "manifest.csv", stage="rscore")
    rscript = shutil.which("Rscript")
    if not rscript:
        sys.exit(f"Rscript not on PATH; activate the R environment and run: Rscript {R_SCRIPT} {base}")
    subprocess.run([rscript, str(R_SCRIPT), str(base)], check=True)


# ============================================================================
# Stages: evaluate, benchmark
# ============================================================================

def _surv(df):
    return Surv.from_arrays(df["event"].to_numpy(int).astype(bool), df["time"].to_numpy(float))


def stage_evaluate(cfg, a, out):
    clin = pd.read_csv(Path(out) / "data" / "clinical.csv", dtype={"pid": str})
    disc = clin[clin.split == "Discovery"]
    n_boot, seed = int(cfg["bootstrap"]["n_boot"]), int(cfg["bootstrap"]["seed"])
    n_boot_pub = int(cfg["bootstrap"].get("n_boot_published_refit", n_boot))

    # censoring distribution for the IBS: the cohorts the model was trained on
    y_train = {}

    def train_surv(design, held):
        if (design, held) not in y_train:
            y_train[(design, held)] = _surv(disc if design != "nested" else disc[disc.cohort != held])
        return y_train[(design, held)]

    scols = [surv_col(x) for x in IBS_GRID]
    jobs = []
    for f in sorted(glob.glob(str(Path(out) / "predictions" / "*" / "*" / "*.csv"))):
        p = pd.read_csv(f)
        design = Path(f).parts[-3]
        for split, g in p.groupby("split"):
            r0 = g.iloc[0]
            held = r0.held_out_cohort if design == "nested" else ""
            label = {"design": design, "split": split, "cohort": r0.cohort, "family": r0.get("family", "DCGS_family"),
                     "signature": r0.gene_set, "model": r0.model, "normalization": "zscore", "weighting": r0.weighting,
                     "endpoint": r0.endpoint, "held_out": held, "n_model_genes": r0.n_model_genes,
                     "n_genes_missing": r0.n_genes_missing_in_cohort}
            S = g[scols].to_numpy(float) if all(c in g.columns for c in scols) else None
            B = n_boot if label["family"] == "DCGS_family" else n_boot_pub
            jobs.append((label, g["time_years"].to_numpy(float), g["event"].to_numpy(int),
                         g["risk_score"].to_numpy(float), B, train_surv(design, held), S))

    res = Parallel(n_jobs=a.n_jobs)(delayed(evaluate_scores)(lab, t, e, r, B, seed, y, S)
                                    for lab, t, e, r, B, y, S in jobs)
    (Path(out) / "metrics").mkdir(exist_ok=True)
    pd.DataFrame(res).to_csv(Path(out) / "metrics" / "metrics_dcgs_family.csv", index=False)
    log("metrics written:", len(res), "rows")


def _published_tables(cfg, clin, out):
    """Published score matrices as supplied, plus the R scores of the frozen sets."""
    tables, diag = [], []
    for fam, spec in cfg["benchmarks"]["published"].items():
        parts = []
        for key, rel in {"__training__": spec["training"], **spec["validation"]}.items():
            p = os.path.join(cfg["validation_dir"], rel)
            if not os.path.exists(p):
                log("MISSING benchmark file", p)
                diag.append(dict(family=fam, file=rel, cohort=key, note="file missing"))
                continue
            tab = read_score_table(p, clin["pid"])
            parts.append(tab)
            cs = clin[clin.split == "Discovery"] if key == "__training__" else clin[clin.cohort == key]
            tu = tab[~tab.index.duplicated()]
            vals = tu.reindex(cs["pid"].values)
            diag.append(dict(family=fam, file=rel, cohort=key, n_clinical=len(cs),
                             n_ids_found=int(cs["pid"].isin(tu.index).sum()), n_duplicate_ids=int(tab.index.duplicated().sum()),
                             n_signatures=tab.shape[1], n_signatures_all_nan=int(vals.isna().all(axis=0).sum()), note=""))
        if parts:
            tables.append((fam, pd.concat(parts)))

    scdir = Path(out) / "scoring" / "scores"
    for meth in ("ssGSEA", "SingScore"):
        fs = sorted(glob.glob(str(scdir / f"{meth}_*.csv")))
        if not fs:
            log(f"no {meth} scores in {scdir} (stage rscore not run)")
            continue
        # ids read as text so numeric-looking ids still match clinical.csv
        tab = pd.concat([pd.read_csv(f, index_col=0, dtype=str).rename(index=lambda x: str(x).strip())
                         .apply(pd.to_numeric, errors="coerce") for f in fs])
        tables.append((f"DCGS_family_{meth}", tab))
    return tables, diag


def _external_summary(uni):
    """Per signature: unweighted, n-weighted and inverse-variance-weighted mean C over the external cohorts."""
    ext = uni[uni["split"] == "External_validation"].copy()
    ext["se"] = (ext["c_hi"] - ext["c_lo"]) / 3.92
    keys = ["design", "family", "signature", "model", "weighting"]
    rows = []
    for k, g in ext.groupby(keys, dropna=False):
        g = g.dropna(subset=["c_index"])
        if g.empty:
            continue
        w_iv = 1 / g["se"] ** 2 if g["se"].notna().all() and (g["se"] > 0).all() else None
        rows.append(dict(zip(keys, k), n_cohorts=len(g), total_n=int(g["n"].sum()),
                         c_mean_unweighted=g["c_index"].mean(), c_mean_n_weighted=np.average(g["c_index"], weights=g["n"]),
                         c_mean_iv_weighted=np.average(g["c_index"], weights=w_iv) if w_iv is not None else np.nan,
                         c_min=g["c_index"].min(), c_max=g["c_index"].max(),
                         auc3_mean=g["auc3"].mean(), auc5_mean=g["auc5"].mean(), ibs_mean=g["ibs"].mean()))
    return pd.DataFrame(rows).sort_values("c_mean_n_weighted", ascending=False)


def stage_benchmark(cfg, a, out):
    """Published scores are used as given (higher = higher risk); nothing is refitted or flipped."""
    clin, _ = load_data(out)
    n_boot, seed = int(cfg["bootstrap"]["n_boot_benchmark"]), int(cfg["bootstrap"]["seed"])
    d = Path(out) / "benchmark"
    d.mkdir(exist_ok=True)
    tables, diag = _published_tables(cfg, clin, out)
    pd.DataFrame(diag).to_csv(d / "benchmark_input_diagnostics.csv", index=False)

    excl = set(cfg["benchmarks"].get("exclude_signatures") or [])
    min_n = int(cfg["cv"]["min_cohort_n"])
    jobs, skipped = [], []
    for fam, tab in tables:
        for sig in [c for c in tab.columns if c not in excl]:
            for c, g in clin.groupby("cohort"):
                s = tab[sig].reindex(g["pid"].values)
                ok = s.notna().to_numpy()
                if ok.sum() < min_n:
                    skipped.append(dict(family=fam, signature=sig, cohort=c, n=int(ok.sum()), reason="too_few_scored"))
                    continue
                gg = g[ok]
                label = {"design": "score_no_fitting",
                         "split": "Discovery_apparent" if gg["split"].iloc[0] == "Discovery" else "External_validation",
                         "cohort": c, "family": fam, "signature": sig,
                         "model": fam.split("_")[-1] if fam.startswith("DCGS_family") else "published_score",
                         "normalization": "per-cohort z (as supplied)", "weighting": "NA", "endpoint": cfg["endpoint"],
                         "held_out": ""}
                jobs.append((label, gg["time"].to_numpy(float), gg["event"].to_numpy(int), s[ok].to_numpy(float)))
    log("benchmark evaluations:", len(jobs))
    res = Parallel(n_jobs=a.n_jobs)(delayed(evaluate_scores)(lab, t, e, r, n_boot, seed) for lab, t, e, r in jobs)
    pub = pd.DataFrame(res)
    pub.to_csv(d / "published_and_scoring_metrics.csv", index=False)

    na = pub[pub["c_index"].isna()][["family", "signature", "cohort", "n"]].assign(reason="c_index_nan")
    pd.concat([pd.DataFrame(skipped), na], ignore_index=True).to_csv(d / "benchmark_na_report.csv", index=False)

    mine = pd.read_csv(Path(out) / "metrics" / "metrics_dcgs_family.csv")
    uni = pd.concat([mine, pub], ignore_index=True)
    uni["gene_count"] = uni["n_model_genes"]
    uni.to_csv(d / "unified_metrics.csv", index=False)
    _external_summary(uni).to_csv(d / "external_summary_by_signature.csv", index=False)


# ============================================================================
# Stage: report
# ============================================================================

def stage_report(cfg, a, out):
    o = Path(out)
    lines = [f"# DCGS model training, endpoint {cfg['endpoint']}", f"generated {datetime.datetime.now():%Y-%m-%d %H:%M}", ""]

    man = o / "gene_sets" / "freeze_manifest.json"
    if man.exists():
        sets = json.load(open(man))["sets"]
        lines += ["## Frozen gene sets", ""] + [f"- {k}: {v['n_genes']} genes ({v['selection_rule']})" for k, v in sets.items()] + [""]

    p = o / "data" / "data_audit.csv"
    if p.exists():
        lines += ["## Data", "", pd.read_csv(p).to_string(index=False), ""]

    for title, p in (("Final models", o / "final" / "fit_status.csv"),
                     ("Published-signature refits", o / "final_published" / "fit_status.csv"),
                     ("Nested LOCO models", o / "nested" / "fit_status_all.csv")):
        if not p.exists():
            continue
        s = pd.read_csv(p)
        lines += [f"## {title}", "", s["status"].str.split(":").str[0].value_counts().to_string(), ""]
        bad = s[~s["status"].str.startswith(("ok", "skipped"))]
        if len(bad):
            lines += ["Failed:", bad.to_string(index=False), ""]

    p = o / "benchmark" / "external_summary_by_signature.csv"
    if p.exists():
        s = pd.read_csv(p)
        lines += ["## External validation (cohort-level numbers: benchmark/unified_metrics.csv)", "",
                  "Top 15 by n-weighted mean C-index:", "", s.head(15).to_string(index=False), "",
                  "DCGS family:", "", s[s.family == "DCGS_family"].to_string(index=False), ""]

    (o / "REPORT.md").write_text("\n".join(lines))
    log("report written:", o / "REPORT.md")

# ============================================================================
# Main
# ============================================================================

STAGES = {
    "data": stage_data,
    "select": stage_select,
    "freeze": stage_freeze,
    "fit": stage_fit,
    "fitpub": stage_fitpub,
    "nested": stage_nested,
    "predict": stage_predict,
    "scoreprep": stage_scoreprep,
    "rscore": stage_rscore,
    "evaluate": stage_evaluate,
    "benchmark": stage_benchmark,
    "report": stage_report,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--stage", default="all", choices=list(STAGES) + ["all"])
    ap.add_argument("--n-jobs", type=int, default=1)
    ap.add_argument("--force", action="store_true", help="refit models that are already saved")
    a = ap.parse_args()

    cfg = yaml.safe_load(open(a.config))
    out = os.path.join(cfg["out_dir"], cfg["endpoint"])
    os.makedirs(os.path.join(out, "logs"), exist_ok=True)
    logfile = os.path.join(out, "logs", f"{a.stage}_{datetime.datetime.now():%Y%m%d_%H%M%S}.log")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(logfile), logging.StreamHandler()])
    snapshot = os.path.join(out, "config_snapshot.yaml")
    if not os.path.exists(snapshot):
        shutil.copy(a.config, snapshot)
    np.random.seed(int(cfg["seed"]))

    for name in (list(STAGES) if a.stage == "all" else [a.stage]):
        t0 = datetime.datetime.now()
        log("=" * 60, f"\nstage {name}")
        STAGES[name](cfg, a, out)
        log(f"stage {name} done in {(datetime.datetime.now() - t0).total_seconds() / 60:.1f} min")


if __name__ == "__main__":
    main()
