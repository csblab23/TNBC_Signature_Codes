"""Prediction classes for the fitted CoxPH and DeepSurv models.

Models are scored on expression that is normalised the same way as the training
data (gene-wise z-scores within each cohort). Missing genes or missing values are
errors: nothing is imputed.
"""
import numpy as np
import pandas as pd

SELU_L, SELU_A = 1.0507009873554805, 1.6732632423543772


def activation(z, kind):
    if kind == "selu":
        return SELU_L * np.where(z > 0, z, SELU_A * np.expm1(np.minimum(z, 0)))
    return np.maximum(z, 0.0)


def breslow(eta, time, event, w=None):
    """Breslow baseline cumulative hazard. Returns (event_times, cumulative_hazard)."""
    eta = np.asarray(eta, dtype=float).reshape(-1)
    time = np.asarray(time, dtype=float).reshape(-1)
    event = np.asarray(event, dtype=float).reshape(-1)
    if not (len(eta) == len(time) == len(event)):
        raise ValueError("eta, time and event must have the same length")
    if len(eta) == 0:
        raise ValueError("cannot estimate a baseline hazard from zero samples")
    if not (np.isfinite(eta).all() and np.isfinite(time).all() and np.isfinite(event).all()):
        raise ValueError("eta, time and event must be finite")
    if np.any(time < 0):
        raise ValueError("follow-up times must be non-negative")
    if np.any((event != 0) & (event != 1)):
        raise ValueError("event must be 0/1")

    if w is None:
        w = np.ones(len(eta), dtype=float)
    else:
        w = np.asarray(w, dtype=float).reshape(-1)
        if len(w) != len(eta):
            raise ValueError("w must have the same length as eta")
        if not np.isfinite(w).all() or np.any(w < 0):
            raise ValueError("weights must be finite and non-negative")

    event_times = np.sort(np.unique(time[event == 1]))
    if len(event_times) == 0:
        return np.asarray([], dtype=float), np.asarray([], dtype=float)

    # shift eta for numerical stability, undone by exp(-shift) below
    shift = float(np.max(eta))
    rel_risk = np.exp(eta - shift)
    increments = []
    for t_event in event_times:
        at_risk = time >= t_event
        denom = np.sum(w[at_risk] * rel_risk[at_risk])
        num = np.sum(w[(time == t_event) & (event == 1)])
        if denom <= 0 or not np.isfinite(denom):
            raise ValueError(f"invalid Breslow risk-set denominator at time {t_event}")
        increments.append((num / denom) * np.exp(-shift))
    return event_times, np.cumsum(np.asarray(increments, dtype=float))


class _Base:
    def __init__(self, genes):
        self.genes = list(genes)
        if not self.genes:
            raise ValueError("a model needs at least one gene")
        if len(set(self.genes)) != len(self.genes):
            raise ValueError("duplicate genes in the model gene list")
        self.base_t = np.asarray([], dtype=float)
        self.base_H = np.asarray([], dtype=float)
        self.meta = {}

    def design(self, df):
        """Design matrix in the model's gene order. Missing genes or values raise."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("model input must be a pandas DataFrame")
        missing = [g for g in self.genes if g not in df.columns]
        if missing:
            raise ValueError(f"missing genes ({len(missing)}/{len(self.genes)}): {missing}")
        X0 = df.loc[:, self.genes].apply(pd.to_numeric, errors="coerce")
        bad = X0.columns[X0.isna().any()].tolist()
        if bad:
            raise ValueError(f"missing or non-numeric values in: {bad}")
        X = X0.to_numpy(dtype=float)
        if not np.isfinite(X).all():
            raise ValueError("non-finite expression values")
        return X, []

    def _eta(self, X):
        raise NotImplementedError

    def predict_risk(self, df):
        X, _ = self.design(df)
        return self._eta(X)

    def cum_hazard(self, t):
        """Baseline cumulative hazard H0(t) (right-continuous step function)."""
        t_arr = np.asarray(t, dtype=float)
        if not np.isfinite(t_arr).all():
            raise ValueError("prediction time must be finite")
        if len(self.base_t) == 0:
            res = np.zeros_like(t_arr, dtype=float)
        else:
            idx = np.searchsorted(self.base_t, t_arr, side="right") - 1
            res = np.where(idx >= 0, self.base_H[np.maximum(idx, 0)], 0.0)
        return float(res) if np.ndim(t) == 0 else res

    def event_prob(self, df, t):
        """P(event by t) = 1 - exp(-H0(t) * exp(eta))."""
        risk = self.predict_risk(df)
        h0 = self.cum_hazard(t)
        log_H = np.log(max(float(h0), 0.0)) + risk
        if h0 <= 0:
            return np.zeros(len(risk), dtype=float)
        max_log = np.log(np.finfo(float).max) - 2.0
        H = np.exp(np.clip(log_H, -745.0, max_log))
        return -np.expm1(-H)


class LinearCox(_Base):
    def __init__(self, genes, coef):
        super().__init__(genes)
        self.coef = np.asarray(coef, dtype=float).reshape(-1)
        if len(self.coef) != len(self.genes):
            raise ValueError("number of coefficients does not match number of genes")
        if not np.isfinite(self.coef).all():
            raise ValueError("Cox coefficients must be finite")

    def _eta(self, X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[1] != len(self.genes):
            raise ValueError(f"expected {len(self.genes)} columns")
        return X @ self.coef


class DeepSurvNP(_Base):
    """Ensemble of NumPy MLPs; prediction = mean log-risk over the networks.

    Each network is a list of (W, b) pairs. Hidden layers use `act` (relu or selu),
    the output layer is linear.
    """

    def __init__(self, genes, nets, act="relu"):
        super().__init__(genes)
        self.act = act
        self.nets = list(nets)
        if not self.nets:
            raise ValueError("DeepSurv needs at least one network")
        for k, net in enumerate(self.nets):
            if not net:
                raise ValueError(f"network {k} has no layers")
            if np.asarray(net[0][0]).shape[0] != len(self.genes):
                raise ValueError(f"network {k}: input width does not match the gene list")
            for i, (W, b) in enumerate(net):
                W, b = np.asarray(W, dtype=float), np.asarray(b, dtype=float).reshape(-1)
                if W.ndim != 2 or W.shape[1] != len(b):
                    raise ValueError(f"network {k}, layer {i}: bad W/b shapes")
                if not (np.isfinite(W).all() and np.isfinite(b).all()):
                    raise ValueError(f"network {k}, layer {i}: non-finite parameters")
                if i > 0 and np.asarray(net[i - 1][0]).shape[1] != W.shape[0]:
                    raise ValueError(f"network {k}: layer {i} does not match the previous layer")

    @staticmethod
    def forward(net, X, act="relu"):
        h = np.asarray(X, dtype=float)
        for i, (W, b) in enumerate(net):
            h = h @ np.asarray(W, dtype=float) + np.asarray(b, dtype=float).reshape(-1)
            if i < len(net) - 1:
                h = activation(h, act)
        return np.asarray(h, dtype=float).reshape(-1)

    def _eta(self, X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[1] != len(self.genes):
            raise ValueError(f"expected {len(self.genes)} columns")
        return np.mean(np.vstack([self.forward(net, X, self.act) for net in self.nets]), axis=0)
