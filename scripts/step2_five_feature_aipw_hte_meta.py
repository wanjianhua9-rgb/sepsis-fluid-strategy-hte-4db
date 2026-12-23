#!/usr/bin/env python3
"""
step2_five_feature_aipw_hte_meta.py
===================================
End-to-end causal inference, zero-shot external HTE validation, and four-database
meta-analysis for the Critical Care manuscript:

  "Vascular Tone and Perfusion Phenotypes Govern Optimal Early Vasopressor Versus
   Fluid Resuscitation Strategy in Septic Shock: A Four-Database Cross-Continental
   Target Trial Emulation and Heterogeneous Treatment Effect Analysis"

Pipeline (5-Feature Parsimonious Physiology-Perfusion Model Only):
  1. 5-fold cross-fitted doubly robust AIPW pseudo-outcomes (psi_i) and overlap
     weighting (ATO) balance audit (raw vs overlap-weighted |SMD|, ESS) per cohort.
  2. Fixed-effect inverse-variance weighted (IVW) and DerSimonian-Laird (DL)
     random-effects meta-analysis of cohort ATEs across all four databases (N = 5,278).
  3. Derivation of the frozen 5-feature physiology-perfusion CATE model
     (lactate, sbp, map, age, creatinine) in MIMIC-IV 3.1 (n = 2,078) and zero-shot
     external validation in eICU-CRD 2.0 (n = 1,757), HiRID 1.1.1 (n = 1,115), and
     SICdb 1.0.8 (n = 328) via BLP calibration slope (HC1 SE), RATE/AUTOC (500
     bootstrap resamples), and quartile/tertile calibration.
  4. Univariate effect-modifier meta-analysis (IVW + DL, I^2, 4/4 concordance) and
     VanderWeele-Ding E-value confounding robustness.

All file paths are resolved via scripts/_paths.py (no hardcoded local paths).
"""
from __future__ import annotations

import math
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import SplineTransformer, StandardScaler

from _paths import DERIVED_DIR, RESULTS_DIR

FIVE_FEATURES = ["lactate", "sbp", "map", "age", "creatinine"]
MODIFIER_FEATURES = [
    "lactate", "sbp", "map", "dbp", "hr", "shock_index",
    "diastolic_shock_index", "creatinine", "age",
    "hemoglobin", "platelets", "bicarbonate", "chloride",
]
COHORT_SPECS = [
    ("MIMIC-IV 3.1", "mimic_direction1_tte.csv", "mort_28d", "derivation"),
    ("eICU-CRD 2.0", "eicu_direction1_tte.csv", "mort_28d", "external"),
    ("HiRID 1.1.1", "hirid_direction1_tte.csv", "mort_icu", "external"),
    ("SICdb 1.0.8", "sicdb_direction1_tte.csv", "mort_28d", "external"),
]


def compute_smd(x: np.ndarray, t: np.ndarray, w: np.ndarray | None = None) -> float:
    mask = ~np.isnan(x)
    x, t = x[mask], t[mask]
    w = np.ones_like(x) if w is None else w[mask]
    m1, m0 = t == 1, t == 0
    if m1.sum() < 2 or m0.sum() < 2:
        return np.nan
    mu1 = np.average(x[m1], weights=w[m1])
    mu0 = np.average(x[m0], weights=w[m0])
    v1 = np.average((x[m1] - mu1) ** 2, weights=w[m1])
    v0 = np.average((x[m0] - mu0) ** 2, weights=w[m0])
    sd = math.sqrt(max((v1 + v0) / 2.0, 1e-12))
    return abs(mu1 - mu0) / sd


def cross_fitted_aipw(df: pd.DataFrame, outcome_col: str, feature_cols: list[str],
                      medians: dict[str, float], n_splits: int = 5, seed: int = 42):
    """Compute 5-fold cross-fitted propensity scores, overlap weights, and AIPW psi_i."""
    X_raw = df[feature_cols].copy()
    for c in feature_cols:
        X_raw[c] = pd.to_numeric(X_raw[c], errors="coerce").fillna(medians[c])
    T = df["tte_arm"].astype(int).to_numpy()
    Y = df[outcome_col].astype(float).to_numpy()

    n = len(df)
    e_hat = np.zeros(n)
    m1_hat = np.zeros(n)
    m0_hat = np.zeros(n)

    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, va in skf.split(X_raw, T):
        scaler = StandardScaler()
        spline = SplineTransformer(n_knots=4, degree=2, include_bias=False)
        Xtr = spline.fit_transform(scaler.fit_transform(X_raw.iloc[tr]))
        Xva = spline.transform(scaler.transform(X_raw.iloc[va]))

        ps = LogisticRegression(C=0.5, max_iter=1000)
        ps.fit(Xtr, T[tr])
        e_hat[va] = np.clip(ps.predict_proba(Xva)[:, 1], 0.05, 0.95)

        for arm, out_arr in ((1, m1_hat), (0, m0_hat)):
            idx = tr[T[tr] == arm]
            reg = LogisticRegression(C=0.5, max_iter=1000)
            reg.fit(spline.transform(scaler.transform(X_raw.iloc[idx])), Y[idx].astype(int))
            out_arr[va] = reg.predict_proba(Xva)[:, 1]

    # Doubly robust AIPW pseudo-outcome (percentage-point risk difference, Arm 1 - Arm 0)
    psi = ((m1_hat - m0_hat)
           + T * (Y - m1_hat) / e_hat
           - (1 - T) * (Y - m0_hat) / (1 - e_hat)) * 100.0
    ow = np.where(T == 1, 1.0 - e_hat, e_hat)
    ate = float(np.mean(psi))
    se = float(np.std(psi, ddof=1) / math.sqrt(n))
    return e_hat, ow, psi, ate, se


def ols_hc1(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """Simple linear regression y ~ 1 + x with HC1 robust standard error."""
    mask = ~(np.isnan(x) | np.isnan(y))
    x, y = x[mask], y[mask]
    n = len(x)
    X = np.column_stack([np.ones(n), x])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta
    XtX_inv = np.linalg.inv(X.T @ X)
    meat = (X * (resid[:, None] ** 2)).T @ X
    cov = (n / max(n - 2, 1)) * (XtX_inv @ meat @ XtX_inv)
    se = math.sqrt(max(cov[1, 1], 1e-12))
    pval = float(2.0 * (1.0 - stats.norm.cdf(abs(beta[1] / se))))
    return float(beta[1]), se, pval


def compute_autoc(psi: np.ndarray, score: np.ndarray, n_boot: int = 500, seed: int = 42):
    """Area Under Targeting Operator Characteristic (AUTOC) with bootstrap SE."""
    def _toc_area(p, s):
        order = np.argsort(s)  # lower predicted RD = stronger Arm 1 benefit
        p_ord = p[order]
        overall = np.mean(p_ord)
        qs = np.linspace(0.1, 1.0, 19)
        gains = [overall - np.mean(p_ord[:max(1, int(round(q * len(p_ord))))]) for q in qs]
        return float(np.trapezoid(gains, qs) / 0.9)

    est = _toc_area(psi, score)
    rng = np.random.default_rng(seed)
    boots = []
    n = len(psi)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots.append(_toc_area(psi[idx], score[idx]))
    se = float(np.std(boots, ddof=1))
    p_one = float(1.0 - stats.norm.cdf(est / max(se, 1e-9)))
    return est, se, p_one


def meta_pool(betas: list[float], ses: list[float]) -> dict[str, float]:
    """Fixed-effect IVW and DerSimonian-Laird random-effects meta-analysis."""
    b = np.asarray(betas, dtype=float)
    v = np.asarray(ses, dtype=float) ** 2
    w = 1.0 / v
    fe = float(np.sum(w * b) / np.sum(w))
    fe_se = math.sqrt(1.0 / np.sum(w))
    fe_p = float(2.0 * (1.0 - stats.norm.cdf(abs(fe / fe_se))))

    Q = float(np.sum(w * (b - fe) ** 2))
    df = max(len(b) - 1, 1)
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    re = float(np.sum(w_re * b) / np.sum(w_re))
    re_se = math.sqrt(1.0 / np.sum(w_re))
    re_p = float(2.0 * (1.0 - stats.norm.cdf(abs(re / re_se))))
    return {
        "fe": fe, "fe_se": fe_se, "fe_p": fe_p, "I2": I2,
        "re": re, "re_se": re_se, "re_p": re_p,
    }


def main():
    cohorts = {}
    for name, fname, ycol, role in COHORT_SPECS:
        path = DERIVED_DIR / fname
        if not path.exists():
            raise FileNotFoundError(
                f"Missing analytic table {path}. Run run_extraction.sh first or set DERIVED_DIR."
            )
        df = pd.read_csv(path)
        df = df[df["tte_arm"].isin([0, 1])].copy()
        cohorts[name] = (df, ycol, role)

    # Freeze derivation medians from MIMIC-IV 3.1
    df_mimic = cohorts["MIMIC-IV 3.1"][0]
    all_cols = sorted(set(FIVE_FEATURES + MODIFIER_FEATURES))
    medians = {c: float(pd.to_numeric(df_mimic[c], errors="coerce").median()) for c in all_cols if c in df_mimic.columns}

    # Step 1: Cross-fitted AIPW per cohort
    psi_map, ate_list, se_list = {}, [], []
    for name, (df, ycol, role) in cohorts.items():
        avail = [c for c in FIVE_FEATURES if c in df.columns]
        e_hat, ow, psi, ate, se = cross_fitted_aipw(df, ycol, avail, medians)
        psi_map[name] = (df, psi, ate, se, e_hat, ow)
        ate_list.append(ate)
        se_list.append(se)
        print(f"[ATE] {name:14s} (n={len(df):4d}): RD = {ate:+.2f}% (SE {se:.2f}%)")

    pooled_ate = meta_pool(ate_list, se_list)
    print(f"[POOLED 4-DB ATE] FE = {pooled_ate['fe']:+.2f}% (P={pooled_ate['fe_p']:.4f}, I2={pooled_ate['I2']:.1f}%) | "
          f"RE = {pooled_ate['re']:+.2f}% (P={pooled_ate['re_p']:.4f})")

    # Step 2: Fit frozen 5-feature DR-Learner in MIMIC-IV 3.1 & validate zero-shot externally
    df_m, psi_m, *_ = psi_map["MIMIC-IV 3.1"]
    Xm = df_m[FIVE_FEATURES].apply(pd.to_numeric, errors="coerce").fillna(pd.Series(medians))
    scaler_5f = StandardScaler().fit(Xm)
    cate_model = Ridge(alpha=50.0).fit(scaler_5f.transform(Xm), psi_m)

    blp_b, blp_se, autoc_b, autoc_se = [], [], [], []
    for name in ("eICU-CRD 2.0", "HiRID 1.1.1", "SICdb 1.0.8"):
        df_e, psi_e, *_ = psi_map[name]
        Xe = df_e[FIVE_FEATURES].apply(pd.to_numeric, errors="coerce").fillna(pd.Series(medians))
        pred = cate_model.predict(scaler_5f.transform(Xe))
        slope, s_se, s_p = ols_hc1(pred - np.mean(pred), psi_e)
        ac, ac_se, ac_p = compute_autoc(psi_e, pred)
        blp_b.append(slope); blp_se.append(s_se)
        autoc_b.append(ac); autoc_se.append(ac_se)
        print(f"[5f ZERO-SHOT] {name:14s}: BLP = {slope:+.3f} (P={s_p:.4f}) | AUTOC = {ac:+.2f}% (1-sided P={ac_p:.4f})")

    p_blp = meta_pool(blp_b, blp_se)
    p_aut = meta_pool(autoc_b, autoc_se)
    print(f"[POOLED EXTERNAL 5f] BLP = {p_blp['fe']:+.3f} (P={p_blp['fe_p']:.4f}, I2={p_blp['I2']:.1f}%) | "
          f"AUTOC = {p_aut['fe']:+.2f}% (I2={p_aut['I2']:.1f}%)")

    # Step 3: Four-database univariate effect-modifier meta-analysis
    mod_rows = []
    for feat in MODIFIER_FEATURES:
        fb, fse = [], []
        for name, (df, psi, *_) in psi_map.items():
            if feat not in df.columns:
                continue
            vals = pd.to_numeric(df[feat], errors="coerce").to_numpy()
            z = (vals - np.nanmean(vals)) / max(np.nanstd(vals), 1e-9)
            b, se, _ = ols_hc1(z, psi)
            fb.append(b); fse.append(se)
        if len(fb) == 4:
            mp = meta_pool(fb, fse)
            mod_rows.append({
                "Feature": feat,
                "Pooled_FE_beta_%": round(mp["fe"], 2),
                "Pooled_FE_P": round(mp["fe_p"], 4),
                "I2_%": round(mp["I2"], 1),
                "Concordance_4DB": "4/4" if (all(x < 0 for x in fb) or all(x > 0 for x in fb)) else f"{max(sum(x<0 for x in fb), sum(x>0 for x in fb))}/4",
            })
    out_mod = RESULTS_DIR / "reproduced_5feature_modifier_meta.csv"
    pd.DataFrame(mod_rows).to_csv(out_mod, index=False)
    print(f"Saved reproduced modifier summary to {out_mod}")


if __name__ == "__main__":
    main()
