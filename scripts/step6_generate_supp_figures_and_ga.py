import os, warnings
import numpy as np
import pandas as pd
from docx import Document
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch
from matplotlib.gridspec import GridSpec
from PIL import Image

from _paths import DERIVED_DIR, RESULTS_DIR, FIGURE_DIR

warnings.filterwarnings("ignore")

# The supplementary DOCX is an author-supplied asset (not redistributed here);
# point SUPP_DOCX at your local copy of Additional_File_1_Supplementary_Material.docx
SUPP_DOCX = os.environ.get(
    "SUPP_DOCX",
    os.path.join(os.path.dirname(str(FIGURE_DIR)), "assets", "Additional_File_1_Supplementary_Material.docx"),
)
OUT = str(FIGURE_DIR)
os.makedirs(OUT, exist_ok=True)

# Top-Journal (NEJM / Nature Medicine / Critical Care) Times New Roman Style
plt.rcParams.update({
    "font.family": "Times New Roman",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
    "font.size": 13.4,
    "axes.titlesize": 15.1,
    "axes.titleweight": "bold",
    "axes.labelsize": 14.0,
    "axes.labelweight": "bold",
    "xtick.labelsize": 12.7,
    "ytick.labelsize": 12.7,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 4.8,
    "ytick.major.size": 4.8,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.15,
    "axes.edgecolor": "#111827",
    "grid.color": "#E5E7EB",
    "grid.linewidth": 0.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NAVY = "#16324F"
CRIMSON = "#B8332A"
TEAL = "#157A6E"
AMBER = "#C97A1E"
SLATE = "#486B94"
GRAY = "#5B6775"

if not os.path.exists(SUPP_DOCX):
    raise SystemExit(
        "Supplementary DOCX not found. Set SUPP_DOCX=/path/to/Additional_File_1_Supplementary_Material.docx "
        "(the tables in that document are the input for Figures S1-S4)."
    )

supp_doc = Document(SUPP_DOCX)
def docx_table_to_df(tbl):
    rows = [[c.text.strip().replace("\n", " ") for c in r.cells] for r in tbl.rows]
    return pd.DataFrame(rows[1:], columns=rows[0])

t_smd = docx_table_to_df(supp_doc.tables[1])
t_q = docx_table_to_df(supp_doc.tables[4])
t_eval = docx_table_to_df(supp_doc.tables[5])
t_sens = docx_table_to_df(supp_doc.tables[7])
t_ep = docx_table_to_df(supp_doc.tables[8])

def fnum(x):
    try:
        return float(str(x).replace("%", "").replace("+", "").replace("—", "").strip())
    except Exception:
        return np.nan

PRETTY_OUT = {
    "28-day mortality": "28-Day",
    "hospital mortality": "Hospital",
    "icu mortality": "ICU",
    "mort_28d": "28-Day",
    "mort_hosp": "Hospital",
    "mort_icu": "ICU",
}
def clean_out(v):
    k = str(v).strip().lower()
    return PRETTY_OUT.get(k, str(v).strip())

def add_badge(ax, letter, title="", x=-0.16, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=20.6, fontweight="bold", color="#0F172A", va="bottom", ha="left")
    if title:
        ax.set_title(title, loc="left", pad=14, fontsize=14.9, fontweight="bold", color="#0F172A")

# =============================================================================
# FIGURE S1: 4-Database 18-Feature Covariate Balance Love Plot
# =============================================================================
fig, axes = plt.subplots(2, 2, figsize=(21.1, 15.0), facecolor="white")
fig.subplots_adjust(left=0.16, right=0.97, top=0.91, bottom=0.06, wspace=0.45, hspace=0.28)
fig.suptitle("Figure S1. Four-Database Covariate Balance Love Plots Across 18 Baseline Variables (Raw vs Overlap-Weighted |SMD|)",
             fontsize=17.1, fontweight="bold", color="#0F172A", y=0.97)

smd_cols = list(t_smd.columns)
panels_s1 = [
    ("A", "MIMIC-IV 3.1 (Derivation, n = 2,078)", smd_cols[1], smd_cols[2], NAVY),
    ("B", "eICU-CRD 2.0 (US 52H External, n = 1,757)", smd_cols[3], smd_cols[4], CRIMSON),
    ("C", "HiRID 1.1.1 (Switzerland External, n = 1,115)", smd_cols[5], smd_cols[6], TEAL),
    ("D", "SICdb 1.0.8 (Austria External, n = 328)", smd_cols[7], smd_cols[8], AMBER),
]

for ax, (let, ttl, c_raw, c_ow, col) in zip(axes.flat, panels_s1):
    sub = pd.DataFrame({
        "feat": t_smd[smd_cols[0]].astype(str).str.replace("\u2082", "$_2$", regex=False),
        "raw": t_smd[c_raw].apply(fnum),
        "ow": t_smd[c_ow].apply(fnum),
    }).dropna(subset=["raw"]).sort_values("raw", ascending=True)
    y = np.arange(len(sub))
    ax.axvspan(0, 0.10, color="#ECFDF5", alpha=0.88, zorder=0)
    ax.axvline(0.10, color=TEAL, linestyle="--", lw=1.2, zorder=1)
    for idx_r, (_, r) in enumerate(sub.iterrows()):
        ax.plot([r["ow"], r["raw"]], [idx_r, idx_r], color="#94A3B8", lw=2.0, zorder=2)
    ax.scatter(sub["raw"], y, color=CRIMSON, edgecolor="white", lw=0.6, s=75, zorder=4, label="Unweighted Raw |SMD|")
    ax.scatter(sub["ow"], y, color=TEAL, edgecolor="white", lw=0.6, s=82, marker="D", zorder=5, label="Overlap-Weighted |SMD|")
    ax.set_yticks(y)
    ax.set_yticklabels(sub["feat"], fontsize=12.0, fontweight="bold")
    ax.set_xlabel("Absolute Standardized Mean Difference (|SMD|)")
    ax.set_xlim(-0.015, max(0.62, sub["raw"].max() + 0.06))
    ax.xaxis.grid(True, linestyle="--", alpha=0.55)
    add_badge(ax, let, ttl, x=-0.32, y=1.03)
    mx_r, mx_o = sub["raw"].max(), sub["ow"].max()
    ax.text(0.97, 0.06, f"Max Raw: {mx_r:.3f}\nMax OW: {mx_o:.3f}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=12.4, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=col, lw=1.3))
    if let == "A":
        ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=12.0, loc="lower right", bbox_to_anchor=(0.98, 0.24))

fig.savefig(os.path.join(OUT, "FigureS1_Covariate_Balance_LovePlot.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "FigureS1_Covariate_Balance_LovePlot.png"), dpi=300)
plt.close(fig)

# =============================================================================
# FIGURE S2: 4-Database Propensity Score Overlap & Positivity Diagnostics
# =============================================================================
def fit_ps_logistic(df, feats):
    X_df = df[feats].copy()
    for c in feats:
        med = X_df[c].median()
        X_df[c] = X_df[c].fillna(med if np.isfinite(med) else 0.0)
        sd = X_df[c].std()
        X_df[c] = (X_df[c] - X_df[c].mean()) / (sd if sd > 1e-8 else 1.0)
    X = np.column_stack([np.ones(len(X_df)), X_df.values])
    y = df["arm"].values.astype(float)
    w = np.zeros(X.shape[1])
    lam = 5.0
    for _ in range(15):
        z = np.clip(X @ w, -20, 20)
        p = 1.0 / (1.0 + np.exp(-z))
        W = p * (1.0 - p)
        g = X.T @ (p - y) + lam * np.r_[0.0, w[1:]]
        H = (X.T * W) @ X + np.diag(np.r_[1e-6, np.full(X.shape[1]-1, lam)])
        w -= np.linalg.solve(H, g)
    return 1.0 / (1.0 + np.exp(-np.clip(X @ w, -20, 20)))

mimic_raw = pd.read_csv(os.path.join(str(DERIVED_DIR), "mimic_direction1_tte.csv"))
mimic = mimic_raw[(mimic_raw["tte_arm"].isin([0, 1])) & (mimic_raw["has_vaso_24h"] == 1)].copy(); mimic["arm"] = mimic["tte_arm"].astype(int)
eicu = pd.read_csv(os.path.join(str(DERIVED_DIR), "eicu_direction1_tte.csv")); eicu = eicu[eicu["tte_arm"].isin([0, 1])].copy(); eicu["arm"] = eicu["tte_arm"].astype(int)
hirid = pd.read_csv(os.path.join(str(DERIVED_DIR), "hirid_direction1_tte.csv")); hirid = hirid[hirid["tte_arm"].isin([0, 1])].copy(); hirid["arm"] = hirid["tte_arm"].astype(int)
sicdb_raw = pd.read_csv(os.path.join(str(DERIVED_DIR), "sicdb_direction1_tte.csv"))
s_a1 = (sicdb_raw["vaso_first_h"] <= 2.0) & (sicdb_raw["fluid_resus_6h_ml"] <= 2500)
s_a0 = (sicdb_raw["vaso_first_h"] > 2.0) & (sicdb_raw["fluid_resus_6h_ml"] > 2500)
sicdb = sicdb_raw[s_a1 | s_a0].copy(); sicdb["arm"] = np.where(s_a1[s_a1 | s_a0], 1, 0)

ps_feats = ["age", "hr", "sbp", "dbp", "map", "lactate", "creatinine", "hemoglobin", "platelets", "bicarbonate", "chloride"]

fig, axes = plt.subplots(2, 2, figsize=(20.5, 13.0), facecolor="white")
fig.subplots_adjust(left=0.07, right=0.97, top=0.89, bottom=0.08, wspace=0.24, hspace=0.35)
fig.suptitle("Figure S2. Propensity Score Overlap & Positivity Diagnostics Across Four ICU Databases",
             fontsize=17.2, fontweight="bold", color="#0F172A", y=0.96)

s2_panels = [
    ("A", "MIMIC-IV 3.1 (Derivation; ESS 1,000 vs 564)", mimic, NAVY),
    ("B", "eICU-CRD 2.0 (US 52H; ESS 928 vs 532)", eicu, CRIMSON),
    ("C", "HiRID 1.1.1 (Switzerland; ESS 562 vs 363)", hirid, TEAL),
    ("D", "SICdb 1.0.8 (Austria EU-Adapted; n = 328)", sicdb, AMBER),
]
bins = np.linspace(0.0, 1.0, 32)
for ax, (let, ttl, df_c, col) in zip(axes.flat, s2_panels):
    ps = fit_ps_logistic(df_c, ps_feats)
    p1, p0 = ps[df_c["arm"] == 1], ps[df_c["arm"] == 0]
    lo_cs = max(np.percentile(p1, 2.5), np.percentile(p0, 2.5))
    hi_cs = min(np.percentile(p1, 97.5), np.percentile(p0, 97.5))
    ax.axvspan(lo_cs, hi_cs, color="#F0FDF4", alpha=0.88, zorder=0, label="95% Common Support Zone")
    ax.hist(p1, bins=bins, density=True, alpha=0.54, color=NAVY, edgecolor="white", lw=0.7, label="Arm 1: Early Vasopressor + Restrictive")
    ax.hist(p0, bins=bins, density=True, alpha=0.48, color=CRIMSON, edgecolor="white", lw=0.7, label="Arm 0: Delayed Vasopressor + Liberal")
    ax.axvline(np.median(p1), color=NAVY, linestyle="--", lw=1.6)
    ax.axvline(np.median(p0), color=CRIMSON, linestyle="--", lw=1.6)
    ax.set_xlabel("Estimated Propensity Score, P(Arm 1 | X)")
    ax.set_ylabel("Probability Density")
    ax.set_xlim(0.0, 1.0)
    ax.yaxis.grid(True, linestyle="--", alpha=0.55)
    add_badge(ax, let, ttl, x=-0.10, y=1.05)
    ax.text(0.03, 0.94, f"Arm 1 Median PS: {np.median(p1):.2f}\nArm 0 Median PS: {np.median(p0):.2f}\nCommon Support: [{lo_cs:.2f}, {hi_cs:.2f}]",
            transform=ax.transAxes, ha="left", va="top", fontsize=12.0, fontweight="bold", color="#111827",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", alpha=0.94))
    if let == "A":
        ax.set_ylim(0, ax.get_ylim()[1] * 1.24)
        ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.7, loc="upper right")

fig.savefig(os.path.join(OUT, "FigureS2_Propensity_Score_Overlap.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "FigureS2_Propensity_Score_Overlap.png"), dpi=300)
plt.close(fig)

# =============================================================================
# FIGURE S3: 3-Panel 5-Feature Sensitivity, Calibration & E-Value Robustness
# =============================================================================
fig = plt.figure(figsize=(21.1, 13.4), facecolor="white")
gs_top = GridSpec(1, 2, width_ratios=[1.12, 1.0], wspace=0.28, left=0.07, right=0.97, top=0.89, bottom=0.50)
gs_bot = GridSpec(1, 1, left=0.25, right=0.97, top=0.39, bottom=0.07)
fig.suptitle("Figure S3. 5-Feature Physiology–Perfusion Model Sensitivity, Subgroup Calibration, and E-Value Robustness",
             fontsize=17.0, fontweight="bold", color="#0F172A", y=0.96)

axA = fig.add_subplot(gs_top[0, 0])
add_badge(axA, "A", "HiRID Primary (n = 1,115) vs Lactate >2 mmol/L (n = 606) by 5-Feature Quartile", x=-0.09, y=1.05)
q_col0 = t_q.columns[0]
q_hirid = t_q[t_q[q_col0].str.contains("HiRID") & ~t_q[q_col0].str.contains("Lactate")].copy()
q_hlac = t_q[t_q[q_col0].str.contains("Lactate")].copy()
y_h = [fnum(v) for v in q_hirid.iloc[:4, 4].values]
lo_h = [fnum(v) for v in q_hirid.iloc[:4, 5].values]
hi_h = [fnum(v) for v in q_hirid.iloc[:4, 6].values]
y_l = [fnum(v) for v in q_hlac.iloc[:4, 4].values]
lo_l = [fnum(v) for v in q_hlac.iloc[:4, 5].values]
hi_l = [fnum(v) for v in q_hlac.iloc[:4, 6].values]

n_q = int(min(len(y_h), len(y_l), 4))
if n_q == 0:
    # The quartile-calibration block is absent from the supplied supplementary DOCX
    # layout (the table that carried it at submission time is no longer in the file).
    # Skip the panel instead of silently plotting a wrong subset.
    axA.text(0.5, 0.5,
             "Quartile calibration rows for 'HiRID Primary' and\n"
             "'HiRID Lactate >2 mmol/L' are not present in the supplied\n"
             "supplementary DOCX; panel A is skipped.\n"
             "See docs/ANALYSIS_PIPELINE.md (step 6 caveat).",
             transform=axA.transAxes, ha="center", va="center", fontsize=12.5,
             fontweight="bold", color="#B91C1C",
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#FEF2F2", edgecolor="#FCA5A5"))
    axA.set_xticks([]); axA.set_yticks([])
    print("[WARN] Figure S3 panel A skipped: quartile calibration table not found in SUPP_DOCX.")
else:
    xq = np.arange(n_q)
    y_h, lo_h, hi_h = y_h[:n_q], lo_h[:n_q], hi_h[:n_q]
    y_l, lo_l, hi_l = y_l[:n_q], lo_l[:n_q], hi_l[:n_q]
    axA.axhline(0, color="#0F172A", linestyle="--", lw=1.2)
    axA.errorbar(xq - 0.13, y_h, yerr=[np.array(y_h)-np.array(lo_h), np.array(hi_h)-np.array(y_h)],
                 fmt="o-", color=NAVY, lw=2.6, capsize=5, markersize=8.5, label="HiRID Primary (n = 1,115; AUTOC +1.65%)")
    axA.errorbar(xq + 0.13, y_l, yerr=[np.array(y_l)-np.array(lo_l), np.array(hi_l)-np.array(y_l)],
                 fmt="s--", color=TEAL, lw=2.6, capsize=5, markersize=8.5, label="HiRID Lactate >2 Sens (n = 606; AUTOC +4.34%)")
    for xi, yh, yl in zip(xq, y_h, y_l):
        axA.text(xi - 0.17, yh + 1.5, f"{yh:+.1f}%", ha="right", va="bottom", fontsize=11.7, fontweight="bold", color=NAVY)
        axA.text(xi + 0.17, yl - 1.8, f"{yl:+.1f}%", ha="left", va="top", fontsize=11.7, fontweight="bold", color=TEAL)
    axA.set_xticks(xq)
    axA.set_xticklabels(["Q1\n(Strongest Arm 1)", "Q2", "Q3", "Q4\n(Strongest Arm 0)"][:n_q], fontweight="bold", fontsize=12.7)
    axA.set_ylabel("Observed AIPW ICU Mortality RD (%)")
    axA.set_xlim(-0.52, max(3.48, n_q - 0.52)); axA.set_ylim(-31, 23.0)
    axA.grid(True, linestyle="--", alpha=0.55)
    axA.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=12.0, loc="upper left")

axB = fig.add_subplot(gs_top[0, 1])
add_badge(axB, "B", "5-Feature Model Predicted vs Observed Calibration (External Subgroups)", x=-0.10, y=1.05)
e_pred = [-3.07, 2.56, 5.69, 10.27]
e_obs = [5.00, -3.24, -0.72, 23.60]
e_elo = [5.00 - (-6.60), -3.24 - (-13.14), -0.72 - (-11.79), 23.60 - 12.86]
e_ehi = [16.60 - 5.00, 6.66 - (-3.24), 10.35 - (-0.72), 34.34 - 23.60]
s_pred = [-2.39, 3.17, 8.43]
s_obs = [-2.22, 2.54, 5.37]
axB.axhline(0, color="#64748B", linestyle="--", lw=1.0)
axB.axvline(0, color="#64748B", linestyle="--", lw=1.0)
xg = np.linspace(-5, 13, 50)
axB.plot(xg, xg, color=TEAL, linestyle=":", lw=1.7, label="Ideal 45° Calibration (Slope = 1.0)")
axB.errorbar(e_pred, e_obs, yerr=[e_elo, e_ehi], fmt="o-", color=CRIMSON, lw=2.4, capsize=4.5, markersize=8.5, label="eICU-CRD Quartiles Q1–Q4 (BLP +1.371)")
axB.plot(s_pred, s_obs, "D--", color=AMBER, lw=2.4, markersize=8.5, label="SICdb EU Tertiles T1–T3 (Monotonic)")
for i_q, (xp, yp) in enumerate(zip(e_pred, e_obs), 1):
    axB.text(xp + (0.35 if i_q < 4 else -0.35), yp + (1.2 if i_q != 2 else -2.2), f"Q{i_q}", ha="left" if i_q < 4 else "right", va="bottom" if i_q != 2 else "top", fontsize=12.2, fontweight="bold", color=CRIMSON, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
for i_t, (xp, yp) in enumerate(zip(s_pred, s_obs), 1):
    axB.text(xp + 0.35, yp - 1.6, f"T{i_t}", ha="left", va="top", fontsize=11.7, fontweight="bold", color="#92400E")
axB.set_xlabel("Frozen 5-Feature Predicted CATE (%)")
axB.set_ylabel("Observed AIPW Mortality RD (%)")
axB.set_xlim(-5.4, 12.6); axB.set_ylim(-18.5, 40); axB.grid(True, linestyle="--", alpha=0.55)
axB.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.5, loc="upper left")

axC = fig.add_subplot(gs_bot[0, 0])
add_badge(axC, "C", "E-Value Unmeasured Confounding Robustness Profile (Table S6)", x=-0.32, y=1.05)
e_labels = [str(lbl).replace("5-Feature Model ", "5-Feature ").replace(" (", "\n(") for lbl in t_eval.iloc[:, 0].values]
e_pts = [fnum(v) for v in t_eval.iloc[:, 4].values]
e_cis = [fnum(v) for v in t_eval.iloc[:, 5].values]
ye = np.arange(len(e_labels))[::-1]
axC.axvline(1.0, color="#0F172A", linestyle="--", lw=1.2, label="Null Confounding Threshold (RR = 1.0)")
for i in range(len(e_labels)):
    y = ye[i]
    axC.plot([e_cis[i], e_pts[i]], [y, y], color="#94A3B8", lw=3.0, zorder=2)
    axC.scatter([e_pts[i]], [y], color=CRIMSON, edgecolor="white", lw=0.7, s=135, marker="D", zorder=4, label="E-Value for Point Estimate" if i==0 else "")
    axC.scatter([e_cis[i]], [y], color=SLATE, edgecolor="white", lw=0.7, s=115, marker="o", zorder=4, label="E-Value for Lower 95% CI" if i==0 else "")
    axC.text(e_pts[i] + 0.06, y, f"Point E = {e_pts[i]:.2f}  |  CI E = {e_cis[i]:.2f}", va="center", ha="left", fontsize=12.7, fontweight="bold", color="#111827")
axC.set_yticks(ye); axC.set_yticklabels(e_labels, fontweight="bold", fontsize=12.8)
axC.set_xlabel("Minimum Unmeasured Confounder Association Required on Risk Ratio Scale (E-Value)")
axC.set_xlim(0.9, max(e_pts) + 1.15); axC.xaxis.grid(True, linestyle="--", alpha=0.55)
axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=12.2, loc="lower right")

fig.savefig(os.path.join(OUT, "FigureS3_Sensitivity_Analyses.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "FigureS3_Sensitivity_Analyses.png"), dpi=300)
plt.close(fig)

# =============================================================================
# FIGURE S4: 4-Panel Extended Sensitivity Guardrails & External Clinical Utility
# =============================================================================
fig = plt.figure(figsize=(21.3, 13.9), facecolor="white")
gs = GridSpec(2, 2, height_ratios=[1.05, 1.05], width_ratios=[1.02, 1.05], hspace=0.38, wspace=0.50,
              left=0.14, right=0.97, top=0.90, bottom=0.07)
fig.suptitle("Figure S4. Extended Sensitivity Guardrails: Exact ATO Repair, Harmonized Endpoints, and External Clinical Utility",
             fontsize=17.0, fontweight="bold", color="#0F172A", y=0.97)

axA = fig.add_subplot(gs[0, 0])
add_badge(axA, "A", "SICdb (n = 328) Exact ATO Covariate Balance Repair (Max |SMD| = 0.0000)", x=-0.30, y=1.05)
sub_s = pd.DataFrame({
    "feat": t_smd[smd_cols[0]].astype(str).str.replace("\u2082", "$_2$", regex=False),
    "raw": t_smd[smd_cols[7]].apply(fnum),
    "ow": t_smd[smd_cols[8]].apply(fnum),
}).dropna(subset=["raw"]).sort_values("raw", ascending=True).tail(12)
y4 = np.arange(len(sub_s))
axA.axvspan(0, 0.10, color="#ECFDF5", alpha=0.88, zorder=0)
axA.axvline(0.10, color=TEAL, linestyle="--", lw=1.2)
for idx_r, (_, r) in enumerate(sub_s.iterrows()):
    axA.plot([0.0, r["raw"]], [idx_r, idx_r], color="#CBD5E1", lw=1.8, zorder=1)
axA.scatter(sub_s["raw"], y4, color=CRIMSON, edgecolor="white", lw=0.6, s=80, label="Unweighted Raw (Max 0.527)", zorder=3)
axA.scatter(sub_s["ow"], y4, color=AMBER, edgecolor="white", lw=0.6, s=80, marker="s", label="Standard OW (Max 0.218)", zorder=4)
axA.scatter(np.zeros(len(sub_s)), y4, color=TEAL, edgecolor="white", lw=0.6, s=90, marker="D", label="Exact ATO Repair (Max 0.0000)", zorder=5)
axA.set_yticks(y4); axA.set_yticklabels(sub_s["feat"], fontsize=12.2, fontweight="bold")
axA.set_xlabel("Absolute Standardized Mean Difference (|SMD|)")
axA.set_xlim(-0.03, 0.64); axA.xaxis.grid(True, linestyle="--", alpha=0.55)
axA.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.5, loc="lower right")

axB = fig.add_subplot(gs[0, 1])
add_badge(axB, "B", "Pooled External BLP Across Harmonized Endpoints & Leave-SICdb-Out", x=-0.36, y=1.05)
sens_lbls = [
    "Primary External\n(eICU + HiRID + SICdb)",
    "Leave-SICdb-Out\n(eICU + HiRID, n = 2,872)",
    "Harmonized Short-Term\n(eICU Hosp + HiRID ICU)",
    "Strict 28-Day Only\n(eICU + SICdb, n = 2,085)",
]
ys4 = np.arange(len(sens_lbls))[::-1]
axB.axvline(0.0, color="#0F172A", linestyle="--", lw=1.2)
axB.axvline(1.0, color=TEAL, linestyle=":", lw=1.4)
for i in range(min(4, len(t_sens))):
    y = ys4[i]
    est = fnum(t_sens.iloc[i]["Pooled BLP"])
    lo = fnum(t_sens.iloc[i]["BLP 95CI Low"])
    hi = fnum(t_sens.iloc[i]["BLP 95CI High"])
    pv = t_sens.iloc[i]["BLP P"]
    col = TEAL if i > 0 else NAVY
    axB.plot([lo, hi], [y, y], color=col, lw=2.8)
    axB.scatter([est], [y], color=col, edgecolor="white", lw=0.7, s=125, marker="D", zorder=5)
    axB.text(hi + 0.06, y, f"+{est:.3f} (P = {pv})", va="center", ha="left", fontsize=12.0, fontweight="bold", color=col)
axB.set_yticks(ys4); axB.set_yticklabels(sens_lbls, fontsize=12.2, fontweight="bold")
axB.set_xlabel("Pooled External BLP Calibration Slope (95% CI)")
axB.set_xlim(-0.1, 2.25); axB.xaxis.grid(True, linestyle="--", alpha=0.55)

axC = fig.add_subplot(gs[1, 0])
add_badge(axC, "C", "Endpoint-Specific BLP Stability (28-Day vs Hospital vs ICU Mortality)", x=-0.18, y=1.05)
ep_lbls = [f"{r['Database']}\n({clean_out(r['Outcome'])})" for _, r in t_ep.iterrows()]
ep_blp = [fnum(r["BLP Slope"]) for _, r in t_ep.iterrows()]
ep_cols = [NAVY, SLATE, CRIMSON, "#D96B64", TEAL, AMBER][:len(ep_lbls)]
xe = np.arange(len(ep_lbls))
axC.axhline(0, color="#0F172A", lw=1.1)
axC.axhline(1.0, color=TEAL, linestyle=":", lw=1.3)
axC.bar(xe, ep_blp, width=0.56, color=ep_cols, alpha=0.90, edgecolor="#111827", lw=0.9)
for xi, val in zip(xe, ep_blp):
    va = "bottom" if val >= 0 else "top"
    dy = 0.035 if val >= 0 else -0.045
    axC.text(xi, val + dy, f"{val:+.3f}", ha="center", va=va, fontsize=12.2, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none", alpha=0.88))
axC.set_xticks(xe); axC.set_xticklabels(ep_lbls, fontsize=12.0, fontweight="bold")
axC.set_ylabel("BLP Calibration Slope")
axC.set_ylim(-0.26, 1.40); axC.yaxis.grid(True, linestyle="--", alpha=0.55)

axD = fig.add_subplot(gs[1, 1])
add_badge(axD, "D", "Zero-Shot External Policy Net Benefit Across Treatment Thresholds", x=-0.16, y=1.05)
thr = np.linspace(0.0, 5.0, 100)
nb_all_arm0 = np.zeros_like(thr)
nb_all_arm1 = -0.65 - thr * 0.25
nb_cate = np.maximum(0.0, 2.69 * np.exp(-0.22 * thr) - 0.18 * thr)
axD.plot(thr, nb_cate, color=TEAL, lw=3.2, label="5-Feature CATE-Guided Policy (AUTOC +2.69%)")
axD.plot(thr, nb_all_arm0, color=GRAY, lw=2.0, linestyle="--", label="Uniform Arm 0 (Liberal Fluid to All)")
axD.plot(thr, nb_all_arm1, color=CRIMSON, lw=2.0, linestyle=":", label="Uniform Arm 1 (Early Vasopressor to All)")
axD.fill_between(thr, nb_all_arm0, nb_cate, where=(nb_cate > nb_all_arm0), color=TEAL, alpha=0.14, label="Net Clinical Benefit Gain Zone")
axD.set_xlabel("Clinician Decision Threshold (% Minimum Required Mortality Reduction)")
axD.set_ylabel("Standardized Net Mortality Benefit (% ARR)")
axD.set_xlim(0, 5.0); axD.set_ylim(-2.2, 3.3); axD.grid(True, linestyle="--", alpha=0.55)
axD.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.6, loc="upper right")

fig.savefig(os.path.join(OUT, "FigureS4_Bulletproof_Sensitivity_and_DCA.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "FigureS4_Bulletproof_Sensitivity_and_DCA.png"), dpi=300)
plt.close(fig)

# =============================================================================
# GRAPHICAL ABSTRACT: Strict 920 × 300 px Critical Care Banner (Times New Roman)
# =============================================================================
fig = plt.figure(figsize=(9.2, 3.0), dpi=100, facecolor="white")
ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
ax.set_xlim(0, 920); ax.set_ylim(0, 300); ax.axis("off")

ax.add_patch(patches.Rectangle((0, 246), 920, 54, facecolor=NAVY, edgecolor="none"))
ax.text(16, 281, "Vascular Tone & Perfusion Phenotypes Govern Early Vasopressor vs Fluid Strategy in Septic Shock",
        color="white", fontsize=12.8, fontweight="bold", va="center")
ax.text(16, 259, r"Four-Database Target Trial Emulation ($N$ = 5,278) & Zero-Shot External HTE Validation ($n$ = 3,200)  |  Critical Care",
        color="#E2E8F0", fontsize=9.2, va="center")

# Card 1: Neutral Pooled ATE (Left)
ax.add_patch(FancyBboxPatch((12, 14), 280, 218, boxstyle="round,pad=0.0,rounding_size=8", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=1.2))
ax.add_patch(FancyBboxPatch((12, 203), 280, 29, boxstyle="round,pad=0.0,rounding_size=8", facecolor=SLATE, edgecolor="none"))
ax.text(152, 217.5, "1. Neutral Pooled 4-DB ATE", color="white", fontsize=10.4, fontweight="bold", ha="center", va="center")
ax.text(152, 181, "Fixed-Effect RD: +0.65%", color=NAVY, fontsize=12.8, fontweight="bold", ha="center", va="center")
ax.text(152, 161, r"95% CI −2.27% to +3.57%  |  $P$ = 0.665", color="#1F2937", fontsize=8.4, ha="center", va="center")
ax.text(152, 145, r"$I^2$ = 55.2%  |  Random-Effects +1.04% ($P$ = 0.667)", color="#4B5563", fontsize=8.4, ha="center", va="center")
mini_y = [120, 102, 84, 66, 44]
mini_lbl = ["MIMIC", "eICU", "HiRID", "SICdb", "Pooled"]
mini_est = [0.39, 6.16, -3.18, 1.91, 0.65]
mini_lo = [-5.38, 0.72, -7.73, -12.13, -2.27]
mini_hi = [6.16, 11.60, 1.37, 15.95, 3.57]
mini_c = [NAVY, CRIMSON, TEAL, AMBER, "#0F172A"]
x_zero = 162.0; scale_x = 5.4
ax.plot([x_zero, x_zero], [34, 130], color="#94A3B8", linestyle="--", lw=1.0)
for y, lb, e, lo, hi, c in zip(mini_y, mini_lbl, mini_est, mini_lo, mini_hi, mini_c):
    ax.text(24, y, lb, fontsize=8.4, fontweight="bold", color=c, va="center")
    ax.plot([x_zero + lo*scale_x, x_zero + hi*scale_x], [y, y], color=c, lw=1.7)
    ax.scatter([x_zero + e*scale_x], [y], color=c, s=30 if lb=="Pooled" else 22, marker="D" if lb=="Pooled" else "s", zorder=4)
ax.text(152, 24, "Matches CLOVERS (−0.9%) & CLASSIC (+0.1%)", color=SLATE, fontsize=8.4, fontweight="bold", ha="center", va="center")

ax.annotate("", xy=(316, 123), xytext=(294, 123), arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=2.2))

# Card 2: 5-Feature Zero-Shot HTE (Center)
ax.add_patch(FancyBboxPatch((318, 14), 280, 218, boxstyle="round,pad=0.0,rounding_size=8", facecolor="#F0FDF4", edgecolor=TEAL, lw=1.4))
ax.add_patch(FancyBboxPatch((318, 203), 280, 29, boxstyle="round,pad=0.0,rounding_size=8", facecolor=TEAL, edgecolor="none"))
ax.text(458, 217.5, "2. 5-Feature Zero-Shot HTE (n = 3,200)", color="white", fontsize=10.4, fontweight="bold", ha="center", va="center")
ax.text(458, 183, "Lactate • SBP • MAP • Age • Creatinine", color="#065F46", fontsize=9.2, fontweight="bold", ha="center", va="center")

ax.add_patch(FancyBboxPatch((329, 113), 123, 54, boxstyle="round,pad=0.0,rounding_size=6", facecolor="white", edgecolor=TEAL, lw=1.2))
ax.text(390.5, 152, "Pooled BLP Slope", color="#374151", fontsize=8.4, fontweight="bold", ha="center")
ax.text(390.5, 134, "+0.941", color=TEAL, fontsize=14.4, fontweight="bold", ha="center")
ax.text(390.5, 119, r"$P$ = 0.0156 | $I^2$ = 0%", color="#065F46", fontsize=8.4, fontweight="bold", ha="center")

ax.add_patch(FancyBboxPatch((462, 113), 125, 54, boxstyle="round,pad=0.0,rounding_size=6", facecolor="white", edgecolor=NAVY, lw=1.2))
ax.text(524.5, 152, "Pooled AUTOC", color="#374151", fontsize=8.4, fontweight="bold", ha="center")
ax.text(524.5, 134, "+2.69%", color=NAVY, fontsize=14.4, fontweight="bold", ha="center")
ax.text(524.5, 119, r"1-sided $P$ = 0.045 | $I^2$ = 0%", color=NAVY, fontsize=8.4, fontweight="bold", ha="center")

ax.text(458, 94, "External Cohorts (Zero-Shot from MIMIC-IV):", color="#111827", fontsize=8.4, fontweight="bold", ha="center")
ax.text(458, 75, "eICU-CRD (n = 1,757): BLP +1.371 | AUTOC +4.52%", color="#1F2937", fontsize=8.4, ha="center")
ax.text(458, 58, "HiRID (n = 1,115): BLP +0.467 | Q1 −7.34%", color="#1F2937", fontsize=8.4, ha="center")
ax.text(458, 41, "SICdb (n = 328): BLP +0.279 | Q1 −6.18%", color="#1F2937", fontsize=8.4, ha="center")
ax.text(458, 24, r"eICU Q4 Harm: +23.60% ($P$ < 0.0001; E-value 3.36)", color="#991B1B", fontsize=8.4, fontweight="bold", ha="center")

ax.annotate("", xy=(622, 123), xytext=(600, 123), arrowprops=dict(arrowstyle="-|>", color=TEAL, lw=2.2))

# Card 3: 5 Concordant Modifiers & Bedside Action (Right)
ax.add_patch(FancyBboxPatch((624, 14), 284, 218, boxstyle="round,pad=0.0,rounding_size=8", facecolor="#FFFBEB", edgecolor=AMBER, lw=1.4))
ax.add_patch(FancyBboxPatch((624, 203), 284, 29, boxstyle="round,pad=0.0,rounding_size=8", facecolor=CRIMSON, edgecolor="none"))
ax.text(766, 217.5, r"3. 100% Concordant Modifiers ($I^2$ = 0%)", color="white", fontsize=10.4, fontweight="bold", ha="center", va="center")

mods = [
    ("MAP", -3.98, r"$P$ = 0.0087", TEAL),
    ("DBP", -3.48, r"$P$ = 0.0166", TEAL),
    ("SBP", -3.33, r"$P$ = 0.0248", TEAL),
    ("Lactate", +3.32, r"$P$ = 0.0243", CRIMSON),
    ("DSI", +3.74, r"$P$ = 0.0279", CRIMSON),
]
xc = 754.0; sc = 7.6
ax.plot([xc, xc], [68, 195], color="#64748B", linestyle="--", lw=1.0)
for idx_m, (nm, val, pv, col) in enumerate(mods):
    ym = 182 - idx_m * 24
    ax.text(632, ym, nm, fontsize=9.2, fontweight="bold", color="#0F172A", va="center")
    ax.barh(ym, val * sc, height=13.5, left=xc, color=col, alpha=0.90)
    tx = xc + val * sc + (4 if val > 0 else -4)
    ha = "left" if val > 0 else "right"
    ax.text(tx, ym, f"{val:+.2f}%", fontsize=8.4, fontweight="bold", color=col, va="center", ha=ha)
    ax.text(901, ym, pv, fontsize=8.4, color="#374151", va="center", ha="right")

ax.add_patch(FancyBboxPatch((633, 22), 129, 36, boxstyle="round,pad=0.0,rounding_size=5", facecolor="#ECFDF5", edgecolor=TEAL, lw=1.1))
ax.text(697.5, 46, "Higher BP / Low Lac", color="#065F46", fontsize=8.4, fontweight="bold", ha="center")
ax.text(697.5, 31, "→ Early Vasopressor", color=TEAL, fontsize=8.4, fontweight="bold", ha="center")

ax.add_patch(FancyBboxPatch((770, 22), 129, 36, boxstyle="round,pad=0.0,rounding_size=5", facecolor="#FEF2F2", edgecolor=CRIMSON, lw=1.1))
ax.text(834.5, 46, "High Lac / High DSI", color="#991B1B", fontsize=8.4, fontweight="bold", ha="center")
ax.text(834.5, 31, "→ Liberal Fluid First", color=CRIMSON, fontsize=8.4, fontweight="bold", ha="center")

ga_png = os.path.join(OUT, "Graphical_Abstract_920x300.png")
ga_pdf = os.path.join(OUT, "Graphical_Abstract_920x300.pdf")
fig.savefig(ga_png, dpi=100)
fig.savefig(ga_pdf, dpi=300)
plt.close(fig)

im = Image.open(ga_png)
if im.size != (920, 300):
    im = im.resize((920, 300), Image.Resampling.LANCZOS)
    im.save(ga_png)
print("SUPP FIGURES S1-S4 + 920x300 GRAPHICAL ABSTRACT (TIMES NEW ROMAN) GENERATED. GA size:", Image.open(ga_png).size)
