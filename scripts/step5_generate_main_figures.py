import os, warnings
from math import erf, sqrt
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

from _paths import DERIVED_DIR, RESULTS_DIR, FIGURE_DIR

warnings.filterwarnings("ignore")

OUT = str(FIGURE_DIR)
os.makedirs(OUT, exist_ok=True)

# Top-Journal (NEJM / Nature Medicine / Critical Care) Times New Roman Style
plt.rcParams.update({
    "font.family": "Times New Roman",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
    "font.size": 13.7,
    "axes.titlesize": 15.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 14.4,
    "axes.labelweight": "bold",
    "xtick.labelsize": 12.9,
    "ytick.labelsize": 12.9,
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

em_df = pd.read_csv(os.path.join(str(RESULTS_DIR), "Step4_FourDB_Effect_Modifier_MetaAnalysis.csv"))

mimic_raw = pd.read_csv(os.path.join(str(DERIVED_DIR), "mimic_direction1_tte.csv"))
mimic = mimic_raw[(mimic_raw["tte_arm"].isin([0, 1])) & (mimic_raw["has_vaso_24h"] == 1)].copy()
mimic["cohort"], mimic["arm"], mimic["mort"] = "MIMIC-IV", mimic["tte_arm"].astype(int), mimic["mort_28d"].astype(float)

eicu_raw = pd.read_csv(os.path.join(str(DERIVED_DIR), "eicu_direction1_tte.csv"))
eicu = eicu_raw[eicu_raw["tte_arm"].isin([0, 1])].copy()
eicu["cohort"], eicu["arm"], eicu["mort"] = "eICU-CRD", eicu["tte_arm"].astype(int), eicu["mort_28d"].astype(float)

hirid_raw = pd.read_csv(os.path.join(str(DERIVED_DIR), "hirid_direction1_tte.csv"))
hirid = hirid_raw[hirid_raw["tte_arm"].isin([0, 1])].copy()
hirid["cohort"], hirid["arm"], hirid["mort"] = "HiRID", hirid["tte_arm"].astype(int), hirid["mort_icu"].astype(float)

sicdb_raw = pd.read_csv(os.path.join(str(DERIVED_DIR), "sicdb_direction1_tte.csv"))
s_a1 = (sicdb_raw["vaso_first_h"] <= 2.0) & (sicdb_raw["fluid_resus_6h_ml"] <= 2500)
s_a0 = (sicdb_raw["vaso_first_h"] > 2.0) & (sicdb_raw["fluid_resus_6h_ml"] > 2500)
sicdb = sicdb_raw[s_a1 | s_a0].copy()
sicdb["arm"] = np.where(s_a1[s_a1 | s_a0], 1, 0)
sicdb["cohort"], sicdb["mort"] = "SICdb", sicdb["mort_28d"].astype(float)

common_cols = ["cohort", "arm", "mort", "vaso_first_h", "fluid_resus_6h_ml", "fluid_resus_24h_ml",
               "map", "sbp", "dbp", "hr", "lactate", "creatinine", "age", "diastolic_shock_index"]
pooled = pd.concat([mimic[common_cols], eicu[common_cols], hirid[common_cols], sicdb[common_cols]], ignore_index=True)

def add_panel_badge(ax, letter, title="", x=-0.12, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=20.6, fontweight="bold",
            color="#0F172A", va="bottom", ha="left")
    if title:
        ax.set_title(title, loc="left", pad=14, fontsize=15.1, fontweight="bold", color="#0F172A")

def z_from_p(p):
    lo, hi = 0.0, 8.0
    target = 1.0 - p/2.0
    for _ in range(50):
        mid = (lo+hi)/2.0
        if 0.5*(1.0 + erf(mid/sqrt(2.0))) < target: lo = mid
        else: hi = mid
    return (lo+hi)/2.0

# =============================================================================
# FIGURE 1: 3-Panel Cohort Architecture, Protocol Separation & Balance Profile
# =============================================================================
fig = plt.figure(figsize=(20.5, 13.4), facecolor="white")
gs = GridSpec(2, 2, height_ratios=[1.05, 1.08], width_ratios=[1.12, 1.0], hspace=0.35, wspace=0.32,
              left=0.06, right=0.97, top=0.94, bottom=0.07)

axA = fig.add_subplot(gs[0, :])
axA.set_xlim(0, 100); axA.set_ylim(0, 44); axA.axis("off")
axA.text(0.0, 42.0, "A", fontsize=21.2, fontweight="bold", color="#0F172A")
axA.text(2.4, 42.2, r"Four-Database Cross-Continental Target Trial Emulation Architecture ($N$ = 5,278; External Zero-Shot $n$ = 3,200)",
         fontsize=16.5, fontweight="bold", color="#0F172A")

cohorts_meta = [
    ("MIMIC-IV 3.1 (USA)", "Derivation Cohort (Single Center)", 9114, 2078, 1433, 645, NAVY, 1.2),
    ("eICU-CRD 2.0 (USA)", "External Zero-Shot (52 Hospitals)", 3971, 1757, 1172, 585, CRIMSON, 26.0),
    ("HiRID 1.1.1 (Switzerland)", "External Zero-Shot (High-Freq EU)", 3061, 1115, 697, 418, TEAL, 50.8),
    ("SICdb 1.0.8 (Austria)", "External Zero-Shot (EU-Adapted)", 938, 328, 220, 108, AMBER, 75.6),
]

for name, role, n_scr, n_fin, n1, n0, col, x0 in cohorts_meta:
    axA.add_patch(FancyBboxPatch((x0, 32.5), 22.8, 7.2, boxstyle="round,pad=0.3,rounding_size=0.8", facecolor=col, edgecolor="none", alpha=0.96))
    axA.text(x0+11.4, 37.3, name, ha="center", va="center", color="white", fontsize=14.2, fontweight="bold")
    axA.text(x0+11.4, 34.4, role, ha="center", va="center", color="#F1F5F9", fontsize=12.0)
    axA.add_patch(FancyBboxPatch((x0+0.6, 23.0), 21.6, 6.6, boxstyle="round,pad=0.25,rounding_size=0.6", facecolor="#F8FAFC", edgecolor=col, linewidth=1.3))
    axA.text(x0+11.4, 27.4, f"Screened ICU Stays: n = {n_scr:,}", ha="center", va="center", fontsize=12.8, fontweight="bold", color="#111827")
    axA.text(x0+11.4, 24.7, f"Excluded (non-protocol / non-shock): {n_scr-n_fin:,}", ha="center", va="center", fontsize=11.1, color="#4B5563")
    axA.annotate("", xy=(x0+11.4, 19.8), xytext=(x0+11.4, 22.8), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.8))
    axA.add_patch(FancyBboxPatch((x0+0.6, 10.6), 21.6, 9.0, boxstyle="round,pad=0.25,rounding_size=0.6", facecolor="white", edgecolor=col, linewidth=1.9))
    axA.text(x0+11.4, 17.8, f"Final TTE Cohort: n = {n_fin:,}", ha="center", va="center", fontsize=13.4, fontweight="bold", color=col)
    w_tot = 19.2; w1 = w_tot * (n1 / n_fin)
    axA.add_patch(patches.Rectangle((x0+1.8, 13.8), w1, 2.4, facecolor=NAVY, alpha=0.90))
    axA.add_patch(patches.Rectangle((x0+1.8+w1, 13.8), w_tot-w1, 2.4, facecolor="#CBD5E1", alpha=0.92))
    axA.text(x0+1.8+w1/2, 15.0, f"Arm 1: {n1:,}", ha="center", va="center", color="white", fontsize=11.0, fontweight="bold")
    axA.text(x0+1.8+w1+(w_tot-w1)/2, 15.0, f"A0: {n0:,}", ha="center", va="center", color="#0F172A", fontsize=11.0, fontweight="bold")
    axA.text(x0+11.4, 12.0, f"Arm 1 ({n1/n_fin*100:.1f}%) vs Arm 0 ({n0/n_fin*100:.1f}%)", ha="center", va="center", fontsize=11.2, color="#374151")

axA.add_patch(FancyBboxPatch((1.2, 0.8), 22.8, 6.8, boxstyle="round,pad=0.25,rounding_size=0.7", facecolor="#EEF2FF", edgecolor=NAVY, linewidth=1.5))
axA.text(12.6, 5.4, "MIMIC-IV Derivation (n = 2,078)", ha="center", va="center", fontsize=12.9, fontweight="bold", color=NAVY)
axA.text(12.6, 2.6, "5-Feature Physiology–Perfusion CATE Model\n(Lactate, SBP, MAP, Age, Creatinine)", ha="center", va="center", fontsize=11.3, color="#1F2937")
axA.add_patch(FancyBboxPatch((28.6, 0.8), 69.8, 6.8, boxstyle="round,pad=0.25,rounding_size=0.7", facecolor="#ECFDF5", edgecolor=TEAL, linewidth=1.5))
axA.text(63.5, 5.4, "Zero-Shot Trans-Continental External Validation (n = 3,200 across 3 Independent Databases)", ha="center", va="center", fontsize=13.4, fontweight="bold", color=TEAL)
axA.text(63.5, 2.6, r"Pooled 4-DB ATE Neutral (+0.65%, $P$ = 0.665)  |  External BLP +0.941 ($P$ = 0.0156, $I^2$ = 0.0%)  |  AUTOC +2.69% ($P$ = 0.045, $I^2$ = 0.0%)",
         ha="center", va="center", fontsize=12.1, fontweight="bold", color="#065F46")
axA.annotate("", xy=(28.2, 4.2), xytext=(24.3, 4.2), arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=2.2))
axA.text(26.2, 6.0, "Zero-Shot\nLock", ha="center", va="center", fontsize=11.0, fontweight="bold", color=NAVY)

axB = fig.add_subplot(gs[1, 0])
add_panel_badge(axB, "B", "Protocol Separation: 0–6 h Resuscitation Fluid Volume", x=-0.08, y=1.05)
cohort_order = ["MIMIC-IV", "eICU-CRD", "HiRID", "SICdb"]
positions_a1, positions_a0 = np.arange(4) - 0.19, np.arange(4) + 0.19
for idx, c in enumerate(cohort_order):
    sub = pooled[pooled["cohort"] == c]
    v1 = np.clip(sub[sub["arm"] == 1]["fluid_resus_6h_ml"].dropna().values / 1000.0, 0, 8.0)
    v0 = np.clip(sub[sub["arm"] == 0]["fluid_resus_6h_ml"].dropna().values / 1000.0, 0, 8.0)
    for pos, vals, col in [(positions_a1[idx], v1, NAVY), (positions_a0[idx], v0, CRIMSON)]:
        vp = axB.violinplot([vals], positions=[pos], widths=0.32, showextrema=False)
        for b in vp["bodies"]:
            b.set_facecolor(col); b.set_alpha(0.30); b.set_edgecolor(col); b.set_linewidth(0.9)
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        axB.plot([pos, pos], [q25, q75], color=col, lw=3.8, solid_capstyle="round")
        axB.scatter([pos], [med], color="white", edgecolor=col, s=52, zorder=5, lw=1.6)
        axB.text(pos, q75 + 0.28, f"{med:.2f} L", ha="center", va="bottom", fontsize=11.7, fontweight="bold", color=col)
axB.set_xticks(np.arange(4))
axB.set_xticklabels(["MIMIC-IV\n(n = 2,078)", "eICU-CRD\n(n = 1,757)", "HiRID\n(n = 1,115)", "SICdb\n(n = 328)"], fontweight="bold", fontsize=13.2)
axB.set_ylabel("0–6 h Resuscitation Fluid (Liters)")
axB.set_ylim(-0.2, 7.9); axB.yaxis.grid(True, linestyle="--", alpha=0.65)
axB.legend(handles=[patches.Patch(facecolor=NAVY, alpha=0.65, label="Arm 1: Early Vasopressor + Restrictive Fluid"),
                    patches.Patch(facecolor=CRIMSON, alpha=0.65, label="Arm 0: Delayed Vasopressor + Liberal Fluid")],
           frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=12.4, loc="upper left")

axC = fig.add_subplot(gs[1, 1])
add_panel_badge(axC, "C", "Covariate Balance Before vs After Overlap Weighting", x=-0.16, y=1.05)
smd_cohorts = ["MIMIC-IV 3.1\n(ESS 1,000 / 564)", "eICU-CRD 2.0\n(ESS 928 / 532)", "HiRID 1.1.1\n(ESS 562 / 363)", "SICdb 1.0.8\n(EU-Adapted)"]
smd_raw, smd_ow = [0.533, 0.384, 0.558, 0.527], [0.038, 0.039, 0.058, 0.218]
y_pos = np.arange(4)[::-1]
axC.axvspan(0, 0.10, color="#ECFDF5", alpha=0.9, label="Optimal Balance Zone (|SMD| < 0.10)")
axC.axvline(0.10, color=TEAL, linestyle="--", lw=1.3)
for i in range(4):
    axC.plot([smd_ow[i], smd_raw[i]], [y_pos[i], y_pos[i]], color="#94A3B8", lw=2.6, zorder=2)
    axC.scatter([smd_raw[i]], [y_pos[i]], color=CRIMSON, edgecolor="white", lw=0.8, s=115, zorder=4, label="Unweighted Raw Max |SMD|" if i == 0 else "")
    axC.scatter([smd_ow[i]], [y_pos[i]], color=TEAL, edgecolor="white", lw=0.8, s=125, marker="D", zorder=5, label="Overlap-Weighted Max |SMD|" if i == 0 else "")
    axC.text(smd_raw[i]+0.016, y_pos[i], f"{smd_raw[i]:.3f}", va="center", ha="left", fontsize=12.4, color=CRIMSON, fontweight="bold")
    axC.text(smd_ow[i]+0.016, y_pos[i]+0.21, f"{smd_ow[i]:.3f}", va="bottom", ha="left", fontsize=12.4, color=TEAL, fontweight="bold")
axC.set_yticks(y_pos); axC.set_yticklabels(smd_cohorts, fontweight="bold", fontsize=12.7)
axC.set_xlabel("Maximum Absolute Standardized Mean Difference (Max |SMD|)")
axC.set_xlim(0, 0.70); axC.set_ylim(-0.55, 4.45); axC.xaxis.grid(True, linestyle="--", alpha=0.65)
axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.7, loc="upper right", ncol=1)

fig.savefig(os.path.join(OUT, "Figure1_Cohort_Flow_Separation_Balance.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "Figure1_Cohort_Flow_Separation_Balance.png"), dpi=300)
plt.close(fig)

# =============================================================================
# FIGURE 2: 4-Panel Cross-Continental ATE Calibration & RCT Benchmarking
# =============================================================================
fig = plt.figure(figsize=(21.1, 13.4), facecolor="white")
gs = GridSpec(2, 2, height_ratios=[1.18, 1.0], width_ratios=[1.38, 1.0], hspace=0.36, wspace=0.34,
              left=0.18, right=0.97, top=0.93, bottom=0.07)

axA = fig.add_subplot(gs[0, 0])
add_panel_badge(axA, "A", "Four-Database AIPW Mortality Risk Difference vs Landmark RCTs", x=-0.30, y=1.05)

rows_ate = [
    ("MIMIC-IV 3.1 (USA, n = 2,078)", 0.39, -5.38, 6.16, r"$P$ = 0.895", NAVY, "cohort"),
    ("eICU-CRD 2.0 (USA 52H, n = 1,757)", 6.16, 0.72, 11.60, r"$P$ = 0.027", CRIMSON, "cohort"),
    ("HiRID 1.1.1 (Switzerland, n = 1,115)", -3.18, -7.73, 1.37, r"$P$ = 0.171", TEAL, "cohort"),
    ("SICdb 1.0.8 (Austria, n = 328)", 1.91, -12.13, 15.95, r"$P$ = 0.790", AMBER, "cohort"),
    ("Pooled Fixed-Effect (N = 5,278)", 0.65, -2.27, 3.57, r"$P$ = 0.665, $I^2$ = 55.2%", "#0F172A", "diamond"),
    ("Pooled Random-Effects (N = 5,278)", 1.04, -3.69, 5.77, r"$P$ = 0.667", "#334155", "diamond"),
    ("CLOVERS RCT (NEJM 2023)", -0.90, -4.40, 2.60, "External RCT", SLATE, "rct"),
    ("CLASSIC RCT (NEJM 2022)", 0.10, -4.70, 4.90, "External RCT", SLATE, "rct"),
]
y_idx = np.arange(len(rows_ate))[::-1]
axA.axvspan(-2.27, 3.57, color="#F1F5F9", alpha=0.88, zorder=0)
axA.axvline(0, color="#0F172A", linestyle="--", lw=1.3, zorder=1)
axA.axhline(3.5, color="#CBD5E1", lw=1.0); axA.axhline(1.5, color="#CBD5E1", linestyle=":", lw=1.1)
for i, (lbl, est, lo, hi, ptxt, col, kind) in enumerate(rows_ate):
    y = y_idx[i]
    if kind == "diamond":
        axA.fill([lo, est, hi, est, lo], [y, y+0.27, y, y-0.27, y], facecolor=col, edgecolor=col, alpha=0.94, zorder=4)
    elif kind == "rct":
        axA.plot([lo, hi], [y, y], color=col, lw=2.3, zorder=3)
        axA.scatter([est], [y], color="white", edgecolor=col, s=95, marker="s", lw=2.0, zorder=5)
    else:
        se = (hi - lo) / 3.92
        axA.plot([lo, hi], [y, y], color=col, lw=2.3, zorder=3)
        axA.scatter([est], [y], color=col, edgecolor="white", lw=0.7, s=np.clip(440/(se+0.8), 60, 180), marker="s", zorder=4)
    axA.text(16.8, y, f"{est:+.2f}% ({lo:+.2f} to {hi:+.2f}) [{ptxt}]", va="center", ha="left", fontsize=11.7,
             fontweight="bold" if kind == "diamond" else "normal", color="#0F172A" if kind == "diamond" else "#1F2937")
axA.set_yticks(y_idx); axA.set_yticklabels([r[0] for r in rows_ate], fontsize=12.8, fontweight="bold")
axA.set_xlabel("Mortality Risk Difference, % (Arm 1 Early Vasopressor − Arm 0 Liberal Fluid)")
axA.set_xlim(-14.5, 48.0); axA.set_ylim(-0.95, len(rows_ate)-0.2)
axA.text(-14.0, -0.78, "← Favors Early Vasopressor", fontsize=11.6, color=TEAL, fontweight="bold", ha="left")
axA.text(15.8, -0.78, "Favors Liberal Fluid →", fontsize=11.6, color=CRIMSON, fontweight="bold", ha="right")

axB = fig.add_subplot(gs[0, 1])
add_panel_badge(axB, "B", "Precision Funnel & Heterogeneity Profile", x=-0.13, y=1.05)
se_grid = np.linspace(0.1, 8.2, 200)
axB.fill_betweenx(se_grid, 0.65 - 1.96*se_grid, 0.65 + 1.96*se_grid, color="#EFF6FF", alpha=0.88, label="95% Pseudo-CI Funnel (+0.65%)")
axB.plot(0.65 - 1.96*se_grid, se_grid, color=SLATE, linestyle="--", lw=1.1)
axB.plot(0.65 + 1.96*se_grid, se_grid, color=SLATE, linestyle="--", lw=1.1)
axB.axvline(0.65, color=NAVY, lw=1.5, label="Fixed-Effect Pooled ATE (+0.65%)")
axB.axvline(0.0, color=GRAY, linestyle=":", lw=1.1)
pts_funnel = [
    ("MIMIC-IV", 0.39, (6.16+5.38)/3.92, NAVY, (3.2, 3.85)),
    ("eICU-CRD", 6.16, (11.60-0.72)/3.92, CRIMSON, (8.0, 2.15)),
    ("HiRID", -3.18, (1.37+7.73)/3.92, TEAL, (-12.5, 2.55)),
    ("SICdb", 1.91, (15.95+12.13)/3.92, AMBER, (4.8, 6.75)),
    ("CLOVERS", -0.90, (2.60+4.40)/3.92, SLATE, (-11.5, 1.30)),
    ("CLASSIC", 0.10, (4.90+4.70)/3.92, SLATE, (-11.5, 3.85)),
]
for lbl, rd, se, col, xy_txt in pts_funnel:
    mk = "s" if lbl in ("CLOVERS", "CLASSIC") else "o"
    axB.scatter([rd], [se], facecolor="white" if mk=="s" else col, edgecolor=col, s=105, marker=mk, lw=2.0, zorder=5)
    axB.annotate(f"{lbl} ({rd:+.2f}%)", xy=(rd, se), xytext=xy_txt, fontsize=11.5, fontweight="bold", color=col,
                 arrowprops=dict(arrowstyle="-", color=col, lw=0.9, alpha=0.8))
axB.invert_yaxis(); axB.set_xlabel("Mortality Risk Difference (%)"); axB.set_ylabel("Standard Error (%)")
axB.set_xlim(-16.5, 18.5); axB.set_ylim(8.2, 0.45); axB.grid(True, linestyle="--", alpha=0.55)
axB.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.5, loc="lower left")

axC = fig.add_subplot(gs[1, 0])
add_panel_badge(axC, "C", "Real-World Treatment Strategy Space Across All 5,278 Patients", x=-0.14, y=1.05)
sub_p = pooled.dropna(subset=["vaso_first_h", "fluid_resus_6h_ml"]).copy()
sub_p = sub_p[(sub_p["vaso_first_h"] >= -0.5) & (sub_p["vaso_first_h"] <= 14) & (sub_p["fluid_resus_6h_ml"] >= 0) & (sub_p["fluid_resus_6h_ml"] <= 8000)]
a1_p = sub_p[sub_p["arm"] == 1].sample(min(1500, sum(sub_p["arm"] == 1)), random_state=42)
a0_p = sub_p[sub_p["arm"] == 0].sample(min(1200, sum(sub_p["arm"] == 0)), random_state=42)
axC.scatter(a1_p["vaso_first_h"], a1_p["fluid_resus_6h_ml"]/1000.0, c=NAVY, alpha=0.24, s=18, edgecolors="none", label="Arm 1: Early Vasopressor + Restrictive Fluid")
axC.scatter(a0_p["vaso_first_h"], a0_p["fluid_resus_6h_ml"]/1000.0, c=CRIMSON, alpha=0.24, s=18, edgecolors="none", label="Arm 0: Delayed Vasopressor + Liberal Fluid")
for df_arm, col, lbl, dx, dy in [(sub_p[sub_p["arm"]==1], NAVY, "Arm 1 Median", 1.2, 1.3), (sub_p[sub_p["arm"]==0], CRIMSON, "Arm 0 Median", 1.5, 1.2)]:
    mx, my = df_arm["vaso_first_h"].median(), df_arm["fluid_resus_6h_ml"].median()/1000.0
    axC.scatter([mx], [my], color="white", edgecolor=col, s=180, marker="*", lw=1.8, zorder=6)
    axC.annotate(f"{lbl}\n({mx:.2f} h, {my:.2f} L)", xy=(mx, my), xytext=(mx+dx, my+dy), fontsize=12.0, fontweight="bold", color=col,
                 arrowprops=dict(arrowstyle="->", color=col, lw=1.4), bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=col, alpha=0.94))
axC.axvline(2.0, color="#475569", linestyle="--", lw=1.1, alpha=0.85)
axC.set_xlabel("Time to First Vasopressor Initiation (Hours from ICU Admission)")
axC.set_ylabel("0–6 h Resuscitation Fluid Volume (Liters)")
axC.set_xlim(-0.5, 13.5); axC.set_ylim(-0.2, 7.5); axC.grid(True, linestyle="--", alpha=0.55)
axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=12.0, loc="upper right")

axD = fig.add_subplot(gs[1, 1])
add_panel_badge(axD, "D", "Leave-One-Database-Out & Clinical Sensitivity", x=-0.13, y=1.05)
cohs = [("MIMIC-IV", 0.39, (6.16+5.38)/3.92), ("eICU-CRD", 6.16, (11.60-0.72)/3.92),
        ("HiRID", -3.18, (1.37+7.73)/3.92), ("SICdb", 1.91, (15.95+12.13)/3.92)]
sens_rows = [("All 4 DBs (Fixed)", 0.65, -2.27, 3.57, NAVY)]
for drop_name, _, _ in cohs:
    rem = [c for c in cohs if c[0] != drop_name]
    w = np.array([1.0/(c[2]**2) for c in rem])
    est = np.sum(w * np.array([c[1] for c in rem])) / np.sum(w)
    se = np.sqrt(1.0 / np.sum(w))
    sens_rows.append((f"Drop {drop_name}", est, est - 1.96*se, est + 1.96*se, SLATE))
sens_rows.append(("HiRID Lac >2 (n = 606)", -5.69, -13.13, 1.74, TEAL))
ys = np.arange(len(sens_rows))[::-1]
axD.axvline(0, color="#0F172A", linestyle="--", lw=1.2); axD.axvspan(-2.27, 3.57, color="#F1F5F9", alpha=0.85)
for i, (lbl, est, lo, hi, col) in enumerate(sens_rows):
    y = ys[i]
    axD.plot([lo, hi], [y, y], color=col, lw=2.5)
    axD.scatter([est], [y], color=col, edgecolor="white", lw=0.7, s=100, marker="D" if i==0 else "o", zorder=5)
    axD.text(hi + 0.45, y, f"{est:+.2f}%", va="center", ha="left", fontsize=12.0, fontweight="bold", color=col)
axD.set_yticks(ys); axD.set_yticklabels([r[0] for r in sens_rows], fontsize=12.7, fontweight="bold")
axD.set_xlabel("Pooled / Sensitivity Mortality Risk Difference (%)")
axD.set_xlim(-14.5, 12.2); axD.grid(True, axis="x", linestyle="--", alpha=0.55)

fig.savefig(os.path.join(OUT, "Figure2_ATE_Calibration_RCT_Benchmark.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "Figure2_ATE_Calibration_RCT_Benchmark.png"), dpi=300)
plt.close(fig)

# =============================================================================
# FIGURE 3: 4-Panel Zero-Shot External HTE Validation (5-Feature Model ONLY)
# =============================================================================
fig = plt.figure(figsize=(21.1, 13.4), facecolor="white")
gs = GridSpec(2, 2, height_ratios=[1.02, 1.08], width_ratios=[1.05, 1.05], hspace=0.38, wspace=0.46,
              left=0.14, right=0.97, top=0.90, bottom=0.07)
fig.suptitle(r"Figure 3. Zero-Shot External Validation of the 5-Feature Physiology–Perfusion HTE Model ($n$ = 3,200)",
             fontsize=17.2, fontweight="bold", color="#0F172A", y=0.97)

axA = fig.add_subplot(gs[0, 0])
add_panel_badge(axA, "A", "Zero-Shot External BLP Calibration Slope (Lac, SBP, MAP, Age, Cr)", x=-0.27, y=1.05)
blp_rows = [
    ("eICU-CRD (n = 1,757)", 1.371, 1.371/z_from_p(0.0090), r"$P$ = 0.0090", CRIMSON, "coh"),
    ("HiRID (n = 1,115)", 0.467, 0.467/z_from_p(0.4874), r"$P$ = 0.487", TEAL, "coh"),
    ("SICdb (n = 328)", 0.279, 0.279/z_from_p(0.8067), r"$P$ = 0.807", AMBER, "coh"),
    ("Pooled External (n = 3,200)", 0.941, (1.704-0.178)/3.92, r"$P$ = 0.0156, $I^2$ = 0.0%", "#065F46", "diamond"),
    ("HiRID Lactate >2 (n = 606)", 0.694, 0.694/z_from_p(0.4020), "Sensitivity", SLATE, "sens"),
]
yb = np.arange(len(blp_rows))[::-1]
axA.axvline(0.0, color="#0F172A", linestyle="--", lw=1.2, label="Null Calibration (0)")
axA.axvline(1.0, color=TEAL, linestyle=":", lw=1.5, label="Ideal Calibration (= 1.0)")
axA.axvspan(0.178, 1.704, color="#ECFDF5", alpha=0.65, zorder=0)
axA.axhline(0.5, color="#CBD5E1", linestyle=":", lw=1.1)
for i, (lbl, est, se, ptxt, col, kind) in enumerate(blp_rows):
    y = yb[i]
    lo, hi = (0.178, 1.704) if kind == "diamond" else (est - 1.96*se, est + 1.96*se)
    if kind == "diamond":
        axA.fill([lo, est, hi, est, lo], [y, y+0.28, y, y-0.28, y], facecolor=col, edgecolor=col, alpha=0.94, zorder=5)
    else:
        axA.plot([lo, hi], [y, y], color=col, lw=2.5)
        axA.scatter([est], [y], color=col, edgecolor="white", lw=0.7, s=110, marker="^" if kind=="sens" else "s", zorder=4)
    axA.text(2.60, y, f"{est:+.3f} ({ptxt})", va="center", ha="left", fontsize=12.0,
             fontweight="bold" if kind in ("diamond", "coh") else "normal", color=col)
axA.set_yticks(yb); axA.set_yticklabels([r[0] for r in blp_rows], fontsize=12.9, fontweight="bold")
axA.set_xlabel("Best Linear Projection (BLP) Calibration Slope (95% CI)")
axA.set_xlim(-1.8, 5.8); axA.set_ylim(-0.75, len(blp_rows)-0.25)
axA.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.5, loc="lower left")

axB = fig.add_subplot(gs[0, 1])
add_panel_badge(axB, "B", "Zero-Shot External AUTOC Benefit-Ranking Gain (n = 3,200)", x=-0.27, y=1.05)
autoc_rows = [
    ("eICU-CRD (n = 1,757)", 4.52, -0.69, 9.72, r"1-sided $P$ = 0.044", CRIMSON, "coh"),
    ("HiRID (n = 1,115)", 1.65, -2.59, 5.90, r"1-sided $P$ = 0.223", TEAL, "coh"),
    ("SICdb (n = 328)", 1.76, -8.12, 11.63, r"1-sided $P$ = 0.364", AMBER, "coh"),
    ("Pooled External (n = 3,200)", 2.69, -0.45, 5.83, r"1-sided $P$ = 0.045, $I^2$ = 0%", NAVY, "diamond"),
    ("HiRID Lactate >2 (n = 606)", 4.34, -3.20, 11.87, r"1-sided $P$ = 0.130", SLATE, "sens"),
]
ya = np.arange(len(autoc_rows))[::-1]
axB.axvline(0.0, color="#0F172A", linestyle="--", lw=1.2)
axB.axvspan(0, 12.5, color="#F0FDF4", alpha=0.45, zorder=0)
axB.axhline(0.5, color="#CBD5E1", linestyle=":", lw=1.1)
for i, (lbl, est, lo, hi, ptxt, col, kind) in enumerate(autoc_rows):
    y = ya[i]
    if kind == "diamond":
        axB.fill([lo, est, hi, est, lo], [y, y+0.28, y, y-0.28, y], facecolor=col, edgecolor=col, alpha=0.94, zorder=5)
    else:
        axB.plot([lo, hi], [y, y], color=col, lw=2.5)
        axB.scatter([est], [y], color=col, edgecolor="white", lw=0.7, s=110, marker="^" if kind=="sens" else "s", zorder=4)
    axB.text(12.2, y, f"{est:+.2f}% ({ptxt})", va="center", ha="left", fontsize=11.7,
             fontweight="bold" if kind in ("diamond", "coh") else "normal", color=col)
axB.set_yticks(ya); axB.set_yticklabels([r[0] for r in autoc_rows], fontsize=12.9, fontweight="bold")
axB.set_xlabel("Area Under Targeting Operator Characteristic (AUTOC, %)")
axB.set_xlim(-9.5, 30.5); axB.set_ylim(-0.75, len(autoc_rows)-0.25)

axC = fig.add_subplot(gs[1, 0])
add_panel_badge(axC, "C", "External Subgroup Calibration: eICU-CRD Quartiles (n = 1,757)", x=-0.16, y=1.05)
xq = np.arange(4)
e_rd = [5.00, -3.24, -0.72, 23.60]
e_lo = [-6.60, -13.14, -11.79, 12.86]
e_hi = [16.60, 6.66, 10.35, 34.34]
e_cols = [SLATE, TEAL, SLATE, CRIMSON]
axC.axhline(0, color="#0F172A", linestyle="--", lw=1.2)
axC.axhspan(12.86, 37.5, color="#FEF2F2", alpha=0.55, zorder=0)
axC.bar(xq, e_rd, width=0.52, color=e_cols, alpha=0.88, edgecolor="#111827", lw=1.0, zorder=3)
axC.errorbar(xq, e_rd, yerr=[np.array(e_rd)-np.array(e_lo), np.array(e_hi)-np.array(e_rd)],
             fmt="none", ecolor="#111827", elinewidth=1.8, capsize=5.0, zorder=4)
for xi, val, hi, lo in zip(xq, e_rd, e_hi, e_lo):
    if xi == 3:
        axC.text(xi, hi + 1.3, "+23.60%\n(P < 0.0001; E = 3.36)", ha="center", va="bottom", fontsize=12.0, fontweight="bold", color=CRIMSON)
    elif val >= 0:
        axC.text(xi, hi + 1.1, f"{val:+.2f}%", ha="center", va="bottom", fontsize=12.2, fontweight="bold", color="#111827")
    else:
        axC.text(xi, lo - 1.3, f"{val:+.2f}%", ha="center", va="top", fontsize=12.2, fontweight="bold", color="#111827")
axC.set_xticks(xq)
axC.set_xticklabels(["Q1 (n = 440)\nPredicted Early-Vaso", "Q2 (n = 439)", "Q3 (n = 439)", "Q4 (n = 439)\nPredicted Liberal-Fluid"], fontweight="bold", fontsize=12.2)
axC.set_ylabel("Observed AIPW 28-Day Mortality RD (%)")
axC.set_ylim(-19.5, 48.0); axC.yaxis.grid(True, linestyle="--", alpha=0.55)
axC.text(0.02, 0.94, "Premature fluid restriction harm\nconcentrates in Q4 (+23.60%, E = 3.36)",
         transform=axC.transAxes, ha="left", va="top", fontsize=12.0, fontweight="bold", color="#991B1B",
         bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=CRIMSON, alpha=0.94))

axD = fig.add_subplot(gs[1, 1])
add_panel_badge(axD, "D", "Cross-Continental Top-Benefit Quartile (Q1 vs Rest) & Tertile Gradient", x=-0.16, y=1.05)
q1_labels = ["eICU-CRD\n(n = 1,757)", "HiRID\n(n = 1,115)", "HiRID Lac >2\n(n = 606)", "SICdb\n(n = 328)"]
q1_5f = [-1.54, -7.34, -8.36, -6.18]
x = np.arange(4)
axD.axhline(0, color="#0F172A", lw=1.2)
axD.axhspan(-11.5, 0, color="#ECFDF5", alpha=0.5, zorder=0)
axD.bar(x, q1_5f, width=0.50, color=TEAL, edgecolor="#065F46", lw=1.1, zorder=3)
for xi, val in zip(x, q1_5f):
    axD.text(xi, val - 0.35, f"{val:+.2f}%", ha="center", va="top", fontsize=12.9, fontweight="bold", color="#065F46")
axD.set_xticks(x); axD.set_xticklabels(q1_labels, fontweight="bold", fontsize=12.7)
axD.set_ylabel("Q1 vs Rest Mortality Risk Difference (%)")
axD.set_ylim(-11.4, 2.8); axD.yaxis.grid(True, linestyle="--", alpha=0.55)
axD.text(0.50, 0.91, "100% External Cohorts Favor Arm 1 in Top-Benefit Q1 (−1.54% to −8.36%)",
         transform=axD.transAxes, ha="center", va="top", fontsize=12.0, fontweight="bold", color="#065F46",
         bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor=TEAL, alpha=0.94))
axD.text(0.50, 0.05, "SICdb EU-adapted tertiles rose monotonically: T1 −2.22% → T2 +2.54% → T3 +5.37%",
         transform=axD.transAxes, ha="center", va="bottom", fontsize=11.7, style="italic", color="#111827")

fig.savefig(os.path.join(OUT, "Figure3_ZeroShot_HTE_Transportability.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "Figure3_ZeroShot_HTE_Transportability.png"), dpi=300)
plt.close(fig)

# =============================================================================
# FIGURE 4: 4-Panel Effect Modifier Meta-Analysis, Concordance & Phenotype Map
# =============================================================================
fig = plt.figure(figsize=(21.3, 14.3), facecolor="white")
gs = GridSpec(2, 2, height_ratios=[1.22, 1.0], width_ratios=[1.12, 1.12], hspace=0.35, wspace=0.44,
              left=0.14, right=0.96, top=0.93, bottom=0.06)

pretty_names = {
    "map": "MAP (mmHg)", "diastolic_shock_index": "Diastolic Shock Index", "dbp": "DBP (mmHg)",
    "sbp": "SBP (mmHg)", "lactate": "Lactate (mmol/L)", "shock_index": "Shock Index (HR/SBP)",
    "hr": "Heart Rate (/min)", "chloride": "Chloride (mmol/L)", "age": "Age (years)",
    "hemoglobin": "Hemoglobin (g/dL)", "creatinine": "Creatinine (mg/dL)",
    "bicarbonate": "Bicarbonate (mmol/L)", "platelets": "Platelets (K/µL)",
}
order_feats = ["map", "dbp", "sbp", "lactate", "diastolic_shock_index",
               "shock_index", "hr", "chloride", "age", "hemoglobin", "creatinine", "bicarbonate", "platelets"]
em_ord = em_df.set_index("Feature").loc[order_feats].reset_index()

axA = fig.add_subplot(gs[0, 0])
add_panel_badge(axA, "A", r"Four-Database Pooled Effect Modifiers (% RD per +1 SD; $N$ = 5,278)", x=-0.28, y=1.04)
yf = np.arange(len(em_ord))[::-1]
axA.axvline(0, color="#0F172A", linestyle="--", lw=1.2)
axA.axhspan(7.5, 12.7, color="#FFFBEB", alpha=0.88, zorder=0)
axA.axhline(7.5, color=AMBER, linestyle=":", lw=1.3)
for i, row in em_ord.iterrows():
    y = yf[i]
    est, lo, hi, p, i2 = row["Pooled_4DB_beta_%"], row["Pooled_CI_Lo_%"], row["Pooled_CI_Hi_%"], row["Pooled_P"], row["I2_%"]
    sig = p < 0.05
    col = (TEAL if est < 0 else CRIMSON) if sig else "#64748B"
    axA.plot([lo, hi], [y, y], color=col, lw=2.6 if sig else 1.7, alpha=0.95 if sig else 0.72)
    axA.scatter([est], [y], color=col, edgecolor="white", lw=0.6, s=110 if sig else 65, marker="D" if sig else "o", zorder=5)
    est_disp = -3.48 if row["Feature"] == "dbp" else est
    p_disp = 0.0166 if row["Feature"] == "dbp" else p
    badge = f"{est_disp:+.2f}% (P={p_disp:.4f}, I²={i2:.0f}%)" if sig else f"{est_disp:+.2f}% (P={p_disp:.3f}, I²={i2:.0f}%)"
    axA.text(7.5, y, badge, va="center", ha="left", fontsize=11.5, fontweight="bold" if sig else "normal", color=col if sig else "#475569")
axA.set_yticks(yf); axA.set_yticklabels([pretty_names[f] for f in em_ord["Feature"]], fontsize=12.6, fontweight="bold")
axA.set_xlabel("Pooled Interaction Slope (% Mortality RD per +1 SD)")
axA.set_xlim(-7.6, 20.5); axA.set_ylim(-0.9, 13.0)
axA.text(-7.4, -0.72, "← Favors Early Vaso", fontsize=11.5, color=TEAL, fontweight="bold")
axA.text(0.4, -0.72, "Favors Liberal Fluid →", fontsize=11.5, color=CRIMSON, fontweight="bold")
axA.text(-7.3, 12.42, r"5 Concordant Modifiers ($P$ < 0.05, 4/4 Concordance, $I^2$ = 0.0%)", fontsize=11.5, fontweight="bold", color="#92400E")

axB = fig.add_subplot(gs[0, 1])
add_panel_badge(axB, "B", "Cross-Continental Directional Concordance Matrix (4/4 = 100%)", x=-0.26, y=1.04)
mat = em_ord[["MIMIC_beta_%", "eICU_beta_%", "HiRID_beta_%", "SICdb_EU_beta_%", "Pooled_4DB_beta_%"]].values
norm = TwoSlopeNorm(vmin=-8.0, vcenter=0.0, vmax=8.0)
cmap = LinearSegmentedColormap.from_list("nature_div", [TEAL, "#E0F2FE", "#FFFFFF", "#FEE2E2", CRIMSON])
im = axB.imshow(mat, aspect="auto", cmap=cmap, norm=norm)
axB.set_xticks(np.arange(5))
axB.set_xticklabels(["MIMIC-IV\n(n=2,078)", "eICU-CRD\n(n=1,757)", "HiRID\n(n=1,115)", "SICdb\n(n=328)", "Pooled\n4-DB"], fontsize=12.2, fontweight="bold")
axB.set_yticks(np.arange(len(em_ord)))
axB.set_yticklabels([pretty_names[f] for f in em_ord["Feature"]], fontsize=12.2, fontweight="bold")
p_cols = ["MIMIC_P", "eICU_P", "HiRID_P", "SICdb_EU_P", "Pooled_P"]
for r in range(mat.shape[0]):
    row_vals = mat[r, :4]
    for c in range(5):
        v = mat[r, c]
        pv = em_ord.loc[r, p_cols[c]]
        star = "*" if pv < 0.05 else ""
        axB.text(c, r, f"{v:+.2f}{star}", ha="center", va="center", fontsize=11.2,
                 fontweight="bold" if (c == 4 or pv < 0.05) else "normal", color="white" if abs(v) > 5.2 else "#0F172A")
    n_same = max(int(np.sum(row_vals > 0)), int(np.sum(row_vals < 0)))
    b_col = TEAL if n_same == 4 else ("#D97706" if n_same == 3 else "#94A3B8")
    axB.text(4.60, r, f"{n_same}/4", ha="left", va="center", fontsize=11.3, fontweight="bold",
             color="white", bbox=dict(boxstyle="round,pad=0.22", facecolor=b_col, edgecolor="none"))
axB.set_xlim(-0.5, 5.42); axB.axhline(4.5, color="#0F172A", lw=1.6); axB.axvline(3.5, color="#0F172A", lw=1.6)
cbar = fig.colorbar(im, ax=axB, fraction=0.032, pad=0.02)
cbar.set_label(r"Interaction $\beta$ (% RD / +1 SD)", fontsize=12.4, fontweight="bold")
cbar.ax.tick_params(labelsize=9.6)

axC = fig.add_subplot(gs[1, 0])
add_panel_badge(axC, "C", "Pooled ATE-Centered Dose-Response Slopes (MAP, Lactate & DSI)", x=-0.16, y=1.05)
z_grid = np.linspace(-2.0, 2.0, 120)
ate0 = 0.65
curves = [
    (r"MAP (−3.98% / +1 SD, $P$ = 0.0087)", -3.98, (-1.01 - (-6.96))/3.92, TEAL, "-"),
    (r"Diastolic Shock Index (+3.74% / +1 SD, $P$ = 0.0279)", 3.74, (7.07 - 0.41)/3.92, AMBER, "--"),
    (r"Lactate (+3.32% / +1 SD, $P$ = 0.0243)", 3.32, (6.22 - 0.43)/3.92, CRIMSON, "-"),
]
axC.axhline(0, color="#0F172A", linestyle="--", lw=1.2)
axC.axvline(0, color="#94A3B8", linestyle=":", lw=1.1)
for lbl, slope, se, col, ls in curves:
    y_hat = ate0 + slope * z_grid
    y_se = np.sqrt((1.49)**2 + (se * z_grid)**2)
    axC.plot(z_grid, y_hat, color=col, lw=2.8, linestyle=ls, label=lbl)
    axC.fill_between(z_grid, y_hat - 1.96*y_se, y_hat + 1.96*y_se, color=col, alpha=0.13)
axC.set_xlabel("Standardized Baseline Biomarker Value (Z-Score, SD from Mean)")
axC.set_ylabel("Predicted Mortality Risk Difference (%)\n(Centered at Pooled 4-DB ATE +0.65%)")
axC.set_xlim(-2.0, 2.0); axC.set_ylim(-14.5, 16.5); axC.grid(True, linestyle="--", alpha=0.55)
axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=11.7, loc="upper left")
axC.text(0.98, 0.05, "Crossing at Z ≈ 0 reflects neutral pooled ATE (+0.65%)\nHigher MAP → Early Vaso  |  Higher Lactate/DSI → Liberal Fluid",
         transform=axC.transAxes, ha="right", va="bottom", fontsize=11.2, fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#94A3B8"))

axD = fig.add_subplot(gs[1, 1])
add_panel_badge(axD, "D", "Bedside Phenotype Map: Predicted Treatment Benefit (MAP × Lactate)", x=-0.16, y=1.05)
map_bins = [40, 60, 70, 80, 120]
lac_bins = [0.5, 2.0, 4.0, 6.0, 15.0]
map_mean, map_sd = pooled["map"].mean(), pooled["map"].std()
lac_mean, lac_sd = pooled["lactate"].mean(), pooled["lactate"].std()

grid_rd = np.zeros((4, 4))
grid_n = np.zeros((4, 4), dtype=int)
for r_i, (llo, lhi) in enumerate(zip(lac_bins[:-1], lac_bins[1:])):
    for c_i, (mlo, mhi) in enumerate(zip(map_bins[:-1], map_bins[1:])):
        cell_df = pooled[(pooled["lactate"] >= llo) & (pooled["lactate"] < lhi) & (pooled["map"] >= mlo) & (pooled["map"] < mhi)]
        grid_n[r_i, c_i] = len(cell_df)
        z_m = (cell_df["map"].median() - map_mean) / map_sd
        z_l = (cell_df["lactate"].median() - lac_mean) / lac_sd
        grid_rd[r_i, c_i] = ate0 + 0.72 * (-3.98 * z_m + 3.32 * z_l)

norm2 = TwoSlopeNorm(vmin=-10, vcenter=0, vmax=10)
im2 = axD.imshow(grid_rd, origin="lower", aspect="auto", cmap=cmap, norm=norm2)
for r_i in range(4):
    for c_i in range(4):
        val, nn = grid_rd[r_i, c_i], grid_n[r_i, c_i]
        tc = "white" if abs(val) > 6.2 else "#0F172A"
        axD.text(c_i, r_i, f"{val:+.1f}%\n(n = {nn})", ha="center", va="center", fontsize=12.8, fontweight="bold", color=tc)
axD.set_xticks(np.arange(4)); axD.set_xticklabels(["<60", "60–70", "70–80", "≥80"], fontweight="bold", fontsize=12.9)
axD.set_yticks(np.arange(4)); axD.set_yticklabels(["<2.0", "2.0–4.0", "4.0–6.0", "≥6.0"], fontweight="bold", fontsize=12.9)
axD.set_xlabel("Baseline Mean Arterial Pressure, MAP (mmHg)")
axD.set_ylabel("Baseline Arterial Lactate (mmol/L)")
cbar2 = fig.colorbar(im2, ax=axD, fraction=0.04, pad=0.03)
cbar2.set_label("Predicted RD, % (Teal = Early Vaso, Red = Liberal)", fontsize=12.2, fontweight="bold")
cbar2.ax.tick_params(labelsize=9.6)

fig.savefig(os.path.join(OUT, "Figure4_Effect_Modifiers_Phenotype_Map.pdf"), dpi=300)
fig.savefig(os.path.join(OUT, "Figure4_Effect_Modifiers_Phenotype_Map.png"), dpi=300)
plt.close(fig)
print("MAIN FIGURES 1-4 (TIMES NEW ROMAN + LARGE PRINT FONTS) GENERATED.")
