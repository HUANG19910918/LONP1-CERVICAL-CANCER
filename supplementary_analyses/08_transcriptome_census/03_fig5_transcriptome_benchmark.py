# 03_fig5_transcriptome_benchmark.py
# Publication-grade Figure 5 (170 mm full-page BMC/Biology Direct width = 6.69 in; 600 dpi TIFF/PNG + vector PDF/SVG).
# Typography: Times New Roman (matching Figures 1, 3, 4), NPG color palette, classic open axes, zero label overlap.

import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, beta as beta_dist, fisher_exact, mannwhitneyu
from PIL import Image

here = os.path.dirname(os.path.abspath(__file__))
sa_dir = os.path.dirname(here)
ctrl_dir = os.path.join(sa_dir, "06_control_genes")
res_dir = os.path.join(here, "results")
fig_dir = os.path.join(here, "figures")
os.makedirs(fig_dir, exist_ok=True)

plt.rcParams.update({
    "font.family": "Times New Roman",
    "mathtext.fontset": "stix",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.5,
    "axes.titlesize": 8.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.0,
    "axes.labelweight": "bold",
    "axes.linewidth": 0.75,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "legend.fontsize": 6.8,
    "legend.frameon": False,
})

NPG = {
    "red": "#E64B35", "darkred": "#DC0000", "blue": "#4DBBD5", "green": "#00A087",
    "navy": "#3C5488", "salmon": "#F39B7F", "purple": "#8491B4", "teal": "#91D1C2",
    "brown": "#7E6148", "grey": "#9E9E9E", "lightgrey": "#D9DDE2",
}

ctrl_T = pd.read_csv(os.path.join(ctrl_dir, "control_genes_seed_table.csv"))
census = pd.read_csv(os.path.join(res_dir, "transcriptome_17262_gene_census.csv"), low_memory=False)
arms = pd.read_csv(os.path.join(res_dir, "chromosome_arm_summary.csv"))

exp_df = census[census.is_expressed_q25].copy()
lit_df = census[census.group == "literature"].copy()
lon_row = census[census.entrez == 9361].iloc[0]
bg_exp = exp_df[exp_df.group == "transcriptome"].copy()
dos_exp = exp_df[exp_df.is_dosage_sensitive].copy()

fig = plt.figure(figsize=(6.693, 8.35))
axA = fig.add_axes([0.235, 0.715, 0.255, 0.220])
axB = fig.add_axes([0.585, 0.715, 0.390, 0.232])
axC = fig.add_axes([0.138, 0.398, 0.342, 0.212])
axD = fig.add_axes([0.665, 0.398, 0.310, 0.222])
axE = fig.add_axes([0.095, 0.064, 0.505, 0.245])
axF = fig.add_axes([0.695, 0.064, 0.280, 0.245])

def add_panel_label(fig_obj, x, y, letter):
    fig_obj.text(x, y, letter, fontsize=12.5, fontweight="bold", fontfamily="Times New Roman", va="top", ha="left")

for (x, y, lab) in [(0.012, 0.988, "A"), (0.515, 0.988, "B"), (0.012, 0.668, "C"),
                    (0.515, 0.668, "D"), (0.012, 0.348, "E"), (0.625, 0.348, "F")]:
    add_panel_label(fig, x, y, lab)

# Panel A
lon_c = ctrl_T[ctrl_T.entrez == 9361].iloc[0]
t19 = ctrl_T[ctrl_T.seed_class == "19p13.3"]
g_match19 = t19[(~t19.is_mito) & (np.abs(t19.mean_log2_expr - lon_c.mean_log2_expr) <= 1.0) & (np.abs(t19.cn_expr_rho - lon_c.cn_expr_rho) <= 0.10)]
g_mito = ctrl_T[ctrl_T.seed_class == "mito_other_chr"]
g_rand = ctrl_T[ctrl_T.seed_class == "random_expr_matched_non_mito"]

PATHWAYS_A = [
    ("REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY", "GCN2 stress / translation (R)"),
    ("REACTOME_MITOCHONDRIAL_PROTEIN_IMPORT", "Mito. protein import (R)"),
    ("REACTOME_RESPIRATORY_ELECTRON_TRANSPORT", "Electron transport (R)"),
    ("REACTOME_TRANSLATION", "Translation (R)"),
    ("GOBP_MITOCHONDRIAL_TRANSLATION", "Mito. translation (GO)"),
    ("GOBP_OXIDATIVE_PHOSPHORYLATION", "Oxidative phosphorylation (GO)"),
    ("GOBP_MITOCHONDRIAL_RESPIRATORY_CHAIN_COMPLEX_ASSEMBLY", "Resp. chain assembly (GO)"),
    ("REACTOME_MITOCHONDRIAL_PROTEIN_DEGRADATION", "Mito. protein degradation (R)"),
]
axA.axvline(0.5, color="#888888", lw=0.65, ls="--", zorder=1)
for idx, (pw_key, pw_lab) in enumerate(PATHWAYS_A):
    col_nm = f"AUC_{pw_key}|B|exclChr19"
    rq25, rmed, rq75 = g_rand[col_nm].quantile([0.25, 0.50, 0.75])
    axA.plot([rq25, rq75], [idx + 0.18, idx + 0.18], color=NPG["grey"], lw=1.3, alpha=0.8, zorder=2)
    axA.scatter([rmed], [idx + 0.18], s=13, color=NPG["grey"], zorder=3)
    nq25, nmed, nq75 = g_match19[col_nm].quantile([0.25, 0.50, 0.75])
    axA.plot([nq25, nq75], [idx + 0.06, idx + 0.06], color=NPG["blue"], lw=1.5, zorder=3)
    axA.scatter([nmed], [idx + 0.06], s=16, color=NPG["blue"], edgecolor="white", lw=0.3, zorder=4)
    mq25, mmed, mq75 = g_mito[col_nm].quantile([0.25, 0.50, 0.75])
    axA.plot([mq25, mq75], [idx - 0.10, idx - 0.10], color=NPG["navy"], lw=1.6, zorder=4)
    axA.scatter([mmed], [idx - 0.10], s=18, color=NPG["navy"], edgecolor="white", lw=0.3, zorder=5)
    axA.scatter([lon_c[col_nm]], [idx - 0.10], marker="D", s=26, color=NPG["darkred"], edgecolor="black", lw=0.45, zorder=6)

axA.set_yticks(np.arange(len(PATHWAYS_A)))
axA.set_yticklabels([lab for _, lab in PATHWAYS_A], fontsize=6.7)
axA.invert_yaxis(); axA.set_xlim(0.32, 0.98); axA.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
axA.set_xlabel("Enrichment AUC (Model B, chr19 excluded)")
axA.set_title("Control-gene specificity of LONP1", pad=25, loc="center", x=0.22)
leg_A = [
    Line2D([0], [0], marker="D", color="none", markerfacecolor=NPG["darkred"], markeredgecolor="black", markeredgewidth=0.45, markersize=4.6, label="LONP1 (19p13.3)"),
    Line2D([0], [0], marker="o", color=NPG["navy"], lw=1.4, markersize=3.8, label="Off-chr19 mito. (n=29)"),
    Line2D([0], [0], marker="o", color=NPG["blue"], lw=1.4, markersize=3.8, label="19p13.3 non-mito. (n=26)"),
    Line2D([0], [0], marker="o", color=NPG["grey"], lw=1.2, markersize=3.5, label="Random non-mito. (n=300)"),
]
axA.legend(handles=leg_A, loc="lower left", bbox_to_anchor=(-0.74, 1.01), ncol=2, fontsize=6.0, columnspacing=0.8, handletextpad=0.35)

# Panel B
v_arms = arms[arms.n_genes_expressed >= 30].copy()
x_arm = v_arms.pct_dosage_sensitive_expressed.values
y_arm = v_arms.pct_pos_dominant_expr_raw.values
sz_arm = 12 + (v_arms.n_genes_expressed.values / 750.0) * 55.0
coef = np.polyfit(x_arm, y_arm, 1); xg = np.linspace(0, 78, 100); yg = np.polyval(coef, xg)
n_a = len(x_arm)
se_fit = np.sqrt(np.sum((y_arm - np.polyval(coef, x_arm)) ** 2) / (n_a - 2)) * np.sqrt(1.0 / n_a + (xg - x_arm.mean()) ** 2 / np.sum((x_arm - x_arm.mean()) ** 2))
axB.fill_between(xg, yg - 1.96 * se_fit, yg + 1.96 * se_fit, color=NPG["salmon"], alpha=0.20, lw=0, zorder=1)
axB.plot(xg, yg, color=NPG["red"], lw=1.1, ls="-", zorder=2)
is_19p = v_arms.arm == "19p"
axB.scatter(x_arm[~is_19p], y_arm[~is_19p], s=sz_arm[~is_19p], color=NPG["navy"], alpha=0.72, edgecolor="white", lw=0.45, zorder=3)
axB.scatter(x_arm[is_19p], y_arm[is_19p], s=sz_arm[is_19p] * 1.25, color=NPG["darkred"], edgecolor="black", lw=0.7, zorder=5)
ARM_OFFSETS = {"19p": (-54, -3), "19q": (7, 5), "3p": (-16, 5), "3q": (6, 4), "1q": (-20, 9), "8q": (7, -3),
               "17p": (-22, 7), "5q": (6, 3), "11q": (-18, -11), "20q": (8, -10), "15q": (5, -4), "Xp": (6, 3)}
for _, r_a in v_arms.iterrows():
    anm = r_a["arm"]
    if anm in ARM_OFFSETS:
        dx, dy = ARM_OFFSETS[anm]
        lbl = "19p (LONP1)" if anm == "19p" else anm
        col = NPG["darkred"] if anm == "19p" else "#222222"
        axB.annotate(lbl, (r_a.pct_dosage_sensitive_expressed, r_a.pct_pos_dominant_expr_raw),
                     xytext=(dx, dy), textcoords="offset points", fontsize=6.5, fontweight="bold" if anm == "19p" else "normal", color=col,
                     arrowprops=dict(arrowstyle="-", lw=0.4, color=col, shrinkA=0, shrinkB=2) if abs(dx) > 12 else None)
r_sp = spearmanr(x_arm, y_arm)
axB.text(0.04, 0.94, f"41 chromosome arms (14,862 genes)\nSpearman ρ = {r_sp.statistic:.2f}, P = 1.1×10⁻⁴", transform=axB.transAxes, va="top", ha="left", fontsize=6.8)
axB.set_xlim(-2, 78); axB.set_ylim(0, 68); axB.set_xlabel("Dosage-sensitive genes on arm (%)"); axB.set_ylabel("Positionally dominant genes (%)"); axB.set_title("Chromosome-arm positional hijacking", pad=8)

# Panel C
strata = [("All expressed\n(n=14,862)", exp_df), ("Dosage-sensitive\n(n=4,030)", dos_exp), ("Literature biomarkers\n(n=30)", lit_df)]
bar_h = 0.24
for si, (slab, sdf) in enumerate(strata):
    p_raw = 100.0 * (sdf.top50_same_arm_raw >= 0.50).mean()
    p_A = 100.0 * (sdf.top50_same_arm_A >= 0.50).mean()
    p_B = 100.0 * (sdf.top50_same_arm_B >= 0.50).mean()
    p_enr_raw = 100.0 * (sdf.positional != "none").mean()
    axC.barh(si - bar_h, p_enr_raw, height=bar_h * 0.88, color=NPG["salmon"], alpha=0.38, edgecolor="none", label="Raw enriched (P<10⁻³)" if si == 0 else None)
    axC.barh(si - bar_h, p_raw, height=bar_h * 0.88, color=NPG["red"], edgecolor="none", label="Raw dominant (≥50%)" if si == 0 else None)
    axC.barh(si, p_A, height=bar_h * 0.88, color=NPG["blue"], edgecolor="none", label="Partial A (gene CN)" if si == 0 else None)
    axC.barh(si + bar_h, p_B, height=bar_h * 0.88, color=NPG["navy"], edgecolor="none", label="Partial B (CN+arm+purity)" if si == 0 else None)
    axC.text(p_enr_raw + 1.5, si - bar_h, f"{p_raw:.1f}% ({p_enr_raw:.0f}% any)", va="center", fontsize=6.1, color="#222222")
    axC.text(p_A + 1.5, si, f"{p_A:.1f}%", va="center", fontsize=6.1, color=NPG["navy"])
    axC.text(p_B + 1.5, si + bar_h, f"{p_B:.1f}%", va="center", fontsize=6.1, color=NPG["navy"], fontweight="bold")
axC.set_yticks(np.arange(len(strata))); axC.set_yticklabels([s for s, _ in strata], fontsize=6.8); axC.invert_yaxis()
axC.set_xlim(0, 128); axC.set_xticks([0, 25, 50, 75, 100]); axC.set_xlabel("Genes with top-50 same-arm dominance (%)")
axC.set_title("Deconfounding removes positional bias", pad=25, x=0.38)
axC.legend(loc="lower left", bbox_to_anchor=(-0.28, 1.01), ncol=2, fontsize=5.9, columnspacing=0.7, handletextpad=0.3)
axC.text(0.99, 0.01, "42.7% of raw dominant genes yield 0 ORA sets\n(median 2 → 11 significant sets after Model B)", transform=axC.transAxes, ha="right", va="bottom", fontsize=5.5, color="#333333", style="italic", bbox=dict(boxstyle="round,pad=0.22", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.45))

# Panel D
ATTRACTOR_LABELS = {
    "REACTOME_TRANSLATION": "Translation (R) [LONP1 T*]", "GOBP_CILIUM_ORGANIZATION": "Cilium organization (GO)",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT (Hallmark)", "HALLMARK_MITOTIC_SPINDLE": "Mitotic spindle (Hallmark)",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE": "IFN-γ response (Hallmark)", "GOBP_SKIN_DEVELOPMENT": "Epidermal development (GO)",
    "REACTOME_FORMATION_OF_THE_CORNIFIED_ENVELOPE": "Cornified envelope (R)", "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT": "Electron transport (R)",
    "HALLMARK_E2F_TARGETS": "E2F cell-cycle targets (H)", "GOBP_AXONEME_ASSEMBLY": "Axoneme assembly (GO)",
}
vc_tstar = exp_df[exp_df.program_present].Tstar.value_counts().head(10)
pcts_d = 100.0 * vc_tstar.values / len(exp_df)
axD.barh(np.arange(len(vc_tstar)), pcts_d, height=0.68, color=[NPG["darkred"] if k == "REACTOME_TRANSLATION" else NPG["navy"] for k in vc_tstar.index], alpha=0.88)
for yi, (cnt, pct_v, k_nm) in enumerate(zip(vc_tstar.values, pcts_d, vc_tstar.index)):
    axD.text(pct_v + 0.4, yi, f"{pct_v:.1f}% ({cnt:,})", va="center", fontsize=6.2, fontweight="bold" if k_nm == "REACTOME_TRANSLATION" else "normal", color=NPG["darkred"] if k_nm == "REACTOME_TRANSLATION" else "#222222")
axD.set_yticks(np.arange(len(vc_tstar))); axD.set_yticklabels([ATTRACTOR_LABELS.get(k, k) for k in vc_tstar.index], fontsize=6.5)
for tick_lbl, k_nm in zip(axD.get_yticklabels(), vc_tstar.index):
    if k_nm == "REACTOME_TRANSLATION": tick_lbl.set_color(NPG["darkred"]); tick_lbl.set_fontweight("bold")
axD.invert_yaxis(); axD.set_xlim(0, 31.5); axD.set_xlabel("Share of expressed transcriptome (%)"); axD.set_title("Top 10 attractors absorb 66.0% of genes", pad=8)

# Panel E
axE.axvspan(50, 104, color=NPG["salmon"], alpha=0.14, lw=0, zorder=0)
axE.axhspan(90, 103, xmin=0, xmax=50/104, color=NPG["teal"], alpha=0.22, lw=0, zorder=0)
axE.axvline(50, color=NPG["red"], lw=0.75, ls="--", alpha=0.75, zorder=2)
axE.axhline(90, color=NPG["green"], lw=0.75, ls="--", alpha=0.75, zorder=2)
bg_valid = bg_exp.dropna(subset=["specificity_pct_all"])
axE.scatter(100.0 * bg_valid.top50_same_arm_raw, bg_valid.specificity_pct_all, s=2.2, color="#C5CCD6", alpha=0.28, lw=0, rasterized=True, zorder=1, label=f"Expressed transcriptome (n={len(bg_valid):,})")
lit_spec = lit_df[lit_df.specificity_class_all == "seed-specific"]; lit_shar = lit_df[lit_df.specificity_class_all != "seed-specific"]
axE.scatter(100.0 * lit_shar.top50_same_arm_raw, lit_shar.specificity_pct_all, s=26, color=NPG["navy"], edgecolor="white", lw=0.45, zorder=4, label=f"Literature: shared module (n={len(lit_shar)}/30)")
axE.scatter(100.0 * lit_spec.top50_same_arm_raw, lit_spec.specificity_pct_all, s=32, marker="^", color=NPG["green"], edgecolor="black", lw=0.45, zorder=5, label=f"Literature: gene-specific (n={len(lit_spec)}/30)")
axE.scatter([100.0 * lon_row.top50_same_arm_raw], [lon_row.specificity_pct_all], s=72, marker="*", color=NPG["darkred"], edgecolor="black", lw=0.55, zorder=6, label="LONP1 (96% same-arm, 48.5th pct)")
GENE_LABELS_E = {"LONP1": (-36, 9), "TMEM33": (-36, 10), "SMYD2": (-33, -11), "TPM3": (-28, 6), "TFRC": (6, 4), "P4HA2": (-30, -8),
                 "GSS": (-22, 6), "RFC5": (6, -3), "MCM3": (6, -6), "NUSAP1": (-32, -5), "KIF14": (-28, -7), "RRM2": (18, 0),
                 "IDO1": (27, -1), "SLC30A1": (26, -7), "GJA1": (24, -14), "CDC45": (5, -4), "MPC1": (5, 3)}
for _, gr in pd.concat([lit_df, census[census.entrez == 9361]]).iterrows():
    gnm = gr["gene"]
    if gnm in GENE_LABELS_E:
        dx, dy = GENE_LABELS_E[gnm]
        col = NPG["darkred"] if gnm == "LONP1" else (NPG["green"] if gr["specificity_class_all"] == "seed-specific" else "#1E293B")
        axE.annotate(gnm, (100.0 * gr["top50_same_arm_raw"], gr["specificity_pct_all"]), xytext=(dx, dy), textcoords="offset points",
                     fontsize=6.1, fontweight="bold" if gnm in ("LONP1", "RRM2", "IDO1", "TMEM33", "SMYD2") else "normal", color=col,
                     arrowprops=dict(arrowstyle="-", lw=0.38, color=col, shrinkA=0, shrinkB=2.2))
axE.text(99, 2.5, "Positional dominance\ntrap (≥50% same-arm)", ha="right", va="bottom", fontsize=5.9, color=NPG["darkred"], style="italic")
axE.text(47.5, 96.5, "Gene-specific\nzone", ha="right", va="center", fontsize=5.8, color="#006B5A", fontweight="bold")
axE.set_xlim(-3, 104); axE.set_ylim(-3, 104); axE.set_xlabel("Raw top-50 partners on same chromosome arm (%)"); axE.set_ylabel("Module specificity percentile (vs all off-arm peers)")
axE.set_title("Audit of 30 published cervical cancer targets + LONP1", pad=8)
axE.legend(loc="lower left", bbox_to_anchor=(0.01, 0.02), fontsize=5.9, handletextpad=0.25, labelspacing=0.28, frameon=True, facecolor="white", framealpha=0.82, edgecolor="none")

# Panel F
def binom_ci(k, n, alpha=0.05):
    lo = 0.0 if k == 0 else beta_dist.ppf(alpha / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta_dist.ppf(1 - alpha / 2, k + 1, n - k)
    return 100.0 * (k / n), 100.0 * lo, 100.0 * hi
groups_F = [
    ("Literature\nbiomarkers\n(n=30)", int((lit_df.specificity_class_all == "seed-specific").sum()), len(lit_df), NPG["green"]),
    ("Transcriptome\nbackground\n(n=14,831)", int((bg_exp.specificity_class_all == "seed-specific").sum()), len(bg_exp), NPG["navy"]),
    ("Dosage-\nsensitive\n(n=4,030)", int((dos_exp.specificity_class_all == "seed-specific").sum()), len(dos_exp), NPG["purple"]),
]
for xi, (glab, k_v, n_v, c_v) in enumerate(groups_F):
    rate, lo, hi = binom_ci(k_v, n_v)
    axF.bar(xi, rate, width=0.52, color=c_v, alpha=0.86, edgecolor="black", lw=0.5, zorder=3)
    axF.errorbar([xi], [rate], yerr=[[rate - lo], [hi - rate]], fmt="none", ecolor="black", elinewidth=0.85, capsize=3, zorder=4)
    axF.text(xi, hi + 1.1, f"{rate:.1f}%\n({k_v}/{n_v})" if n_v < 100 else f"{rate:.1f}%\n({k_v:,})", ha="center", va="bottom", fontsize=6.2, fontweight="bold" if xi == 0 else "normal")
axF.axhline(10.0, color="#666666", lw=0.65, ls="--", zorder=2)
axF.text(1.42, 8.7, "~10% null", ha="center", va="top", fontsize=5.4, color="#555555", style="italic")
axF.plot([0, 0, 1, 1], [36.9, 38.2, 38.2, 36.9], color="black", lw=0.65)
axF.text(0.5, 39.0, "Fisher OR = 1.12, P = 0.78 (n.s.)", ha="center", va="bottom", fontsize=6.2)
axF.set_xticks(np.arange(len(groups_F))); axF.set_xticklabels([g[0] for g in groups_F], fontsize=6.6)
axF.set_ylim(0, 44); axF.set_ylabel("Gene-specific co-expression (%)"); axF.set_title("Specificity vs genome background", pad=8)

base_out = os.path.join(fig_dir, "Figure5_transcriptome_benchmark")
fig.savefig(base_out + ".pdf"); fig.savefig(base_out + ".svg"); fig.savefig(base_out + ".png", dpi=600); plt.close(fig)
im = Image.open(base_out + ".png").convert("RGB")
im.save(base_out + ".tif", compression="tiff_lzw", dpi=(600, 600)); im.save(base_out + ".jpg", quality=95, dpi=(600, 600))
print("Saved Figure 5:", base_out)
