# 02_fig6_depmap_crispr.py
# Publication-grade Figure 6 (170 mm BMC/Biology Direct full-page width = 6.693 in; 600 dpi TIFF/PNG + vector PDF/SVG).
# Typography: Times New Roman (matching Figures 1, 3, 4, 5), NPG palette, classic open axes, zero text collisions.
#
# Panels:
#   A: LONP1 CRISPR knockout essentiality (Chronos gene-effect score) across cervical cancer cell lines
#      (colored by histological subtype, compared against pan-cancer distribution and essentiality thresholds).
#   B: Essentiality contrast in cervical cancer cell lines: LONP1 & mitochondrial proteostasis module vs
#      LONP1's top 19p13.3 non-mitochondrial transcriptomic co-expression neighbors.
#   C: Disappearance of the 19p13.3 positional artifact in experimental CRISPR co-essentiality:
#      19p13.3 enrichment Odds Ratio (95% CI) in TCGA Raw -> Partial A -> Partial B -> DepMap CRISPR co-essentiality.
#   D: Orthogonal genome-wide separation: TCGA-CESC raw co-expression vs DepMap CRISPR functional co-essentiality,
#      separating 19p13.3 chromosomal passengers (high RNA rho, ~0 CRISPR rho) from true mitochondrial co-dependencies.
#   E: Pathway-level functional convergence of LONP1 in experimental CRISPR co-essentiality vs CN-adjusted TCGA Model B
#      (off-chr19 MSigDB pathways).
#   F: System-wide orthogonal CRISPR validation across positionally dominant TCGA-CESC genes:
#      experimental CRISPR co-essentiality support of raw same-arm co-expression partners vs Model-B deconfounded off-arm partners.

import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import wilcoxon, mannwhitneyu, spearmanr
from PIL import Image

here = os.path.dirname(os.path.abspath(__file__))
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
    "legend.fontsize": 6.6,
    "legend.frameon": False,
})

NPG = {
    "red": "#E64B35",
    "darkred": "#DC0000",
    "blue": "#4DBBD5",
    "green": "#00A087",
    "navy": "#3C5488",
    "salmon": "#F39B7F",
    "purple": "#8491B4",
    "teal": "#91D1C2",
    "brown": "#7E6148",
    "grey": "#9E9E9E",
}

# Load analysis outputs
cv_lines = pd.read_csv(os.path.join(res_dir, "cervical_cell_lines_LONP1.csv")).dropna(subset=["LONP1_Chronos"]).copy()
lin_ess = pd.read_csv(os.path.join(res_dir, "lineage_LONP1_essentiality.csv"))
comp_ess = pd.read_csv(os.path.join(res_dir, "cervix_essentiality_mito_vs_19p133.csv"))
or_df = pd.read_csv(os.path.join(res_dir, "LONP1_19p133_enrichment_TCGA_vs_CRISPR.csv"))
merged = pd.read_csv(os.path.join(res_dir, "LONP1_TCGA_coexpr_vs_DepMap_CRISPR_coessentiality.csv"))
pw_df = pd.read_csv(os.path.join(res_dir, "LONP1_pathway_AUC_CRISPR_vs_TCGA.csv"))
bench_df = pd.read_csv(os.path.join(res_dir, "positional_dominant_CRISPR_orthogonal_benchmark.csv"))

# Known cross-contaminated lines in historical CCLE Cervix annotation (flag cleanly if present)
CONTAM = {"SF767", "BGC823", "BGC-823", "GLC-82", "GLC82"}
cv_auth = cv_lines[~cv_lines["CellLineName"].astype(str).isin(CONTAM)].copy()
if len(cv_auth) >= 10:
    cv_plot = cv_auth.sort_values("LONP1_Chronos", ascending=True).reset_index(drop=True)
else:
    cv_plot = cv_lines.sort_values("LONP1_Chronos", ascending=True).reset_index(drop=True)

fig = plt.figure(figsize=(6.693, 8.35))

axA = fig.add_axes([0.145, 0.718, 0.335, 0.232])
axB = fig.add_axes([0.595, 0.718, 0.380, 0.232])

axC = fig.add_axes([0.195, 0.402, 0.285, 0.218])
axD = fig.add_axes([0.595, 0.402, 0.380, 0.222])

axE = fig.add_axes([0.235, 0.066, 0.255, 0.238])
axF = fig.add_axes([0.605, 0.066, 0.370, 0.238])

def add_panel_label(fig_obj, x, y, letter):
    fig_obj.text(x, y, letter, fontsize=12.5, fontweight="bold", fontfamily="Times New Roman", va="top", ha="left")

add_panel_label(fig, 0.012, 0.988, "A")
add_panel_label(fig, 0.510, 0.988, "B")
add_panel_label(fig, 0.012, 0.668, "C")
add_panel_label(fig, 0.510, 0.668, "D")
add_panel_label(fig, 0.012, 0.346, "E")
add_panel_label(fig, 0.510, 0.346, "F")

# ==============================================================================
# PANEL A: LONP1 CRISPR essentiality across Cervical Cancer cell lines
# ==============================================================================
axA.axvline(0.0, color="#777777", lw=0.65, ls=":", zorder=1)
axA.axvline(-0.5, color=NPG["salmon"], lw=0.75, ls="--", zorder=1)
axA.axvline(-1.0, color=NPG["darkred"], lw=0.75, ls="--", zorder=1)
axA.text(-1.0, -0.85, "−1.0", ha="center", va="bottom", fontsize=5.5, color=NPG["darkred"])
axA.text(-0.5, -0.85, "−0.5", ha="center", va="bottom", fontsize=5.5, color="#C05621")

ya = np.arange(len(cv_plot))
is_scc = cv_plot["OncotreeCode"].astype(str) == "CESC"
cols_a = [NPG["navy"] if s else NPG["red"] for s in is_scc]

for yi, (_, row_a) in enumerate(cv_plot.iterrows()):
    c_i = NPG["navy"] if str(row_a["OncotreeCode"]) == "CESC" else NPG["red"]
    axA.plot([0, row_a["LONP1_Chronos"]], [yi, yi], color=c_i, lw=1.0, alpha=0.65, zorder=2)
    axA.scatter([row_a["LONP1_Chronos"]], [yi], s=22, color=c_i, edgecolor="white", lw=0.35, zorder=4)

axA.set_yticks(ya)
axA.set_yticklabels(cv_plot["CellLineName"].astype(str).tolist(), fontsize=6.2)
axA.invert_yaxis()
xmin_a = min(-1.45, float(cv_plot["LONP1_Chronos"].min()) - 0.18)
axA.set_xlim(xmin_a, 0.22)
axA.set_xlabel("LONP1 CRISPR Chronos score")
axA.set_title(f"LONP1 essentiality in cervical lines (n={len(cv_plot)})", pad=22, x=0.42)

leg_a = [
    Line2D([0], [0], marker="o", color="none", markerfacecolor=NPG["navy"], markersize=4.5, label="Squamous (CESC)"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor=NPG["red"], markersize=4.5, label="Adeno / other"),
]
axA.legend(handles=leg_a, loc="lower left", bbox_to_anchor=(-0.22, 1.01), ncol=2, fontsize=6.0, columnspacing=0.8, handletextpad=0.25)

med_cv = cv_plot["LONP1_Chronos"].median()
dep_pct_cv = 100.0 * (cv_plot["LONP1_Chronos"] < -0.5).mean()
n_dep_cv = int((cv_plot["LONP1_Chronos"] < -0.5).sum())
axA.text(0.03, 0.04, f"Median = {med_cv:.2f}\nChronos <−0.5: {n_dep_cv}/{len(cv_plot)} ({dep_pct_cv:.0f}%)",
         transform=axA.transAxes, fontsize=5.8, va="bottom", ha="left",
         bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", lw=0.45))

# ==============================================================================
# PANEL B: Essentiality of Mitochondrial Proteostasis Peers vs 19p13.3 Neighbors
# ==============================================================================
# Pick top 7 mito proteostasis genes (including LONP1) and top 7 19p13.3 non-mito neighbors
mito_sub = comp_ess[comp_ess.category == "Mitochondrial proteostasis"].copy()
order_mito = ["LONP1", "HSPD1", "HSPE1", "HSPA9", "TIMM44", "PMPCB", "AFG3L2", "CLPP"]
mito_sub = mito_sub.set_index("gene").reindex([g for g in order_mito if g in set(mito_sub.gene)]).reset_index()

nb_sub = comp_ess[comp_ess.category == "19p13.3 non-mito neighbors"].copy()
order_nb = ["THOP1", "HDGFL2", "WDR18", "SGTA", "ZBTB7A", "DOT1L", "KHSRP"]
nb_sub = nb_sub.set_index("gene").reindex([g for g in order_nb if g in set(nb_sub.gene)]).reset_index()

comb_b = pd.concat([mito_sub, nb_sub], ignore_index=True)
yb = np.arange(len(comb_b))

axB.axvline(0.0, color="#777777", lw=0.65, ls=":", zorder=1)
axB.axvline(-0.5, color=NPG["salmon"], lw=0.7, ls="--", zorder=1)
axB.axvline(-1.0, color=NPG["darkred"], lw=0.7, ls="--", zorder=1)
sep_y = len(mito_sub) - 0.5
axB.axhline(sep_y, color="#94A3B8", lw=0.65, ls="-", zorder=1)

for yi, (_, rb) in enumerate(comb_b.iterrows()):
    is_lon = rb["gene"] == "LONP1"
    is_m = rb["category"] == "Mitochondrial proteostasis"
    col_b = NPG["darkred"] if is_lon else (NPG["navy"] if is_m else NPG["blue"])
    mk_b = "D" if is_lon else "o"
    axB.plot([rb["cervix_q25"], rb["cervix_q75"]], [yi, yi], color=col_b, lw=1.6, zorder=3)
    axB.scatter([rb["cervix_median_Chronos"]], [yi], marker=mk_b, s=26 if is_lon else 19,
                color=col_b, edgecolor="black" if is_lon else "white", lw=0.4, zorder=4)

axB.set_yticks(yb)
axB.set_yticklabels(comb_b["gene"].tolist(), fontsize=6.4)
for t_lbl, g_nm in zip(axB.get_yticklabels(), comb_b["gene"]):
    if g_nm == "LONP1":
        t_lbl.set_color(NPG["darkred"])
        t_lbl.set_fontweight("bold")
axB.invert_yaxis()
xmin_b = min(-2.1, float(comb_b["cervix_q25"].min()) - 0.15)
axB.set_xlim(xmin_b, 0.32)
axB.set_xlabel("Cervical cell-line Chronos (median, IQR)")
axB.set_title("Mito. proteostasis vs 19p13.3 neighbors", pad=8)

axB.text(xmin_b + 0.05, 0.4, "Mito. proteostasis", fontsize=6.0, fontweight="bold", color=NPG["navy"], va="top")
axB.text(xmin_b + 0.05, sep_y + 0.7, "19p13.3 non-mito.\nco-expr. neighbors", fontsize=5.9, fontweight="bold", color="#1E6B85", va="top")

# ==============================================================================
# PANEL C: 19p13.3 Positional Enrichment OR: TCGA RNA-seq vs DepMap CRISPR
# ==============================================================================
MOD_ORDER = [
    ("rho_raw", "TCGA Raw\nco-expression"),
    ("rho_partial_A", "TCGA Partial A\n(gene CN)"),
    ("rho_partial_B", "TCGA Partial B\n(CN+arm+purity)"),
    ("crispr_rho", "DepMap CRISPR\nco-essentiality"),
    ("crispr_rho_lineage_adj", "DepMap CRISPR\n(lineage-adj.)"),
]
axC.axvline(1.0, color="#666666", lw=0.7, ls="--", zorder=1)
cut_colors = {"Top 50": NPG["red"], "Top 164": NPG["navy"]}

for ci_idx, cut_nm in enumerate(["Top 50", "Top 164"]):
    sub_c = or_df[or_df.cutoff == cut_nm].set_index("modality").reindex([m for m, _ in MOD_ORDER]).reset_index()
    yc_pos = np.arange(len(MOD_ORDER)) + (ci_idx - 0.5) * 0.25
    for yi_c, (_, rc) in zip(yc_pos, sub_c.iterrows()):
        or_v = max(float(rc["OR_cond"]) if not np.isnan(rc["OR_cond"]) else 0.0, 0.18)
        lo_v = max(float(rc["CI_low"]), 0.10)
        hi_v = min(max(float(rc["CI_high"]), or_v * 1.05), 550.0)
        col_c = cut_colors[cut_nm]
        mk_c = "o" if rc["n_19p13_3_in_top"] > 0 else "v"
        axC.errorbar([or_v], [yi_c], xerr=[[or_v - lo_v], [hi_v - or_v]],
                     fmt=mk_c, ms=3.8, color=col_c, ecolor=col_c, elinewidth=0.9, capsize=2.0,
                     label=f"{cut_nm} partners" if yi_c == yc_pos[0] else None, zorder=3)
        txt_or = f"{rc['OR_cond']:.1f} ({int(rc['n_19p13_3_in_top'])})" if rc["n_19p13_3_in_top"] > 0 else f"0/{int(rc['top_k'])}"
        axC.text(hi_v * 1.22, yi_c, txt_or, va="center", fontsize=5.6, color=col_c)

axC.set_xscale("log")
axC.set_xlim(0.08, 6500.0)
axC.set_xticks([0.1, 1, 10, 100, 1000])
axC.set_yticks(np.arange(len(MOD_ORDER)))
axC.set_yticklabels([lab for _, lab in MOD_ORDER], fontsize=6.4)
axC.invert_yaxis()
axC.set_xlabel("19p13.3 enrichment OR (95% CI)")
axC.set_title("19p13.3 bias vanishes in CRISPR", pad=22, x=0.38)
axC.legend(loc="lower left", bbox_to_anchor=(-0.20, 1.01), ncol=2, fontsize=5.9, columnspacing=0.8, handletextpad=0.3)

# ==============================================================================
# PANEL D: Orthogonal Genome-wide Scatter: TCGA Raw Co-expression vs CRISPR Co-essentiality
# ==============================================================================
m_valid = merged.dropna(subset=["rho_raw", "crispr_rho"]).copy()
m_valid["on_19p13_3"] = m_valid["on_19p13_3"].fillna(False).astype(bool)

MITO_SET_D = {"CLPP", "TIMM13", "TIMM44", "MRPL4", "NDUFA11", "NDUFS7", "POLRMT", "MRPL54",
              "HSPD1", "HSPE1", "HSPA9", "GRPEL1", "AFG3L2", "PMPCB", "PMPCA", "TRAP1", "PHB", "PHB1", "PHB2",
              "TUFM", "LRPPRC", "MRPL12", "MRPS12", "YME1L1", "SPG7", "TIMM23", "NDUFAF4", "CLPX"}
is_19p_nonmito = m_valid["on_19p13_3"] & (~m_valid["gene"].isin(MITO_SET_D))
is_19p_mito = m_valid["on_19p13_3"] & (m_valid["gene"].isin(MITO_SET_D))
is_other = ~m_valid["on_19p13_3"]

axD.axhline(0.0, color="#888888", lw=0.6, ls="--", zorder=1)
axD.axvline(0.0, color="#888888", lw=0.6, ls="--", zorder=1)

axD.scatter(m_valid.loc[is_other, "rho_raw"], m_valid.loc[is_other, "crispr_rho"],
            s=1.8, color="#C8CFD8", alpha=0.30, lw=0, rasterized=True, zorder=1,
            label=f"Other genes (n={is_other.sum():,})")
axD.scatter(m_valid.loc[is_19p_nonmito, "rho_raw"], m_valid.loc[is_19p_nonmito, "crispr_rho"],
            s=14, facecolor=NPG["blue"], edgecolor="#1B4F72", alpha=0.88, lw=0.35, zorder=3,
            label=f"19p13.3 non-mito. (n={is_19p_nonmito.sum()})")
axD.scatter(m_valid.loc[is_19p_mito, "rho_raw"], m_valid.loc[is_19p_mito, "crispr_rho"],
            s=18, color=NPG["red"], edgecolor="black", lw=0.4, zorder=4,
            label="19p13.3 mito. genes")

# Highlight top CRISPR functional partners & right-edge 19p13.3 passengers cleanly outside the dense y~0 center cloud
CAND_D = [
    # Top genome-wide off-chr19 mitochondrial CRISPR co-essential partners
    ("MIPEP", (10, 4), NPG["navy"]),
    ("HSCB", (-32, 6), NPG["navy"]),
    ("MARS2", (14, -4), NPG["navy"]),
    ("PITRM1", (-40, -7), NPG["navy"]),
    ("MRPL12", (-4, 9), NPG["navy"]),
    ("LRPPRC", (-38, -2), NPG["navy"]),
    ("HSPD1", (-20, -10), NPG["navy"]),
    ("HSPE1", (-34, -9), NPG["navy"]),
    # 19p13.3 mitochondrial & ribosome-biogenesis genes with real CRISPR dependency
    ("CLPP", (6, 2), NPG["darkred"]),
    ("WDR18", (-12, 9), "#1B4F72"),
    # 19p13.3 top raw RNA-seq co-expression passengers collapsing to ~0 in CRISPR
    ("THOP1", (6, -9), "#1B4F72"),
    ("HDGFL2", (6, 3), "#1B4F72"),
    ("SGTA", (6, 8), "#1B4F72"),
]

for g_nm, (dx, dy), col_d in CAND_D:
    sub_g = m_valid[m_valid["gene"] == g_nm]
    if len(sub_g):
        gx, gy = float(sub_g["rho_raw"].iloc[0]), float(sub_g["crispr_rho"].iloc[0])
        if col_d == NPG["navy"]:
            axD.scatter([gx], [gy], s=19, color=NPG["navy"], edgecolor="white", lw=0.35, zorder=5)
        axD.annotate(g_nm, (gx, gy), xytext=(dx, dy), textcoords="offset points",
                     fontsize=5.8, fontweight="bold" if g_nm in ("MIPEP", "PITRM1", "HSPD1", "CLPP", "THOP1", "HDGFL2") else "normal",
                     color=col_d, arrowprops=dict(arrowstyle="-", lw=0.38, color=col_d, shrinkA=0, shrinkB=2))

axD.set_xlim(-0.48, 0.88)
axD.set_ylim(-0.32, 0.53)
axD.set_xlabel("TCGA-CESC raw co-expression with LONP1 (ρ)")
axD.set_ylabel("DepMap CRISPR co-essentiality (ρ)")
axD.set_title("Passengers vs functional co-dependencies", pad=8)
axD.legend(loc="lower left", fontsize=5.7, handletextpad=0.2, labelspacing=0.24,
           frameon=True, facecolor="white", framealpha=0.86, edgecolor="none")

# ==============================================================================
# PANEL E: Pathway-level Convergence (CRISPR Co-essentiality vs TCGA Model B, off-chr19)
# ==============================================================================
PW_SHOW = [
    ("GOBP_MITOCHONDRIAL_TRANSLATION", "Mito. translation (GO)"),
    ("GOBP_MITOCHONDRIAL_GENE_EXPRESSION", "Mito. gene expression (GO)"),
    ("GOBP_MITOCHONDRIAL_RESPIRATORY_CHAIN_COMPLEX_ASSEMBLY", "Resp. chain assembly (GO)"),
    ("REACTOME_MITOCHONDRIAL_PROTEIN_IMPORT", "Mito. protein import (R)"),
    ("GOBP_OXIDATIVE_PHOSPHORYLATION", "Oxidative phosphorylation (GO)"),
    ("REACTOME_RESPIRATORY_ELECTRON_TRANSPORT", "Electron transport (R)"),
    ("REACTOME_MITOCHONDRIAL_PROTEIN_DEGRADATION", "Mito. protein degradation (R)"),
    ("GOBP_CYTOPLASMIC_TRANSLATION", "Cytoplasmic translation (GO)"),
]
pw_sub = pw_df.set_index("gene_set").reindex([k for k, _ in PW_SHOW]).dropna().reset_index()
ye = np.arange(len(pw_sub))
lab_map_e = dict(PW_SHOW)

axE.axvline(0.5, color="#888888", lw=0.65, ls="--", zorder=1)
bh_e = 0.34
axE.barh(ye - bh_e / 2, pw_sub["AUC_crispr"], height=bh_e * 0.9, color=NPG["darkred"], alpha=0.88, label="DepMap CRISPR")
axE.barh(ye + bh_e / 2, pw_sub["AUC_tcga_B"], height=bh_e * 0.9, color=NPG["navy"], alpha=0.88, label="TCGA Model B")

axE.set_yticks(ye)
axE.set_yticklabels([lab_map_e.get(k, k) for k in pw_sub["gene_set"]], fontsize=6.5)
axE.invert_yaxis()
axE.set_xlim(0.35, 0.98)
axE.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
axE.set_xlabel("Off-chr19 pathway AUC")
axE.set_title("CRISPR vs deconfounded RNA-seq", pad=22, x=0.30)
axE.legend(loc="lower left", bbox_to_anchor=(-0.62, 1.01), ncol=2, fontsize=5.9, columnspacing=0.8, handletextpad=0.3)

# ==============================================================================
# PANEL F: Experimental CRISPR Essentiality Audit of 30 Published Cervical Targets + LONP1
# ==============================================================================
lit_ess = pd.read_csv(os.path.join(res_dir, "literature_30_plus_LONP1_cervix_CRISPR_audit.csv"))
lit_ess = lit_ess.sort_values("cervix_median_Chronos", ascending=True).reset_index(drop=True)

axF.axhspan(-2.75, -0.50, color=NPG["salmon"], alpha=0.12, lw=0, zorder=0)
axF.axhline(0.0, color="#777777", lw=0.65, ls=":", zorder=1)
axF.axhline(-0.5, color=NPG["red"], lw=0.75, ls="--", zorder=1)
axF.axhline(-1.0, color=NPG["darkred"], lw=0.65, ls="--", alpha=0.65, zorder=1)

xf_ranks = np.arange(1, len(lit_ess) + 1)
for xi_r, (_, rf) in zip(xf_ranks, lit_ess.iterrows()):
    gnm = rf["gene"]
    med_v = float(rf["cervix_median_Chronos"])
    tier = str(rf["essentiality_tier"])
    if gnm == "LONP1":
        axF.scatter([xi_r], [med_v], marker="*", s=70, color=NPG["darkred"], edgecolor="black", lw=0.55, zorder=6)
    elif "Core" in tier:
        axF.scatter([xi_r], [med_v], marker="o", s=24, color=NPG["navy"], edgecolor="white", lw=0.35, zorder=5)
    elif "Context" in tier:
        axF.scatter([xi_r], [med_v], marker="o", s=22, color=NPG["blue"], edgecolor="#1B4F72", lw=0.35, zorder=4)
    else:
        axF.scatter([xi_r], [med_v], marker="o", s=17, color="#94A3B8", edgecolor="white", lw=0.25, zorder=3)

LABELS_F = {
    "RRM2": (6, -3),
    "CDC45": (6, -2),
    "RPS27A": (6, -3),
    "LONP1": (-32, 5),
    "RFC5": (7, -6),
    "MCM3": (6, -3),
    "KIF14": (6, -9),
    "TFRC": (-24, 6),
    "IDO1": (-14, 9),
    "TMEM33": (-10, -13),
    "GSS": (-16, 10),
    "SMYD2": (-16, -14),
    "MPC1": (-16, 9),
}
for xi_r, (_, rf) in zip(xf_ranks, lit_ess.iterrows()):
    gnm = rf["gene"]
    if gnm in LABELS_F:
        dx, dy = LABELS_F[gnm]
        med_v = float(rf["cervix_median_Chronos"])
        col_f = NPG["darkred"] if gnm == "LONP1" else (NPG["navy"] if med_v < -0.5 else "#334155")
        fw_f = "bold" if gnm in ("LONP1", "RRM2", "SMYD2", "TMEM33") else "normal"
        axF.annotate(gnm, (xi_r, med_v), xytext=(dx, dy), textcoords="offset points",
                     fontsize=5.7, fontweight=fw_f, color=col_f,
                     arrowprops=dict(arrowstyle="-", lw=0.35, color=col_f, shrinkA=0, shrinkB=2))

lit_only = lit_ess[lit_ess["gene"] != "LONP1"]
n_non = int((lit_only["cervix_n_dep_gt05"] == 0).sum())
n_core = int((lit_only["cervix_median_Chronos"] < -0.5).sum())
n_ctx = len(lit_only) - n_non - n_core

axF.text(0.35, 0.05,
         f"30 published cervical targets:\n"
         f"• {n_non}/30 ({100*n_non/30:.0f}%) non-essential (0/18 lines)\n"
         f"• {n_ctx}/30 ({100*n_ctx/30:.0f}%) context-dependent\n"
         f"• {n_core}/30 ({100*n_core/30:.0f}%) core essential (+ LONP1)",
         transform=axF.transAxes, ha="left", va="bottom", fontsize=5.5,
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CBD5E1", lw=0.45))

axF.set_xlim(0, 32.5)
axF.set_ylim(-2.68, 0.52)
axF.set_xticks([1, 5, 10, 15, 20, 25, 31])
axF.set_xlabel("Genes ranked by cervical CRISPR essentiality")
axF.set_ylabel("Cervical median Chronos score")
axF.set_title("CRISPR audit of 30 published targets + LONP1", pad=8)

# Export PDF, SVG, 600-dpi PNG, 600-dpi LZW TIFF, and JPG
base_out = os.path.join(fig_dir, "Figure6_depmap_crispr_validation")
fig.savefig(base_out + ".pdf")
fig.savefig(base_out + ".svg")
fig.savefig(base_out + ".png", dpi=600)
plt.close(fig)

im = Image.open(base_out + ".png").convert("RGB")
im.save(base_out + ".tif", compression="tiff_lzw", dpi=(600, 600))
im.save(base_out + ".jpg", quality=95, dpi=(600, 600))
print("Saved Figure 6 in PDF, SVG, PNG (600 dpi), TIF (600 dpi LZW), and JPG:", base_out)
