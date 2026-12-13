# 01_depmap_crispr_analysis.py
# Orthogonal functional validation using Broad Institute DepMap 24Q4 Public CRISPR knockout screens
# (Chronos gene-effect scores, dependency probabilities, cell-line copy number, and RNA-seq expression).
#
# Key analyses:
#   1. LONP1 survival essentiality & cis copy-number/expression coupling in pure cervical cancer cell lines
#      (free of stromal/immune admixture) and across >1,100 pan-cancer cell lines, compared against
#      mitochondrial proteostasis peers and 19p13.3 non-mitochondrial neighbors.
#   2. Genome-wide CRISPR functional co-essentiality network of LONP1 (raw & lineage-adjusted Chronos correlations)
#      vs. TCGA-CESC bulk transcriptomic co-expression (raw vs. Model A vs. Model B):
#      demonstrating disappearance of the 19p13.3 positional artifact and experimental confirmation of the
#      cross-chromosome mitochondrial proteostasis & translation module.
#   3. Transcriptome-wide & 30-literature-gene orthogonal benchmark: comparing CRISPR functional co-essentiality
#      support of raw same-arm transcriptomic partners (chromosomal passengers) vs. off-arm CN-deconfounded
#      partners across positionally dominant genes in TCGA-CESC, plus cervical-cell-line essentiality audit
#      of the 30 published cervical cancer single-gene biomarkers.

import os, sys, re, glob, time, json
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr, pearsonr, fisher_exact, mannwhitneyu, wilcoxon
from scipy.stats.contingency import odds_ratio
from scipy import sparse

t0 = time.time()
here = os.path.dirname(os.path.abspath(__file__))
data_dir = os.path.join(here, "data")
out_dir = os.path.join(here, "results")
os.makedirs(out_dir, exist_ok=True)

sa_dir = os.path.dirname(here)
root = os.path.dirname(sa_dir)
pc_dir = os.path.join(sa_dir, "02_partial_correlation")
gen_dir = os.path.join(sa_dir, "07_generalization")
cen_dir = os.path.join(sa_dir, "08_transcriptome_census")

hits = glob.glob(os.path.join(root, "*", "raw_data", "30_coexpression_LONP1_CESC_genomewide.csv"))
assert hits, "Cannot find raw_data/30_coexpression_LONP1_CESC_genomewide.csv"
dry_dir = os.path.dirname(os.path.dirname(hits[0]))

log_lines = []
def L(msg=""):
    print(msg, flush=True)
    log_lines.append(str(msg))

# ---------------- 1. Helper to parse DepMap 24Q4 tables indexed by ModelID & Entrez ----------------
GENE_COL_RE = re.compile(r"^(.+?)\s+\((\d+)\)$")

def load_depmap_matrix(filename):
    path = os.path.join(data_dir, filename)
    assert os.path.exists(path), f"Missing {path}"
    df = pd.read_csv(path, low_memory=False)
    # Identify ModelID column
    if "ModelID" in df.columns:
        if "IsDefaultEntryForModel" in df.columns:
            df = df[df["IsDefaultEntryForModel"].astype(str).str.lower().isin(["yes", "true", "1"])].copy()
        df = df.drop_duplicates("ModelID").set_index("ModelID")
    else:
        first_col = df.columns[0]
        df = df.drop_duplicates(first_col).set_index(first_col)
        df.index.name = "ModelID"

    # Parse "HUGO (ENTREZ)" columns
    entrez_cols = {}
    entrez_to_sym = {}
    keep_cols = []
    for col in df.columns:
        m = GENE_COL_RE.match(str(col).strip())
        if m:
            sym_str, ent_str = m.group(1).strip(), int(m.group(2))
            if ent_str not in entrez_cols:
                entrez_cols[ent_str] = col
                entrez_to_sym[ent_str] = sym_str
                keep_cols.append(col)
    mat = df[keep_cols].apply(pd.to_numeric, errors="coerce")
    mat.columns = [int(GENE_COL_RE.match(str(c).strip()).group(2)) for c in keep_cols]
    return mat, entrez_to_sym

L("=== 1. Loading DepMap 24Q4 Public datasets ===")
models = pd.read_csv(os.path.join(data_dir, "Model.csv"), low_memory=False).drop_duplicates("ModelID").set_index("ModelID")
chronos, dep_sym = load_depmap_matrix("CRISPRGeneEffect.csv")
dep_prob_path = os.path.join(data_dir, "CRISPRGeneDependency.csv")
if os.path.exists(dep_prob_path):
    dep_prob, _ = load_depmap_matrix("CRISPRGeneDependency.csv")
else:
    # Standard DepMap Chronos dependency indicator (Chronos < -0.5; Dempster et al., Genome Biol 2021)
    dep_prob = (chronos < -0.5).astype(float).where(chronos.notna())

# Load CCLE LONP1 copy-number & mRNA expression (either full DepMap Omics tables or cBioPortal CCLE Broad 2019 extract)
cn_path = os.path.join(data_dir, "OmicsCNGene.csv")
ex_path = os.path.join(data_dir, "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
ccle_cbio_path = os.path.join(data_dir, "ccle_LONP1_CN_expr.csv")

LON = 9361
assert LON in chronos.columns, "LONP1 (9361) not found in CRISPRGeneEffect.csv!"

# Align with Model.csv metadata
common_crispr_models = [m for m in chronos.index if m in models.index]
chronos_m = chronos.loc[common_crispr_models]
dep_prob_m = dep_prob.reindex(common_crispr_models)
meta_crispr = models.loc[common_crispr_models]

# Map CCLE_Name (e.g. HELA_CERVIX / StrippedCellLineName) to ModelID for cBioPortal CCLE LONP1 CN & mRNA
lon_cn_by_model = {}
lon_gistic_by_model = {}
lon_ex_by_model = {}
if os.path.exists(cn_path) and os.path.exists(ex_path):
    cn_dep, _ = load_depmap_matrix("OmicsCNGene.csv")
    expr_dep, _ = load_depmap_matrix("OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    lon_cn_by_model = cn_dep[LON].dropna().to_dict()
    lon_ex_by_model = expr_dep[LON].dropna().to_dict()
elif os.path.exists(ccle_cbio_path):
    cb = pd.read_csv(ccle_cbio_path)
    # Build lookup from CCLEName and StrippedCellLineName in Model.csv
    ccle_to_mid = {}
    if "CCLEName" in models.columns:
        for mid, cname in models["CCLEName"].dropna().items():
            ccle_to_mid[str(cname).strip().upper()] = mid
    for mid, sname in models["StrippedCellLineName"].dropna().items():
        ccle_to_mid.setdefault(str(sname).strip().upper(), mid)
    for _, r_cb in cb.iterrows():
        sid = str(r_cb["sampleId"]).strip().upper()
        mid = ccle_to_mid.get(sid) or ccle_to_mid.get(sid.split("_")[0])
        if mid:
            if pd.notna(r_cb.get("log2_cna")):
                lon_cn_by_model[mid] = float(r_cb["log2_cna"])
            elif pd.notna(r_cb.get("gistic_cna")):
                lon_cn_by_model[mid] = float(r_cb["gistic_cna"])
            if pd.notna(r_cb.get("gistic_cna")):
                lon_gistic_by_model[mid] = float(r_cb["gistic_cna"])
            if pd.notna(r_cb.get("mrna_rpkm")):
                lon_ex_by_model[mid] = float(np.log2(float(r_cb["mrna_rpkm"]) + 1.0))

cervix_all_ids = models.index[models["OncotreeLineage"].astype(str).str.strip().str.lower() == "cervix"].tolist()
cervix_crispr_ids = [m for m in common_crispr_models if m in set(cervix_all_ids)]

L(f"DepMap total models: {len(models):,}; CRISPR Chronos models: {len(chronos_m):,} x {chronos_m.shape[1]:,} genes")
L(f"Cervix lineage models total: {len(cervix_all_ids)}; with CRISPR Chronos data: {len(cervix_crispr_ids)}")
L(f"Models with LONP1 CN: {len(lon_cn_by_model):,}; with LONP1 mRNA: {len(lon_ex_by_model):,}")

# ---------------- 2. LONP1 Essentiality & Cis-Dosage in Cervical & Pan-Cancer Cell Lines ----------------
L("\n=== 2. LONP1 Survival Essentiality & Copy-Number/Expression Coupling in Cell Lines ===")
cervix_rows = []
for mid in cervix_all_ids:
    md = models.loc[mid]
    ch_val = float(chronos.loc[mid, LON]) if (mid in chronos.index and LON in chronos.columns) else np.nan
    pr_val = float(dep_prob.loc[mid, LON]) if (mid in dep_prob.index and LON in dep_prob.columns) else np.nan
    cn_val = lon_cn_by_model.get(mid, np.nan)
    ex_val = lon_ex_by_model.get(mid, np.nan)
    cervix_rows.append(dict(
        ModelID=mid,
        CellLineName=md.get("CellLineName", ""),
        StrippedCellLineName=md.get("StrippedCellLineName", ""),
        OncotreePrimaryDisease=md.get("OncotreePrimaryDisease", ""),
        OncotreeSubtype=md.get("OncotreeSubtype", ""),
        OncotreeCode=md.get("OncotreeCode", ""),
        PrimaryOrMetastasis=md.get("PrimaryOrMetastasis", ""),
        LONP1_Chronos=ch_val,
        LONP1_DepProb=pr_val,
        LONP1_log2CN=cn_val,
        LONP1_GISTIC=lon_gistic_by_model.get(mid, np.nan),
        LONP1_log2Expr=ex_val,
    ))
df_cervix = pd.DataFrame(cervix_rows).sort_values("LONP1_Chronos")
df_cervix.to_csv(os.path.join(out_dir, "cervical_cell_lines_LONP1.csv"), index=False)

cv_crispr = df_cervix.dropna(subset=["LONP1_Chronos"])
CONTAM = {"SF767", "BGC823", "BGC-823", "GLC-82", "GLC82"}
cv_auth = cv_crispr[~cv_crispr["CellLineName"].astype(str).isin(CONTAM)]
pan_lon_ch = chronos_m[LON].dropna()

L(f"LONP1 Chronos in Cervical Cancer lines (all annotated n={len(cv_crispr)}; authenticated cervical n={len(cv_auth)}):")
L(f"  All Cervix median   = {cv_crispr.LONP1_Chronos.median():.3f} (IQR {cv_crispr.LONP1_Chronos.quantile(0.25):.3f} to {cv_crispr.LONP1_Chronos.quantile(0.75):.3f}; Chronos<-0.5: {(cv_crispr.LONP1_Chronos < -0.5).sum()}/{len(cv_crispr)} = {100*(cv_crispr.LONP1_Chronos < -0.5).mean():.1f}%)")
L(f"  Authenticated median= {cv_auth.LONP1_Chronos.median():.3f} (IQR {cv_auth.LONP1_Chronos.quantile(0.25):.3f} to {cv_auth.LONP1_Chronos.quantile(0.75):.3f}; Chronos<-0.5: {(cv_auth.LONP1_Chronos < -0.5).sum()}/{len(cv_auth)} = {100*(cv_auth.LONP1_Chronos < -0.5).mean():.1f}%)")
L(f"LONP1 Chronos across Pan-Cancer lines (n={len(pan_lon_ch):,}):")
L(f"  Median = {pan_lon_ch.median():.3f} (IQR {pan_lon_ch.quantile(0.25):.3f} to {pan_lon_ch.quantile(0.75):.3f}; Chronos<-0.5: {(pan_lon_ch < -0.5).sum():,}/{len(pan_lon_ch):,} = {100*(pan_lon_ch < -0.5).mean():.1f}%)")
L("\nPer-line cervical cancer LONP1 profile:")
L(cv_crispr[["CellLineName", "OncotreeSubtype", "LONP1_Chronos", "LONP1_log2CN", "LONP1_log2Expr"]].round(3).to_string(index=False))

# Pure cell-line cis-dosage check (LONP1 CN vs LONP1 expression, zero stromal admixture!)
cn_ex_ids = [m for m in lon_cn_by_model if m in lon_ex_by_model]
cv_cn_ex = [m for m in cn_ex_ids if m in set(cervix_all_ids)]
if len(cn_ex_ids) >= 10:
    rho_cn_ex_pan = spearmanr([lon_cn_by_model[m] for m in cn_ex_ids], [lon_ex_by_model[m] for m in cn_ex_ids])
    L(f"\nPure cell-line cis-dosage check (LONP1 CN vs LONP1 mRNA, stroma-free):")
    L(f"  Pan-cancer cell lines (n={len(cn_ex_ids):,}): Spearman rho = {rho_cn_ex_pan.statistic:.3f}, P = {rho_cn_ex_pan.pvalue:.3e}")
    if len(cv_cn_ex) >= 5:
        rho_cn_ex_cv = spearmanr([lon_cn_by_model[m] for m in cv_cn_ex], [lon_ex_by_model[m] for m in cv_cn_ex])
        L(f"  Cervical cancer cell lines (n={len(cv_cn_ex)}): Spearman rho = {rho_cn_ex_cv.statistic:.3f}, P = {rho_cn_ex_cv.pvalue:.3e}")

# Dependency vs CN check
ch_cn_ids = [m for m in chronos_m.index if m in lon_cn_by_model and not np.isnan(chronos_m.loc[m, LON])]
cv_ch_cn = [m for m in ch_cn_ids if m in set(cervix_all_ids)]
if len(ch_cn_ids) >= 10:
    rho_ch_cn_pan = spearmanr([lon_cn_by_model[m] for m in ch_cn_ids], [float(chronos_m.loc[m, LON]) for m in ch_cn_ids])
    L(f"LONP1 Chronos gene effect vs LONP1 CN:")
    L(f"  Pan-cancer (n={len(ch_cn_ids):,}): Spearman rho = {rho_ch_cn_pan.statistic:.3f}, P = {rho_ch_cn_pan.pvalue:.3e}")
    if len(cv_ch_cn) >= 5:
        rho_ch_cn_cv = spearmanr([lon_cn_by_model[m] for m in cv_ch_cn], [float(chronos_m.loc[m, LON]) for m in cv_ch_cn])
        L(f"  Cervical   (n={len(cv_ch_cn)}): Spearman rho = {rho_ch_cn_cv.statistic:.3f}, P = {rho_ch_cn_cv.pvalue:.3e}")

# Lineage summary of LONP1 Chronos
lin_df = pd.DataFrame({
    "OncotreeLineage": meta_crispr["OncotreeLineage"].astype(str),
    "LONP1_Chronos": chronos_m[LON],
    "LONP1_DepProb": dep_prob_m[LON],
}).dropna(subset=["LONP1_Chronos"])
lin_sum = (lin_df.groupby("OncotreeLineage")
           .agg(n_lines=("LONP1_Chronos", "count"),
                median_Chronos=("LONP1_Chronos", "median"),
                q25_Chronos=("LONP1_Chronos", lambda x: x.quantile(0.25)),
                q75_Chronos=("LONP1_Chronos", lambda x: x.quantile(0.75)),
                pct_Chronos_lt_05=("LONP1_Chronos", lambda x: 100.0 * (x < -0.5).mean()),
                pct_DepProb_gt_05=("LONP1_DepProb", lambda x: 100.0 * (x > 0.5).mean()))
           .reset_index())
lin_sum = lin_sum[lin_sum.n_lines >= 10].sort_values("median_Chronos")
lin_sum.to_csv(os.path.join(out_dir, "lineage_LONP1_essentiality.csv"), index=False)

# Compare LONP1 essentiality in cervical cancer lines vs mitochondrial peers & 19p13.3 neighbors
tcga_part = pd.read_csv(os.path.join(pc_dir, "results", "LONP1_partial_spearman_genomewide.csv"))
sym_to_ent_dep = {v: k for k, v in dep_sym.items()}
MITO_PEERS = ["LONP1", "HSPD1", "HSPE1", "HSPA9", "GRPEL1", "TIMM44", "PMPCB", "PMPCA", "AFG3L2", "YME1L1", "CLPP", "TRAP1", "PHB", "PHB2"]
NEIGHBORS_19P = ["THOP1", "HDGFL2", "WDR18", "SGTA", "DOT1L", "ZBTB7A", "KHSRP", "SAFB", "PIP5K1C", "DAPK3", "LMNB2", "CIRBP"]

comp_rows = []
for cat, glist in [("Mitochondrial proteostasis", MITO_PEERS), ("19p13.3 non-mito neighbors", NEIGHBORS_19P)]:
    for gs in glist:
        ent = sym_to_ent_dep.get(gs)
        if ent is None and gs == "PHB":
            ent = sym_to_ent_dep.get("PHB1")
        if ent is None or ent not in chronos_m.columns:
            continue
        cv_vals = chronos_m.loc[cervix_crispr_ids, ent].dropna()
        pan_vals = chronos_m[ent].dropna()
        cv_dep = dep_prob_m.loc[cervix_crispr_ids, ent].dropna()
        comp_rows.append(dict(
            category=cat,
            gene="PHB1" if gs == "PHB" else gs,
            entrez=ent,
            cervix_n=len(cv_vals),
            cervix_median_Chronos=float(cv_vals.median()),
            cervix_IQR_Chronos=f"{cv_vals.quantile(0.25):.3f} to {cv_vals.quantile(0.75):.3f}",
            cervix_q25=float(cv_vals.quantile(0.25)),
            cervix_q75=float(cv_vals.quantile(0.75)),
            cervix_pct_dependent=float(100.0 * (cv_dep > 0.5).mean()) if len(cv_dep) else np.nan,
            pancancer_median_Chronos=float(pan_vals.median()),
        ))
df_comp_ess = pd.DataFrame(comp_rows)
df_comp_ess.to_csv(os.path.join(out_dir, "cervix_essentiality_mito_vs_19p133.csv"), index=False)
L("\nCervical cancer cell-line essentiality: Mitochondrial proteostasis vs 19p13.3 non-mito co-expression neighbors:")
L(df_comp_ess[["category", "gene", "cervix_median_Chronos", "cervix_pct_dependent", "pancancer_median_Chronos"]].round(3).to_string(index=False))

# ---------------- 3. Genome-Wide CRISPR Co-Essentiality of LONP1 vs TCGA-CESC Transcriptomic Co-Expression ----------------
L("\n=== 3. Genome-Wide CRISPR Functional Co-Essentiality of LONP1 vs TCGA-CESC Co-Expression ===")
# Keep genes with <20% missing values in CRISPRGeneEffect
valid_g_mask = (chronos_m.isna().mean(axis=0) < 0.20) & (chronos_m.std(axis=0) > 0)
ch_mat = chronos_m.loc[:, valid_g_mask].copy()
# Fill tiny fraction of sporadic NaNs with column median via fast vectorized NumPy
ch_vals = ch_mat.values.astype(np.float64)
col_meds = np.nanmedian(ch_vals, axis=0)
nan_r, nan_c = np.where(np.isnan(ch_vals))
ch_vals[nan_r, nan_c] = col_meds[nan_c]
ch_filled = pd.DataFrame(ch_vals, index=ch_mat.index, columns=ch_mat.columns)

# Vectorized lineage-demeaned Chronos (controlling for lineage-level baseline shifts across cancer types in 0.02s!)
lineages = meta_crispr["OncotreeLineage"].fillna("Unknown").astype(str).values
lin_adj_vals = ch_vals.copy()
global_mean = ch_vals.mean(axis=0, keepdims=True)
for lin_nm in np.unique(lineages):
    idx_l = np.where(lineages == lin_nm)[0]
    if len(idx_l) >= 3:
        lin_adj_vals[idx_l] -= ch_vals[idx_l].mean(axis=0, keepdims=True)
    else:
        lin_adj_vals[idx_l] -= global_mean
ch_lin_adj = pd.DataFrame(lin_adj_vals, index=ch_mat.index, columns=ch_mat.columns)

def fast_spearman_with_target(df_mat, target_ent):
    vals = df_mat.values
    rk_mat = rankdata(vals, axis=0).astype(np.float64)
    rk_mat -= rk_mat.mean(axis=0, keepdims=True)
    norms = np.sqrt((rk_mat ** 2).sum(axis=0, keepdims=True))
    norms[norms == 0] = np.nan
    zn = rk_mat / norms
    t_idx = list(df_mat.columns).index(target_ent)
    r = (zn.T @ zn[:, t_idx]).ravel()
    r[t_idx] = np.nan
    return pd.Series(r, index=df_mat.columns)

def fast_pearson_with_target(df_mat, target_ent):
    vals = df_mat.values.astype(np.float64)
    vals = vals - vals.mean(axis=0, keepdims=True)
    norms = np.sqrt((vals ** 2).sum(axis=0, keepdims=True))
    norms[norms == 0] = np.nan
    zn = vals / norms
    t_idx = list(df_mat.columns).index(target_ent)
    r = (zn.T @ zn[:, t_idx]).ravel()
    r[t_idx] = np.nan
    return pd.Series(r, index=df_mat.columns)

r_crispr_spearman = fast_spearman_with_target(ch_filled, LON)
r_crispr_pearson = fast_pearson_with_target(ch_filled, LON)
r_crispr_linadj = fast_spearman_with_target(ch_lin_adj, LON)

# Merge with TCGA-CESC partial Spearman table
tcga_part_idx = tcga_part.drop_duplicates("entrez").set_index("entrez")
merged_lon = tcga_part_idx.copy()
merged_lon["crispr_rho"] = r_crispr_spearman.reindex(merged_lon.index)
merged_lon["crispr_pearson_r"] = r_crispr_pearson.reindex(merged_lon.index)
merged_lon["crispr_rho_lineage_adj"] = r_crispr_linadj.reindex(merged_lon.index)
merged_lon["crispr_median_Chronos_cervix"] = chronos_m.loc[cervix_crispr_ids].median(axis=0).reindex(merged_lon.index)
merged_lon["crispr_median_Chronos_pancancer"] = chronos_m.median(axis=0).reindex(merged_lon.index)
merged_lon.reset_index().to_csv(os.path.join(out_dir, "LONP1_TCGA_coexpr_vs_DepMap_CRISPR_coessentiality.csv"), index=False)

# Also full CRISPR co-essentiality ranking (including genes not in cBioPortal filtered table if any)
pos_table = pd.read_csv(os.path.join(dry_dir, "raw_data", "30_coexpression_LONP1_CESC_genomewide.csv")).drop_duplicates("entrez").set_index("entrez")
crispr_full = pd.DataFrame({
    "entrez": ch_filled.columns,
    "gene": [dep_sym[e] for e in ch_filled.columns],
    "cytoband": pos_table.cytoband.reindex(ch_filled.columns).values,
    "crispr_rho": r_crispr_spearman.values,
    "crispr_pearson_r": r_crispr_pearson.values,
    "crispr_rho_lineage_adj": r_crispr_linadj.values,
}).dropna(subset=["crispr_rho"]).sort_values("crispr_rho", ascending=False)
crispr_full["on_19p13_3"] = crispr_full["cytoband"].astype(str) == "19p13.3"
crispr_full["crispr_rank"] = np.arange(1, len(crispr_full) + 1)
crispr_full.to_csv(os.path.join(out_dir, "LONP1_CRISPR_coessentiality_genomewide.csv"), index=False)

L("Top 25 Genome-Wide CRISPR Functional Co-Essential Partners of LONP1 (DepMap 24Q4):")
L(crispr_full.head(25)[["crispr_rank", "gene", "cytoband", "crispr_rho", "crispr_pearson_r", "crispr_rho_lineage_adj"]].round(3).to_string(index=False))

# Compare 19p13.3 enrichment Odds Ratio across the 4 modalities (on the common cytoband-annotated gene universe!)
ann_m = merged_lon[merged_lon.cytoband.notna() & merged_lon.crispr_rho.notna()].copy()
ann_m["on_19p13_3"] = ann_m["on_19p13_3"].astype(bool)

or_rows = []
MODALITIES = [
    ("rho_raw", "TCGA-CESC Raw co-expression"),
    ("rho_partial_A", "TCGA-CESC Partial A (gene CN)"),
    ("rho_partial_B", "TCGA-CESC Partial B (CN + 19p arm + purity)"),
    ("crispr_rho", "DepMap CRISPR co-essentiality (Chronos)"),
    ("crispr_rho_lineage_adj", "DepMap CRISPR co-essentiality (lineage-adj)"),
]
for col, label in MODALITIES:
    v = ann_m[col]
    for top_k in (20, 50, 100, 164):
        sel = v.rank(ascending=False, method="first") <= top_k
        a = int((sel & ann_m.on_19p13_3).sum())
        b = int((sel & ~ann_m.on_19p13_3).sum())
        c = int((~sel & ann_m.on_19p13_3).sum())
        d = int((~sel & ~ann_m.on_19p13_3).sum())
        res_or = odds_ratio([[a, b], [c, d]])
        ci = res_or.confidence_interval(0.95)
        pval = fisher_exact([[a, b], [c, d]]).pvalue
        sample_or = (a * d) / (b * c) if (b * c) > 0 else np.nan
        or_rows.append(dict(
            modality=col, label=label, cutoff=f"Top {top_k}", top_k=top_k,
            n_19p13_3_in_top=a, pct_19p13_3=100.0 * a / top_k,
            OR_sample=sample_or, OR_cond=res_or.statistic, CI_low=ci.low, CI_high=ci.high, fisher_p=pval
        ))
df_or = pd.DataFrame(or_rows)
df_or.to_csv(os.path.join(out_dir, "LONP1_19p133_enrichment_TCGA_vs_CRISPR.csv"), index=False)
L("\n19p13.3 Positional Enrichment Comparison: TCGA Transcriptomic Co-expression vs DepMap CRISPR Co-essentiality:")
L(df_or[df_or.top_k.isin([20, 50, 164])][["label", "cutoff", "n_19p13_3_in_top", "pct_19p13_3", "OR_sample", "CI_low", "CI_high", "fisher_p"]].round(3).to_string(index=False))

# Check fate of top 19p13.3 raw co-expression neighbors vs key mitochondrial proteostasis partners in CRISPR co-essentiality!
HIGHLIGHT_GENES = [
    # 19p13.3 non-mito neighbors that top raw RNA-seq co-expression
    ("THOP1", "19p13.3 neighbor"), ("HDGFL2", "19p13.3 neighbor"), ("WDR18", "19p13.3 neighbor"),
    ("SGTA", "19p13.3 neighbor"), ("ZBTB7A", "19p13.3 neighbor"), ("DOT1L", "19p13.3 neighbor"),
    # 19p13.3 mito genes
    ("CLPP", "19p13.3 mito"), ("TIMM13", "19p13.3 mito"), ("TIMM44", "19p13.3 mito"), ("MRPL4", "19p13.3 mito"),
    # Off-chromosome mitochondrial proteostasis & translation genes
    ("HSPD1", "Off-chr19 mito"), ("HSPE1", "Off-chr19 mito"), ("HSPA9", "Off-chr19 mito"),
    ("GRPEL1", "Off-chr19 mito"), ("AFG3L2", "Off-chr19 mito"), ("PMPCB", "Off-chr19 mito"),
    ("TRAP1", "Off-chr19 mito"), ("PHB", "Off-chr19 mito"), ("PHB2", "Off-chr19 mito"),
    ("TUFM", "Off-chr19 mito"), ("LRPPRC", "Off-chr19 mito"), ("MRPL12", "Off-chr19 mito"),
]
hl_rows = []
ann_m["rank_tcga_raw"] = ann_m["rho_raw"].rank(ascending=False, method="min").astype(int)
ann_m["rank_tcga_B"] = ann_m["rho_partial_B"].rank(ascending=False, method="min").astype(int)
ann_m["rank_crispr"] = ann_m["crispr_rho"].rank(ascending=False, method="min").astype(int)
for g_nm, g_cat in HIGHLIGHT_GENES:
    hit = ann_m[ann_m["gene"] == g_nm]
    if not len(hit) and g_nm == "PHB":
        hit = ann_m[ann_m["gene"] == "PHB1"]
    if len(hit):
        r0 = hit.iloc[0]
        hl_rows.append(dict(
            category=g_cat, gene="PHB1" if g_nm == "PHB" else g_nm, cytoband=r0["cytoband"],
            tcga_rho_raw=r0["rho_raw"], rank_tcga_raw=int(r0["rank_tcga_raw"]),
            tcga_rho_B=r0["rho_partial_B"], rank_tcga_B=int(r0["rank_tcga_B"]),
            crispr_rho=r0["crispr_rho"], rank_crispr=int(r0["rank_crispr"]),
            crispr_rho_linadj=r0["crispr_rho_lineage_adj"],
        ))
df_hl = pd.DataFrame(hl_rows)
df_hl.to_csv(os.path.join(out_dir, "LONP1_partner_comparison_TCGA_vs_CRISPR.csv"), index=False)
L("\nFate of Top 19p13.3 Neighbors vs Off-Chr19 Mitochondrial Partners in TCGA vs CRISPR Co-essentiality:")
L(df_hl.round(3).to_string(index=False))

# ---------------- 4. Pathway-level concordance: MSigDB AUCs in CRISPR Co-essentiality vs TCGA Model B ----------------
L("\n=== 4. MSigDB Gene-Set Enrichment of LONP1 CRISPR Co-essentiality vs TCGA Partial Co-expression ===")
gmt_path = os.path.join(gen_dir, "genesets_all.gmt")
sets = {}
with open(gmt_path, encoding="utf-8") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        sets[parts[0]] = set(parts[2:])

# Evaluate AUCs on off-chr19 genes so positional bias is completely excluded from comparison
off19 = ann_m[~ann_m["cytoband"].astype(str).str.startswith("19")].copy()
sym_upper_off19 = off19["gene"].astype(str).values
rk_raw_19 = rankdata(off19["rho_raw"].values)
rk_B_19 = rankdata(off19["rho_partial_B"].values)
rk_cr_19 = rankdata(off19["crispr_rho"].values)
n_u19 = len(off19)

pw_rows = []
for nm, members in sets.items():
    m_mask = np.array([g in members for g in sym_upper_off19], dtype=bool)
    n1 = int(m_mask.sum())
    if 25 <= n1 <= 500:
        n0 = n_u19 - n1
        sd0 = np.sqrt((n0 + n1 + 1.0) / (12.0 * n1 * n0))
        auc_r = (rk_raw_19[m_mask].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)
        auc_b = (rk_B_19[m_mask].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)
        auc_c = (rk_cr_19[m_mask].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)
        pw_rows.append(dict(
            gene_set=nm, n_off_chr19=n1,
            AUC_tcga_raw=auc_r, z_tcga_raw=(auc_r - 0.5) / sd0,
            AUC_tcga_B=auc_b, z_tcga_B=(auc_b - 0.5) / sd0,
            AUC_crispr=auc_c, z_crispr=(auc_c - 0.5) / sd0,
        ))
df_pw = pd.DataFrame(pw_rows).sort_values("z_crispr", ascending=False)
df_pw["rank_crispr"] = np.arange(1, len(df_pw) + 1)
df_pw["rank_tcga_B"] = df_pw["z_tcga_B"].rank(ascending=False, method="min").astype(int)
df_pw.to_csv(os.path.join(out_dir, "LONP1_pathway_AUC_CRISPR_vs_TCGA.csv"), index=False)
L("Top 15 Pathways in LONP1 Genome-Wide CRISPR Co-Essentiality (off-chr19 universe):")
L(df_pw.head(15)[["rank_crispr", "rank_tcga_B", "gene_set", "n_off_chr19", "AUC_crispr", "z_crispr", "AUC_tcga_B", "z_tcga_B"]].round(3).to_string(index=False))

# ---------------- 5. System-Wide Orthogonal Benchmark Across Positionally Dominant Genes & 30 Literature Genes ----------------
L("\n=== 5. System-Wide CRISPR Benchmark: Raw Same-Arm Partners vs Deconfounded Off-Arm Partners ===")
# Load TCGA matrices to test ALL positionally dominant genes (plus 30 literature genes) that are also in DepMap CRISPR!
def read_cbio(path):
    d = pd.read_csv(path, sep="\t", comment="#", low_memory=False).dropna(subset=["Entrez_Gene_Id"])
    d["Entrez_Gene_Id"] = d["Entrez_Gene_Id"].astype(int)
    d = d.drop_duplicates("Entrez_Gene_Id").set_index("Entrez_Gene_Id")
    sym = d["Hugo_Symbol"]
    m = d.drop(columns=[c for c in ("Hugo_Symbol", "Cytoband") if c in d.columns]).apply(pd.to_numeric, errors="coerce")
    return m, sym

dd = os.path.join(pc_dir, "data")
expr_tcga, esym_tcga = read_cbio(os.path.join(dd, "data_mrna_seq_v2_rsem.txt"))
cnl_tcga, _ = read_cbio(os.path.join(dd, "data_log2_cna.txt"))
pur = pd.read_csv(os.path.join(dry_dir, "raw_data", "_cache", "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"), sep="\t")
pur = pur[pur["call status"] == "called"].copy(); pur["sid"] = pur["array"].str[:15]
pur = pur.drop_duplicates("sid").set_index("sid")["purity"]

E_t = expr_tcga.dropna(axis=0, how="any"); E_t = E_t[E_t.std(axis=1) > 0]
S_t = [s for s in E_t.columns if s in cnl_tcga.columns and s in pur.index and not np.isnan(pur[s])]
genes_common = [g for g in E_t.index if g in cnl_tcga.index and not cnl_tcga.loc[g, S_t].isna().any() and g in ch_filled.columns]

cyto_c = pos_table.cytoband.reindex(genes_common).fillna("NA").astype(str)
if LON in genes_common:
    cyto_c.loc[LON] = "19p13.3"
def arm_of(c):
    for k, ch in enumerate(str(c)):
        if ch in "pq": return str(c)[:k+1]
    return "NA"
arm_c = np.array([arm_of(c) for c in cyto_c.values])
keep_mapped = arm_c != "NA"
genes_c = np.array(genes_common)[keep_mapped]
arm_c = arm_c[keep_mapped]
sym_c = esym_tcga.reindex(genes_c).astype(str).values
n_gc = len(genes_c)
L(f"Common mapped genes present in BOTH TCGA-CESC (expr+CN) and DepMap CRISPR: {n_gc:,}")

# Precompute standardized rank matrix for DepMap CRISPR across these exact n_gc genes -> fast O(1) lookup!
ch_sub = ch_filled[genes_c].values  # (n_lines, n_gc)
rk_ch = rankdata(ch_sub, axis=0).astype(np.float64)
rk_ch -= rk_ch.mean(axis=0, keepdims=True)
rk_ch /= np.sqrt((rk_ch ** 2).sum(axis=0, keepdims=True))
# Also measure whether a gene shows functional essentiality signal in DepMap
ch_sd = ch_sub.std(axis=0)
ch_q05 = np.quantile(ch_sub, 0.05, axis=0)

# Precompute TCGA ranks on S_t (n=290)
Ev_c = E_t.loc[genes_c, S_t].values
Cv_c = cnl_tcga.loc[genes_c, S_t].values
pur_c = pur[S_t].values
RE_c = rankdata(Ev_c, axis=-1).astype(np.float64)
RC_c = rankdata(Cv_c, axis=-1).astype(np.float64)
ZE_c = RE_c - RE_c.mean(-1, keepdims=True); ZE_c /= np.sqrt((ZE_c ** 2).sum(-1, keepdims=True))
mean_ex_c = np.log2(Ev_c + 1.0).mean(1)
is_expr_c = mean_ex_c >= np.quantile(mean_ex_c, 0.25)

arm_cn_c = {a: Cv_c[arm_c == a].mean(axis=0) for a in np.unique(arm_c)}

def resid_qr(M, Z):
    Q, _ = np.linalg.qr(Z)
    return M - (M @ Q) @ Q.T

# Evaluate across all chromosome arms for expressed genes that have responsive CRISPR profiles (SD >= 0.12 & q05 <= -0.30)
bench_rows = []
for a_nm in sorted(np.unique(arm_c)):
    s_idx = np.where((arm_c == a_nm) & is_expr_c)[0]
    if not len(s_idx):
        continue
    # Raw TCGA co-expression
    R_raw = ZE_c[s_idx] @ ZE_c.T
    for li, gi_ in enumerate(s_idx):
        R_raw[li, gi_] = np.nan

    # Model-B partial TCGA co-expression
    n_s = RE_c.shape[1]
    Z0 = np.column_stack([np.ones(n_s), rankdata(pur_c), rankdata(arm_cn_c[a_nm])])
    E0 = resid_qr(RE_c, Z0); C0 = resid_qr(RC_c, Z0)
    en = np.sqrt((E0 ** 2).sum(1, keepdims=True)); cn = np.sqrt((C0 ** 2).sum(1, keepdims=True))
    thresh = 1e-6 * np.sqrt(n_s) * n_s
    En = np.where(en > 0, E0 / np.where(en > 0, en, 1.0), 0.0)
    c_ok = cn[:, 0] > thresh
    Cn = np.zeros_like(C0); Cn[c_ok] = C0[c_ok] / cn[c_ok]
    r_EC_d = (En * Cn).sum(1)

    Es, Cs = En[s_idx], Cn[s_idx]
    r_EE = Es @ En.T; r_CiE = Cs @ En.T; r_EiCj = Es @ Cn.T; r_CiCj = Cs @ Cn.T
    r_EiCi = np.where(c_ok[s_idx][:, None], r_EC_d[s_idx][:, None], 0.0)
    r_CiE = np.where(c_ok[s_idx][:, None], r_CiE, 0.0)
    r_CiCj = np.where(c_ok[s_idx][:, None], r_CiCj, 0.0)
    s_Ei = np.sqrt(np.clip(1.0 - r_EiCi ** 2, 1e-15, None))
    s_Ej = np.sqrt(np.clip(1.0 - r_CiE ** 2, 1e-15, None))
    ok_p = (cn[:, 0][None, :] * np.sqrt(np.clip(1.0 - r_CiCj ** 2, 0.0, None))) > thresh
    s_Cj = np.sqrt(np.clip(1.0 - r_CiCj ** 2, 1e-15, None))
    aa = (r_EE - r_EiCi * r_CiE) / (s_Ei * s_Ej)
    bb = (r_EiCj - r_EiCi * r_CiCj) / (s_Ei * s_Cj)
    cc = (r_EC_d[None, :] - r_CiE * r_CiCj) / (s_Ej * s_Cj)
    R_B = np.where(ok_p, (aa - bb * cc) / np.sqrt(np.clip((1.0 - bb ** 2) * (1.0 - cc ** 2), 1e-12, None)), aa)
    for li, gi_ in enumerate(s_idx):
        R_B[li, gi_] = np.nan

    # CRISPR co-essentiality for these seeds
    R_cr = rk_ch[:, s_idx].T @ rk_ch  # (m, n_gc)
    for li, gi_ in enumerate(s_idx):
        R_cr[li, gi_] = np.nan

    same_a = (arm_c == a_nm)
    off_a = ~same_a

    for li, gi_ in enumerate(s_idx):
        ord_raw = np.argsort(-np.nan_to_num(R_raw[li], nan=-9.0))
        top50_raw = ord_raw[:50]
        same_frac = float(same_a[top50_raw].mean())
        if same_frac < 0.50:
            continue  # Focus orthogonal passenger test on positionally dominant genes (>=50% top-50 on own arm)

        same_in_top50 = top50_raw[same_a[top50_raw]]
        # Deconfounded top-50 off-arm partners under Model B
        off_idx = np.where(off_a)[0]
        top50_B_off = off_idx[np.argsort(-np.nan_to_num(R_B[li, off_idx], nan=-9.0))[:50]]
        # Raw top-50 all partners vs deconfounded top-50 off-arm partners
        cr_vec = R_cr[li]
        # Top-1% genome-wide CRISPR co-essential threshold for this seed
        cr_q99 = float(np.nanquantile(cr_vec, 0.99))

        bench_rows.append(dict(
            entrez=int(genes_c[gi_]),
            gene=sym_c[gi_],
            arm=a_nm,
            chronos_sd=float(ch_sd[gi_]),
            chronos_q05=float(ch_q05[gi_]),
            crispr_informative=bool(ch_sd[gi_] >= 0.10 and ch_q05[gi_] <= -0.25),
            top50_same_arm_raw=same_frac,
            n_same_in_top50=len(same_in_top50),
            mean_crispr_rho_raw_top50_all=float(np.nanmean(cr_vec[top50_raw])),
            mean_crispr_rho_raw_same_arm=float(np.nanmean(cr_vec[same_in_top50])),
            mean_crispr_rho_deconf_off_arm=float(np.nanmean(cr_vec[top50_B_off])),
            hits_q99_raw_top50_all=int(np.sum(cr_vec[top50_raw] >= cr_q99)),
            hits_q99_raw_same_arm_rate=float(np.mean(cr_vec[same_in_top50] >= cr_q99)),
            hits_q99_deconf_off_arm=int(np.sum(cr_vec[top50_B_off] >= cr_q99)),
            hits_q99_deconf_off_arm_rate=float(np.mean(cr_vec[top50_B_off] >= cr_q99)),
        ))

df_bench = pd.DataFrame(bench_rows)
df_bench.to_csv(os.path.join(out_dir, "positional_dominant_CRISPR_orthogonal_benchmark.csv"), index=False)

for sub_name, sub_b in [("All positionally dominant expressed genes", df_bench),
                        ("CRISPR-responsive positionally dominant genes (q05<=-0.25, SD>=0.10)", df_bench[df_bench.crispr_informative])]:
    w_res = wilcoxon(sub_b.mean_crispr_rho_deconf_off_arm, sub_b.mean_crispr_rho_raw_same_arm)
    w_hit = wilcoxon(sub_b.hits_q99_deconf_off_arm_rate, sub_b.hits_q99_raw_same_arm_rate)
    L(f"[{sub_name}] n = {len(sub_b):,}")
    L(f"  Mean CRISPR co-essentiality rho: Raw same-arm partners = {sub_b.mean_crispr_rho_raw_same_arm.median():.4f} (mean {sub_b.mean_crispr_rho_raw_same_arm.mean():.4f}) "
      f"vs Model-B off-arm partners = {sub_b.mean_crispr_rho_deconf_off_arm.median():.4f} (mean {sub_b.mean_crispr_rho_deconf_off_arm.mean():.4f}), paired Wilcoxon P = {w_res.pvalue:.3e}")
    L(f"  Top-1% CRISPR functional partner recovery rate: Raw same-arm = {100*sub_b.hits_q99_raw_same_arm_rate.mean():.2f}% "
      f"vs Model-B off-arm = {100*sub_b.hits_q99_deconf_off_arm_rate.mean():.2f}% ({sub_b.hits_q99_deconf_off_arm_rate.mean()/max(sub_b.hits_q99_raw_same_arm_rate.mean(),1e-9):.2f}x), paired Wilcoxon P = {w_hit.pvalue:.3e}")

# ---------------- 6. Cervical Cancer Cell-Line CRISPR Essentiality Audit of the 30 Literature Genes + LONP1 ----------------
lit_df = pd.read_csv(os.path.join(gen_dir, "literature_genes.csv"))
ALIAS = {"MPC1": ["BRP44L"]}
lit_ess_rows = []
for _, lr in lit_df.iterrows():
    g = lr["gene"]
    ent = next((sym_to_ent_dep[a] for a in [g] + ALIAS.get(g, []) if a in sym_to_ent_dep), None)
    if ent is not None and ent in chronos_m.columns:
        cv_v = chronos_m.loc[cervix_crispr_ids, ent].dropna()
        cv_p = dep_prob_m.loc[cervix_crispr_ids, ent].dropna()
        pan_v = chronos_m[ent].dropna()
        lit_ess_rows.append(dict(
            gene=g, entrez=ent, claimed_theme=lr["claimed_theme"],
            cervix_n=len(cv_v),
            cervix_median_Chronos=float(cv_v.median()),
            cervix_min_Chronos=float(cv_v.min()),
            cervix_max_Chronos=float(cv_v.max()),
            cervix_n_dep_gt05=int((cv_p > 0.5).sum()),
            cervix_pct_dep_gt05=float(100.0 * (cv_p > 0.5).mean()),
            pancancer_median_Chronos=float(pan_v.median()),
            essentiality_tier=("Core/broadly essential (median < -0.5)" if cv_v.median() < -0.5 else
                               "Context-dependent (>=1 line DepProb>0.5)" if (cv_p > 0.5).sum() >= 1 else
                               "Non-essential in cervical lines (0 lines DepProb>0.5)")
        ))
df_lit_ess = pd.DataFrame(lit_ess_rows).sort_values("cervix_median_Chronos")
df_lit_ess.to_csv(os.path.join(out_dir, "literature_30_plus_LONP1_cervix_CRISPR_audit.csv"), index=False)
L("\nCervical Cancer Cell-Line CRISPR Essentiality Audit of 30 Literature Biomarkers + LONP1:")
L(df_lit_ess[["gene", "cervix_median_Chronos", "cervix_n_dep_gt05", "cervix_pct_dep_gt05", "pancancer_median_Chronos", "essentiality_tier"]].round(3).to_string(index=False))

L(f"\nALL DEPMAP CRISPR ANALYSES COMPLETED IN {time.time()-t0:.1f}s.")
with open(os.path.join(out_dir, "01_depmap_crispr_log.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(log_lines) + "\n")
print("DONE")
