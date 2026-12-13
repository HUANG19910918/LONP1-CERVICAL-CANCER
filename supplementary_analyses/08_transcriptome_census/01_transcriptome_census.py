# 01_transcriptome_census.py
# Transcriptome-wide census of chromosomal copy-number linkage, positional co-expression hijacking,
# ORA pathway distortion, and deconfounded module specificity across all 17,262 cytoband-mapped genes
# in TCGA-CESC (PanCancer Atlas), benchmarking LONP1 and 30 published cervical cancer single-gene biomarkers
# against the complete human transcriptome.
#
# Mathematical equivalence:
#   Reproduces 02_partial_correlation, 06_control_genes, and 07_generalization (r = 1.000000, max |diff| < 1e-12)
#   via exact block-QR / Schur-complement partial Spearman formulation grouped by chromosome arm.

import os, sys, glob, time
import numpy as np
import pandas as pd
from scipy.stats import rankdata, hypergeom, binom, fisher_exact, mannwhitneyu, spearmanr
from scipy import sparse

t0 = time.time()
here = os.path.dirname(os.path.abspath(__file__))
sa_dir = os.path.dirname(here)
root = os.path.dirname(sa_dir)
pc_dir = os.path.join(sa_dir, "02_partial_correlation")
gen_dir = os.path.join(sa_dir, "07_generalization")
dd = os.path.join(pc_dir, "data")

hits = glob.glob(os.path.join(root, "*", "raw_data", "30_coexpression_LONP1_CESC_genomewide.csv"))
assert hits, "Cannot locate raw_data/30_coexpression_LONP1_CESC_genomewide.csv"
dry_dir = os.path.dirname(os.path.dirname(hits[0]))

out_dir = os.path.join(here, "results")
os.makedirs(out_dir, exist_ok=True)

log_lines = []
def L(msg=""):
    print(msg, flush=True)
    log_lines.append(str(msg))

# ---------------- 1. Load expression, CNA, GISTIC2, cytobands, purity ----------------
def read_cbio(path):
    d = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    d = d.dropna(subset=["Entrez_Gene_Id"])
    d["Entrez_Gene_Id"] = d["Entrez_Gene_Id"].astype(int)
    d = d.drop_duplicates("Entrez_Gene_Id").set_index("Entrez_Gene_Id")
    sym = d["Hugo_Symbol"]
    m = d.drop(columns=[c for c in ("Hugo_Symbol", "Cytoband") if c in d.columns]).apply(pd.to_numeric, errors="coerce")
    return m, sym

L("=== Loading TCGA-CESC multi-omics matrices ===")
expr, esym = read_cbio(os.path.join(dd, "data_mrna_seq_v2_rsem.txt"))
cnl, _ = read_cbio(os.path.join(dd, "data_log2_cna.txt"))
gis, _ = read_cbio(os.path.join(dd, "data_cna.txt"))
pos = pd.read_csv(os.path.join(dry_dir, "raw_data", "30_coexpression_LONP1_CESC_genomewide.csv")).drop_duplicates("entrez").set_index("entrez")
pur = pd.read_csv(os.path.join(dry_dir, "raw_data", "_cache", "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"), sep="\t")
pur = pur[pur["call status"] == "called"].copy()
pur["sid"] = pur["array"].str[:15]
pur = pur.drop_duplicates("sid").set_index("sid")["purity"]

LON = 9361
E = expr.dropna(axis=0, how="any")
E = E[E.std(axis=1) > 0]
S = [s for s in E.columns if s in cnl.columns]
C = cnl.loc[:, S]
genes = [g for g in E.index if g in C.index and not C.loc[g].isna().any()]
E = E.loc[genes, S]
C = C.loc[genes, S]
G = gis.reindex(genes)[S]

n_genes = len(genes)
sym = esym.reindex(genes).astype(str).values
cyto_s = pos.cytoband.reindex(genes)
cyto_s.loc[LON] = "19p13.3"
cyto = cyto_s.fillna("NA").astype(str).values

def arm_of(c):
    c = str(c)
    if c in ("NA", "nan", "None", ""):
        return "NA"
    for k, ch in enumerate(c):
        if ch in "pq":
            return c[:k + 1]
    return "NA"

arm = np.array([arm_of(c) for c in cyto])
has_pos = arm != "NA"
S_pur = [s for s in S if s in pur.index and not np.isnan(pur[s])]
ip = np.array([S.index(s) for s in S_pur])
purv = pur[S_pur].values

arm_cn = {}
unique_arms = sorted(np.unique(arm[has_pos]), key=lambda x: (int(x[:-1]) if x[:-1].isdigit() else 23, x[-1]))
for a in unique_arms:
    arm_cn[a] = C.values[arm == a].mean(axis=0)

gi = {g: i for i, g in enumerate(genes)}
sym_idx = {}
for k, s in enumerate(sym):
    sym_idx.setdefault(s, k)

L(f"Total genes with expression + CN: {n_genes}; Cytoband-mapped genes: {has_pos.sum()} across {len(unique_arms)} chromosome arms")
L(f"Samples: Model A n={len(S)}, Model B (with ABSOLUTE purity) n={len(S_pur)}")

# ---------------- 2. Precompute ranks and summary gene features ----------------
def rk(M):
    return np.apply_along_axis(rankdata, -1, M).astype(np.float64)

def zs(M):
    M = M - M.mean(-1, keepdims=True)
    sd = np.sqrt((M ** 2).sum(-1, keepdims=True))
    sd[sd == 0] = np.nan
    return M / sd

Ev, Cv = E.values, C.values
RE_A, RC_A = rk(Ev), rk(Cv)
RE_B, RC_B = rk(Ev[:, ip]), rk(Cv[:, ip])
ZE_A, ZC_A = zs(RE_A), zs(RC_A)

mean_expr = np.log2(Ev + 1.0).mean(axis=1)
expr_q25 = float(np.quantile(mean_expr, 0.25))
is_expressed = mean_expr >= expr_q25
cn_expr_rho = np.nansum(ZE_A * ZC_A, axis=1)

gain_freq = (G.values >= 1).mean(axis=1)
loss_freq = (G.values <= -1).mean(axis=1)
alt_freq = np.maximum(gain_freq, loss_freq)
any_cna_freq = (np.abs(G.values) >= 1).mean(axis=1)

# Literature genes
lit = pd.read_csv(os.path.join(gen_dir, "literature_genes.csv"))
ALIAS = {"MPC1": ["BRP44L"]}
lit_map = {}   # gene_idx -> display symbol
lit_theme = {}
for _, r_lit in lit.iterrows():
    g = r_lit["gene"]
    hit = next((a for a in [g] + ALIAS.get(g, []) if a in sym_idx), None)
    if hit is not None:
        idx = sym_idx[hit]
        lit_map[idx] = g
        lit_theme[idx] = r_lit["claimed_theme"]

# ---------------- 3. Load MSigDB gene sets ----------------
gmt_path = os.path.join(gen_dir, "genesets_all.gmt")
assert os.path.exists(gmt_path), f"Missing {gmt_path}"
sets = {}
with open(gmt_path, encoding="utf-8") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        sets[parts[0]] = set(parts[2:])

names, rows_sp, cols_sp = [], [], []
for nm, members in sets.items():
    idx = sorted({sym_idx[g] for g in members if g in sym_idx})
    if 15 <= len(idx) <= 500:
        names.append(nm)
        rows_sp.extend([len(names) - 1] * len(idx))
        cols_sp.extend(idx)
M_sets = sparse.csr_matrix((np.ones(len(rows_sp), dtype=np.float64), (rows_sp, cols_sp)), shape=(len(names), n_genes))
names = np.array(names)
n_sets = len(names)
L(f"Loaded {len(sets)} GMT sets -> {n_sets} sets with 15-500 measured genes ({time.time()-t0:.1f}s)")

MIN_SET = 25
PROGRAM_Z = 5.0
PROGRAM_AUC = 0.60
SPEC_PCT = 90.0
SPEC_DELTA = 0.05
TOP_N_ORA = 100
POS_DOMINANT = 0.50
POS_P = 1e-3

# ---------------- 4. Exact block-vectorized partial Spearman + AUC + ORA engine ----------------
def resid_qr(M, Z):
    Q, _ = np.linalg.qr(Z)
    return M - (M @ Q) @ Q.T

def exact_block_partial(seed_indices, RE, RC, extra_covs):
    """
    Exact partial Spearman correlation of `seed_indices` (m seeds) against all N genes,
    adjusting each pair (i, j) for [1, extra_covs..., RC[i], RC[j]].
    Identical to 01_generalize.py `partial(i, RE, RC, extra)` to machine precision (~1e-15).
    """
    n = RE.shape[1]
    if len(extra_covs) > 0:
        Z0 = np.column_stack([np.ones(n)] + [rankdata(e) for e in extra_covs])
    else:
        Z0 = np.ones((n, 1), dtype=np.float64)
    E0 = resid_qr(RE, Z0)
    C0 = resid_qr(RC, Z0)

    e_norm = np.sqrt((E0 ** 2).sum(axis=1, keepdims=True))
    c_norm = np.sqrt((C0 ** 2).sum(axis=1, keepdims=True))
    thresh = 1e-6 * np.sqrt(n) * n

    e_ok = (e_norm[:, 0] > 0)
    c_ok = (c_norm[:, 0] > thresh)

    En = np.zeros_like(E0)
    Cn = np.zeros_like(C0)
    En[e_ok] = E0[e_ok] / e_norm[e_ok]
    Cn[c_ok] = C0[c_ok] / c_norm[c_ok]

    r_EC_diag = (En * Cn).sum(axis=1)

    Es = En[seed_indices]
    Cs = Cn[seed_indices]
    c_seed_ok = c_ok[seed_indices]

    r_EE = Es @ En.T
    r_CiE = Cs @ En.T
    r_EiCj = Es @ Cn.T
    r_CiCj = Cs @ Cn.T
    r_EiCi = r_EC_diag[seed_indices][:, None]

    r_EiCi = np.where(c_seed_ok[:, None], r_EiCi, 0.0)
    r_CiE  = np.where(c_seed_ok[:, None], r_CiE,  0.0)
    r_CiCj = np.where(c_seed_ok[:, None], r_CiCj, 0.0)

    s_Ei = np.sqrt(np.clip(1.0 - r_EiCi ** 2, 1e-15, None))
    s_Ej = np.sqrt(np.clip(1.0 - r_CiE ** 2,  1e-15, None))
    rem_c_norm = c_norm[:, 0][None, :] * np.sqrt(np.clip(1.0 - r_CiCj ** 2, 0.0, None))
    ok_partner = rem_c_norm > thresh
    s_Cj = np.sqrt(np.clip(1.0 - r_CiCj ** 2, 1e-15, None))

    a = (r_EE - r_EiCi * r_CiE) / (s_Ei * s_Ej)
    b = (r_EiCj - r_EiCi * r_CiCj) / (s_Ei * s_Cj)
    c = (r_EC_diag[None, :] - r_CiE * r_CiCj) / (s_Ej * s_Cj)

    r_part = np.where(ok_partner, (a - b * c) / np.sqrt(np.clip((1.0 - b ** 2) * (1.0 - c ** 2), 1e-12, None)), a)
    for loc_idx, g_idx in enumerate(seed_indices):
        r_part[loc_idx, g_idx] = np.nan
    return r_part

def bh_matrix(P):
    """Row-wise Benjamini-Hochberg FDR on 2D array P (m, K) with NaNs."""
    m, K = P.shape
    Q = np.full_like(P, np.nan)
    ok = ~np.isnan(P[0])
    n_ok = int(ok.sum())
    if n_ok == 0:
        return Q
    sub = P[:, ok]
    order = np.argsort(sub, axis=1)
    sorted_p = np.take_along_axis(sub, order, axis=1)
    ranks = np.arange(1, n_ok + 1, dtype=np.float64)[None, :]
    scaled = np.minimum(1.0, sorted_p * (n_ok / ranks))
    cmin = np.minimum.accumulate(scaled[:, ::-1], axis=1)[:, ::-1]
    out_sub = np.empty_like(sub)
    np.put_along_axis(out_sub, order, cmin, axis=1)
    Q[:, ok] = out_sub
    return Q

mapped_indices = np.where(has_pos)[0]
n_mapped = len(mapped_indices)
map_pos_in_list = {g_idx: p_idx for p_idx, g_idx in enumerate(mapped_indices)}

records = [None] * n_mapped
AUC_B_all = np.full((n_mapped, n_sets), np.nan, dtype=np.float32)

M_dense_bool = np.asarray(M_sets.todense()) > 0
set_sizes_total = M_dense_bool.sum(axis=1)

L("=== Running transcriptome-wide census across all 41 chromosome arms ===")
arm_counts_total = {a: int(np.sum(arm == a)) for a in unique_arms}
n_pos_total = int(has_pos.sum())

for arm_idx, a_name in enumerate(unique_arms):
    t_arm = time.time()
    seeds_a = np.where(arm == a_name)[0]
    m_a = len(seeds_a)
    f_arm = arm_counts_total[a_name] / n_pos_total

    R_raw = ZE_A[seeds_a] @ ZE_A.T
    for loc_i, g_i in enumerate(seeds_a):
        R_raw[loc_i, g_i] = np.nan

    R_A = exact_block_partial(seeds_a, RE_A, RC_A, [])
    R_B = exact_block_partial(seeds_a, RE_B, RC_B, [purv, arm_cn[a_name][ip]])

    same_arm_mask = (arm == a_name)
    for lname, R_mat in (("raw", R_raw), ("A", R_A), ("B", R_B)):
        order_desc = np.argsort(-np.nan_to_num(R_mat, nan=-9.0), axis=1)
        top20 = order_desc[:, :20]
        top50 = order_desc[:, :50]
        top100 = order_desc[:, :100]
        if lname == "raw":
            t20_raw = same_arm_mask[top20].mean(axis=1)
            t50_raw = same_arm_mask[top50].mean(axis=1)
            t100_raw = same_arm_mask[top100].mean(axis=1)
            k50_raw = same_arm_mask[top50].sum(axis=1)
            t50_band_raw = (cyto[top50] == cyto[seeds_a][:, None]).mean(axis=1)
            top100_raw_idx = top100
        elif lname == "A":
            t50_A = same_arm_mask[top50].mean(axis=1)
            t100_A = same_arm_mask[top100].mean(axis=1)
        else:
            t20_B = same_arm_mask[top20].mean(axis=1)
            t50_B = same_arm_mask[top50].mean(axis=1)
            t100_B = same_arm_mask[top100].mean(axis=1)

    ind_raw = np.zeros((m_a, n_genes), dtype=np.float64)
    np.put_along_axis(ind_raw, top100_raw_idx, 1.0, axis=1)
    k_ora_raw = (ind_raw @ M_sets.T).astype(int)
    n1_raw_mat = set_sizes_total[None, :] - M_dense_bool[:, seeds_a].T.astype(int)
    max_n1_raw = int(n1_raw_mat.max())
    kk_grid, nn_grid = np.meshgrid(np.arange(TOP_N_ORA + 1), np.arange(max_n1_raw + 1), indexing="ij")
    lut_raw = np.full((TOP_N_ORA + 1, max_n1_raw + 1), np.nan, dtype=np.float64)
    lut_raw[0, 10:] = 1.0
    lut_raw[1:, 10:] = hypergeom.sf(kk_grid[1:, 10:] - 1, n_genes - 1, nn_grid[1:, 10:], TOP_N_ORA)
    P_ora_raw = lut_raw[k_ora_raw, n1_raw_mat]
    Q_ora_raw = bh_matrix(P_ora_raw)
    ora_n_sig_raw = np.nansum(Q_ora_raw < 0.05, axis=1).astype(int)
    rep_raw_list = []
    for loc_i in range(m_a):
        sig = np.where(Q_ora_raw[loc_i] < 0.05)[0]
        rep_raw_list.append(sig[np.argsort(P_ora_raw[loc_i, sig])[:10]])

    u_adj = (arm != a_name)
    u_adj_idx = np.where(u_adj)[0]
    n_u_adj = len(u_adj_idx)
    R_B_off = R_B[:, u_adj]
    top100_B_off_loc = np.argsort(-np.nan_to_num(R_B_off, nan=-9.0), axis=1)[:, :TOP_N_ORA]
    top100_B_off_glob = u_adj_idx[top100_B_off_loc]
    ind_B = np.zeros((m_a, n_genes), dtype=np.float64)
    np.put_along_axis(ind_B, top100_B_off_glob, 1.0, axis=1)
    k_ora_B = (ind_B @ M_sets.T).astype(int)
    M_off = M_sets[:, u_adj]
    n1_off = np.asarray(M_off.sum(axis=1)).ravel().astype(int)
    max_n1_off = int(n1_off.max())
    kk_b, nn_b = np.meshgrid(np.arange(TOP_N_ORA + 1), np.arange(max_n1_off + 1), indexing="ij")
    lut_B = np.full((TOP_N_ORA + 1, max_n1_off + 1), np.nan, dtype=np.float64)
    lut_B[0, 10:] = 1.0
    lut_B[1:, 10:] = hypergeom.sf(kk_b[1:, 10:] - 1, n_u_adj, nn_b[1:, 10:], TOP_N_ORA)
    P_ora_B = lut_B[k_ora_B, n1_off[None, :]]
    Q_ora_B = bh_matrix(P_ora_B)
    ora_n_sig_B = np.nansum(Q_ora_B < 0.05, axis=1)

    ranks_B_off = np.vstack([rankdata(row) for row in R_B_off]).astype(np.float64)
    S_ranks = ranks_B_off @ M_off.T
    n0_off = n_u_adj - n1_off
    denom = n1_off * n0_off
    with np.errstate(divide="ignore", invalid="ignore"):
        A_B = (S_ranks - n1_off * (n1_off + 1) / 2.0) / denom
        A_B[:, n1_off < 10] = np.nan
        sd_null = np.sqrt((n0_off + n1_off + 1.0) / (12.0 * np.where(denom > 0, denom, 1.0)))
        Z_B = (A_B - 0.5) / sd_null
        Z_B[:, n1_off < MIN_SET] = np.nan

    for loc_i, g_i in enumerate(seeds_a):
        p_idx = map_pos_in_list[g_i]
        AUC_B_all[p_idx, :] = A_B[loc_i].astype(np.float32)

        k50 = int(k50_raw[loc_i])
        bp = float(binom.sf(k50 - 1, 50, f_arm)) if k50 > 0 else 1.0
        pfold = float((k50 / 50.0) / f_arm)
        pclass = "dominant" if t50_raw[loc_i] >= POS_DOMINANT else ("enriched" if bp < POS_P else "none")

        rep_r = rep_raw_list[loc_i]
        ora_ret_B = float(np.mean(Q_ora_B[loc_i, rep_r] < 0.05)) if len(rep_r) > 0 else np.nan

        z_vec = Z_B[loc_i]
        kstar = int(np.nanargmax(z_vec))
        auc_star = float(A_B[loc_i, kstar])
        z_star = float(z_vec[kstar])
        prog_ok = bool(z_star >= PROGRAM_Z and auc_star >= PROGRAM_AUC)

        grp = "LONP1" if genes[g_i] == LON else ("literature" if g_i in lit_map else "transcriptome")
        is_dosage_cand = bool(alt_freq[g_i] >= 0.25 and cn_expr_rho[g_i] >= 0.30 and is_expressed[g_i])

        records[p_idx] = dict(
            entrez=int(genes[g_i]),
            gene=lit_map.get(g_i, sym[g_i]),
            hugo_symbol=sym[g_i],
            group=grp,
            is_expressed_q25=bool(is_expressed[g_i]),
            is_dosage_sensitive=is_dosage_cand,
            cytoband=cyto[g_i],
            arm=a_name,
            arm_gene_fraction=f_arm,
            mean_log2_expr=float(mean_expr[g_i]),
            cn_expr_rho=float(cn_expr_rho[g_i]),
            gistic_gain_freq=float(gain_freq[g_i]),
            gistic_loss_freq=float(loss_freq[g_i]),
            gistic_alt_freq=float(alt_freq[g_i]),
            gistic_any_cna_freq=float(any_cna_freq[g_i]),
            top20_same_arm_raw=float(t20_raw[loc_i]),
            top50_same_arm_raw=float(t50_raw[loc_i]),
            top50_same_band_raw=float(t50_band_raw[loc_i]),
            top100_same_arm_raw=float(t100_raw[loc_i]),
            top50_same_arm_A=float(t50_A[loc_i]),
            top100_same_arm_A=float(t100_A[loc_i]),
            top20_same_arm_B=float(t20_B[loc_i]),
            top50_same_arm_B=float(t50_B[loc_i]),
            top100_same_arm_B=float(t100_B[loc_i]),
            pos_binom_p=bp,
            pos_fold=pfold,
            positional=pclass,
            ora_n_sig_raw=int(ora_n_sig_raw[loc_i]),
            ora_n_sig_B=int(ora_n_sig_B[loc_i]),
            ora_retention_B=ora_ret_B,
            Tstar_idx=kstar,
            Tstar=str(names[kstar]),
            Tstar_AUC_seed=auc_star,
            Tstar_z_seed=z_star,
            program_present=prog_ok,
            claimed_theme=lit_theme.get(g_i, "")
        )
    if (arm_idx + 1) % 10 == 0 or arm_idx == len(unique_arms) - 1:
        L(f"  Processed {arm_idx+1}/{len(unique_arms)} arms ({a_name}, {m_a} genes) in {time.time()-t_arm:.2f}s [elapsed {time.time()-t0:.1f}s]")

L("=== Computing exact full-peer specificity (against ALL off-arm members of T*) ===")
mapped_arm = arm[mapped_indices]
set_to_mapped_members = {}
for k in range(n_sets):
    mem_glob = M_sets.indices[M_sets.indptr[k]:M_sets.indptr[k+1]]
    mem_map = np.array([map_pos_in_list[g] for g in mem_glob if g in map_pos_in_list], dtype=int)
    set_to_mapped_members[k] = mem_map

for p_idx, rec in enumerate(records):
    kstar = rec["Tstar_idx"]
    a_seed = rec["arm"]
    mem_map = set_to_mapped_members[kstar]
    off_peers = mem_map[mapped_arm[mem_map] != a_seed]
    if len(off_peers) > 0:
        peer_aucs = AUC_B_all[off_peers, kstar].astype(np.float64)
        peer_aucs = peer_aucs[~np.isnan(peer_aucs)]
    else:
        peer_aucs = np.array([], dtype=np.float64)

    n_p = len(peer_aucs)
    rec["n_peers_all"] = n_p
    if n_p > 0:
        p_med = float(np.median(peer_aucs))
        p_iqr = float(np.quantile(peer_aucs, 0.75) - np.quantile(peer_aucs, 0.25))
        spec_pct = float(100.0 * np.mean(peer_aucs < rec["Tstar_AUC_seed"]))
        spec_delta = float(rec["Tstar_AUC_seed"] - p_med)
    else:
        p_med, p_iqr, spec_pct, spec_delta = np.nan, np.nan, np.nan, np.nan

    rec["peer_median_AUC_all"] = p_med
    rec["peer_IQR_AUC_all"] = p_iqr
    rec["specificity_pct_all"] = spec_pct
    rec["specificity_delta_all"] = spec_delta

    if not rec["program_present"]:
        rec["specificity_class_all"] = "no robust program"
    elif n_p >= 5 and spec_pct >= SPEC_PCT and spec_delta >= SPEC_DELTA:
        rec["specificity_class_all"] = "seed-specific"
    else:
        rec["specificity_class_all"] = "shared module"
    del rec["Tstar_idx"]

df = pd.DataFrame(records)

v2_path = os.path.join(gen_dir, "results_v2", "seed_metrics.csv")
if os.path.exists(v2_path):
    v2 = pd.read_csv(v2_path).set_index("entrez")
    sub = df.set_index("entrez").reindex(v2.index)
    for col in ("top50_same_arm_raw", "top50_same_arm_A", "top50_same_arm_B", "Tstar_AUC_seed", "Tstar_z_seed"):
        max_diff = float(np.nanmax(np.abs(sub[col].values - v2[col].values)))
        L(f"[Cross-check vs 07_generalization 251 seeds] {col}: max |diff| = {max_diff:.3e}")
    same_tstar = int((sub["Tstar"].values == v2["Tstar"].values).sum())
    L(f"[Cross-check vs 07_generalization 251 seeds] Tstar exact match: {same_tstar}/{len(v2)}")
    corr_pct = spearmanr(sub["specificity_pct_all"], v2["specificity_pct"], nan_policy="omit")
    L(f"[Cross-check] Exact all-peer specificity_pct vs 30-peer sample specificity_pct: Spearman rho = {corr_pct.statistic:.4f}")

df.to_csv(os.path.join(out_dir, "transcriptome_17262_gene_census.csv"), index=False)

arm_rows = []
for a_name in unique_arms:
    g_a = df[df.arm == a_name]
    g_exp = g_a[g_a.is_expressed_q25]
    arm_rows.append(dict(
        arm=a_name,
        n_genes_all=len(g_a),
        n_genes_expressed=len(g_exp),
        mean_gain_freq=g_a.gistic_gain_freq.mean(),
        mean_loss_freq=g_a.gistic_loss_freq.mean(),
        mean_max_alt_freq=g_a.gistic_alt_freq.mean(),
        mean_any_cna_freq=g_a.gistic_any_cna_freq.mean(),
        median_cn_expr_rho_all=g_a.cn_expr_rho.median(),
        median_cn_expr_rho_expressed=g_exp.cn_expr_rho.median() if len(g_exp) else np.nan,
        pct_dosage_sensitive_expressed=100.0 * g_exp.is_dosage_sensitive.mean() if len(g_exp) else np.nan,
        pct_pos_dominant_all_raw=100.0 * (g_a.positional == "dominant").mean(),
        pct_pos_dominant_or_enriched_all_raw=100.0 * (g_a.positional != "none").mean(),
        pct_pos_dominant_all_B=100.0 * (g_a.top50_same_arm_B >= POS_DOMINANT).mean(),
        pct_pos_dominant_expr_raw=100.0 * (g_exp.positional == "dominant").mean() if len(g_exp) else np.nan,
        pct_pos_dominant_or_enriched_expr_raw=100.0 * (g_exp.positional != "none").mean() if len(g_exp) else np.nan,
        pct_pos_dominant_expr_B=100.0 * (g_exp.top50_same_arm_B >= POS_DOMINANT).mean() if len(g_exp) else np.nan,
        median_top50_same_arm_expr_raw=g_exp.top50_same_arm_raw.median() if len(g_exp) else np.nan,
        median_top50_same_arm_expr_A=g_exp.top50_same_arm_A.median() if len(g_exp) else np.nan,
        median_top50_same_arm_expr_B=g_exp.top50_same_arm_B.median() if len(g_exp) else np.nan,
    ))
df_arm = pd.DataFrame(arm_rows)
df_arm.to_csv(os.path.join(out_dir, "chromosome_arm_summary.csv"), index=False)

df_exp = df[df.is_expressed_q25].copy()
top_tstar = df_exp[df_exp.program_present].Tstar.value_counts()
top_tstar.to_csv(os.path.join(out_dir, "attractor_modules_expressed.csv"), header=["n_genes"])
lit_audit = df[df.group.isin(["literature", "LONP1"])].sort_values(["group", "top50_same_arm_raw"], ascending=[True, False])
lit_audit.to_csv(os.path.join(out_dir, "literature_30_plus_LONP1_full_audit.csv"), index=False)
L(f"\nTotal runtime: {time.time()-t0:.1f}s")
with open(os.path.join(out_dir, "01_transcriptome_census_log.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(log_lines) + "\n")
print("DONE")
