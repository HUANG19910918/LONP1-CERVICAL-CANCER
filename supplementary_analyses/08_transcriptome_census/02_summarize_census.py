import os
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

here = os.path.dirname(os.path.abspath(__file__))
res_dir = os.path.join(here, "results")
gen_dir = os.path.join(os.path.dirname(here), "07_generalization")

p = os.path.join(res_dir, "transcriptome_17262_gene_census.csv")
df = pd.read_csv(p)
lit = set(pd.read_csv(os.path.join(gen_dir, "literature_genes.csv"))["gene"])

df["group"] = "transcriptome"
df.loc[df["gene"].isin(lit), "group"] = "literature"
df.loc[df["entrez"] == 9361, "group"] = "LONP1"
df.to_csv(p, index=False)

lit_audit = df[df.group.isin(["literature", "LONP1"])].sort_values(["group", "top50_same_arm_raw"], ascending=[True, False])
lit_audit.to_csv(os.path.join(res_dir, "literature_30_plus_LONP1_full_audit.csv"), index=False)

df_exp = df[df.is_expressed_q25]
df_lit = df[df.group == "literature"]
df_lon = df[df.group == "LONP1"]
df_bg = df_exp[df.group == "transcriptome"]

print("=== LONP1 EXACT CENSUS ROW ===")
print(df_lon[["entrez", "gene", "cytoband", "top50_same_arm_raw", "top50_same_arm_A", "top50_same_arm_B",
              "Tstar", "Tstar_AUC_seed", "peer_median_AUC_all", "n_peers_all", "specificity_pct_all", "specificity_class_all"]].to_string(index=False))

a1 = int((df_lit.specificity_class_all == "seed-specific").sum())
b1 = len(df_lit) - a1
a0 = int((df_bg.specificity_class_all == "seed-specific").sum())
b0 = len(df_bg) - a0
fe = fisher_exact([[a1, b1], [a0, b0]])
mw = mannwhitneyu(df_lit.specificity_pct_all, df_bg.specificity_pct_all)

print(f"\nLiterature n={len(df_lit)}: pos_dominant={(df_lit.positional=='dominant').sum()}/30, pos_enriched={(df_lit.positional=='enriched').sum()}/30")
print(f"Seed-specific (all off-arm peers): {a1}/{len(df_lit)} ({100*a1/len(df_lit):.1f}%) vs Transcriptome background {a0}/{len(df_bg)} ({100*a0/len(df_bg):.1f}%)")
print(f"Fisher OR = {fe.statistic:.2f}, P = {fe.pvalue:.4f}")
print(f"Specificity percentile median: {df_lit.specificity_pct_all.median():.1f} vs {df_bg.specificity_pct_all.median():.1f} (Mann-Whitney P = {mw.pvalue:.4f})")

print("\n=== TOP 10 ATTRACTOR MODULES ACROSS EXPRESSED TRANSCRIPTOME (n=14,862) ===")
vc = df_exp[df_exp.program_present].Tstar.value_counts()
for nm, cnt in vc.head(10).items():
    print(f"  {nm:68s}: {cnt:5d} ({100*cnt/len(df_exp):5.2f}%)")
print(f"Top 10 attractors combined: {vc.head(10).sum():,}/{len(df_exp):,} ({100*vc.head(10).sum()/len(df_exp):.1f}%)")
print(f"Top 20 attractors combined: {vc.head(20).sum():,}/{len(df_exp):,} ({100*vc.head(20).sum()/len(df_exp):.1f}%)")

print("\n=== TOP 12 CHROMOSOME ARMS BY POSITIONAL DOMINANCE (EXPRESSED GENES) ===")
arm_df = pd.read_csv(os.path.join(res_dir, "chromosome_arm_summary.csv"))
arm_sub = arm_df[arm_df.n_genes_expressed >= 30].sort_values("pct_pos_dominant_expr_raw", ascending=False)
print(arm_sub.head(12)[["arm", "n_genes_expressed", "mean_any_cna_freq", "pct_dosage_sensitive_expressed",
                        "pct_pos_dominant_expr_raw", "pct_pos_dominant_expr_B", "median_top50_same_arm_expr_raw", "median_top50_same_arm_expr_B"]].round(3).to_string(index=False))
