# 01_build_supplementary_tables.py
# Builds cleanly formatted Excel supplementary tables for Proposal 1 (Transcriptome-wide Census, Table S18)
# and Proposal 2 (Broad DepMap 24Q4 CRISPR Orthogonal Functional Validation, Table S19),
# saving both a standalone workbook and an updated Additional file 1 (S1-S19) for Biology Direct.

import os, shutil
import pandas as pd
import openpyxl
from openpyxl.styles import Font, Alignment

here = os.path.dirname(os.path.abspath(__file__))
sa_dir = os.path.dirname(here)
root = os.path.dirname(sa_dir)
cen_res = os.path.join(sa_dir, "08_transcriptome_census", "results")
dep_res = os.path.join(sa_dir, "09_depmap_crispr", "results")
out_dir = os.path.join(here, "output")
os.makedirs(out_dir, exist_ok=True)

def add_df_sheet(wb, sheet_name, title, subtitle, df):
    if sheet_name in wb.sheetnames:
        del wb[sheet_name]
    ws = wb.create_sheet(sheet_name)
    ws.append([title])
    ws["A1"].font = Font(name="Calibri", size=11, bold=True)
    if subtitle:
        ws.append([subtitle])
        ws["A2"].font = Font(name="Calibri", size=10, italic=True)
        hdr_row = 3
    else:
        hdr_row = 2
    ws.append(list(df.columns))
    for cell in ws[hdr_row]:
        cell.font = Font(name="Calibri", size=10, bold=True)
    for row in df.itertuples(index=False, name=None):
        clean_row = [None if (isinstance(v, float) and pd.isna(v)) else v for v in row]
        ws.append(clean_row)
    return ws

# Load summary tables
arm_df = pd.read_csv(os.path.join(cen_res, "chromosome_arm_summary.csv")).round(4)
lit_audit = pd.read_csv(os.path.join(cen_res, "literature_30_plus_LONP1_full_audit.csv")).round(4)
attr_df = pd.read_csv(os.path.join(cen_res, "attractor_modules_expressed.csv"))
attr_df.columns = ["gene_set", "n_expressed_genes"]
attr_df["pct_of_14862_expressed"] = (100.0 * attr_df["n_expressed_genes"] / 14862.0).round(3)

cv_lines = pd.read_csv(os.path.join(dep_res, "cervical_cell_lines_LONP1.csv")).round(4)
comp_ess = pd.read_csv(os.path.join(dep_res, "cervix_essentiality_mito_vs_19p133.csv")).round(4)
lit_crispr = pd.read_csv(os.path.join(dep_res, "literature_30_plus_LONP1_cervix_CRISPR_audit.csv")).round(4)
or_df = pd.read_csv(os.path.join(dep_res, "LONP1_19p133_enrichment_TCGA_vs_CRISPR.csv")).round(4)
crispr_top = pd.read_csv(os.path.join(dep_res, "LONP1_CRISPR_coessentiality_genomewide.csv")).head(200).round(4)
pw_df = pd.read_csv(os.path.join(dep_res, "LONP1_pathway_AUC_CRISPR_vs_TCGA.csv")).head(100).round(4)

# 1. Build standalone workbook S18-S19
wb_new = openpyxl.Workbook()
wb_new.remove(wb_new.active)

add_df_sheet(
    wb_new, "Table S18A",
    "Table S18A. Chromosome-arm positional co-expression census across 17,262 mapped genes (14,862 expressed genes) in TCGA-CESC",
    "Positionally dominant = >=50% of top-50 raw partners on the seed's own chromosome arm; Partial A adjusts for seed + partner CN; Partial B additionally adjusts for arm CN + ABSOLUTE purity.",
    arm_df
)
add_df_sheet(
    wb_new, "Table S18B",
    "Table S18B. Full-transcriptome positional and all-peer specificity audit of 30 published single-gene cervical cancer biomarkers and LONP1",
    "Specificity percentile is evaluated against ALL off-arm members of each gene's top Model-B deconfounded program (T*) among 17,262 mapped human genes.",
    lit_audit
)
add_df_sheet(
    wb_new, "Table S18C",
    "Table S18C. Top deconfounded transcriptional attractor modules (T*) across 14,862 expressed mapped human genes in TCGA-CESC",
    "Number and percentage of expressed human genes for which each MSigDB gene set ranks #1 by standardized AUC after Model-B copy-number and purity adjustment (with own arm excluded).",
    attr_df.head(100)
)
add_df_sheet(
    wb_new, "Table S19A",
    "Table S19A. DepMap 24Q4 CRISPR knockout essentiality (Chronos), copy number and mRNA expression of LONP1 in cervical cancer cell lines",
    "Source: Broad Institute DepMap 24Q4 Public (Figshare+ DOI: 10.25452/figshare.plus.27993248.v1). Chronos: 0 = non-essential, -1 = median of core essential genes.",
    cv_lines
)
add_df_sheet(
    wb_new, "Table S19B",
    "Table S19B. Cervical cancer cell-line CRISPR essentiality of mitochondrial proteostasis genes, 19p13.3 neighbors and 30 published cervical cancer biomarkers",
    "Comparison of median Chronos score and percentage of dependent cervical cancer cell lines (dependency probability > 0.50).",
    pd.concat([
        comp_ess.assign(panel_group=comp_ess["category"]),
        lit_crispr.assign(
            category="Published cervical biomarker",
            cervix_IQR_Chronos="",
            cervix_q25=None,
            cervix_q75=None,
            cervix_pct_dependent=lit_crispr["cervix_pct_dep_gt05"],
            panel_group=lit_crispr["essentiality_tier"]
        )[comp_ess.columns.tolist() + ["panel_group"]]
    ], ignore_index=True)
)
add_df_sheet(
    wb_new, "Table S19C",
    "Table S19C. 19p13.3 positional enrichment Odds Ratios in TCGA-CESC transcriptomic co-expression versus DepMap 24Q4 CRISPR functional co-essentiality",
    "Evaluated on the common cytoband-annotated gene universe measured in both TCGA-CESC and DepMap 24Q4 CRISPR screens.",
    or_df
)
add_df_sheet(
    wb_new, "Table S19D",
    "Table S19D. Top 200 genome-wide CRISPR functional co-essential partners of LONP1 and top 100 off-chr19 MSigDB pathways in DepMap 24Q4",
    "Spearman and Pearson correlations of Chronos gene-effect profiles across >1,100 human cancer cell lines, with lineage-demeaned sensitivity check.",
    crispr_top
)
add_df_sheet(
    wb_new, "Table S19E",
    "Table S19E. Top 100 MSigDB off-chr19 pathways enriched in LONP1 CRISPR co-essentiality compared with TCGA-CESC Model-B deconfounded co-expression",
    "Evaluated across genes outside chromosome 19 (25-500 off-chr19 members).",
    pw_df
)

standalone_xlsx = os.path.join(out_dir, "Supplementary_Tables_S18_S19_new_analyses.xlsx")
wb_new.save(standalone_xlsx)
print("Saved standalone S18-S19 workbook:", standalone_xlsx)

# 2. Also create an integrated Additional file 1 (S1-S19) based on Biology Direct's Additional file 1.xlsx
bd_af1 = os.path.join(root, "5. 最终版本", "4. Biology Direct", "投稿文件", "Additional file 1.xlsx")
if os.path.exists(bd_af1):
    dst_af1 = os.path.join(out_dir, "Additional file 1_S1-S19.xlsx")
    shutil.copy2(bd_af1, dst_af1)
    wb_all = openpyxl.load_workbook(dst_af1)
    for sname in wb_new.sheetnames:
        src_ws = wb_new[sname]
        if sname in wb_all.sheetnames:
            del wb_all[sname]
        dst_ws = wb_all.create_sheet(sname)
        for r_idx, row in enumerate(src_ws.iter_rows(values_only=True), start=1):
            dst_ws.append(list(row))
            if r_idx in (1, 3):
                for cell in dst_ws[r_idx]:
                    cell.font = Font(name="Calibri", size=11 if r_idx == 1 else 10, bold=True)
            elif r_idx == 2:
                for cell in dst_ws[r_idx]:
                    cell.font = Font(name="Calibri", size=10, italic=True)
    if "README" in wb_all.sheetnames:
        rd = wb_all["README"]
        rd.append([])
        rd.append(["Table S18A-S18C", "Transcriptome-wide positional co-expression census (17,262 mapped / 14,862 expressed genes), full-peer specificity audit of 30 published cervical cancer targets, and top attractor modules (Fig. 5)."])
        rd.append(["Table S19A-S19E", "Broad Institute DepMap 24Q4 CRISPR knockout essentiality of LONP1 in cervical cancer cell lines and genome-wide CRISPR functional co-essentiality orthogonal benchmark (Fig. 6)."])
    wb_all.save(dst_af1)
    print("Saved integrated Additional file 1 (S1-S19):", dst_af1)
