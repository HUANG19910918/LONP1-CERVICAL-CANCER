# Changelog

## V1.5.0 (2026-12-13)
Added three modules to `supplementary_analyses/` extending the specificity benchmark to the full human transcriptome and adding experimental CRISPR knockout validation:
- `08_transcriptome_census/`: exact block-vectorized transcriptome-wide census across all 17,262 cytoband-mapped genes (14,862 expressed genes across 41 chromosome arms) in TCGA-CESC, quantifying raw vs. Model-A/Model-B positional hijacking, top-100 ORA blindness, universal attractor collapse (top 10 sets absorb 66.0% of expressed genes; Reactome translation alone 20.8%), and full-peer specificity audit of LONP1 (48.5th percentile of 309 off-arm peers) and 30 published cervical cancer targets (Fig. 5; Tables S18A–C).
- `09_depmap_crispr/`: Broad Institute DepMap 24Q4 Public CRISPR knockout validation (1,178 cancer cell lines; 17 authenticated cervical cancer lines; Figshare+ DOI `10.25452/figshare.plus.27993248.v1`), demonstrating strong copy-number-independent survival essentiality of LONP1 in cervical cancer cells (median Chronos −1.41; 14/17 [82%] dependent), disappearance of 19p13.3 positional bias in genome-wide CRISPR co-essentiality (top-50 OR 246.4 in RNA-seq vs. 1.7, P=0.44 in CRISPR), functional coupling with mitochondrial translation and matrix proteostasis (MIPEP, HSCB, MARS2, PITRM1; AUC 0.92–0.99) versus null coupling with cytoplasmic translation (AUC 0.46), and cervical cell-line essentiality audit of 30 published targets (Fig. 6; Tables S19A–E).
- `10_package_updates/`: reproducible scripts assembling Supplementary Tables S18–S19 (`Additional file 1_S1-S19.xlsx`) and updating the Biology Direct manuscript package.
Existing analyses (V1.4.0) are unchanged.

## V1.4.0 (2026-11-20)
Added two analyses to `supplementary_analyses/` testing whether the LONP1 co-expression program is specific to LONP1:
- `06_control_genes/`: comparison of LONP1 with matched 19p13.3 controls, mitochondrial genes on other chromosomes and random expression-matched genes (Table S16). Model B uses the same 240 tumors as `02_partial_correlation` and reproduces its LONP1 correlations.
- `07_generalization/`: the same pipeline applied to 251 seed genes, including 30 genes from single-gene cervical cancer studies, with prespecified positional, retention and specificity readouts (Tables S17A–B).
Existing analyses (V1.3.0) are unchanged.

## V1.3.0 (2026-10-14)
Added `supplementary_analyses/` for the manuscript revision:
- Multi-cohort single-cell analysis (88 samples from GSE208653, E-MTAB-11948, GSE197461, GSE236738, GSE173231 and GSE333892): QC, inferCNV malignant-cell classification with CopyKAT cross-check, pseudobulk LONP1, 19p13.3 copy-gain comparison and normal–SIL–cancer comparison (Fig. 2H–K; Figs. S5–S6; Table S10).
- Copy-number- and purity-adjusted partial Spearman co-expression with fgsea (Fig. 4H–J).
- cis-eQTL Mendelian randomization and colocalization for LONP1 and 15 partner genes, with an R MendelianRandomization cross-check (Figs. S7–S8; Tables S11–S12).
- Assembly script for the new figure panels and Additional files, and the Supplementary Methods text.
Existing analyses (V1.2.0) are unchanged.

## V1.2.0 (2026-10-02)
Enrichr custom-background sensitivity analysis; PHB1 epithelial correlations; CITATION/README updates.
