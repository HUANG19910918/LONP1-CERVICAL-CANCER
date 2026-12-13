# 02_update_manuscript_and_bd_package.py
# Integrates Proposal 1 (17,262-gene transcriptome census + Fig. 5 + Table S18) and
# Proposal 2 (Broad DepMap 24Q4 CRISPR essentiality & co-essentiality benchmark + Fig. 6 + Table S19)
# into the Biology Direct manuscript, Cover Letter, and submission package while preserving
# formatting and untouched Zotero field codes, and runs automated Biology Direct compliance checks.

import os, shutil, copy
import docx
from docx.oxml import OxmlElement

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(os.path.dirname(here))
zotero_src = os.path.join(root, "5. 最终版本", "3. 投稿辅助文件", "Manuscript_Zotero工作版.docx")
bd_dir = os.path.join(root, "5. 最终版本", "4. Biology Direct", "投稿文件")
bak_dir = os.path.join(root, "5. 最终版本", "2. 投稿", "历史版本", "BD_8_加入全转录组普查与CRISPR前")
os.makedirs(bak_dir, exist_ok=True)

# Backup Cover Letter & Additional file 1 before updating
for fn in ("Cover Letter.docx", "Additional file 1.xlsx"):
    src_f = os.path.join(bd_dir, fn)
    bak_f = os.path.join(bak_dir, fn)
    if os.path.exists(src_f) and not os.path.exists(bak_f):
        shutil.copy2(src_f, bak_f)

doc = docx.Document(zotero_src)

def set_para_text_preserve_style(para, new_text):
    """Replace paragraph text while preserving paragraph style and first-run font properties."""
    font_name = None
    font_size = None
    bold = None
    italic = None
    if para.runs:
        r0 = para.runs[0]
        font_name = r0.font.name
        font_size = r0.font.size
        bold = r0.bold
        italic = r0.italic
    # Clear existing XML children except pPr
    p_elm = para._p
    for child in list(p_elm):
        if not child.tag.endswith("}pPr"):
            p_elm.remove(child)
    run = para.add_run(new_text)
    if font_name: run.font.name = font_name
    if font_size: run.font.size = font_size
    if bold is not None: run.bold = bold
    if italic is not None: run.italic = italic

def set_para_with_bold_lead(para, lead_bold, rest_text):
    """Replace paragraph with a bold lead-in phrase followed by regular text."""
    font_name = para.runs[0].font.name if para.runs else None
    font_size = para.runs[0].font.size if para.runs else None
    p_elm = para._p
    for child in list(p_elm):
        if not child.tag.endswith("}pPr"):
            p_elm.remove(child)
    r1 = para.add_run(lead_bold)
    r1.bold = True
    r2 = para.add_run(rest_text)
    r2.bold = False
    for r in (r1, r2):
        if font_name: r.font.name = font_name
        if font_size: r.font.size = font_size

def insert_para_after(para, text, style=None, lead_bold=None):
    """Insert a new paragraph immediately after `para`."""
    new_p = OxmlElement("w:p")
    para._p.addnext(new_p)
    p_obj = docx.text.paragraph.Paragraph(new_p, para._parent)
    if style is not None:
        p_obj.style = style
    if lead_bold:
        r1 = p_obj.add_run(lead_bold); r1.bold = True
        r2 = p_obj.add_run(text); r2.bold = False
    else:
        p_obj.add_run(text)
    return p_obj

# Locate key paragraphs by stable prefix matching (safer than hard-coded indices after insertions)
def find_para(prefix):
    for p in doc.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError(f"Paragraph starting with '{prefix}' not found!")

# ---------------- 1. Title, Abstract (<=350 words), Keywords ----------------
NEW_TITLE = (
    "Copy-number linkage and shared modules confound single-gene co-expression inference in cervical cancer: "
    "a multi-resolution dissection of LONP1 with transcriptome-wide and CRISPR benchmarks"
)
set_para_text_preserve_style(doc.paragraphs[0], NEW_TITLE)

p_abs_bg = find_para("Background: Co-expression is used")
set_para_with_bold_lead(
    p_abs_bg, "Background: ",
    "Co-expression is widely used to infer gene function in cancer, yet genes on recurrently altered chromosome arms can co-vary through shared copy number or broad transcriptional programs. Using Lon peptidase 1 (LONP1; chromosome 19p13.3) in cervical cancer as an index case, we tested how far copy number, genomic position and sample composition explain single-gene expression and co-expression, benchmarked these effects across the human transcriptome, and validated functional co-dependencies in experimental CRISPR knockout screens."
)

p_abs_res = find_para("Results: We integrated bulk RNA")
set_para_with_bold_lead(
    p_abs_res, "Results: ",
    "We integrated TCGA and GTEx bulk RNA-seq (304 tumors, 13 normal samples), three microarray cohorts, six single-cell RNA-seq cohorts (88 samples; 561,330 cells), a transcriptome-wide census of 17,262 mapped genes (14,862 expressed genes across 41 chromosome arms), and Broad DepMap 24Q4 CRISPR knockout screens (1,178 cell lines; 17 authenticated cervical lines). LONP1 expression correlated with DNA copy number (rho=0.41, p=3.1×10⁻¹³), whereas mutations were rare (1/294) and bulk tumor–normal elevation (p=7.2×10⁻⁴) was not consistently reproduced in microdissected or single-cell epithelium. Eighteen of the 20 strongest LONP1 partners mapped to 19p13.3 (odds ratio 82.2; ~15 after copy-number and purity adjustment). Outside 19p13.3, mitochondrial translation and proteostasis enrichment exceeded matched 19p13.3 non-mitochondrial neighbors but matched off-chromosome mitochondrial genes. Across all 14,862 expressed genes, 63.1% showed positional partner bias (32.2% dominant, falling to 2.7% after adjustment) and the top 10 deconfounded attractor programs absorbed 66.0% of genes (Reactome translation alone: 20.8%, where LONP1 ranked at the 48.5th percentile of 309 off-arm peers). Thirty published cervical cancer single-gene targets were no more gene-specific than the transcriptome background (4/30 [13.3%] versus 1,797/14,831 [12.1%], Fisher p=0.78). In DepMap CRISPR screens, LONP1 was strongly essential in cervical cancer cells (median Chronos −1.41; 14/17 [82%] dependent, copy-number-independent), whereas 22/30 (73%) published targets were non-essential in all cervical lines. In genome-wide CRISPR co-essentiality, 19p13.3 enrichment vanished (top-50 odds ratio 246.4 in RNA-seq versus 1.7, p=0.44 in CRISPR), and LONP1 coupled specifically with mitochondrial translation and matrix proteostasis (MIPEP, HSCB, MARS2, PITRM1; pathway AUC 0.92–0.99) rather than cytoplasmic translation (AUC 0.46)."
)

p_abs_con = find_para("Conclusions: Copy number and genomic")
set_para_with_bold_lead(
    p_abs_con, "Conclusions: ",
    "Copy number and genomic position dominate LONP1 co-expression, and deconfounded tumor co-expression modules are typically shared across thousands of genes. Experimental CRISPR screens confirm LONP1 survival essentiality while cleanly separating chromosomal passengers and global transcriptional co-expression from true mitochondrial functional co-dependencies."
)

p_kw = find_para("Keywords:")
set_para_with_bold_lead(
    p_kw, "Keywords: ",
    "LONP1; cervical cancer; copy number; 19p13.3; co-expression specificity; single-cell RNA-seq; CRISPR essentiality"
)

# ---------------- 2. Background last paragraph (P014) ----------------
p_bg_last = find_para("Here we address this question")
set_para_text_preserve_style(
    p_bg_last,
    "Here we address this question with a multi-cohort integrative study anchored on LONP1 and extended to a transcriptome-wide and functional-genomic benchmark. We first ask which LONP1 signals in cervical cancer omics data track copy number, chromosomal position or sample composition, and which remain after these factors are excluded or adjusted for. We then test whether the remaining associations are specific to LONP1—first against matched control genes, and then across the entire cytoband-mapped human transcriptome in TCGA-CESC (17,262 genes; 14,862 expressed genes across 41 chromosome arms), including 30 genes previously reported in single-gene cervical cancer studies. Finally, to provide an orthogonal experimental benchmark beyond observational transcriptomics, we integrate genome-wide CRISPR knockout screens from the Broad Institute Cancer Dependency Map (DepMap 24Q4; 1,178 cancer cell lines, including 17 authenticated cervical cancer lines) to evaluate LONP1 cell-survival essentiality, test whether 19p13.3 co-expression partners represent chromosomal passengers or true functional co-dependencies, and audit the cervical-cell-line essentiality of the 30 published cervical cancer targets. Associations with survival and immune marker signatures and a germline Mendelian randomization (MR) analysis are reported briefly, with full details in Additional file 2. The patient-omics analyses are associative; while DepMap CRISPR screens directly measure cell-autonomous survival dependency, LONP1 protease activity, stress signaling and matched-tissue protein abundance are not tested here."
)

# ---------------- 3. Methods updates ----------------
p_design = find_para("This was a multi-cohort in silico secondary analysis")
set_para_text_preserve_style(
    p_design,
    "This was a multi-cohort integrative secondary analysis of publicly available human patient omics and functional-genomics screening data; no new patient samples were collected and no new laboratory experiments were performed. We combined bulk RNA sequencing (RNA-seq) data from TCGA cervical cancer (TCGA-CESC) and GTEx, three microarray cohorts (GSE9750, GSE7803 and GSE63514), six single-cell RNA-seq cohorts (GSE208653, E-MTAB-11948, GSE197461, GSE236738, GSE173231 and GSE333892), TCGA copy-number, somatic mutation, clinical and tumor purity data, an external survival cohort (GSE44001), Human Protein Atlas immunohistochemistry records, GWAS and eQTL summary statistics (FinnGen, Pan-UKB, BioBank Japan, eQTLGen and GTEx), and genome-wide CRISPR knockout screens from Broad Institute DepMap 24Q4 Public together with Cancer Cell Line Encyclopedia (CCLE) copy-number calls."
)

p_ethics = find_para("This study analyzed only publicly available, de-identified")
set_para_text_preserve_style(
    p_ethics,
    "This study analyzed only publicly available, de-identified human data from TCGA, GTEx, NCBI GEO, ArrayExpress, the Human Protein Atlas, published GWAS/eQTL summary statistics (FinnGen, Pan-UKB, BioBank Japan, eQTLGen) and public cancer cell-line functional screening repositories (Broad Institute DepMap 24Q4 Public and cBioPortal CCLE). Ethics approval and informed consent were obtained by the original studies, and no additional ethics approval or consent was required for this secondary analysis."
)

p_gen = find_para("Generalization. The pipeline was applied to 251 seeds")
set_para_with_bold_lead(
    p_gen, "Generalization and transcriptome-wide census. ",
    "We first applied the co-expression and specificity pipeline to 251 prespecified seeds: LONP1; 30 genes reported as prognostic or functional in single-gene bioinformatic studies of cervical cancer (Additional file 1: Table S17A); 120 dosage-sensitive genes sampled from recurrently altered arms (GISTIC2 gain or loss in ≥25% of tumors, copy-number–expression Spearman rho ≥0.3, expression above the lowest quartile; at most eight per arm, from arms with ≥20 candidates); and 100 random expressed genes. To eliminate random gene-sampling and peer-sampling variance, we then extended the identical pipeline via an exact block-vectorized QR/Schur-complement implementation to all 17,262 cytoband-mapped human genes with expression and copy-number data in TCGA-CESC (14,862 expressed genes at or above the 25th expression percentile, spanning 41 chromosome arms with ≥30 expressed genes; Additional file 1: Table S18A–C). For generality across arms, model B adjusted for the mean log2 copy number of the seed’s own arm and ABSOLUTE purity across all 290 tumors; the vectorized census reproduced the 251-seed correlations and top-program AUCs exactly (max |difference| ≤ 1.1×10⁻¹⁶; 251/251 exact T* matches). Three prespecified readouts were computed. (i) Positional dominance: the fraction of a seed’s 50 strongest unadjusted partners on its own arm, compared with the arm’s share of mapped genes by a binomial test (dominant, ≥50%; enriched, P<10⁻³). (ii) Over-representation blindness and retention: among the 100 strongest unadjusted partners (hypergeometric test across 5,142 MSigDB GO Biological Process, Reactome and Hallmark sets of 15–500 measured genes, Benjamini–Hochberg FDR<0.05), we recorded the fraction of positionally dominant genes yielding zero significant sets before adjustment and the retention of top raw sets after model-B adjustment with the seed’s own arm excluded. (iii) Full-peer specificity: for the gene set with the highest standardized model-B AUC among 3,668 sets with ≥25 off-arm members (T*), each seed’s AUC was compared against the exact model-B AUCs of all off-arm members of T* in the transcriptome (typically 80–430 peers, replacing 30-peer subsampling). A seed was classified as seed-specific if it exceeded ≥90% of all off-arm peers and their median AUC by ≥0.05, as a shared-module member otherwise, and as having no robust program if z<5 or AUC<0.60."
)

# Insert new Methods subsection for DepMap CRISPR immediately after p_gen
h_crispr_m = insert_para_after(p_gen, "CRISPR essentiality and co-essentiality orthogonal validation", style=doc.styles["Heading 2"])
p_crispr_m = insert_para_after(
    h_crispr_m,
    "To test cellular survival dependency and obtain an experimental functional benchmark orthogonal to patient RNA-seq co-expression, we downloaded Broad Institute DepMap 24Q4 Public CRISPR knockout Chronos gene-effect scores (CRISPRGeneEffect.csv; 1,178 cancer cell lines × 17,916 genes) and cell-line metadata (Model.csv) from Figshare+ (https://doi.org/10.25452/figshare.plus.27993248.v1; MD5-verified) together with LONP1 GISTIC2 copy-number calls across 1,030 CCLE lines from cBioPortal (study ccle_broad_2019; 663 lines overlapping CRISPR screens). On the Chronos scale, 0 represents the median of non-essential genes and −1.0 the median of common core-essential genes; following DepMap conventions, Chronos < −0.5 defined cell-line dependency. Of 18 Cervix-lineage models with CRISPR data, 17 authenticated cervical cancer lines were analyzed as the primary cervical panel after excluding the known HeLa-contaminated line SF767 (results including all 18 models were nearly identical and are reported alongside). Essentiality of LONP1 in cervical cancer lines was compared with curated mitochondrial matrix proteostasis partners, top 19p13.3 non-mitochondrial co-expression neighbors and the 30 published cervical cancer biomarker genes. Genome-wide CRISPR functional co-essentiality with LONP1 was computed across all 1,178 cell lines as the Spearman correlation of Chronos profiles (genes with <20% missingness, median-imputed for sporadic missing values), with Pearson correlation and lineage-demeaned Chronos Spearman correlation (subtracting OncotreeLineage means for lineages with ≥3 lines) as sensitivity analyses. Enrichment of 19p13.3 genes among top-20, top-50 and top-164 LONP1 partners was compared across TCGA raw, model A, model B and DepMap CRISPR co-essentiality on the common cytoband-annotated gene universe using Fisher’s exact test and conditional maximum-likelihood odds ratios with 95% confidence intervals. Pathway-level concordance between LONP1 CRISPR co-essentiality and TCGA model-B co-expression was quantified by MSigDB gene-set AUCs and standardized Z-scores across all genes outside chromosome 19 (25–500 off-chr19 members; Additional file 1: Table S19A–E).",
    style=doc.styles["Normal"]
)

p_sw = find_para("Statistical analyses were performed in R 4.3.3")
set_para_text_preserve_style(
    p_sw,
    "Statistical analyses were performed in R 4.3.3 (survival) and Python 3.10–3.11 (pandas, SciPy, statsmodels, lifelines 0.30, Scanpy 1.11), with key results cross-checked between environments; figures were drawn with plotnine 0.15 and matplotlib. The control-gene and 251-seed generalization analyses used Python 3.11 (NumPy 2.4, pandas 3.1, SciPy 1.17) and R 4.6.2 (msigdbr 26.1.1). Supplementary single-cell, partial-correlation and MR analyses used Python 3.13 (Scanpy 1.11.5 with Scrublet, infercnvpy 0.6.1) and R 4.6.1 (CopyKAT 1.2.5, fgsea 1.38.0, MendelianRandomization 0.10.0, coloc 5.2.3), with PLINK 1.90b7.2 for LD clumping. The transcriptome-wide 17,262-gene census, Broad DepMap 24Q4 CRISPR analyses and publication figures (Figs. 5 and 6) were executed in Python 3.13.5 (NumPy 2.3.1, pandas 2.3.2, SciPy 1.16.1, matplotlib 3.10.5). Two-sided tests were used where applicable; over-representation analyses (Fisher’s exact test and Enrichr) were one-sided, and Kruskal–Wallis tests were omnibus tests. Statistical significance was assessed at 0.05 using adjusted p values where multiple-testing correction was applied. Analysis scripts, extracted source tables and verification reports are publicly deposited (see Availability of data and materials). Large language models (Claude, Anthropic; Gemini, Google) were used for language polishing and code verification; the authors reviewed and edited all AI-assisted output and take full responsibility for the content."
)

# ---------------- 4. Results updates ----------------
p_res_ctrl1 = find_para("We next asked whether this program was specific to LONP1")
set_para_text_preserve_style(
    p_res_ctrl1,
    "We next asked whether this program was specific to LONP1 (Fig. 5A; Additional file 1: Table S16). Compared with 26 non-mitochondrial 19p13.3 genes matched for expression and copy-number dependence, LONP1 showed stronger enrichment for every mitochondrial gene set tested across all three models and after removing chromosome 19 from the background (88th–100th percentile; for mitochondrial translation in model B, AUC 0.85 versus a control median of 0.63). The program was therefore not shared by LONP1’s chromosomal neighbors. It was, however, shared to the same degree by mitochondrial genes elsewhere in the genome: LONP1 ranked between the 45th and 69th percentiles among 29 mitochondrial genes on other chromosomes (mitochondrial translation, AUC 0.85 versus 0.86; Fig. 5A)."
)

p_res_ctrl2 = find_para("Ranking all 3,668 evaluable gene sets after model-B adjustment")
set_para_text_preserve_style(
    p_res_ctrl2,
    "Ranking all 3,668 evaluable gene sets after model-B adjustment showed that LONP1’s strongest program was cytoplasmic translation, ribosome biogenesis and rRNA processing (ranks 1–11, including Hallmark MYC targets), followed by mitochondrial translation (rank 12), mitochondrial gene expression (rank 17) and mitochondrial protein import (rank 38) (Additional file 1: Table S17B). Extending the pipeline to the entire cytoband-mapped human transcriptome in TCGA-CESC (17,262 genes; 14,862 expressed genes across 41 chromosome arms; Fig. 5B–F; Additional file 1: Tables S18A–C) revealed that LONP1’s positional and modular behavior is the genome-wide rule. Across all 14,862 expressed genes, 63.1% (9,381/14,862) exhibited significant same-arm partner enrichment, including 32.2% (4,784/14,862) that were positionally dominant (≥50% of their top-50 raw partners on their own arm); among all 4,030 dosage-sensitive expressed genes, 95.5% (3,849/4,030) showed positional bias and 68.2% (2,749/4,030) were positionally dominant (Fig. 5C). Across the 41 chromosome arms with ≥30 expressed genes, arm-level positional dominance scaled directly with the fraction of dosage-sensitive genes on the arm (Spearman rho=0.57, P=1.1×10⁻⁴; Fig. 5B), with chromosome 19p—which hosts LONP1—ranking third highest genome-wide (49.1% dominant), behind only 3p (61.8%) and 19q (51.2%) and ahead of 3q (47.0%). Model-B adjustment collapsed positional dominance from 32.2% to 2.7% transcriptome-wide (and from 68.2% to 3.4% among dosage-sensitive genes; Fig. 5C). Notably, positional hijacking blinded conventional top-100 over-representation analysis: 42.7% (2,045/4,784) of positionally dominant expressed genes returned zero significant MSigDB pathways (FDR<0.05) before adjustment, with median significant sets recovering 5.5-fold (from 2 to 11) after model-B adjustment."
)

p_res_ctrl3 = find_para("The positional pattern was reproduced at the level of top partners")
set_para_text_preserve_style(
    p_res_ctrl3,
    "After model-B deconfounding, the expressed human transcriptome collapsed onto a small set of universal transcriptional attractors: just 10 gene sets accounted for the top-ranked program (T*) of 66.0% (9,813/14,862) of all expressed human genes (top 20 sets: 82.0%; Fig. 5D; Additional file 1: Table S18C). Reactome translation—LONP1’s own top deconfounded program—alone ranked #1 for 3,093 expressed genes (20.8% of the expressed transcriptome). Compared against all 309 off-arm members of Reactome translation in the full-transcriptome census (eliminating peer-sampling variance), LONP1’s AUC (0.853) sat virtually at the peer median (0.854; 48.5th percentile; shared module; reproducing the 57th percentile obtained in the 30-peer 251-seed sample in Additional file 1: Table S17A). Auditing 30 genes previously highlighted in single-gene cervical cancer bioinformatic studies against the full transcriptome confirmed the same pattern (Fig. 5E–F; Additional file 1: Table S18B): half (15/30) had significant raw same-arm partner bias, including eight positionally dominant targets (TMEM33 100% on 4p, SMYD2 82% on 1q, TPM3 80% on 1q, TFRC 64% on 3q, GSS 62% on 20q, P4HA2 62% on 5q, RFC5 54% on 12q and MCM3 50% on 6p). After model-B adjustment, only 4 of 30 published targets (13.3%: RRM2, IDO1, GJA1 and SLC30A1) met full-peer gene-specificity criteria, statistically indistinguishable from the 12.1% (1,797/14,831) rate across the background expressed transcriptome (Fisher odds ratio 1.12, P=0.78; median specificity percentile 69.2 versus 60.6, Mann–Whitney P=0.095; Fig. 5F)."
)

# Insert new Results subsection for DepMap CRISPR right after p_res_ctrl3!
h_crispr_r = insert_para_after(
    p_res_ctrl3,
    "Experimental CRISPR knockout screens validate LONP1 essentiality and separate chromosomal passengers from mitochondrial functional co-dependencies",
    style=doc.styles["Heading 2"]
)
p_crispr_r1 = insert_para_after(
    h_crispr_r,
    "To benchmark these transcriptomic findings against experimental functional perturbations, we analyzed Broad Institute DepMap 24Q4 genome-wide CRISPR knockout Chronos scores across 1,178 cancer cell lines, including 17 authenticated cervical cancer lines (18 Cervix-lineage models including SF767; Fig. 6; Additional file 1: Tables S19A–E). LONP1 was strongly essential for cervical cancer cell survival (authenticated median Chronos −1.41, IQR −1.87 to −0.64; 14/17 [82.4%] below the −0.5 dependency threshold; all 18 models: median −1.40, 15/18 [83.3%]; Fig. 6A), closely matching its pan-cancer core essentiality (1,178 lines, median −1.38, 95.8% dependent). Across 663 cell lines with overlapping CCLE GISTIC2 copy-number data, LONP1 knockout dependency did not correlate with LONP1 copy number (Spearman rho=−0.034, P=0.38), indicating that 19p13.3 copy gain increases LONP1 mRNA dosage without creating copy-number-specific addiction. In cervical cancer cell lines, LONP1 essentiality mirrored that of nuclear-encoded mitochondrial matrix proteostasis partners on other chromosomes (HSPE1 −3.43, HSPA9 −2.30, PHB1 −2.03, PHB2 −1.99, PMPCB −1.66, HSPD1 −1.64, AFG3L2 −1.34, TIMM44 −0.83; 89–100% of cervical lines dependent), whereas most top 19p13.3 non-mitochondrial co-expression neighbors were non-essential (THOP1 −0.16, HDGFL2 −0.07, SGTA −0.08, DOT1L −0.02, KHSRP −0.06; 0/18 cervical lines dependent; Fig. 6B).",
    style=doc.styles["Normal"]
)
p_crispr_r2 = insert_para_after(
    p_crispr_r1,
    "Genome-wide CRISPR functional co-essentiality completely eliminated the 19p13.3 positional artifact observed in tumor RNA-seq (Fig. 6C–D; Additional file 1: Tables S19C–D). Among the 50 strongest LONP1 partners on the common annotated universe, 19p13.3 enrichment dropped from an odds ratio of 246.4 (35/50 genes, P<10⁻⁴⁰) in raw TCGA-CESC RNA-seq and 39.8 (15/50) in model B to 1.7 (1/50, Fisher P=0.44) in DepMap CRISPR co-essentiality (top 164 partners: odds ratio 78.2 in raw RNA-seq and 23.8 in model B versus 2.2 [4/164], P=0.12 in CRISPR; lineage-demeaned CRISPR top-50 odds ratio 1.7, P=0.44; Fig. 6C). The top non-mitochondrial 19p13.3 RNA-seq partners collapsed to null functional correlation in CRISPR screens—THOP1 (#2 in TCGA RNA-seq, rho=0.68) fell to rank #7,629 in CRISPR (rho=0.006), HDGFL2 (#3, rho=0.67) to rank #10,762 (rho=−0.024) and SGTA (#5, rho=0.63) to rank #5,386 (rho=0.027)—confirming that they are chromosomal co-expression passengers (Fig. 6D). By contrast, LONP1’s strongest genome-wide CRISPR co-essential partners were overwhelmingly off-chromosome mitochondrial matrix proteases, chaperones, mtDNA maintenance factors and mitoribosome/tRNA-synthetase subunits, led by #1 MIPEP (13q12.12, rho=0.442), #2 HSCB (22q12.1, 0.409), #3 MARS2 (2q33.1, 0.404), #4 PITRM1 (10p15.2, 0.400; the matrix presequence-degrading metalloprotease that cooperates with LONP1), #5 TAMM41 (3p25.2, 0.396), #6 POLG (15q26.1, 0.389), MRPL12 (17q25.3, 0.318), LRPPRC (2p21, 0.300), HSPD1 (2q33.1, 0.282) and HSPE1 (2q33.1, 0.279).",
    style=doc.styles["Normal"]
)
p_crispr_r3 = insert_para_after(
    p_crispr_r2,
    "At the pathway level outside chromosome 19 (Fig. 6E; Additional file 1: Table S19E), all five top-ranked MSigDB gene sets in LONP1 CRISPR co-essentiality—mitochondrial gene expression (#1, AUC 0.920), mitochondrial translation (#2, AUC 0.950; Reactome mitochondrial translation elongation AUC 0.990) and respiratory electron transport (#5, AUC 0.819)—ranked within the top 6–10 pathways of copy-number-adjusted TCGA model-B co-expression. Crucially, however, cytoplasmic translation—which was strongly enriched in patient RNA-seq (model-B AUC 0.786) due to broad proliferative co-transcription—showed no enrichment in CRISPR co-essentiality (AUC 0.459; Fig. 6E), cleanly separating transcriptional co-regulation of bulk protein synthesis from LONP1’s specific functional coupling to intramitochondrial translation and protein quality control. Finally, auditing the 30 published single-gene cervical cancer targets in the cervical cancer CRISPR panel (Fig. 6F; Additional file 1: Table S19B) showed that 22 of 30 (73.3%)—including positionally hijacked targets such as TMEM33, SMYD2, TPM3, GSS and P4HA2 as well as microenvironment-associated genes such as IDO1, CD3G and SPP1—were non-essential in all 18 cervical cancer cell lines (0/18 lines with Chronos < −0.5; median −0.22 to +0.25), three (10.0%: KIF14, TFRC, GJA1) were context-dependent, and only five core replication/ribosome genes (16.7%: RRM2, CDC45, RPS27A, RFC5 and MCM3) shared core survival essentiality with LONP1.",
    style=doc.styles["Normal"]
)

# ---------------- 5. Discussion, Table 1, Limitations, Conclusions ----------------
p_disc_imp = find_para("Implications beyond LONP1.")
set_para_with_bold_lead(
    p_disc_imp, "Implications beyond LONP1. ",
    "Extending the same pipeline from 251 sampled genes to all 17,262 cytoband-mapped human genes (14,862 expressed genes across 41 chromosome arms) shows that the confounding patterns identified for LONP1 are pervasive across the cancer transcriptome. Nearly two-thirds of expressed genes (63.1%) showed significant positional partner concentration—including 95.5% of dosage-sensitive genes—and 42.7% of positionally dominant genes yielded zero significant pathways in conventional top-100 ORA before adjustment. Equally important, deconfounding alone does not establish gene-specific function: two-thirds of the expressed human transcriptome (66.0%) collapsed onto just 10 universal transcriptional attractors (led by translation at 20.8%), and 30 genes highlighted by single-gene cervical cancer studies were neither more specific to their top transcriptional program than the genome background (4/30 [13.3%] versus 12.1%, P=0.78) nor frequently essential for cervical cancer cell survival in DepMap CRISPR screens (22/30 [73.3%] non-essential in all cervical lines). A significant pathway enrichment among co-expression partners is therefore expected for almost any expressed gene and, on its own, provides weak evidence of specific gene function. Single-gene co-expression studies should routinely report the chromosomal distribution of top partners, adjust for gene- and arm-level copy number, benchmark specificity against all off-arm members of the top program, and cross-check candidate functional partnerships against orthogonal perturbation data such as DepMap CRISPR co-essentiality."
)

p_disc_not = find_para("Not tested here.")
set_para_with_bold_lead(
    p_disc_not, "Orthogonal functional evidence and what remains untested. ",
    "Integrating Broad DepMap 24Q4 CRISPR knockout screens directly resolves two questions that patient transcriptomics alone cannot answer. First, LONP1 is a potent, cell-autonomous survival dependency in cervical cancer cells (median Chronos −1.41; 82% of authenticated lines dependent), consistent with our prior shRNA knockdown phenotypes in cervical cancer cells (Wang et al. 2023), even though LONP1 mRNA shows no robust association with patient survival or germline cancer risk and its dependency does not track 19p13.3 copy number. Second, CRISPR co-essentiality provides an experimental ground truth that cleanly removes the 19p13.3 positional artifact (OR collapsing from 246.4 to 1.7) and distinguishes broad proliferative co-transcription of cytosolic ribosomes (CRISPR AUC 0.46) from LONP1’s true functional partnership with mitochondrial matrix presequence processing and translation (MIPEP, PITRM1, MARS2, HSPD1/E1; AUC 0.92–0.99). What remains untested in this study is matched-tissue LONP1 protein abundance across normal cervix, precancerous lesions and invasive carcinoma (Human Protein Atlas immunohistochemistry is unmatched and semi-quantitative), direct biochemical protease activity, mitochondrial stress signaling and in vivo therapeutic window. Prospective matched-tissue immunohistochemistry and functional assays controlling for 19p13.3 copy-number background and mitochondrial mass are needed to bridge these layers."
)

# Update Table 1 cleanly
tbl = doc.tables[0]
# Row 3: Extra-locus co-expression
tbl.rows[3].cells[1].text = (
    "Mitochondrial translation, respiration and quality-control partners retained after excluding 19p13.3 and after CN/purity adjustment; "
    "stronger than matched 19p13.3 neighbors, similar to off-chr19 mitochondrial genes; LONP1 at the 48.5th percentile of all 309 off-arm translation peers "
    "across 14,862 expressed genes; exploratory within-epithelium support."
)
tbl.rows[3].cells[2].text = (
    "The association is not fully explained by measured copy number or genomic position and belongs to a broad translation and mitochondrial module shared across thousands of genes."
)
# Row 5: Update Functional mechanism -> Orthogonal CRISPR functional evidence + Untested biochemical/tissue layers
tbl.rows[5].cells[0].text = "CRISPR functional dependency & co-essentiality"
tbl.rows[5].cells[1].text = (
    "DepMap 24Q4 CRISPR screens (1,178 lines; 17 authenticated cervical lines): LONP1 median Chronos −1.41 (82% dependent, CN-independent); "
    "19p13.3 co-essentiality OR=1.7 (p=0.44); top partners MIPEP, HSCB, MARS2, PITRM1 (mitochondrial translation AUC 0.95–0.99 vs cytoplasmic translation 0.46)."
)
tbl.rows[5].cells[2].text = (
    "LONP1 is essential for cervical cancer cell survival and functionally coupled to mitochondrial matrix proteostasis and translation rather than 19p13.3 neighbors or cytosolic ribosomes."
)
tbl.rows[5].cells[3].text = (
    "Matched patient-tissue protein upregulation, enzymatic protease activity, stress signaling or in vivo therapeutic selectivity (experimental/histological testing required)."
)

p_lim_conf = find_para("Confounding and deconvolution.")
set_para_with_bold_lead(
    p_lim_conf, "Confounding, specificity and CRISPR caveats. ",
    "Immune analysis used compact marker signatures rather than full deconvolution, and ABSOLUTE purity captures only within-tumor composition variation. Excluding 19p13.3 genes reduces but does not eliminate positional co-expression, as broader 19p arm-level copy variation may contribute. The control-gene and transcriptome-wide census used prespecified AUC-based readouts and fixed thresholds; alternative enrichment statistics could classify individual borderline genes differently, and the 30-gene literature list is a curated sample rather than a systematic review. In DepMap 24Q4, 17 authenticated cervical cancer cell lines represent in vitro monolayer growth rather than the intact tumor microenvironment, so non-essentiality of microenvironment-linked literature genes (such as IDO1 or CD3G) reflects cell-autonomous survival only. Furthermore, while Chronos corrects for copy-number cutting toxicity, mild residual local proximity correlation can persist between adjacent genes in genome-wide CRISPR screens, which is why our pathway concordance analyses were restricted to genes outside chromosome 19. Finally, the 19p13.3 inferCNV gain calls were not recomputed without LONP1, and bulk cell-type deconvolution was not performed."
)

p_conc = find_para("In cervical cancer omics data, LONP1 expression is associated")
set_para_text_preserve_style(
    p_conc,
    "In cervical cancer omics data, LONP1 expression is associated with DNA copy number at 19p13.3, and its strongest co-expression partners are chromosomal neighbors, with substantial regional enrichment remaining even after copy-number adjustment. Bulk tumor elevation has not been consistently verified in epithelium. Outside 19p13.3, LONP1 co-expresses with mitochondrial translation, respiration and protein quality-control genes—an association shared with mitochondrial genes elsewhere rather than specific to LONP1. Across all 14,862 expressed human genes in TCGA-CESC, positional partner hijacking (63.1%) and collapse onto universal transcriptional attractors (66.0% in 10 sets) are the rule, and 30 published single-gene cervical cancer targets show no greater transcriptional specificity than the genome background (13.3% versus 12.1%, P=0.78). Orthogonal Broad DepMap 24Q4 CRISPR screens confirm that LONP1 is genuinely essential for cervical cancer cell survival (median Chronos −1.41; 82% of lines dependent) while eliminating the 19p13.3 positional artifact (OR 1.7, P=0.44) and isolating LONP1’s true functional partnership with mitochondrial translation and matrix proteostasis rather than cytoplasmic translation. Single-gene cancer co-expression studies should therefore pair positional annotation, copy-number adjustment and full-peer specificity testing with orthogonal functional perturbation benchmarks before inferring gene-specific function."
)

# ---------------- 6. Declarations, Data Availability, Acknowledgements ----------------
p_eth_dec = find_para("This study used only publicly available, de-identified human data")
set_para_text_preserve_style(
    p_eth_dec,
    "This study used only publicly available, de-identified human data from TCGA, GTEx, NCBI GEO, ArrayExpress, the Human Protein Atlas, published GWAS/eQTL summary statistics (FinnGen, Pan-UKB, BioBank Japan, eQTLGen) and public cancer cell-line functional screening data (Broad Institute DepMap 24Q4 Public and cBioPortal CCLE). Ethics approval and informed consent were obtained by the original studies, and no additional ethics approval or consent was required for this secondary analysis. See also the Ethics statement in Methods."
)

p_da1 = find_para("The datasets analyzed during the current study are available")
set_para_text_preserve_style(
    p_da1,
    "The datasets analyzed during the current study are available in the following public repositories: the UCSC Xena Toil hub (dataset TcgaTargetGtex_rsem_gene_tpm); cBioPortal (studies cesc_tcga_pan_can_atlas_2018 and ccle_broad_2019); the NCBI Gene Expression Omnibus under accession numbers GSE9750, GSE7803, GSE63514, GSE208653, GSE197461, GSE236738, GSE173231, GSE333892 and GSE44001; ArrayExpress under accession E-MTAB-11948; Broad Institute DepMap 24Q4 Public archived on Figshare+ (https://doi.org/10.25452/figshare.plus.27993248.v1); GWAS summary statistics from FinnGen R12, Pan-UKB and BioBank Japan; eQTL summary statistics from eQTLGen and the eQTL Catalogue; the GDC PanCanAtlas publication page; and the Human Protein Atlas. The analysis scripts (including supplementary-analyses/06_control_genes, 07_generalization, 08_transcriptome_census and 09_depmap_crispr), per-sample extracted datasets, derived tables and verification reports are available in the GitHub repository (https://github.com/HUANG19910918/LONP1-CERVICAL-CANCER) and archived in Zenodo (https://doi.org/10.5281/zenodo.24397154; concept DOI https://doi.org/10.5281/zenodo.22840981 always resolves to the latest version)."
)

p_ack = find_para("The results shown here are in part based upon data generated")
set_para_text_preserve_style(
    p_ack,
    "The results shown here are in part based upon data generated by the TCGA Research Network (National Cancer Institute), the GTEx Project, and the Broad Institute Cancer Dependency Map (DepMap) and CCLE teams. We thank the participants and investigators of the FinnGen study, the UK Biobank resource and the Pan-UKB team, BioBank Japan, and the eQTLGen Consortium."
)

# ---------------- 7. Figure Legends (Fig. 5 & Fig. 6, titles <=15 words, legends <=300 words) & Supplementary Information ----------------
p_fig4_leg = find_para("Fig. 4 The LONP1 co-expression landscape")
# Check if Fig. 5 / Fig. 6 legends already exist
has_fig5 = any(p.text.strip().startswith("Fig. 5") for p in doc.paragraphs)
if not has_fig5:
    p_fig5_leg = insert_para_after(
        p_fig4_leg,
        "Fig. 5 Control-gene specificity and transcriptome-wide positional confounding benchmark in TCGA-CESC. "
        "(A) Control-gene specificity of LONP1 (red diamonds) across eight mitochondrial and translation MSigDB gene sets (model B, chromosome 19 excluded) compared with 29 off-chromosome mitochondrial genes (navy, median and IQR), 26 expression- and dosage-matched non-mitochondrial 19p13.3 neighbors (sky blue) and 300 expression-matched non-mitochondrial genes outside chromosome 19 (grey); dashed line, null AUC 0.5. "
        "(B) Chromosome-arm landscape across 41 arms with ≥30 expressed genes (n=14,862 genes): percentage of dosage-sensitive genes versus percentage of positionally dominant genes (≥50% of top-50 raw partners on own arm; point size proportional to arm gene count; red line and shading, linear fit with 95% CI; Spearman rho=0.57, P=1.1×10⁻⁴; 19p highlighted in red). "
        "(C) Collapse of top-50 same-arm dominance from raw Spearman (red; light salmon shows total significant positional enrichment at binomial P<10⁻³) to model A (sky blue) and model B (navy) across all expressed genes (n=14,862), dosage-sensitive genes (n=4,030) and 30 published cervical cancer biomarkers; inset notes raw top-100 ORA blindness among dominant genes. "
        "(D) Top 10 deconfounded attractor modules (T*) absorbing 66.0% of all 14,862 expressed human genes; Reactome translation (LONP1’s top program) ranks #1 for 3,093 genes (20.8%). "
        "(E) Two-dimensional audit of 30 published single-gene cervical cancer biomarkers and LONP1 (red star) overlaid on 14,831 background expressed genes (grey): raw top-50 same-arm partner fraction versus model-B specificity percentile across all off-arm members of T*. "
        "(F) Gene-specific co-expression rate (95% Clopper–Pearson CI) among published cervical biomarkers (4/30, 13.3%), background expressed transcriptome (1,797/14,831, 12.1%) and dosage-sensitive genes (408/4,030, 10.1%); Fisher OR=1.12, P=0.78.",
        style=doc.styles["Normal"]
    )
    p_fig6_leg = insert_para_after(
        p_fig5_leg,
        "Fig. 6 Broad DepMap 24Q4 CRISPR knockout validation of LONP1 essentiality and functional co-dependencies. "
        "(A) LONP1 CRISPR Chronos gene-effect scores across 17 authenticated cervical cancer cell lines (navy, squamous cell carcinoma; vermilion, adenocarcinoma and other subtypes); dashed lines mark the −0.5 dependency threshold and −1.0 core-essential median (median −1.41; 14/17 [82%] dependent). "
        "(B) Cervical cell-line Chronos scores (median and IQR) comparing LONP1 (red diamond) and mitochondrial matrix proteostasis partners (navy) against top 19p13.3 non-mitochondrial transcriptomic co-expression neighbors (sky blue). "
        "(C) 19p13.3 positional enrichment odds ratios (95% CI, log scale) among LONP1’s top-50 (vermilion) and top-164 (navy) partners across raw TCGA-CESC RNA-seq, partial models A and B, and DepMap CRISPR functional co-essentiality (unadjusted and lineage-demeaned across 1,178 cell lines; vertical dashed line, OR=1). "
        "(D) Genome-wide comparison of TCGA-CESC raw co-expression with LONP1 versus DepMap CRISPR co-essentiality across 17,535 overlapping genes, separating 19p13.3 non-mitochondrial chromosomal passengers (sky blue; e.g., THOP1, HDGFL2, SGTA at high RNA rho and near-zero CRISPR rho) from off-chromosome mitochondrial matrix proteostasis and translation co-dependencies (navy; led by MIPEP, HSCB, MARS2, PITRM1, MRPL12, LRPPRC, HSPD1 and HSPE1) and 19p13.3 mitochondrial genes (red; e.g., CLPP). "
        "(E) Off-chromosome-19 MSigDB pathway enrichment AUCs for LONP1 in DepMap CRISPR co-essentiality (red) versus TCGA model-B co-expression (navy), showing strong convergence on mitochondrial translation and respiration alongside complete decoupling from cytoplasmic translation (CRISPR AUC 0.46 vs RNA-seq 0.79). "
        "(F) Experimental cervical cancer cell-line CRISPR essentiality audit of 30 published single-gene cervical cancer biomarkers and LONP1 (red star), ranked by median Chronos score: 22/30 (73%) are non-essential in all 18 cervical lines, 3/30 (10%) are context-dependent and 5/30 (17%) share core essentiality with LONP1.",
        style=doc.styles["Normal"]
    )

p_supp1 = find_para("Additional file 1 (.xlsx).")
set_para_text_preserve_style(
    p_supp1,
    "Additional file 1 (.xlsx). Supplementary Tables S1–S19. Table S1, genome-wide LONP1 co-expression in TCGA-CESC with GRCh38 coordinates and cytobands; Table S2, Enrichr results for bulk co-expressed genes with and without 19p13.3 genes and for negatively correlated genes; Table S3, within-epithelium genome-wide co-expression (GSE208653 sample-by-subcluster profiles); Table S4, Enrichr results for within-epithelium LONP1 partners; Table S5, curated mitochondrial genes with bulk and within-epithelium correlations; Table S6, immune marker signature definitions and correlations; Table S7, pan-cancer tumor-versus-normal statistics; Table S8, proportional-hazards diagnostics, time-varying coefficient models, piecewise models and spline linearity tests for the survival analyses; Table S9, Enrichr sensitivity analysis with custom backgrounds restricted to rankable genes; Table S10, single-cell datasets, samples and cells after quality control used in the supplementary analyses; Table S11, STROBE-MR checklist; Table S12, Mendelian randomization and colocalization results (instruments, estimates, sensitivity analyses and posterior probabilities for all genes and outcomes); Table S13, genome-wide partial Spearman correlations of LONP1 (raw, model A and model B); Table S14, 19p13.3 enrichment contingency tables by ranking; Table S15, full pre-ranked gene-set enrichment (fgsea) results for the three rankings; Table S16, control-gene analysis of the specificity of the LONP1 co-expression program; Table S17A, generalization of the pipeline to 251 seed genes; Table S17B, LONP1 rank on all evaluable gene sets; Table S18A–C, transcriptome-wide positional co-expression census across 17,262 mapped genes (41 chromosome arms), full-peer audit of 30 published cervical cancer targets and top 100 deconfounded attractor modules; Table S19A–E, Broad Institute DepMap 24Q4 CRISPR essentiality of LONP1 in cervical cancer cell lines, essentiality audit of mitochondrial peers, 19p13.3 neighbors and 30 literature targets, 19p13.3 enrichment ORs across RNA-seq and CRISPR, top 200 CRISPR co-essential partners of LONP1 and top 100 off-chr19 MSigDB pathways."
)

# Save updated Zotero working manuscript AND copy to Biology Direct submission folder!
doc.save(zotero_src)
bd_ms = os.path.join(bd_dir, "Manuscript.docx")
shutil.copy2(zotero_src, bd_ms)
print("Saved updated Manuscript to:", zotero_src)
print("Copied submission Manuscript to:", bd_ms)

# ---------------- 8. Update Biology Direct Cover Letter ----------------
cl_path = os.path.join(bd_dir, "Cover Letter.docx")
cl_doc = docx.Document(cl_path)
for p in cl_doc.paragraphs:
    t = p.text.strip()
    if t.startswith("We are pleased to submit our manuscript entitled"):
        set_para_text_preserve_style(
            p,
            f'We are pleased to submit our manuscript entitled "{NEW_TITLE}" for consideration as a Research article in Biology Direct. '
            "Co-expression is widely used to infer the function of a gene in cancer, yet genes in recurrently altered chromosomal regions can be co-expressed simply because they share copy number or belong to broad transcriptional modules. "
            "Our study asks how far copy number, genomic position and sample composition account for the expression and co-expression of a gene, benchmarks these effects across the entire human transcriptome, and validates functional co-dependencies against experimental genome-wide CRISPR knockout screens. "
            "We anchor this investigation on Lon peptidase 1 (LONP1), a mitochondrial matrix protease at chromosome 19p13.3, in cervical cancer."
        )
    elif t.startswith("We integrated bulk RNA sequencing data"):
        set_para_text_preserve_style(
            p,
            "We integrated bulk RNA sequencing data from TCGA and GTEx (304 tumors, 13 normal cervical tissues), three microarray cohorts including laser-capture-microdissected epithelium, six single-cell RNA-seq cohorts (88 samples; 561,330 cells), a transcriptome-wide census of 17,262 mapped genes (14,862 expressed genes across 41 chromosome arms), and Broad Institute DepMap 24Q4 CRISPR knockout screens (1,178 cancer cell lines; 17 authenticated cervical cancer lines). "
            "LONP1 expression correlated with DNA copy number (rho=0.41) while mutations were rare (1/294), and bulk elevation was not consistently verified in epithelium. "
            "Eighteen of LONP1’s 20 strongest RNA-seq partners lay at 19p13.3 (OR 82.2; ~15 after copy-number and purity adjustment), and the residual mitochondrial program was shared with off-chromosome mitochondrial genes rather than LONP1-specific. "
            "Across all 14,862 expressed human genes, 63.1% showed positional partner bias (95.5% of dosage-sensitive genes), and the top 10 deconfounded attractor modules absorbed 66.0% of the transcriptome (Reactome translation alone: 20.8%, where LONP1 ranked at the 48.5th percentile of 309 off-arm peers). "
            "Thirty published cervical cancer single-gene targets were no more specific to their top program than the transcriptome background (4/30 [13.3%] versus 12.1%, P=0.78). "
            "Orthogonal DepMap 24Q4 CRISPR screens confirmed that LONP1 is strongly essential for cervical cancer cell survival (median Chronos −1.41; 14/17 [82%] dependent, copy-number-independent), whereas 22/30 (73%) published targets were non-essential in all cervical lines. "
            "Crucially, in genome-wide CRISPR co-essentiality, 19p13.3 enrichment vanished (top-50 OR 246.4 in RNA-seq versus 1.7, P=0.44 in CRISPR), and LONP1 coupled specifically with mitochondrial matrix proteostasis and translation (MIPEP, HSCB, MARS2, PITRM1; AUC 0.92–0.99) while decoupling completely from cytoplasmic translation (AUC 0.46)."
        )
    elif t.startswith("We believe the work suits Biology Direct"):
        set_para_text_preserve_style(
            p,
            "We believe this work strongly fits Biology Direct, which publishes rigorous computational and molecular biology with broad biological and methodological significance. "
            "First, it integrates bulk, microdissected, single-cell, germline genetic and experimental CRISPR knockout layers to separate chromosomal copy-number passengers and global transcriptional co-expression from true mitochondrial functional co-dependencies. "
            "Second, our 17,262-gene transcriptome census and 30-gene published-target CRISPR audit reach far beyond a single gene, providing an actionable benchmark showing why single-gene cancer co-expression studies must report positional structure, adjust for copy number, evaluate all-peer module specificity and cross-check functional perturbation screens before inferring gene-specific function."
        )
cl_doc.save(cl_path)
print("Updated Cover Letter:", cl_path)

# ---------------- 9. Copy Fig5.tif, Fig6.tif and Additional file 1_S1-S19.xlsx into Biology Direct submission folder ----------------
out_pkg = os.path.join(here, "output")
bd_fig_dir = os.path.join(bd_dir, "Figures")
os.makedirs(bd_fig_dir, exist_ok=True)
shutil.copy2(os.path.join(out_pkg, "Figures", "Fig5.tif"), os.path.join(bd_fig_dir, "Fig5.tif"))
shutil.copy2(os.path.join(out_pkg, "Figures", "Fig6.tif"), os.path.join(bd_fig_dir, "Fig6.tif"))
shutil.copy2(os.path.join(out_pkg, "Additional file 1_S1-S19.xlsx"), os.path.join(bd_dir, "Additional file 1.xlsx"))
print("Updated Biology Direct Figures (Fig1-Fig6.tif) and Additional file 1.xlsx (S1-S19).")

# ---------------- 10. Automated Biology Direct Compliance Verification ----------------
doc_check = docx.Document(bd_ms)
abs_words = sum(len(doc_check.paragraphs[i].text.split()) for i in (6, 7, 8))
fig5_txt = next(p.text for p in doc_check.paragraphs if p.text.startswith("Fig. 5"))
fig6_txt = next(p.text for p in doc_check.paragraphs if p.text.startswith("Fig. 6"))
f5_title = fig5_txt.split(".")[1].strip()
f6_title = fig6_txt.split(".")[1].strip()
full_txt = "\n".join(p.text for p in doc_check.paragraphs)

print("\n=== BIOLOGY DIRECT COMPLIANCE AUDIT ===")
print(f"Abstract word count (limit <= 350): {abs_words} words -> {'PASS' if abs_words <= 350 else 'OVER LIMIT!'}")
print(f"Fig. 5 title words (limit <= 15):   {len(f5_title.split())} words; legend total: {len(fig5_txt.split())} words (limit <= 300) -> {'PASS' if len(fig5_txt.split()) <= 300 else 'OVER LIMIT!'}")
print(f"Fig. 6 title words (limit <= 15):   {len(f6_title.split())} words; legend total: {len(fig6_txt.split())} words (limit <= 300) -> {'PASS' if len(fig6_txt.split()) <= 300 else 'OVER LIMIT!'}")
print(f"Leftover Zotero rank bug '(Bhattacharya et al. 2020)' in Results: {'FOUND!' if 'mitochondrial gene expression (Bhattacharya' in full_txt else 'CLEAN'}")
print(f"Leftover Zotero rank bug '(Liao S 2026)' in Results:              {'FOUND!' if 'mitochondrial protein import (Liao S' in full_txt else 'CLEAN'}")
print("Biology Direct submission files:")
for fn in sorted(os.listdir(bd_dir)):
    fp = os.path.join(bd_dir, fn)
    if os.path.isdir(fp):
        print(f"  [DIR] {fn}: {sorted(os.listdir(fp))}")
    else:
        print(f"  {fn:28s} ({os.path.getsize(fp)/1e6:.2f} MB)")
