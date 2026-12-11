#!/bin/bash

set -euo pipefail

# ============================================================
# GENOME-WIDE (CHR1-22) GWAS FROM IMPUTED MICHIGAN DOSE VCFs
# WITH POST-IMPUTATION QC + GENOME-WIDE PCA COVARIATES
# ============================================================
#
# CHANGES FROM THE CHR1-ONLY VERSION:
#   - Steps 0-2 (R2 keep-list, VCF import, MAF/HWE QC) now run in a loop
#     over chromosomes 1-22, since imputation output (dose.vcf.gz / info.gz)
#     is per-chromosome.
#   - The per-chromosome QC'd pgen filesets are merged with plink2
#     --pmerge-list into one genome-wide pgen. LD pruning and PCA are run
#     ONCE on that merged file, so PCs reflect genome-wide structure
#     (not just chr1) -- this matches your answer to use genome-wide PCA.
#   - The final --glm GWAS is also run ONCE on the merged genome-wide pgen,
#     so you get a single genome-wide result file, Manhattan plot, QQ plot,
#     and lambda GC -- matching your answer to combine outputs genome-wide
#     rather than per-chromosome. (The Manhattan/QQ/lambda R code is
#     otherwise unchanged from the chr1 version -- the Manhattan code
#     already grouped by CHROM and handled multiple chromosomes.)
#   - Requires a plink2 build with --pmerge-list (2.00 alpha 3 or later).
#
# NOTE: this assumes chr1.dose.vcf.gz / chr1.info.gz ... chr22.dose.vcf.gz /
# chr22.info.gz all exist under IMPUTATION_DIR/unzipped/. Any chromosome
# missing its files, or failing QC entirely, is skipped with a warning
# rather than aborting the whole run -- check the log for SKIPPED lines.

BASE_DIR="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"

IMPUTATION_DIR="${BASE_DIR}/output/imputation_vcf/imputed_output"

PHENO="${IMPUTATION_DIR}/phenotype_michigan.txt"
SEX_COVAR="${IMPUTATION_DIR}/sex_covariate.txt"

FINAL_PSAM="${BASE_DIR}/3_PCA_ethnicity_match/final_ethnicity_matched_SNP_QC.psam"

CHROMS=$(seq 1 22)

# ------------------------------------------------------------
# GENOME-WIDE OUTPUT PATHS
# ------------------------------------------------------------

OUT_PREFIX="${IMPUTATION_DIR}/GWAS_allchr"

MERGE_LIST="${OUT_PREFIX}_merge_list.txt"
MERGED_QC="${OUT_PREFIX}_merged_qc"      # genome-wide QC'd pgen (all chr, all passing variants)
PRUNE_OUT="${OUT_PREFIX}_prune"
PCA_OUT="${OUT_PREFIX}_pca"
PCA_EIGENVEC="${PCA_OUT}.eigenvec"

OUT="${IMPUTATION_DIR}/GWAS_allchr_PCA"
RESULT="${OUT}.PHENO.glm.logistic.hybrid"

PNG="${IMPUTATION_DIR}/GWAS_Manhattan_allchr_PCA.png"
PCA_PNG="${IMPUTATION_DIR}/PCA_PC1_PC2_allchr.png"
QQ_PNG="${IMPUTATION_DIR}/GWAS_QQplot_allchr_lambda.png"
LAMBDA_LOG="${OUT}_summary.log"

# ------------------------------------------------------------
# QC / PCA THRESHOLDS -- EDIT AS NEEDED
# ------------------------------------------------------------

RSQ_THRESHOLD=0.8       # minimum imputation R2 (Rsq) to keep a variant, read from chr{N}.info.gz
MAF_THRESHOLD=0.01      # minimum minor allele frequency
HARD_CALL_THRESHOLD=0.4999 # dosage-to-hardcall rounding used ONLY for HWE/MAF/PCA bookkeeping (must be < 0.5)
HWE_THRESHOLD=1e-6      # HWE p-value threshold (plink2 tests controls only when case/control pheno is loaded)

# NOTE: --geno / --mind (variant/sample call-rate filters) are deliberately
# NOT applied here. They operate on hardcalled genotypes, and plink2's
# default hard-call threshold (dosage must be within 0.1 of 0/1/2) marks a
# large fraction of imputed dosages as "missing" for every sample -- this is
# what caused a previous run to drop all samples at --mind. Sample and
# variant call-rate QC belongs on the pre-imputation genotyped array data,
# not on post-imputation dosages. If you specifically want to flag
# poorly-imputed samples, do it via per-sample mean R2 / average dosage
# certainty, not hardcall missingness.

PRUNE_WINDOW=200        # LD pruning window (kb-equivalent SNP count window)
PRUNE_STEP=50           # LD pruning step size
PRUNE_R2=0.2             # LD pruning r2 threshold
PCA_MAF=0.05             # min MAF for variants used in PCA/pruning

NUM_PCS=10               # number of PCs to compute and use as covariates
COVAR_RANGE="PC1-PC10"   # must match NUM_PCS above

# =============================================================
# PRODUCE PHENOTYPE FILE FOR MICHIGAN GWAS (genome-wide, unchanged)
# =============================================================

# ============================================================
# BUILD PHENOTYPE + GENETIC SEX FROM FINAL MATCHED COHORT
# ============================================================

echo ""
echo "============================================================"
echo "BUILDING FINAL PHENOTYPE AND GENETIC-SEX COVARIATE"
echo "============================================================"

if [[ ! -s "${FINAL_PSAM}" ]]; then
    echo "ERROR: Final cohort PSAM not found:"
    echo "${FINAL_PSAM}"
    echo ""
    echo "Run 03.qc_matching_imputation_vcf.sh through final SNP QC first."
    exit 1
fi

Rscript - \
    "${FINAL_PSAM}" \
    "${PHENO}" \
    "${SEX_COVAR}" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

PSAM <- args[1]
PHENO_FILE <- args[2]
SEX_FILE <- args[3]

psam <- read.table(
    PSAM,
    header = TRUE,
    check.names = FALSE,
    comment.char = "",
    stringsAsFactors = FALSE
)

if ("#FID" %in% names(psam)) {
    names(psam)[names(psam) == "#FID"] <- "FID"
}

required <- c(
    "FID",
    "IID",
    "SEX",
    "PHENO1"
)

missing <- setdiff(required, names(psam))

if (length(missing) > 0) {
    stop(
        paste(
            "Final PSAM is missing:",
            paste(missing, collapse = ", ")
        )
    )
}

psam$FID <- as.character(psam$FID)
psam$IID <- as.character(psam$IID)

sample_key <- paste(
    psam$FID,
    psam$IID,
    sep = "_"
)

if (anyDuplicated(sample_key)) {
    stop("Duplicate FID_IID sample IDs found in final PSAM.")
}

if (!all(psam$PHENO1 %in% c(1, 2))) {
    bad <- unique(psam$PHENO1[
        !psam$PHENO1 %in% c(1, 2)
    ])

    stop(
        paste(
            "Unexpected PHENO1 values:",
            paste(bad, collapse = ", ")
        )
    )
}

# ------------------------------------------------------------
# PHENOTYPE
#
# Preserve the existing case/control definition:
#   PHENO1 = 1 -> control
#   PHENO1 = 2 -> case
#
# Michigan/GWAS uses FID_IID as IID.
# ------------------------------------------------------------

pheno <- data.frame(
    FID = 0,
    IID = sample_key,
    PHENO = psam$PHENO1
)

write.table(
    pheno,
    PHENO_FILE,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# GENETIC SEX
#
# PLINK coding:
#   1 = male
#   2 = female
#   0 = unknown
# ------------------------------------------------------------

sex <- data.frame(
    FID = 0,
    IID = sample_key,
    GENETIC_SEX = ifelse(
        psam$SEX %in% c(1, 2),
        psam$SEX,
        0
    )
)

write.table(
    sex,
    SEX_FILE,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\nFinal cohort:\n")
cat("  Samples:", nrow(psam), "\n")

cat("\nPhenotype:\n")
print(table(psam$PHENO1))

cat("\nGenetic sex:\n")
print(
    table(
        sex$GENETIC_SEX,
        useNA = "ifany"
    )
)

cat("\nOutput files:\n")
cat("  ", PHENO_FILE, "\n")
cat("  ", SEX_FILE, "\n")

RSCRIPT

echo ""
echo "Phenotype file:"
echo "${PHENO}"

echo ""
echo "Genetic-sex covariate:"
echo "${SEX_COVAR}"

echo ""
echo "Phenotype preview:"
head "${PHENO}"

echo ""
echo "Genetic-sex preview:"
head "${SEX_COVAR}"

echo ""
echo "============================================================"
echo "CHECKING PHENOTYPE FILE"
echo "============================================================"

ls -lh "${PHENO}"

# ============================================================
# PER-CHROMOSOME LOOP: R2 KEEP-LIST -> IMPORT -> MAF/HWE QC
# ============================================================

QCD_PREFIXES=()

for CHR in ${CHROMS}; do

    VCF="${IMPUTATION_DIR}/unzipped/chr${CHR}.dose.vcf.gz"
    INFO_GZ="${IMPUTATION_DIR}/unzipped/chr${CHR}.info.gz"

    CHR_OUT="${OUT_PREFIX}_chr${CHR}"
    RSQ_KEEP_LIST="${CHR_OUT}_rsq_keep.snplist"
    STEP1_RSQ="${CHR_OUT}_step1_rsq"
    STEP2_QC="${CHR_OUT}_step2_qc"

    echo ""
    echo "============================================================"
    echo "CHR ${CHR}: CHECKING INPUTS"
    echo "============================================================"

    if [[ ! -f "${VCF}" || ! -f "${INFO_GZ}" ]]; then
        echo "SKIPPED chr${CHR}: missing ${VCF} or ${INFO_GZ}"
        continue
    fi

    ls -lh "${VCF}"
    ls -lh "${INFO_GZ}"

    # --------------------------------------------------------
    # STEP 0 -- BUILD R2 KEEP-LIST FROM MINIMAC INFO FILE
    # --------------------------------------------------------
    # chr{N}.info.gz carries one line per variant with columns:
    #   CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO
    # where INFO contains ";"-delimited key=value pairs including R2=.
    # We pull R2 out of that INFO string and keep only variants with
    # R2 >= RSQ_THRESHOLD, writing IDs in the SAME "chrom:pos:ref:alt"
    # format that --set-all-var-ids '@:#:$r:$a' will assign to the VCF
    # variants during import below -- so this list can be used directly
    # with plink2 --extract there.

    echo ""
    echo "============================================================"
    echo "CHR ${CHR} STEP 0: BUILDING R2 >= ${RSQ_THRESHOLD} KEEP LIST FROM $(basename "${INFO_GZ}")"
    echo "============================================================"

    zcat "${INFO_GZ}" | awk -F'\t' -v thr="${RSQ_THRESHOLD}" '
    /^#/ { next }  # skip ##meta lines and the #CHROM header row
    {
        chrom = $1
        pos   = $2
        ref   = $4
        alt   = $5
        info  = $8

        r2 = ""
        n = split(info, fields, ";")
        for (i = 1; i <= n; i++) {
            if (fields[i] ~ /^R2=/) {
                split(fields[i], kv, "=")
                r2 = kv[2]
            }
        }

        if (r2 != "" && r2 + 0 >= thr) {
            print chrom ":" pos ":" ref ":" alt
        }
    }' > "${RSQ_KEEP_LIST}"

    N_KEEP=$(wc -l < "${RSQ_KEEP_LIST}")
    echo "CHR ${CHR}: variants passing R2 >= ${RSQ_THRESHOLD}: ${N_KEEP}"

    if [[ "${N_KEEP}" -eq 0 ]]; then
        echo "SKIPPED chr${CHR}: no variants passed R2 >= ${RSQ_THRESHOLD}."
        continue
    fi

    # --------------------------------------------------------
    # STEP 1 -- IMPORT VCF + APPLY R2 KEEP-LIST
    # --------------------------------------------------------

    echo ""
    echo "============================================================"
    echo "CHR ${CHR} STEP 1: IMPORTING VCF + EXTRACTING R2-QC'D VARIANTS"
    echo "============================================================"

    plink2 \
        --vcf "${VCF}" dosage=DS \
        --set-all-var-ids '@:#:$r:$a' \
        --new-id-max-allele-len 100 missing \
        --extract "${RSQ_KEEP_LIST}" \
        --hard-call-threshold "${HARD_CALL_THRESHOLD}" \
        --make-pgen \
        --out "${STEP1_RSQ}"

    # --------------------------------------------------------
    # STEP 2 -- STANDARD VARIANT QC
    # --------------------------------------------------------
    # - dedupe any variant IDs that collide after renaming
    # - MAF filter
    # - HWE filter -- with PHENO loaded, plink2 tests HWE in
    #   controls only, which is the recommended approach for
    #   case/control GWAS (avoids discarding true disease variants)
    # (no --geno / --mind here -- see note above)

    echo ""
    echo "============================================================"
    echo "CHR ${CHR} STEP 2: MAF / HWE(controls) QC"
    echo "============================================================"

    plink2 \
        --pfile "${STEP1_RSQ}" \
        --pheno "${PHENO}" \
        --pheno-name PHENO \
        --rm-dup exclude-all \
        --maf "${MAF_THRESHOLD}" \
        --hwe "${HWE_THRESHOLD}" \
        --make-pgen \
        --out "${STEP2_QC}"

    if [[ ! -f "${STEP2_QC}.pgen" ]]; then
        echo "SKIPPED chr${CHR}: post-imputation QC step failed to produce output."
        tail -50 "${STEP2_QC}.log" || true
        continue
    fi

    echo "CHR ${CHR}: QC'd variant set:"
    wc -l "${STEP2_QC}.pvar"

    QCD_PREFIXES+=("${STEP2_QC}")

done

if [[ "${#QCD_PREFIXES[@]}" -eq 0 ]]; then
    echo ""
    echo "ERROR: no chromosomes produced a usable QC'd variant set. Aborting."
    exit 1
fi

echo ""
echo "============================================================"
echo "CHROMOSOMES PASSING QC: ${#QCD_PREFIXES[@]} / 22"
echo "============================================================"
printf '%s\n' "${QCD_PREFIXES[@]}"

# ============================================================
# MERGE PER-CHROMOSOME QC'D FILESETS INTO ONE GENOME-WIDE PGEN
# ============================================================

if [[ "${#QCD_PREFIXES[@]}" -eq 1 ]]; then

    # Only one chromosome passed QC -- nothing to merge, just use it directly.
    echo ""
    echo "Only one chromosome passed QC; skipping merge step."
    MERGED_QC="${QCD_PREFIXES[0]}"

else

    echo ""
    echo "============================================================"
    echo "MERGING ${#QCD_PREFIXES[@]} QC'D CHROMOSOME FILESETS -> GENOME-WIDE PGEN"
    echo "============================================================"

    printf '%s\n' "${QCD_PREFIXES[@]}" > "${MERGE_LIST}"

    plink2 \
        --pmerge-list "${MERGE_LIST}" \
        --make-pgen \
        --out "${MERGED_QC}"

    if [[ ! -f "${MERGED_QC}.pgen" ]]; then
        echo ""
        echo "ERROR: genome-wide merge failed to produce output."
        tail -50 "${MERGED_QC}.log"
        exit 1
    fi

fi

echo ""
echo "Genome-wide QC'd variant set:"
wc -l "${MERGED_QC}.pvar"

# ============================================================
# STEP 3 -- LD PRUNING + PCA FOR POPULATION STRATIFICATION
# (genome-wide, computed once on the merged chr1-22 pgen)
# ============================================================

echo ""
echo "============================================================"
echo "STEP 3: LD PRUNING FOR PCA (GENOME-WIDE)"
echo "============================================================"

plink2 \
    --pfile "${MERGED_QC}" \
    --maf "${PCA_MAF}" \
    --indep-pairwise "${PRUNE_WINDOW}" "${PRUNE_STEP}" "${PRUNE_R2}" \
    --out "${PRUNE_OUT}"

echo ""
echo "============================================================"
echo "STEP 3b: RUNNING PCA (${NUM_PCS} PCs) ON PRUNED GENOME-WIDE VARIANTS"
echo "============================================================"

plink2 \
    --pfile "${MERGED_QC}" \
    --extract "${PRUNE_OUT}.prune.in" \
    --pca "${NUM_PCS}" \
    --out "${PCA_OUT}"

if [[ ! -f "${PCA_EIGENVEC}" ]]; then

    echo ""
    echo "ERROR: PCA did not produce an eigenvec file."

    tail -50 "${PCA_OUT}.log"

    exit 1

fi

# plink2 writes the eigenvec header as "#FID IID PC1 PC2 ..." when it has
# real family IDs, or "#IID PC1 PC2 ..." when it doesn't (e.g. VCF import
# with no --double-id/--const-fid). Either way, strip the leading '#' so
# downstream tools (and --covar) treat it as a normal column header.
sed -i '1s/^#//' "${PCA_EIGENVEC}"

echo ""
echo "PCA complete:"
ls -lh "${PCA_EIGENVEC}"


# ============================================================
# VALIDATE FINAL GWAS SAMPLE IDs
# ============================================================

echo ""
echo "============================================================"
echo "VALIDATING GWAS SAMPLE IDS"
echo "============================================================"

Rscript - \
    "${MERGED_QC}.psam" \
    "${PHENO}" \
    "${SEX_COVAR}" \
    "${PCA_EIGENVEC}" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

read_table <- function(file) {

    x <- read.table(
        file,
        header = TRUE,
        check.names = FALSE,
        comment.char = "",
        stringsAsFactors = FALSE
    )

    if ("#FID" %in% names(x)) {
        names(x)[names(x) == "#FID"] <- "FID"
    }

    if (!all(c("FID", "IID") %in% names(x))) {
        stop(
            paste(
                "Missing FID/IID in:",
                file
            )
        )
    }

    x$FID <- as.character(x$FID)
    x$IID <- as.character(x$IID)

    x
}

GENO <- read_table(args[1])
PHENO <- read_table(args[2])
SEX <- read_table(args[3])
PCA <- read_table(args[4])

key <- function(x) {
    paste(
        x$FID,
        x$IID,
        sep = "\t"
    )
}

G <- key(GENO)
P <- key(PHENO)
S <- key(SEX)
C <- key(PCA)

cat("Genotype samples:      ", length(G), "\n")
cat("Phenotype samples:     ", length(P), "\n")
cat("Sex covariate samples: ", length(S), "\n")
cat("PCA samples:           ", length(C), "\n")

if (anyDuplicated(G))
    stop("Duplicate genotype sample IDs.")

if (anyDuplicated(P))
    stop("Duplicate phenotype sample IDs.")

if (anyDuplicated(S))
    stop("Duplicate sex-covariate sample IDs.")

if (anyDuplicated(C))
    stop("Duplicate PCA sample IDs.")

missing_pheno <- !G %in% P
missing_sex   <- !G %in% S
missing_pca   <- !G %in% C

cat(
    "Missing phenotype:     ",
    sum(missing_pheno),
    "\n"
)

cat(
    "Missing genetic sex:   ",
    sum(missing_sex),
    "\n"
)

cat(
    "Missing PCA:           ",
    sum(missing_pca),
    "\n"
)

if (any(missing_pheno))
    stop("Some GWAS genotype samples have no phenotype.")

if (any(missing_sex))
    stop("Some GWAS genotype samples have no genetic-sex record.")

if (any(missing_pca))
    stop("Some GWAS genotype samples have no PCA covariates.")

cat("\nFINAL SAMPLE-ID VALIDATION: PASS\n")

RSCRIPT

# ============================================================
# STEP 4 -- GENOME-WIDE GWAS WITH PCA COVARIATES
# ============================================================

echo ""
echo "============================================================"
echo "STEP 4: RUNNING GENOME-WIDE (CHR1-22) GWAS WITH ${COVAR_RANGE} AS COVARIATES"
echo "============================================================"

plink2 \
    --pfile "${MERGED_QC}" \
    --pheno "${PHENO}" \
    --pheno-name PHENO \
    --covar "${PCA_EIGENVEC}" \
    --covar-name "${COVAR_RANGE}" \
    --covar "${SEX_COVAR}" \
    --covar-name GENETIC_SEX \
    --covar-variance-standardize \
    --glm hide-covar firth-fallback \
    --out "${OUT}"

# ============================================================
# CHECK RESULT
# ============================================================

if [[ ! -f "${RESULT}" ]]; then

    echo ""
    echo "ERROR: GWAS output was not created."

    tail -50 "${OUT}.log"

    exit 1

fi

echo ""
echo "GWAS completed:"
ls -lh "${RESULT}"

# ============================================================
# LAMBDA GC + SUMMARY
# ============================================================

echo ""
echo "============================================================"
echo "GWAS SUMMARY"
echo "============================================================"

Rscript - <<EOF

library(data.table)

gwas <- fread(
    "${RESULT}",
    na.strings = c(".", "NA", "")
)

if ("#CHROM" %in% names(gwas)) {
    setnames(
        gwas,
        "#CHROM",
        "CHROM"
    )
}

gwas[
    ,
    P := as.numeric(P)
]

gwas <- gwas[
    TEST == "ADD" &
    !is.na(P) &
    is.finite(P) &
    P > 0 &
    P <= 1
]

chisq <- qchisq(
    1 - gwas\$P,
    df = 1
)

lambda_gc <- median(chisq) /
    qchisq(
        0.5,
        df = 1
    )

summary_lines <- c(
    "============================================",
    "GENOME-WIDE (CHR1-22) GWAS (QC + PCA COVARIATES)",
    "============================================",
    "",
    paste("Variants:", nrow(gwas)),
    paste("Lambda GC:", lambda_gc),
    paste("P < 5e-8:", sum(gwas\$P < 5e-8)),
    paste("P < 1e-6:", sum(gwas\$P < 1e-6)),
    paste("P < 1e-4:", sum(gwas\$P < 1e-4)),
    paste("P < 0.001:", sum(gwas\$P < 0.001)),
    ""
)

cat("\n")
cat(paste(summary_lines, collapse = "\n"))
cat("\n")

cat("\nTop 20 associations:\n\n")

# Avoid assuming a specific OR/SE column name; include MAC alongside
# P so low-allele-count hits are visible at a glance.
cols <- intersect(
    c(
        "CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "A1_FREQ",
        "OBS_CT",
        "MAC",
        "OR",
        "Z_STAT",
        "P"
    ),
    names(gwas)
)

top20 <- gwas[
    order(P),
    ..cols
][
    1:min(20, .N)
]

print(top20)

# Persist lambda GC + top hits to a log file so this survives beyond
# terminal scrollback and doesn't require re-running plink2 to see again.
con <- file("${LAMBDA_LOG}", open = "a")
writeLines(
    c(
        paste("Run timestamp:", format(Sys.time())),
        summary_lines,
        "Top 20 associations:"
    ),
    con
)
write.table(
    top20,
    con,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
writeLines(c("", ""), con)
close(con)

cat("\nSummary appended to: ${LAMBDA_LOG}\n")

EOF

# ============================================================
# PCA DIAGNOSTIC PLOT (PC1 vs PC2, colored by phenotype)
# ============================================================

echo ""
echo "============================================================"
echo "CREATING PCA DIAGNOSTIC PLOT"
echo "============================================================"

Rscript - <<EOF

library(data.table)
library(ggplot2)

pca <- fread("${PCA_EIGENVEC}")
pheno <- fread("${PHENO}")

# plink2 omits FID from --pca output when the input had no real
# family IDs (e.g. VCF import without --double-id/--const-fid) -- so
# the eigenvec header can be either "IID PC1 PC2 ..." or
# "FID IID PC1 PC2 ...". Detect which columns actually exist in both
# files and merge on those, instead of hardcoding c("FID","IID").

merge_cols <- intersect(c("FID", "IID"), names(pca))

if (length(merge_cols) == 0) {
    stop("Neither FID nor IID found in PCA eigenvec file -- check header.")
}

cat("Merging PCA and phenotype on:", paste(merge_cols, collapse = ", "), "\n")

pca <- merge(
    pca,
    pheno,
    by = merge_cols,
    all.x = TRUE
)

pca[
    ,
    PHENO := factor(PHENO)
]

p <- ggplot(
    pca,
    aes(
        x = PC1,
        y = PC2,
        color = PHENO
    )
) +

    geom_point(
        alpha = 0.7,
        size = 1.2
    ) +

    labs(
        x = "PC1",
        y = "PC2",
        color = "Phenotype",
        title = "PCA: PC1 vs PC2 (genome-wide, chr1-22)"
    ) +

    theme_classic() +

    theme(
        plot.title =
            element_text(
                hjust = 0.5,
                face = "bold"
            )
    )

ggsave(
    "${PCA_PNG}",
    p,
    width = 7,
    height = 6,
    units = "in",
    dpi = 300
)

cat(
    "\nPCA plot created:\n",
    "${PCA_PNG}",
    "\n"
)

EOF

# ============================================================
# MANHATTAN PLOT (genome-wide, chr1-22)
# ============================================================
# Unchanged from the chr1-only version -- this code already groups by
# CHROM and computes cumulative offsets per chromosome, so it plots
# multiple chromosomes correctly with no modification needed.

echo ""
echo "============================================================"
echo "CREATING MANHATTAN PLOT"
echo "============================================================"

Rscript - <<EOF

library(data.table)
library(ggplot2)

gwas <- fread(
    "${RESULT}",
    na.strings = c(".", "NA", "")
)

if ("#CHROM" %in% names(gwas)) {
    setnames(
        gwas,
        "#CHROM",
        "CHROM"
    )
}

gwas[
    ,
    CHROM := as.integer(CHROM)
]

gwas[
    ,
    POS := as.numeric(POS)
]

gwas[
    ,
    P := as.numeric(P)
]

gwas <- gwas[
    TEST == "ADD" &
    !is.na(P) &
    is.finite(P) &
    P > 0 &
    P <= 1 &
    !is.na(POS)
]

setorder(
    gwas,
    CHROM,
    POS
)

chr_lengths <- gwas[
    ,
    .(
        chr_len = max(
            POS,
            na.rm = TRUE
        )
    ),
    by = CHROM
]

chr_lengths[
    ,
    offset := cumsum(
        shift(
            chr_len,
            fill = 0
        )
    )
]

gwas <- merge(
    gwas,
    chr_lengths[
        ,
        .(
            CHROM,
            offset
        )
    ],
    by = "CHROM",
    sort = FALSE
)

gwas[
    ,
    BPcum := POS + offset
]

gwas[
    ,
    logP := -log10(P)
]

axis_df <- gwas[
    ,
    .(
        center =
            (
                min(BPcum) +
                max(BPcum)
            ) / 2
    ),
    by = CHROM
]

p <- ggplot(
    gwas,
    aes(
        x = BPcum,
        y = logP
    )
) +

    geom_point(
        size = 0.6,
        alpha = 0.7
    ) +

    geom_hline(
        yintercept = -log10(5e-8),
        linetype = "dashed"
    ) +

    scale_x_continuous(
        breaks = axis_df\$center,
        labels = axis_df\$CHROM
    ) +

    labs(
        x = "Chromosome",
        y = expression(-log[10](P)),
        title = "Genome-wide GWAS (chr1-22, QC + PCA covariates)"
    ) +

    theme_classic() +

    theme(
        plot.title =
            element_text(
                hjust = 0.5,
                face = "bold"
            )
    )

ggsave(
    "${PNG}",
    p,
    width = 12,
    height = 6,
    units = "in",
    dpi = 300
)

cat(
    "\nManhattan plot created:\n",
    "${PNG}",
    "\n"
)

EOF

# ============================================================
# QQ PLOT WITH LAMBDA GC ANNOTATED
# ============================================================
# NOTE: 'expected' is sorted ascending here (sort(-log10(ppoints(n)))),
# to match 'observed' (also ascending). ppoints(n) itself is ascending,
# so -log10(ppoints(n)) alone would be descending -- pairing that
# directly against ascending 'observed' silently reverses the expected
# axis and produces a QQ plot that curves the wrong way. Sorting fixes it.

echo ""
echo "============================================================"
echo "CREATING QQ PLOT (LAMBDA GC)"
echo "============================================================"

Rscript - <<EOF

library(data.table)
library(ggplot2)

gwas <- fread(
    "${RESULT}",
    na.strings = c(".", "NA", "")
)

if ("#CHROM" %in% names(gwas)) {
    setnames(gwas, "#CHROM", "CHROM")
}

gwas[, P := as.numeric(P)]

gwas <- gwas[
    TEST == "ADD" &
    !is.na(P) &
    is.finite(P) &
    P > 0 &
    P <= 1
]

if (nrow(gwas) == 0) {
    stop("No usable ADD-test rows with valid P-values for QQ plot.")
}

chisq <- qchisq(1 - gwas\$P, df = 1)
lambda_gc <- median(chisq) / qchisq(0.5, df = 1)

n <- nrow(gwas)
qq_dt <- data.table(
    observed = sort(-log10(gwas\$P)),
    expected = sort(-log10(ppoints(n)))
)

lambda_label <- sprintf("lambda[GC] == %.3f", lambda_gc)

p <- ggplot(
    qq_dt,
    aes(x = expected, y = observed)
) +

    geom_point(size = 0.6, alpha = 0.5) +

    geom_abline(
        intercept = 0,
        slope = 1,
        color = "red",
        linetype = "dashed"
    ) +

    annotate(
        "text",
        x = -Inf,
        y = Inf,
        hjust = -0.1,
        vjust = 1.5,
        label = lambda_label,
        parse = TRUE,
        size = 5
    ) +

    labs(
        x = expression(Expected ~ -log[10](P)),
        y = expression(Observed ~ -log[10](P)),
        title = "Genome-wide GWAS QQ plot (chr1-22, QC + PCA covariates)"
    ) +

    theme_classic() +

    theme(
        plot.title = element_text(hjust = 0.5, face = "bold")
    )

ggsave(
    "${QQ_PNG}",
    p,
    width = 6,
    height = 6,
    units = "in",
    dpi = 300
)

cat(
    "\nQQ plot (lambda GC =",
    round(lambda_gc, 4),
    ") created:\n",
    "${QQ_PNG}",
    "\n"
)

EOF

# ============================================================
# FINAL
# ============================================================

echo ""
echo "============================================================"
echo "COMPLETE"
echo "============================================================"

echo ""
echo "Chromosomes passing QC and included:"
printf '%s\n' "${QCD_PREFIXES[@]}"

echo ""
echo "Genome-wide QC'd variant set:"
ls -lh "${MERGED_QC}.pgen" "${MERGED_QC}.pvar" "${MERGED_QC}.psam"

echo ""
echo "PCA eigenvectors (genome-wide):"
ls -lh "${PCA_EIGENVEC}"

echo ""
echo "GWAS (genome-wide):"
ls -lh "${RESULT}"

echo ""
echo "Lambda GC / top-hits log:"
ls -lh "${LAMBDA_LOG}"

echo ""
echo "Manhattan:"
ls -lh "${PNG}"

echo ""
echo "QQ plot (lambda GC):"
ls -lh "${QQ_PNG}"

echo ""
echo "PCA plot:"
ls -lh "${PCA_PNG}"

echo ""
echo "DONE"