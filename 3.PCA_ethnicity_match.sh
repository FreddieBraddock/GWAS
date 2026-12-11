#!/bin/bash

set -euo pipefail

###############################################################################
# RESUMABLE GWAS PROCESSING + ETHNICITY MATCHING + IMPUTATION VCF PIPELINE
# (CORRECTED VERSION 3)
#
# Workflow:
#
# merged
#   ↓
# stage01_merged
#   ↓
# stage02_SNP_QC
#   ↓
# stage03_unique_variant_IDs
#   ↓
# stage04_deduplicated
#   ↓
# stage05_normalized
#   ↓
# stage06_pruned (LD pruning + high-LD region exclusion)
#   ↓
# unrelated sample set (--king-cutoff)
#   ↓
# PCA on unrelated + pruned subset, projected onto full cohort
#   ↓
# ethnicity matching using PC1 + PC2
#   ↓
# final ethnicity-matched cohort
#   ↓
# final SNP QC on ethnicity-matched cohort
#   ↓
# chr1–22 VCFs
#   ↓
# bcftools fixref
#
# The script is designed to be safely rerun.
#
# Completed stages are skipped based on ".done" marker files AND expected
# output files.
#
# IMPORTANT PCA FIX:
#
# PLINK2 --score writes a .sscore file containing metadata columns followed by
# PC1_AVG ... PC10_AVG. The previous version incorrectly extracted columns
# 5-14, which caused NAMED_ALLELE_DOSAGE_SUM to become PC1 and shifted every
# actual PC by one column.
#
# This version does NOT rely on hard-coded .sscore column numbers. It reads
# the .sscore header and explicitly locates PC1_AVG ... PC10_AVG.
#
# The PCA .eigenvec.allele layout is also checked before --score is run.
#
# RESUMABILITY FIX:
#
# pfile_exists(), stage_done(), and mark_done() use exact filenames rather than
# quoted wildcards. The previous quoted-wildcard implementation could treat
# "*" literally.
###############################################################################


###############################################################################
# PATHS
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"

MERGED="${BASE}/merged"

REF="/home/fbraddock/nas/FreddieBraddock/WGS/reference/hg19_nochr.fa"

MATCH_DIR="${BASE}/2_PCA_ethnicity_match"

OUT_DIR="${BASE}/3_PCA_ethnicity_match"

STAGE_DIR="${OUT_DIR}/stages"

VCF_DIR="${OUT_DIR}/imputation_vcf"

FIXED_DIR="${VCF_DIR}/fixed"

DONE_DIR="${STAGE_DIR}/done_markers"


###############################################################################
# RUNTIME OPTIONS
###############################################################################

# Number of threads for plink2 calls.
THREADS=36

# Set to "true" to run explicit sample-level QC.
RUN_SAMPLE_QC=false

# Random seed used to shuffle case processing order in the matching step.
MATCH_SEED=12345

# Optional HWE threshold.
# HWE_THRESHOLD=1e-6


###############################################################################
# CREATE DIRECTORIES
###############################################################################

mkdir -p "${MATCH_DIR}"
mkdir -p "${OUT_DIR}"
mkdir -p "${STAGE_DIR}"
mkdir -p "${VCF_DIR}"
mkdir -p "${FIXED_DIR}"
mkdir -p "${DONE_DIR}"


###############################################################################
# STAGE FILE PREFIXES
###############################################################################

STAGE01="${STAGE_DIR}/stage01_merged"

STAGE02="${STAGE_DIR}/stage02_SNP_QC"

STAGE02B="${STAGE_DIR}/stage02b_sample_QC"

STAGE03="${STAGE_DIR}/stage03_unique_variant_IDs"

STAGE04="${STAGE_DIR}/stage04_deduplicated"

STAGE05="${STAGE_DIR}/stage05_normalized"

STAGE06_PRUNE="${STAGE_DIR}/stage06_pruned"


###############################################################################
# HIGH-LD / LONG-RANGE LD REGIONS (hg19)
###############################################################################

HIGH_LD_REGIONS="${STAGE_DIR}/high_LD_regions_hg19.txt"

if [[ ! -s "${HIGH_LD_REGIONS}" ]]; then

    cat > "${HIGH_LD_REGIONS}" <<'REGIONS'
1   48000000    52000000
2   86000000    100500000
2   134500000   138000000
2   183000000   190000000
3   47500000    50000000
3   83500000    87000000
3   89000000    97500000
5   44500000    50500000
5   98000000    100500000
5   129000000   132000000
5   135500000   138500000
6   25500000    33500000
6   57000000    64000000
6   140000000   142500000
7   55000000    66000000
8   8000000     12000000
8   43000000    50000000
8   112000000   115000000
10  37000000    43000000
11  46000000    57000000
11  87500000    90500000
12  33000000    40000000
12  109500000   112000000
20  32000000    34500000
REGIONS

fi


###############################################################################
# PCA
###############################################################################

PCA_UNRELATED_PREFIX="${OUT_DIR}/unrelated_subset_PCA"

PCA_PREFIX="${OUT_DIR}/final_cohort_PCA"

PCA_EIGENVEC="${PCA_PREFIX}.eigenvec"

PCA_EIGENVAL="${PCA_UNRELATED_PREFIX}.eigenval"

UNRELATED_KEEP="${OUT_DIR}/unrelated_samples.king.cutoff.in.id"

PCA_UNRELATED_ACOUNT="${PCA_UNRELATED_PREFIX}.acount"

PCA_UNRELATED_ALLELE="${PCA_UNRELATED_PREFIX}.eigenvec.allele"


###############################################################################
# MATCHING
###############################################################################

MATCH_FILE="${MATCH_DIR}/case_control_matches.tsv"

KEEP_FILE="${MATCH_DIR}/matched_keep.txt"


###############################################################################
# FINAL DATASET
###############################################################################

FINAL="${OUT_DIR}/final_ethnicity_matched"

FINAL_SNPQC="${OUT_DIR}/final_ethnicity_matched_SNP_QC"


###############################################################################
# FINAL PCA PLOT
###############################################################################

PCA_PLOT="${OUT_DIR}/final_cohort_PCA_PC1_PC2.png"


###############################################################################
# HELPER FUNCTIONS
###############################################################################

# Check whether a complete PLINK2 PFILE exists.
#
# The argument is the PFILE prefix.
#
# Example:
#   pfile_exists "${STAGE05}"
#
pfile_exists() {
    [[ -f "${1}.pgen" &&
       -f "${1}.pvar" &&
       -f "${1}.psam" ]]
}


# Check whether a stage has a .done marker.
#
# Example:
#   stage_done "stage01"
#
stage_done() {
    [[ -f "${DONE_DIR}/${1}.done" ]]
}


# Mark a stage as completed.
mark_done() {
    touch "${DONE_DIR}/${1}.done"
}


###############################################################################
# STEP 1
# Convert merged PLINK1 dataset to PLINK2 PFILE
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: Convert merged dataset to PFILE"
echo "============================================================"

if stage_done "stage01" && pfile_exists "${STAGE01}"; then

    echo "stage01_merged already exists."
    echo "Skipping Step 1."

else

    echo "Creating stage01_merged..."

    plink2 \
        --bfile "${MERGED}" \
        --make-pgen \
        --out "${STAGE01}"

    if ! pfile_exists "${STAGE01}"; then
        echo "ERROR: Step 1 did not produce a complete PFILE:"
        echo "${STAGE01}"
        exit 1
    fi

    mark_done "stage01"

fi


###############################################################################
# STEP 2
# Basic SNP QC
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: SNP QC"
echo "============================================================"

if stage_done "stage02" && pfile_exists "${STAGE02}"; then

    echo "stage02_SNP_QC already exists."
    echo "Skipping Step 2."

else

    echo "Running SNP QC..."

    plink2 \
        --pfile "${STAGE01}" \
        --maf 0.01 \
        --geno 0.05 \
        --max-alleles 2 \
        --make-pgen \
        --out "${STAGE02}"

    if ! pfile_exists "${STAGE02}"; then
        echo "ERROR: Step 2 did not produce a complete PFILE:"
        echo "${STAGE02}"
        exit 1
    fi

    mark_done "stage02"

fi


###############################################################################
# STEP 2B
# Optional sample-level QC
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2B: Sample QC (mind / het / sex check)"
echo "============================================================"

if [[ "${RUN_SAMPLE_QC}" != "true" ]]; then

    echo "RUN_SAMPLE_QC=false — assuming sample-level QC was already done upstream."
    echo "Skipping Step 2B."

    SAMPLE_QC_INPUT="${STAGE02}"

elif stage_done "stage02b" && pfile_exists "${STAGE02B}"; then

    echo "stage02b_sample_QC already exists."
    echo "Skipping Step 2B."

    SAMPLE_QC_INPUT="${STAGE02B}"

else

    echo "Running sample missingness filter..."

    plink2 \
        --pfile "${STAGE02}" \
        --mind 0.05 \
        --make-pgen \
        --out "${STAGE02B}_mind"

    echo "Checking heterozygosity for outlier removal..."

    plink2 \
        --pfile "${STAGE02B}_mind" \
        --het \
        --out "${STAGE02B}_het"

    Rscript - "${STAGE02B}_het.het" "${STAGE02B}_het_outliers.txt" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

het <- read.table(args[1], header = TRUE)

m <- mean(het$F)

s <- sd(het$F)

outliers <- het[
    abs(het$F - m) > 3 * s,
    c("FID", "IID")
]

write.table(
    outliers,
    args[2],
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE,
    sep = "\t"
)

cat(
    "Heterozygosity outliers flagged:",
    nrow(outliers),
    "\n"
)

RSCRIPT

    echo "Removing heterozygosity outliers and running sex check..."

    plink2 \
        --pfile "${STAGE02B}_mind" \
        --remove "${STAGE02B}_het_outliers.txt" \
        --check-sex \
        --make-pgen \
        --out "${STAGE02B}"

    if ! pfile_exists "${STAGE02B}"; then
        echo "ERROR: Step 2B did not produce a complete PFILE:"
        echo "${STAGE02B}"
        exit 1
    fi

    echo "NOTE: review ${STAGE02B}.sexcheck (or equivalent) manually for sex"
    echo "mismatches before proceeding — this script does not auto-remove them."

    mark_done "stage02b"

    SAMPLE_QC_INPUT="${STAGE02B}"

fi


###############################################################################
# STEP 2C
# Genetic sex inference from directly genotyped X chromosome
#
# Genetic sex is inferred from genotype data only.
# No case/control phenotype or recorded sex is used to make the call.
#
# This runs AFTER optional sample-level QC so that sex inference is performed
# on the samples actually entering the downstream pipeline.
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2C: GENETIC SEX INFERENCE"
echo "============================================================"

STAGE02C="${STAGE_DIR}/stage02c_genetic_sex"
GENETIC_SEX_REPORT="${OUT_DIR}/genetic_sex.tsv"

if stage_done "stage02c" && \
   pfile_exists "${STAGE02C}" && \
   [[ -s "${STAGE02C}.sexcheck" ]] && \
   [[ -s "${GENETIC_SEX_REPORT}" ]]; then

    echo "stage02c_genetic_sex already exists."
    echo "Skipping Step 2C."

else

    echo "Input for genetic sex inference:"
    echo "${SAMPLE_QC_INPUT}"

    if ! pfile_exists "${SAMPLE_QC_INPUT}"; then
        echo "ERROR: genetic-sex input PFILE does not exist:"
        echo "${SAMPLE_QC_INPUT}"
        exit 1
    fi

    echo ""
    echo "Checking for chromosome-X variants..."

    X_COUNT=$(
        awk '
            !/^#/ {
                c=toupper($1)
                if (c=="X" || c=="23" || c=="CHRX")
                    n++
            }
            END { print n+0 }
        ' "${SAMPLE_QC_INPUT}.pvar"
    )

    echo "Chromosome-X variants found: ${X_COUNT}"

    if [[ "${X_COUNT}" -eq 0 ]]; then
        echo "ERROR: No chromosome-X variants found in:"
        echo "${SAMPLE_QC_INPUT}.pvar"
        exit 1
    fi

    echo ""
    echo "Inferring genetic sex from chromosome X..."

    plink2 \
        --pfile "${SAMPLE_QC_INPUT}" \
        --split-par hg19 \
        --impute-sex \
            max-female-xf=0.20 \
            min-male-xf=0.80 \
        --make-pgen \
        --out "${STAGE02C}"

    if ! pfile_exists "${STAGE02C}"; then
        echo "ERROR: Step 2C failed to create:"
        echo "${STAGE02C}"
        exit 1
    fi

    if [[ ! -s "${STAGE02C}.sexcheck" ]]; then
        echo "ERROR: PLINK2 sex-check report was not produced:"
        echo "${STAGE02C}.sexcheck"
        exit 1
    fi

    echo ""
    echo "Creating clean genetic-sex report..."

    Rscript - \
        "${STAGE02C}.sexcheck" \
        "${GENETIC_SEX_REPORT}" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

sexcheck <- read.table(
    args[1],
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

names(sexcheck)[names(sexcheck) == "#FID"] <- "FID"

required <- c(
    "FID",
    "IID",
    "PEDSEX",
    "SNPSEX",
    "STATUS",
    "F"
)

missing <- setdiff(required, names(sexcheck))

if (length(missing) > 0) {
    stop(
        paste(
            "Missing expected columns from PLINK2 .sexcheck:",
            paste(missing, collapse = ", ")
        )
    )
}

sexcheck$GENETIC_SEX <- ifelse(
    sexcheck$SNPSEX == 1,
    "M",
    ifelse(
        sexcheck$SNPSEX == 2,
        "F",
        "UNKNOWN"
    )
)

sexcheck$SEX_DISCORDANT <- (
    sexcheck$PEDSEX %in% c(1, 2) &
    sexcheck$SNPSEX %in% c(1, 2) &
    sexcheck$PEDSEX != sexcheck$SNPSEX
)

out <- sexcheck[
    ,
    c(
        "FID",
        "IID",
        "PEDSEX",
        "SNPSEX",
        "GENETIC_SEX",
        "F",
        "STATUS",
        "SEX_DISCORDANT"
    )
]

write.table(
    out,
    args[2],
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\nGenetic sex summary:\n")
print(table(out$GENETIC_SEX, useNA = "ifany"))

cat("\nSex discordance summary:\n")
print(table(out$SEX_DISCORDANT, useNA = "ifany"))

RSCRIPT

    echo ""
    echo "Genetic sex report:"
    echo "${GENETIC_SEX_REPORT}"

    echo ""
    echo "Raw PLINK2 sex-check:"
    echo "${STAGE02C}.sexcheck"

    echo ""
    echo "IMPORTANT:"
    echo "No samples are automatically removed because of sex discordance."
    echo "Unknown/ambiguous genetic sex is retained."

    mark_done "stage02c"

fi

# From this point onward, carry the genotype-inferred SEX field through
# all downstream PGEN files.
SAMPLE_QC_INPUT="${STAGE02C}"


###############################################################################
# STEP 3
# Assign unique variant IDs
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Unique variant IDs"
echo "============================================================"

if stage_done "stage03" && pfile_exists "${STAGE03}"; then

    echo "stage03_unique_variant_IDs already exists."
    echo "Skipping Step 3."

else

    echo "Assigning unique variant IDs..."

    plink2 \
        --pfile "${SAMPLE_QC_INPUT}" \
        --set-all-var-ids @:#:\$r:\$a \
        --new-id-max-allele-len 100 \
        --make-pgen \
        --out "${STAGE03}"

    if ! pfile_exists "${STAGE03}"; then
        echo "ERROR: Step 3 did not produce a complete PFILE:"
        echo "${STAGE03}"
        exit 1
    fi

    mark_done "stage03"

fi


###############################################################################
# STEP 4
# Remove duplicate variants
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4: Remove duplicate variants"
echo "============================================================"

if stage_done "stage04" && pfile_exists "${STAGE04}"; then

    echo "stage04_deduplicated already exists."
    echo "Skipping Step 4."

else

    echo "Removing duplicate variants..."

    plink2 \
        --pfile "${STAGE03}" \
        --rm-dup exclude-mismatch \
        --make-pgen \
        --out "${STAGE04}"

    if ! pfile_exists "${STAGE04}"; then
        echo "ERROR: Step 4 did not produce a complete PFILE:"
        echo "${STAGE04}"
        exit 1
    fi

    mark_done "stage04"

fi


###############################################################################
# STEP 5
# Duplicate genomic position check
###############################################################################

echo ""
echo "============================================================"
echo "STEP 5: Duplicate-position check"
echo "============================================================"

DUPLICATES=$(
    grep -v "^#" "${STAGE04}.pvar" |
    awk '{print $1":"$2}' |
    sort |
    uniq -d |
    wc -l
)

echo "Duplicate genomic positions: ${DUPLICATES}"


###############################################################################
# STEP 6
# Normalise against hg19
###############################################################################

echo ""
echo "============================================================"
echo "STEP 6: Normalisation against hg19"
echo "============================================================"

if stage_done "stage05" && pfile_exists "${STAGE05}"; then

    echo "stage05_normalized already exists."
    echo "Skipping Step 6."

else

    echo "Normalising variants against hg19..."

    plink2 \
        --pfile "${STAGE04}" \
        --normalize \
        --fa "${REF}" \
        --make-pgen \
        --out "${STAGE05}"

    if ! pfile_exists "${STAGE05}"; then
        echo "ERROR: Step 6 did not produce a complete PFILE:"
        echo "${STAGE05}"
        exit 1
    fi

    mark_done "stage05"

fi


###############################################################################
# STEP 6.5
# LD pruning + high-LD region exclusion
###############################################################################

echo ""
echo "============================================================"
echo "STEP 6.5: LD pruning for PCA"
echo "============================================================"

PRUNE_IN="${STAGE06_PRUNE}.prune.in"

if stage_done "stage06_prune" && [[ -s "${PRUNE_IN}" ]]; then

    echo "Pruned variant list already exists."
    echo "Skipping Step 6.5."

else

    echo "Excluding high-LD regions and pruning..."

    plink2 \
        --pfile "${STAGE05}" \
        --exclude range "${HIGH_LD_REGIONS}" \
        --indep-pairwise 200 50 0.2 \
        --threads "${THREADS}" \
        --out "${STAGE06_PRUNE}"

    if [[ ! -s "${PRUNE_IN}" ]]; then
        echo "ERROR: LD-pruned variant list was not created:"
        echo "${PRUNE_IN}"
        exit 1
    fi

    mark_done "stage06_prune"

fi


###############################################################################
# STEP 6.6
# Relatedness filtering + PCA + projection
###############################################################################

echo ""
echo "============================================================"
echo "STEP 6.6: Relatedness filtering + PCA"
echo "============================================================"
echo ""


###############################################################################
# STEP 6.6a
# Identify unrelated samples
###############################################################################

echo "--- Step 6.6a: Identifying unrelated samples (--king-cutoff) ---"

if stage_done "kingcutoff" && [[ -s "${UNRELATED_KEEP}" ]]; then

    echo "Unrelated sample list already exists."
    echo "Skipping Step 6.6a."

else

    plink2 \
        --pfile "${STAGE05}" \
        --extract "${PRUNE_IN}" \
        --king-cutoff 0.125 \
        --threads "${THREADS}" \
        --out "${OUT_DIR}/unrelated_samples"

    if [[ ! -s "${UNRELATED_KEEP}" ]]; then
        echo "ERROR: expected unrelated-sample keep file not found:"
        echo "${UNRELATED_KEEP}"
        exit 1
    fi

    mark_done "kingcutoff"

fi


###############################################################################
# STEP 6.6b
# PCA on unrelated, pruned subset
###############################################################################

echo ""
echo "--- Step 6.6b: PCA + variant loadings + allele counts ---"

if stage_done "pca_unrelated" &&
   [[ -s "${PCA_UNRELATED_ACOUNT}" &&
      -s "${PCA_UNRELATED_ALLELE}" &&
      -s "${PCA_UNRELATED_PREFIX}.eigenvec" ]]; then

    echo "Unrelated-subset PCA + allele counts already exist."
    echo "Skipping Step 6.6b."

else

    echo "Computing PCA + variant loadings on unrelated, pruned subset..."

    plink2 \
        --pfile "${STAGE05}" \
        --extract "${PRUNE_IN}" \
        --keep "${UNRELATED_KEEP}" \
        --pca approx 10 allele-wts \
        --freq counts \
        --threads "${THREADS}" \
        --out "${PCA_UNRELATED_PREFIX}"

    if [[ ! -s "${PCA_UNRELATED_ACOUNT}" ]]; then
        echo "ERROR: expected allele-count file not found:"
        echo "${PCA_UNRELATED_ACOUNT}"
        exit 1
    fi

    if [[ ! -s "${PCA_UNRELATED_ALLELE}" ]]; then
        echo "ERROR: expected allele-weights file not found:"
        echo "${PCA_UNRELATED_ALLELE}"
        exit 1
    fi

    if [[ ! -s "${PCA_UNRELATED_PREFIX}.eigenvec" ]]; then
        echo "ERROR: expected reference PCA eigenvector file not found:"
        echo "${PCA_UNRELATED_PREFIX}.eigenvec"
        exit 1
    fi

    mark_done "pca_unrelated"

fi


###############################################################################
# STEP 6.6c
# Project PCA onto full cohort
###############################################################################

echo ""
echo "--- Step 6.6c: Projecting PCA onto full cohort (--score) ---"

if stage_done "pca_score" && [[ -s "${PCA_EIGENVEC}" ]]; then

    echo "Projected PCA for full cohort already exists."
    echo "Skipping Step 6.6c."

else

    echo "Checking PCA allele-weight file layout..."

    if [[ ! -s "${PCA_UNRELATED_ALLELE}" ]]; then
        echo "ERROR: PCA allele-weight file does not exist:"
        echo "${PCA_UNRELATED_ALLELE}"
        exit 1
    fi

    ###########################################################################
    # Validate .eigenvec.allele header
    #
    # Expected current layout:
    #
    # #CHROM ID REF ALT PROVISIONAL_REF? A1 PC1 PC2 ... PC10
    #
    # We explicitly check this rather than silently assuming the layout.
    ###########################################################################

    ALLELE_HEADER=$(head -1 "${PCA_UNRELATED_ALLELE}")

    echo ""
    echo "PCA allele-weight header:"
    echo "${ALLELE_HEADER}"
    echo ""

    ALLELE_ID_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "ID")
                    print i
        }' "${PCA_UNRELATED_ALLELE}"
    )

    ALLELE_A1_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "A1")
                    print i
        }' "${PCA_UNRELATED_ALLELE}"
    )

    ALLELE_PC1_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC1")
                    print i
        }' "${PCA_UNRELATED_ALLELE}"
    )

    ALLELE_PC10_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC10")
                    print i
        }' "${PCA_UNRELATED_ALLELE}"
    )

    if [[ -z "${ALLELE_ID_COL}" ]]; then
        echo "ERROR: Could not find ID column in:"
        echo "${PCA_UNRELATED_ALLELE}"
        exit 1
    fi

    if [[ -z "${ALLELE_A1_COL}" ]]; then
        echo "ERROR: Could not find A1 column in:"
        echo "${PCA_UNRELATED_ALLELE}"
        exit 1
    fi

    if [[ -z "${ALLELE_PC1_COL}" ]]; then
        echo "ERROR: Could not find PC1 column in:"
        echo "${PCA_UNRELATED_ALLELE}"
        exit 1
    fi

    if [[ -z "${ALLELE_PC10_COL}" ]]; then
        echo "ERROR: Could not find PC10 column in:"
        echo "${PCA_UNRELATED_ALLELE}"
        exit 1
    fi

    echo "ID column: ${ALLELE_ID_COL}"
    echo "A1 column: ${ALLELE_A1_COL}"
    echo "PC1 column: ${ALLELE_PC1_COL}"
    echo "PC10 column: ${ALLELE_PC10_COL}"

    ###########################################################################
    # Verify that PC1-PC10 are consecutive.
    ###########################################################################

    EXPECTED_PC10_COL=$((ALLELE_PC1_COL + 9))

    if [[ "${ALLELE_PC10_COL}" -ne "${EXPECTED_PC10_COL}" ]]; then

        echo "ERROR: PC1-PC10 are not consecutive in:"
        echo "${PCA_UNRELATED_ALLELE}"
        echo ""
        echo "PC1 column:  ${ALLELE_PC1_COL}"
        echo "PC10 column: ${ALLELE_PC10_COL}"
        echo ""
        echo "Refusing to run --score because the score column range would"
        echo "not safely represent PC1-PC10."

        exit 1

    fi

    ###########################################################################
    # We expect ID in column 2 and A1 in column 6 for the current PLINK2
    # .eigenvec.allele format used by this pipeline.
    #
    # Rather than silently using a wrong layout, fail if this changes.
    ###########################################################################

    if [[ "${ALLELE_ID_COL}" -ne 2 ]]; then

        echo "ERROR: Expected ID column 2 but found ID in column:"
        echo "${ALLELE_ID_COL}"
        echo ""
        echo "The --score arguments need to be reviewed for this PLINK2"
        echo "version/output format."

        exit 1

    fi

    if [[ "${ALLELE_A1_COL}" -ne 6 ]]; then

        echo "ERROR: Expected A1 column 6 but found A1 in column:"
        echo "${ALLELE_A1_COL}"
        echo ""
        echo "The --score arguments need to be reviewed for this PLINK2"
        echo "version/output format."

        exit 1

    fi

    if [[ "${ALLELE_PC1_COL}" -ne 7 ||
          "${ALLELE_PC10_COL}" -ne 16 ]]; then

        echo "ERROR: Expected PC1-PC10 in columns 7-16."
        echo "Found PC1 in column:  ${ALLELE_PC1_COL}"
        echo "Found PC10 in column: ${ALLELE_PC10_COL}"
        exit 1

    fi

    echo ""
    echo "PCA allele-weight layout validated."
    echo "Using --score columns 2 6 and PC columns 7-16."
    echo ""

    ###########################################################################
    # Run PCA projection.
    ###########################################################################

    echo "Projecting PCA onto full cohort..."

    plink2 \
        --pfile "${STAGE05}" \
        --extract "${PRUNE_IN}" \
        --read-freq "${PCA_UNRELATED_ACOUNT}" \
        --score "${PCA_UNRELATED_ALLELE}" 2 6 header-read no-mean-imputation variance-standardize \
        --score-col-nums 7-16 \
        --threads "${THREADS}" \
        --out "${PCA_PREFIX}"

    ###########################################################################
    # Confirm .sscore exists.
    ###########################################################################

    if [[ ! -s "${PCA_PREFIX}.sscore" ]]; then

        echo "ERROR: expected projected PCA output not found:"
        echo "${PCA_PREFIX}.sscore"

        exit 1

    fi

    ###########################################################################
    # Show .sscore header.
    ###########################################################################

    echo ""
    echo "Projected PCA .sscore header:"
    head -1 "${PCA_PREFIX}.sscore" | column -t
    echo ""

    ###########################################################################
    # Determine .sscore columns from the header.
    #
    # This is intentionally header-driven.
    #
    # We do NOT assume PC1_AVG is column 6 forever.
    ###########################################################################

    SCORE_FID_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "#FID" || $i == "FID")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_IID_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "IID")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC1_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC1_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC2_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC2_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC3_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC3_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC4_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC4_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC5_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC5_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC6_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC6_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC7_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC7_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC8_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC8_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC9_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC9_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    SCORE_PC10_COL=$(
        awk 'NR==1 {
            for (i=1; i<=NF; i++)
                if ($i == "PC10_AVG")
                    print i
        }' "${PCA_PREFIX}.sscore"
    )

    ###########################################################################
    # Verify all required columns were found.
    ###########################################################################

    if [[ -z "${SCORE_FID_COL}" ||
          -z "${SCORE_IID_COL}" ||
          -z "${SCORE_PC1_COL}" ||
          -z "${SCORE_PC2_COL}" ||
          -z "${SCORE_PC3_COL}" ||
          -z "${SCORE_PC4_COL}" ||
          -z "${SCORE_PC5_COL}" ||
          -z "${SCORE_PC6_COL}" ||
          -z "${SCORE_PC7_COL}" ||
          -z "${SCORE_PC8_COL}" ||
          -z "${SCORE_PC9_COL}" ||
          -z "${SCORE_PC10_COL}" ]]; then

        echo "ERROR: Could not identify all required columns in:"
        echo "${PCA_PREFIX}.sscore"

        echo ""
        echo "Header was:"
        head -1 "${PCA_PREFIX}.sscore"

        exit 1

    fi

    ###########################################################################
    # Verify PC columns are consecutive.
    ###########################################################################

    if [[ "${SCORE_PC2_COL}" -ne $((SCORE_PC1_COL + 1)) ||
          "${SCORE_PC3_COL}" -ne $((SCORE_PC1_COL + 2)) ||
          "${SCORE_PC4_COL}" -ne $((SCORE_PC1_COL + 3)) ||
          "${SCORE_PC5_COL}" -ne $((SCORE_PC1_COL + 4)) ||
          "${SCORE_PC6_COL}" -ne $((SCORE_PC1_COL + 5)) ||
          "${SCORE_PC7_COL}" -ne $((SCORE_PC1_COL + 6)) ||
          "${SCORE_PC8_COL}" -ne $((SCORE_PC1_COL + 7)) ||
          "${SCORE_PC9_COL}" -ne $((SCORE_PC1_COL + 8)) ||
          "${SCORE_PC10_COL}" -ne $((SCORE_PC1_COL + 9)) ]]; then

        echo "ERROR: PC1_AVG-PC10_AVG are not consecutive."
        echo "Refusing to construct PCA .eigenvec."

        exit 1

    fi

    ###########################################################################
    # Construct PCA .eigenvec using the actual header positions.
    ###########################################################################

    awk \
        -v fid_col="${SCORE_FID_COL}" \
        -v iid_col="${SCORE_IID_COL}" \
        -v pc1_col="${SCORE_PC1_COL}" \
        -v pc2_col="${SCORE_PC2_COL}" \
        -v pc3_col="${SCORE_PC3_COL}" \
        -v pc4_col="${SCORE_PC4_COL}" \
        -v pc5_col="${SCORE_PC5_COL}" \
        -v pc6_col="${SCORE_PC6_COL}" \
        -v pc7_col="${SCORE_PC7_COL}" \
        -v pc8_col="${SCORE_PC8_COL}" \
        -v pc9_col="${SCORE_PC9_COL}" \
        -v pc10_col="${SCORE_PC10_COL}" \
        '
        BEGIN {
            OFS="\t"
        }

        NR == 1 {
            print "FID", "IID",
                  "PC1", "PC2", "PC3", "PC4", "PC5",
                  "PC6", "PC7", "PC8", "PC9", "PC10"
            next
        }

        {
            print $fid_col,
                  $iid_col,
                  $pc1_col,
                  $pc2_col,
                  $pc3_col,
                  $pc4_col,
                  $pc5_col,
                  $pc6_col,
                  $pc7_col,
                  $pc8_col,
                  $pc9_col,
                  $pc10_col
        }
        ' \
        "${PCA_PREFIX}.sscore" > "${PCA_EIGENVEC}"

    ###########################################################################
    # Validate generated PCA header.
    ###########################################################################

    EXPECTED_HEADER=$'FID\tIID\tPC1\tPC2\tPC3\tPC4\tPC5\tPC6\tPC7\tPC8\tPC9\tPC10'

    ACTUAL_HEADER=$(head -1 "${PCA_EIGENVEC}")

    if [[ "${ACTUAL_HEADER}" != "${EXPECTED_HEADER}" ]]; then

        echo "ERROR: generated PCA eigenvec has unexpected header:"
        echo "${ACTUAL_HEADER}"

        exit 1

    fi

    ###########################################################################
    # Validate that PCA values are numeric.
    ###########################################################################

    if ! awk '
        NR == 2 {
            for (i = 3; i <= 12; i++) {
                if ($i !~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/)
                    exit 1
            }
            exit 0
        }
    ' "${PCA_EIGENVEC}"; then

        echo "ERROR: one or more PCA values in the generated .eigenvec"
        echo "is not numeric."
        echo ""
        echo "First rows:"
        head -3 "${PCA_EIGENVEC}" | column -t

        exit 1

    fi

    ###########################################################################
    # Validate that the generated PCA contains data.
    ###########################################################################

    PCA_DATA_ROWS=$(tail -n +2 "${PCA_EIGENVEC}" | wc -l)

    if [[ "${PCA_DATA_ROWS}" -eq 0 ]]; then

        echo "ERROR: generated PCA .eigenvec contains no sample rows:"
        echo "${PCA_EIGENVEC}"

        exit 1

    fi

    echo ""
    echo "Projected PCA .eigenvec successfully created and validated:"
    echo "${PCA_EIGENVEC}"
    echo ""
    echo "First three rows:"
    head -3 "${PCA_EIGENVEC}" | column -t
    echo ""

    ###########################################################################
    # Only mark the stage complete AFTER all validation has passed.
    ###########################################################################

    mark_done "pca_score"

fi


################################################################################
# STEP 8 — MATCH CASES TO CONTROLS USING STANDARDIZED PC1 + PC2
#
# Matching method:
#   1. Read projected final_cohort_PCA.eigenvec
#   2. Merge phenotype from stage05_normalized.psam
#   3. Use PC1 + PC2 only
#   4. Standardize both PCs using the CONTROL distribution
#   5. For each case, select the 10 closest currently-available controls
#   6. Remove selected controls so no control can be reused
#   7. Write case_control_matches.tsv
#   8. Write matched_keep.txt
#   9. Create pre- and post-match PCA plots
#  10. Save matched PCA coordinates
################################################################################

echo
echo "============================================================"
echo "STEP 8 — PC1 + PC2 CASE/CONTROL MATCHING"
echo "============================================================"

MATCH_FILE="${MATCH_DIR}/case_control_matches.tsv"
KEEP_FILE="${MATCH_DIR}/matched_keep.txt"

MATCH_PLOT_DIR="${OUT_DIR}/matching_diagnostics"
mkdir -p "${MATCH_PLOT_DIR}"

MATCH_PCA_COORDS="${MATCH_PLOT_DIR}/matched_cohort_PCA_coordinates.tsv"

PRE_MATCH_PLOT="${MATCH_PLOT_DIR}/PCA_cases_controls_PC1_PC2_PRE_MATCH.png"
POST_MATCH_PLOT="${MATCH_PLOT_DIR}/PCA_cases_matched_controls_PC1_PC2_POST_MATCH.png"

################################################################################
# Required inputs
################################################################################

if [[ ! -s "${PCA_EIGENVEC}" ]]; then
    echo "ERROR: PCA eigenvec file not found or empty:"
    echo "  ${PCA_EIGENVEC}"
    exit 1
fi

if [[ ! -s "${STAGE05}.psam" ]]; then
    echo "ERROR: stage05 PSAM not found or empty:"
    echo "  ${STAGE05}.psam"
    exit 1
fi

################################################################################
# Validate PCA header
################################################################################

echo
echo "Checking PCA file:"
echo "  ${PCA_EIGENVEC}"

PCA_HEADER="$(head -n 1 "${PCA_EIGENVEC}")"

echo
echo "PCA header:"
echo "${PCA_HEADER}"

for PC in PC1 PC2; do
    if ! printf '%s\n' "${PCA_HEADER}" | tr '\t' '\n' | grep -Fxq "${PC}"; then
        echo "ERROR: ${PC} not found in PCA file:"
        echo "  ${PCA_EIGENVEC}"
        exit 1
    fi
done

################################################################################
# Run matching in R
################################################################################

Rscript --vanilla - "${PCA_EIGENVEC}" "${STAGE05}.psam" \
    "${MATCH_FILE}" "${KEEP_FILE}" "${MATCH_PLOT_DIR}" "${MATCH_PCA_COORDS}" \
    "${PRE_MATCH_PLOT}" "${POST_MATCH_PLOT}" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

PCA_FILE        <- args[1]
PSAM_FILE       <- args[2]
MATCH_FILE      <- args[3]
KEEP_FILE       <- args[4]
PLOT_DIR        <- args[5]
MATCH_PCA_COORDS <- args[6]
PRE_MATCH_PLOT  <- args[7]
POST_MATCH_PLOT <- args[8]

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

################################################################################
# Read PCA
################################################################################

cat("\n")
cat("Reading PCA:\n")
cat(PCA_FILE, "\n")

pca <- fread(PCA_FILE)

################################################################################
# Normalize FID column name
################################################################################

if ("#FID" %in% names(pca)) {
    setnames(pca, "#FID", "FID")
}

if (!all(c("FID", "IID") %in% names(pca))) {
    stop(
        "PCA file must contain FID and IID columns.\n",
        "Found: ",
        paste(names(pca), collapse = ", ")
    )
}

################################################################################
# Check PC columns
################################################################################

pc.cols <- c("PC1", "PC2")

if (!all(pc.cols %in% names(pca))) {
    stop(
        "PC1 and PC2 are required in PCA file.\n",
        "Found: ",
        paste(names(pca), collapse = ", ")
    )
}

################################################################################
# Read PSAM
################################################################################

cat("Reading PSAM:\n")
cat(PSAM_FILE, "\n")

psam <- fread(PSAM_FILE)

if ("#FID" %in% names(psam)) {
    setnames(psam, "#FID", "FID")
}

if (!all(c("FID", "IID") %in% names(psam))) {
    stop(
        "PSAM file must contain FID and IID columns.\n",
        "Found: ",
        paste(names(psam), collapse = ", ")
    )
}

if (!"PHENO1" %in% names(psam)) {
    stop(
        "PHENO1 not found in:\n",
        PSAM_FILE
    )
}

################################################################################
# Ensure IDs are character
################################################################################

pca[, FID := as.character(FID)]
pca[, IID := as.character(IID)]

psam[, FID := as.character(FID)]
psam[, IID := as.character(IID)]

################################################################################
# Check for duplicate PCA IDs
################################################################################

if (pca[, anyDuplicated(paste(FID, IID))] > 0) {
    stop("Duplicate FID/IID combinations found in PCA file.")
}

################################################################################
# Merge PCA with phenotype
################################################################################

dat <- merge(
    pca,
    psam[, .(FID, IID, PHENO1)],
    by = c("FID", "IID"),
    all.x = FALSE,
    all.y = FALSE
)

################################################################################
# Remove missing PC coordinates
################################################################################

before_complete <- nrow(dat)

dat <- dat[
    is.finite(PC1) &
    is.finite(PC2)
]

removed_complete <- before_complete - nrow(dat)

if (removed_complete > 0) {
    cat(
        "WARNING:",
        removed_complete,
        "samples removed because PC1/PC2 were missing or non-finite.\n"
    )
}

################################################################################
# Define cases and controls
################################################################################

cases <- dat[PHENO1 == 2]
controls <- dat[PHENO1 == 1]

cat("\n")
cat("============================================================\n")
cat("COHORT USED FOR MATCHING\n")
cat("============================================================\n")

cat("Total samples with valid PC1/PC2:", nrow(dat), "\n")
cat("Cases:", nrow(cases), "\n")
cat("Controls:", nrow(controls), "\n")

if (nrow(cases) == 0) {
    stop("No cases found with PHENO1 == 2.")
}

if (nrow(controls) == 0) {
    stop("No controls found with PHENO1 == 1.")
}

################################################################################
# Require 10 controls per case
################################################################################

required_controls <- nrow(cases) * 10

cat("Controls required:", required_controls, "\n")

if (nrow(controls) < required_controls) {
    stop(
        paste0(
            "Not enough controls for 10:1 matching without replacement.\n",
            "Cases: ", nrow(cases), "\n",
            "Controls available: ", nrow(controls), "\n",
            "Controls required: ", required_controls
        )
    )
}

################################################################################
# Standardize PC1 and PC2 using CONTROL distribution
################################################################################

cat("\n")
cat("============================================================\n")
cat("STANDARDIZING PC1 + PC2 USING CONTROL DISTRIBUTION\n")
cat("============================================================\n")

control_means <- sapply(
    controls[, ..pc.cols],
    mean,
    na.rm = TRUE
)

control_sds <- sapply(
    controls[, ..pc.cols],
    sd,
    na.rm = TRUE
)

cat("\nControl PC means:\n")
print(control_means)

cat("\nControl PC SDs:\n")
print(control_sds)

if (any(!is.finite(control_means))) {
    stop("Non-finite control PC mean detected.")
}

if (any(!is.finite(control_sds) | control_sds <= 0)) {
    stop(
        "PC1 or PC2 has zero/non-finite control SD."
    )
}

################################################################################
# Add standardized coordinates
################################################################################

cases_std <- copy(cases)
controls_std <- copy(controls)

cases_std[
    ,
    PC1_Z := (PC1 - control_means["PC1"]) /
             control_sds["PC1"]
]

cases_std[
    ,
    PC2_Z := (PC2 - control_means["PC2"]) /
             control_sds["PC2"]
]

controls_std[
    ,
    PC1_Z := (PC1 - control_means["PC1"]) /
             control_sds["PC1"]
]

controls_std[
    ,
    PC2_Z := (PC2 - control_means["PC2"]) /
             control_sds["PC2"]
]

################################################################################
# MATCHING
################################################################################

cat("\n")
cat("============================================================\n")
cat("SELECTING 10 CLOSEST CONTROLS USING STANDARDIZED PC1 + PC2\n")
cat("============================================================\n")

available_controls <- copy(controls_std)

matched_list <- vector(
    "list",
    nrow(cases_std)
)

for (i in seq_len(nrow(cases_std))) {

    case_fid <- cases_std$FID[i]
    case_iid <- cases_std$IID[i]

    case_pc1 <- cases_std$PC1_Z[i]
    case_pc2 <- cases_std$PC2_Z[i]

    d <- sqrt(
        (available_controls$PC1_Z - case_pc1)^2 +
        (available_controls$PC2_Z - case_pc2)^2
    )

    if (length(d) < 10) {
        stop(
            paste0(
                "Fewer than 10 controls remain for case ",
                case_fid,
                ":",
                case_iid
            )
        )
    }

    if (any(!is.finite(d))) {
        stop(
            paste0(
                "Non-finite matching distance encountered for case ",
                case_fid,
                ":",
                case_iid
            )
        )
    }

    idx <- order(
        d,
        available_controls$FID,
        available_controls$IID
    )[seq_len(10)]

    selected <- available_controls[idx]

    selected_distances <- d[idx]

    matched_list[[i]] <- data.table(
        CASE_FID = case_fid,
        CASE_IID = case_iid,
        CTRL_FID = selected$FID,
        CTRL_IID = selected$IID,
        MATCH_RANK = seq_len(10),
        DISTANCE = selected_distances,
        CASE_PC1 = cases_std$PC1[i],
        CASE_PC2 = cases_std$PC2[i],
        CTRL_PC1 = selected$PC1,
        CTRL_PC2 = selected$PC2,
        CASE_PC1_Z = case_pc1,
        CASE_PC2_Z = case_pc2,
        CTRL_PC1_Z = selected$PC1_Z,
        CTRL_PC2_Z = selected$PC2_Z
    )

    available_controls <- available_controls[-idx]

    if (
        i %% 10 == 0 ||
        i == nrow(cases_std)
    ) {

        cat(
            "Matched",
            i,
            "of",
            nrow(cases_std),
            "cases | Controls remaining:",
            nrow(available_controls),
            "\n"
        )
    }
}

################################################################################
# Combine matches
################################################################################

matched <- rbindlist(matched_list)

setorder(
    matched,
    CASE_FID,
    CASE_IID,
    MATCH_RANK
)

################################################################################
# Validate matching
################################################################################

cat("\n")
cat("============================================================\n")
cat("MATCHING VALIDATION\n")
cat("============================================================\n")

case_counts <- matched[
    ,
    .N,
    by = .(CASE_FID, CASE_IID)
]

if (any(case_counts$N != 10)) {
    print(case_counts[N != 10])

    stop(
        "ERROR: One or more cases does not have exactly 10 controls."
    )
}

control_counts <- matched[
    ,
    .N,
    by = .(CTRL_FID, CTRL_IID)
]

if (any(control_counts$N > 1)) {

    print(
        control_counts[N > 1]
    )

    stop(
        "ERROR: A control has been assigned to more than one case."
    )
}

expected_controls <- nrow(cases_std) * 10

actual_controls <- uniqueN(
    matched[, paste(CTRL_FID, CTRL_IID)]
)

if (actual_controls != expected_controls) {
    stop(
        paste0(
            "ERROR: Expected ",
            expected_controls,
            " unique controls but found ",
            actual_controls,
            "."
        )
    )
}

cat("\n")
cat("PC1 + PC2 standardized distance summary:\n")

print(
    summary(matched$DISTANCE)
)

cat("\n")
cat("Mean distance:",
    mean(matched$DISTANCE),
    "\n"
)

cat("Median distance:",
    median(matched$DISTANCE),
    "\n"
)

cat("Maximum distance:",
    max(matched$DISTANCE),
    "\n"
)

################################################################################
# Create selected IDs
################################################################################

case_ids <- unique(
    matched$CASE_FID
)

control_ids <- unique(
    matched$CTRL_FID
)

selected_fid <- unique(
    c(
        case_ids,
        control_ids
    )
)

################################################################################
# Build final FID/IID keep file
################################################################################

keep <- psam[
    FID %in% selected_fid,
    .(FID, IID)
]

################################################################################
# Make sure every selected FID/IID is present
################################################################################

expected_ids <- unique(
    rbind(
        matched[, .(FID = CASE_FID, IID = CASE_IID)],
        matched[, .(FID = CTRL_FID, IID = CTRL_IID)]
    )
)

missing_ids <- expected_ids[
    !paste(FID, IID) %in% paste(keep$FID, keep$IID)
]

if (nrow(missing_ids) > 0) {

    cat("\nMissing selected IDs:\n")
    print(missing_ids)

    stop(
        "ERROR: One or more selected IDs could not be found in PSAM."
    )
}

################################################################################
# Final cohort validation
################################################################################

final_psam <- merge(
    keep,
    psam,
    by = c("FID", "IID"),
    all.x = TRUE
)

final_cases <- final_psam[PHENO1 == 2]
final_controls <- final_psam[PHENO1 == 1]

cat("\n")
cat("============================================================\n")
cat("FINAL MATCHED COHORT\n")
cat("============================================================\n")

cat("Cases:", nrow(final_cases), "\n")
cat("Controls:", nrow(final_controls), "\n")
cat("Total:", nrow(final_psam), "\n")

if (nrow(final_cases) != nrow(cases_std)) {
    stop("ERROR: Final cohort case count does not match input case count.")
}

if (nrow(final_controls) != expected_controls) {
    stop("ERROR: Final cohort control count is incorrect.")
}

################################################################################
# Write matching outputs
################################################################################

fwrite(
    matched,
    MATCH_FILE,
    sep = "\t"
)

fwrite(
    keep,
    KEEP_FILE,
    sep = "\t",
    col.names = FALSE
)

cat("\nWritten:\n")
cat("  ", MATCH_FILE, "\n", sep = "")
cat("  ", KEEP_FILE, "\n", sep = "")

################################################################################
# Create pre-match PCA plot
################################################################################

cat("\n")
cat("Creating pre-match PCA plot...\n")

pca_plot <- copy(dat)

pca_plot[
    ,
    Group := fifelse(
        PHENO1 == 2,
        "Case",
        fifelse(
            PHENO1 == 1,
            "Control",
            NA_character_
        )
    )
]

pca_plot <- pca_plot[
    !is.na(Group)
]

pre_match_plot <- ggplot(
    pca_plot,
    aes(
        x = PC1,
        y = PC2,
        colour = Group
    )
) +
    geom_point(
        alpha = 0.25,
        size = 0.5
    ) +
    theme_classic() +
    labs(
        title = "PCA: Cases vs Controls — Pre-Match",
        subtitle = "Matching based on standardized PC1 + PC2",
        x = "PC1",
        y = "PC2",
        colour = "Group"
    )

ggsave(
    PRE_MATCH_PLOT,
    pre_match_plot,
    width = 8,
    height = 6,
    dpi = 300
)

################################################################################
# Create post-match PCA dataset
################################################################################

selected_control_ids <- unique(
    matched$CTRL_FID
)

selected_case_ids <- unique(
    matched$CASE_FID
)

post_filter <- pca_plot[
    FID %in% c(
        selected_case_ids,
        selected_control_ids
    )
]

################################################################################
# Validate post-match phenotype counts
################################################################################

post_cases <- post_filter[
    Group == "Case"
]

post_controls <- post_filter[
    Group == "Control"
]

cat("\n")
cat("============================================================\n")
cat("POST-MATCH PCA COHORT\n")
cat("============================================================\n")

cat("Cases:", nrow(post_cases), "\n")
cat("Controls:", nrow(post_controls), "\n")
cat("Total:", nrow(post_filter), "\n")

if (nrow(post_cases) != nrow(cases_std)) {
    stop("ERROR: Post-match PCA case count incorrect.")
}

if (nrow(post_controls) != expected_controls) {
    stop("ERROR: Post-match PCA control count incorrect.")
}

################################################################################
# Post-match PCA plot
################################################################################

cat("\n")
cat("Creating post-match PCA plot...\n")

post_match_plot <- ggplot(
    post_filter,
    aes(
        x = PC1,
        y = PC2,
        colour = Group
    )
) +
    geom_point(
        alpha = 0.5,
        size = 0.7
    ) +
    theme_classic() +
    labs(
        title = "PCA: Cases vs Matched Controls — Post-Match",
        subtitle = "10 controls per case; standardized PC1 + PC2; no control reuse",
        x = "PC1",
        y = "PC2",
        colour = "Group"
    )

ggsave(
    POST_MATCH_PLOT,
    post_match_plot,
    width = 8,
    height = 6,
    dpi = 300
)

################################################################################
# Save PCA coordinates for selected final cohort
################################################################################

matched_coordinates <- post_filter[
    ,
    .(
        FID,
        IID,
        Group,
        PC1,
        PC2,
        PC3,
        PC4,
        PC5,
        PC6,
        PC7,
        PC8,
        PC9,
        PC10
    )
]

fwrite(
    matched_coordinates,
    MATCH_PCA_COORDS,
    sep = "\t"
)

################################################################################
# Save a per-case distance summary
################################################################################

case_distance_summary <- matched[
    ,
    .(
        N_CONTROLS = .N,
        MEAN_DISTANCE = mean(DISTANCE),
        MEDIAN_DISTANCE = median(DISTANCE),
        MAX_DISTANCE = max(DISTANCE),
        MIN_DISTANCE = min(DISTANCE)
    ),
    by = .(
        CASE_FID,
        CASE_IID
    )
]

CASE_DISTANCE_FILE <- file.path(
    PLOT_DIR,
    "per_case_PC1_PC2_distance_summary.tsv"
)

fwrite(
    case_distance_summary,
    CASE_DISTANCE_FILE,
    sep = "\t"
)

################################################################################
# Final report
################################################################################

cat("\n")
cat("============================================================\n")
cat("STEP 8 COMPLETE\n")
cat("============================================================\n")

cat("\nMatching method:\n")
cat("  Standardized PC1 + PC2 Euclidean distance\n")
cat("  10 controls per case\n")
cat("  Controls selected without replacement\n")

cat("\nFinal cohort:\n")
cat("  Cases:    ", nrow(final_cases), "\n", sep = "")
cat("  Controls: ", nrow(final_controls), "\n", sep = "")
cat("  Total:    ", nrow(final_psam), "\n", sep = "")

cat("\nDistance summary:\n")
cat("  Mean:    ", mean(matched$DISTANCE), "\n", sep = "")
cat("  Median:  ", median(matched$DISTANCE), "\n", sep = "")
cat("  Maximum: ", max(matched$DISTANCE), "\n", sep = "")

cat("\nOutput files:\n")
cat("  Match file:\n")
cat("    ", MATCH_FILE, "\n", sep = "")

cat("  Keep file:\n")
cat("    ", KEEP_FILE, "\n", sep = "")

cat("  Pre-match PCA:\n")
cat("    ", PRE_MATCH_PLOT, "\n", sep = "")

cat("  Post-match PCA:\n")
cat("    ", POST_MATCH_PLOT, "\n", sep = "")

cat("  Matched PCA coordinates:\n")
cat("    ", MATCH_PCA_COORDS, "\n", sep = "")

cat("  Per-case distance summary:\n")
cat("    ", CASE_DISTANCE_FILE, "\n", sep = "")

cat("\nDONE\n")

RSCRIPT

################################################################################
# Verify Step 8 outputs from Bash
################################################################################

if [[ ! -s "${MATCH_FILE}" ]]; then
    echo "ERROR: Step 8 did not produce:"
    echo "  ${MATCH_FILE}"
    exit 1
fi

if [[ ! -s "${KEEP_FILE}" ]]; then
    echo "ERROR: Step 8 did not produce:"
    echo "  ${KEEP_FILE}"
    exit 1
fi

if [[ ! -s "${MATCH_PLOT_DIR}/PCA_cases_matched_controls_PC1_PC2_POST_MATCH.png" ]]; then
    echo "ERROR: Step 8 did not produce post-match PCA plot:"
    echo "  ${MATCH_PLOT_DIR}/PCA_cases_matched_controls_PC1_PC2_POST_MATCH.png"
    exit 1
fi

echo
echo "Step 8 outputs verified."
echo

###############################################################################
# STEP 9
# Create final ethnicity-matched cohort
###############################################################################

echo ""
echo "============================================================"
echo "STEP 9: Final ethnicity-matched cohort"
echo "============================================================"

if pfile_exists "${FINAL}"; then

    echo "Final ethnicity-matched cohort already exists."
    echo "Skipping Step 9."

else

    echo "Creating final ethnicity-matched cohort..."

    if [[ ! -s "${KEEP_FILE}" ]]; then
        echo "ERROR: matching keep file does not exist:"
        echo "${KEEP_FILE}"
        exit 1
    fi

    plink2 \
        --pfile "${STAGE05}" \
        --keep "${KEEP_FILE}" \
        --make-pgen \
        --out "${FINAL}"

    if ! pfile_exists "${FINAL}"; then
        echo "ERROR: Step 9 did not produce a complete PFILE:"
        echo "${FINAL}"
        exit 1
    fi

fi


###############################################################################
# STEP 9.5
# Final SNP QC on ethnicity-matched cohort
#
# This applies SNP-level missingness QC to the FINAL matched cohort.
# This is intentionally performed after matching because SNP missingness can
# increase after selecting the final case/control subset.
###############################################################################

echo ""
echo "============================================================"
echo "STEP 9.5: Final SNP QC before chromosome VCF export"
echo "============================================================"

if pfile_exists "${FINAL_SNPQC}"; then

    echo "Final SNP-QC cohort already exists."
    echo "Skipping Step 9.5."

else

    echo "Applying SNP missingness filter to final matched cohort..."

    plink2 \
        --pfile "${FINAL}" \
        --geno 0.05 \
        --max-alleles 2 \
        --make-pgen \
        --out "${FINAL_SNPQC}"

    if ! pfile_exists "${FINAL_SNPQC}"; then
        echo "ERROR: Step 9.5 did not produce a complete PFILE:"
        echo "${FINAL_SNPQC}"
        exit 1
    fi

fi


###############################################################################
# STEP 10
# Final sample check
###############################################################################

echo ""
echo "============================================================"
echo "STEP 10: Final cohort check"
echo "============================================================"

echo ""
echo "Final cohort samples:"
wc -l "${FINAL}.psam"

echo ""
echo "Final phenotype counts:"

awk '
NR > 1 {
    print $4
}
' "${FINAL}.psam" |
sort |
uniq -c


###############################################################################
# STEP 11
# Final PCA plot
###############################################################################

echo ""
echo "============================================================"
echo "STEP 11: Final PCA plot"
echo "============================================================"

if [[ -s "${PCA_PLOT}" ]]; then

    echo "Final PCA plot already exists."
    echo "Skipping Step 11."

else

    echo "Creating final PCA plot..."

    Rscript \
        - \
        "${PCA_EIGENVEC}" \
        "${FINAL}.psam" \
        "${PCA_PLOT}" <<'RSCRIPT'

library(data.table)
library(ggplot2)


###############################################################################
# Arguments
###############################################################################

args <- commandArgs(trailingOnly = TRUE)

PCA_FILE  <- args[1]
PSAM_FILE <- args[2]
OUT_FILE  <- args[3]


###############################################################################
# Read PCA
###############################################################################

pca <- fread(
    PCA_FILE
)


###############################################################################
# Handle PLINK2 PCA headers
###############################################################################

if ("#FID" %in% names(pca)) {

    setnames(
        pca,
        "#FID",
        "FID"
    )

}

if ("#IID" %in% names(pca)) {

    setnames(
        pca,
        "#IID",
        "IID"
    )

}


###############################################################################
# Read final PSAM
###############################################################################

psam <- fread(
    PSAM_FILE
)


###############################################################################
# Handle PSAM header
###############################################################################

if ("#FID" %in% names(psam)) {

    setnames(
        psam,
        "#FID",
        "FID"
    )

}


###############################################################################
# Handle generic PSAM columns if necessary
###############################################################################

if (!all(
    c(
        "FID",
        "IID",
        "PHENO1"
    ) %in% names(psam)
)) {

    if (ncol(psam) >= 4) {

        setnames(
            psam,
            names(psam)[1:4],
            c(
                "FID",
                "IID",
                "SEX",
                "PHENO1"
            )
        )

    }

}


###############################################################################
# Check columns
###############################################################################

if (!all(
    c(
        "FID",
        "IID",
        paste0("PC", 1:10)
    ) %in% names(pca)
)) {

    stop(
        "PCA file does not contain FID, IID and PC1-PC10."
    )

}


if (!all(
    c(
        "FID",
        "IID",
        "PHENO1"
    ) %in% names(psam)
)) {

    stop(
        "Final PSAM does not contain FID, IID and PHENO1."
    )

}


###############################################################################
# Convert IDs to character
###############################################################################

pca[
    ,
    FID := as.character(FID)
]

pca[
    ,
    IID := as.character(IID)
]

psam[
    ,
    FID := as.character(FID)
]

psam[
    ,
    IID := as.character(IID)
]


###############################################################################
# Merge
###############################################################################

dat <- merge(
    pca,
    psam[
        ,
        .(
            FID,
            IID,
            PHENO1
        )
    ],
    by = c(
        "FID",
        "IID"
    ),
    all.x = FALSE
)


###############################################################################
# Define group
###############################################################################

dat[
    ,
    Group := fifelse(
        PHENO1 == 2,
        "Case",
        fifelse(
            PHENO1 == 1,
            "Control",
            NA_character_
        )
    )
]


###############################################################################
# Remove anything else
###############################################################################

dat <- dat[
    !is.na(Group)
]


###############################################################################
# Plot
###############################################################################

p <- ggplot(
    dat,
    aes(
        x = PC1,
        y = PC2,
        colour = Group
    )
) +
    geom_point(
        alpha = 0.65,
        size = 0.8
    ) +
    scale_colour_manual(
        values = c(
            "Control" = "blue",
            "Case" = "red"
        )
    ) +
    theme_classic() +
    labs(
        title =
            "PCA: Final Ethnicity-Matched Cohort",
        subtitle =
            "Cases vs 10:1 matched controls",
        x = "PC1",
        y = "PC2",
        colour = "Group"
    )


###############################################################################
# Save
###############################################################################

ggsave(
    OUT_FILE,
    p,
    width = 8,
    height = 6,
    dpi = 300
)


cat(
    "\nPCA plot written to:\n",
    OUT_FILE,
    "\n"
)

RSCRIPT

fi


###############################################################################
# STEP 12
# Export chromosome VCFs
###############################################################################

echo ""
echo "============================================================"
echo "STEP 12: Chromosome VCFs"
echo "============================================================"

for chr in {1..22}; do

    VCF="${VCF_DIR}/chr${chr}.vcf.gz"

    TBI="${VCF}.tbi"


    if [[ -s "${VCF}" &&
          -s "${TBI}" ]]; then

        echo "chr${chr}: VCF already exists — skipping."

    else

        echo "chr${chr}: exporting..."

        plink2 \
            --pfile "${FINAL_SNPQC}" \
            --chr "${chr}" \
            --export vcf bgz id-delim=_ \
            --out "${VCF_DIR}/chr${chr}"

        tabix \
            -f \
            -p vcf \
            "${VCF}"

    fi

done


###############################################################################
# STEP 13
# Fix REF/ALT orientation
###############################################################################

echo ""
echo "============================================================"
echo "STEP 13: REF/ALT orientation"
echo "============================================================"

for chr in {1..22}; do

    INPUT="${VCF_DIR}/chr${chr}.vcf.gz"

    OUTPUT="${FIXED_DIR}/chr${chr}.vcf.gz"


    if [[ -s "${OUTPUT}" &&
          -s "${OUTPUT}.tbi" ]]; then

        echo "chr${chr}: fixed VCF already exists — skipping."

    else

        echo "chr${chr}: running fixref..."

        rm -f \
            "${OUTPUT}" \
            "${OUTPUT}.tbi"

        bcftools +fixref \
            "${INPUT}" \
            -Oz \
            -o "${OUTPUT}" \
            -- \
            -f "${REF}" \
            -m flip \
            -d

        tabix \
            -f \
            -p vcf \
            "${OUTPUT}"

    fi

done


###############################################################################
# FINAL SUMMARY
###############################################################################

echo ""
echo "============================================================"
echo "FINAL SUMMARY"
echo "============================================================"
echo ""

echo "Full processed cohort:"
echo "${STAGE05}"

echo ""

echo "LD-pruned variant list (used for PCA only):"
echo "${PRUNE_IN}"

echo ""

echo "Unrelated sample list (used to compute PCA):"
echo "${UNRELATED_KEEP}"

echo ""

echo "Reference PCA (unrelated subset):"
echo "${PCA_UNRELATED_PREFIX}.eigenvec"

echo ""

echo "PCA allele weights:"
echo "${PCA_UNRELATED_ALLELE}"

echo ""

echo "PCA allele counts:"
echo "${PCA_UNRELATED_ACOUNT}"

echo ""

echo "PCA (full cohort, projected from unrelated/pruned subset):"
echo "${PCA_EIGENVEC}"

echo ""

echo "PCA score file:"
echo "${PCA_PREFIX}.sscore"

echo ""

echo "Matching file:"
echo "${MATCH_FILE}"

echo ""

echo "Keep file:"
echo "${KEEP_FILE}"

echo ""

echo "Final ethnicity-matched cohort:"
echo "${FINAL}"

echo ""

echo "Final SNP-QC ethnicity-matched cohort:"
echo "${FINAL_SNPQC}"

echo ""

echo "Final PCA plot:"
echo "${PCA_PLOT}"

echo ""

echo "Fixed chromosome VCFs:"
echo "${FIXED_DIR}"

echo ""

echo "============================================================"
echo "PIPELINE COMPLETE"
echo "============================================================"
