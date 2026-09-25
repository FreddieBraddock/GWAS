#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# GWAS PCA DIAGNOSTICS -- NO PIPELINE RERUN
#
# This script:
#   1) optionally calculates PCA on already-existing stage02/stage02B data
#   2) optionally calculates PCA on already-existing stage05 data
#   3) optionally calculates PCA on already-existing LD-pruned variants
#      using ALL samples
#   4) optionally calculates PCA on the chr1 imputed/fixed VCF
#   5) generates diagnostic plots from those PCA results
#   6) plots the EXISTING production PCA, including the corrected
#      final_cohort_PCA.eigenvec
#
# It DOES NOT rerun:
#   - SNP QC
#   - sample QC
#   - normalization
#   - KING
#   - LD pruning
#   - ethnicity matching
#   - VCF export
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"

OUT_DIR="${BASE}/3_PCA_ethnicity_match"
STAGE_DIR="${OUT_DIR}/stages"
DIAG_DIR="${OUT_DIR}/pca_diagnostics"

THREADS=36

###############################################################################
# Existing stage prefixes from the main pipeline
###############################################################################

STAGE02="${STAGE_DIR}/stage02_SNP_QC"
STAGE02B="${STAGE_DIR}/stage02B_sample_QC"
STAGE05="${STAGE_DIR}/stage05_normalized"

PRUNE_IN="${STAGE_DIR}/stage06_pruned.prune.in"

UNRELATED_KEEP="${OUT_DIR}/unrelated_samples.king.cutoff.in.id"

###############################################################################
# chr1 imputed/fixed VCF (new)
###############################################################################

CHR1_VCF="${OUT_DIR}/imputation_vcf/fixed/chr1.vcf.gz"
CHR1_PFILE="${DIAG_DIR}/chr1_converted"

###############################################################################
# Existing production PCA
###############################################################################

PCA_UNRELATED_PREFIX="${OUT_DIR}/unrelated_subset_PCA"
PCA_FULL_PREFIX="${OUT_DIR}/final_cohort_PCA"

PCA_UNRELATED="${PCA_UNRELATED_PREFIX}.eigenvec"
PCA_FULL="${PCA_FULL_PREFIX}.eigenvec"

FINAL_PSAM="${OUT_DIR}/final_ethnicity_matched.psam"

###############################################################################
# Create diagnostics directory
###############################################################################

mkdir -p "${DIAG_DIR}"

###############################################################################
# Helpers
###############################################################################

pfile_exists() {
    [[ -s "${1}.pgen" &&
       -s "${1}.pvar" &&
       -s "${1}.psam" ]]
}

require_file() {
    if [[ ! -s "$1" ]]; then
        echo ""
        echo "ERROR: required file not found or empty:"
        echo "  $1"
        echo ""
        exit 1
    fi
}

###############################################################################
# Check required executables
###############################################################################

command -v plink2 >/dev/null 2>&1 || {
    echo "ERROR: plink2 not found in PATH." >&2
    exit 1
}

command -v bcftools >/dev/null 2>&1 || {
    echo "ERROR: bcftools not found in PATH (needed to fix chr1 VCF sample IDs)." >&2
    exit 1
}

command -v python3 >/dev/null 2>&1 || {
    echo "ERROR: python3 not found in PATH (needed to fix chr1 VCF sample IDs)." >&2
    exit 1
}

command -v Rscript >/dev/null 2>&1 || {
    echo "ERROR: Rscript not found in PATH." >&2
    exit 1
}

###############################################################################
# Choose the sample-QC stage actually used by the main pipeline.
#
# If stage02B exists, use it.
# Otherwise use stage02.
###############################################################################

if pfile_exists "${STAGE02B}"; then
    EARLY_PCA_INPUT="${STAGE02B}"
    EARLY_LABEL="stage02B_sample_QC"
elif pfile_exists "${STAGE02}"; then
    EARLY_PCA_INPUT="${STAGE02}"
    EARLY_LABEL="stage02_SNP_QC"
else
    echo ""
    echo "ERROR: Neither early-stage PFILE exists:"
    echo "  ${STAGE02}.pgen"
    echo "  ${STAGE02B}.pgen"
    echo ""
    exit 1
fi

###############################################################################
# Check all inputs required by this diagnostic script
###############################################################################

require_file "${EARLY_PCA_INPUT}.pgen"
require_file "${EARLY_PCA_INPUT}.pvar"
require_file "${EARLY_PCA_INPUT}.psam"

require_file "${STAGE05}.pgen"
require_file "${STAGE05}.pvar"
require_file "${STAGE05}.psam"

require_file "${PRUNE_IN}"
require_file "${UNRELATED_KEEP}"

require_file "${PCA_UNRELATED}"
require_file "${PCA_FULL}"

require_file "${FINAL_PSAM}"

require_file "${CHR1_VCF}"

###############################################################################
# Basic sanity checks on the corrected production PCA
###############################################################################

echo ""
echo "============================================================"
echo "CHECKING EXISTING PRODUCTION PCA"
echo "============================================================"
echo ""
echo "Production PCA:"
echo "  ${PCA_FULL}"
echo ""

head -n 3 "${PCA_FULL}"

echo ""

###############################################################################
# 1. PCA immediately after SNP/sample QC
###############################################################################

EARLY_PCA_PREFIX="${DIAG_DIR}/01_${EARLY_LABEL}_PCA"

if [[ -s "${EARLY_PCA_PREFIX}.eigenvec" ]]; then

    echo "[1/5] Existing early-stage PCA found; skipping PCA calculation."
    echo "      ${EARLY_PCA_PREFIX}.eigenvec"

else

    echo "[1/5] Calculating PCA on ${EARLY_LABEL}..."

    plink2 \
        --pfile "${EARLY_PCA_INPUT}" \
        --pca approx 10 \
        --threads "${THREADS}" \
        --out "${EARLY_PCA_PREFIX}"

fi

###############################################################################
# 2. PCA after normalization, before LD pruning
###############################################################################

NORM_PCA_PREFIX="${DIAG_DIR}/02_stage05_normalized_PCA"

if [[ -s "${NORM_PCA_PREFIX}.eigenvec" ]]; then

    echo "[2/5] Existing normalized-stage PCA found; skipping PCA calculation."
    echo "      ${NORM_PCA_PREFIX}.eigenvec"

else

    echo "[2/5] Calculating PCA on stage05_normalized..."

    plink2 \
        --pfile "${STAGE05}" \
        --pca approx 10 \
        --threads "${THREADS}" \
        --out "${NORM_PCA_PREFIX}"

fi

###############################################################################
# 3. PCA on LD-pruned variants using ALL samples
###############################################################################

PRUNED_ALL_PCA_PREFIX="${DIAG_DIR}/03_pruned_all_samples_PCA"

if [[ -s "${PRUNED_ALL_PCA_PREFIX}.eigenvec" ]]; then

    echo "[3/5] Existing pruned/all-sample PCA found; skipping PCA calculation."
    echo "      ${PRUNED_ALL_PCA_PREFIX}.eigenvec"

else

    echo "[3/5] Calculating PCA on LD-pruned variants using ALL samples..."

    plink2 \
        --pfile "${STAGE05}" \
        --extract "${PRUNE_IN}" \
        --pca approx 10 \
        --threads "${THREADS}" \
        --out "${PRUNED_ALL_PCA_PREFIX}"

fi

###############################################################################
# 4. PCA on the chr1 imputed/fixed VCF (new)
#
# The VCF is converted to a pgen once (cached), then PCA is run on it
# directly. NOTE: an unfiltered, unpruned single-chromosome VCF will show
# strong LD structure on early PCs -- this is a diagnostic, not a
# replacement for the production genome-wide, LD-pruned PCA.
#
# IMPORTANT -- sample ID fix:
# This VCF's sample names are stored doubled, e.g. "1001443_1001443"
# instead of "1001443". A blanket --id-delim '_' fails because some real
# IDs apparently also contain '_', so plink2 can't tell where the
# duplication boundary is. Instead we rename samples ourselves: for each
# VCF sample name, split it exactly in half around the middle character;
# if that middle character is '_' and both halves are identical, the true
# ID is the first half. This works no matter how many underscores the
# real ID itself contains. IDs that don't fit that pattern are left
# unchanged and flagged for manual review.
###############################################################################

CHR1_SAMPLES_RAW="${DIAG_DIR}/chr1_samples_raw.txt"
CHR1_SAMPLES_FIXED="${DIAG_DIR}/chr1_samples_fixed.txt"
CHR1_VCF_FIXED="${DIAG_DIR}/chr1_ids_fixed.vcf.gz"

if [[ -s "${CHR1_VCF_FIXED}" ]]; then

    echo "[4/5] Existing ID-fixed chr1 VCF found; skipping rename."
    echo "      ${CHR1_VCF_FIXED}"

else

    echo "[4/5] Fixing doubled sample IDs in chr1 VCF..."

    bcftools query -l "${CHR1_VCF}" > "${CHR1_SAMPLES_RAW}"

    python3 - "${CHR1_SAMPLES_RAW}" "${CHR1_SAMPLES_FIXED}" <<'PYEOF'
import sys

raw_path, fixed_path = sys.argv[1], sys.argv[2]

n_fixed = 0
n_unchanged = 0

with open(raw_path) as fin, open(fixed_path, "w") as fout:
    for line in fin:
        sample = line.rstrip("\n")
        L = len(sample)

        new_id = sample  # fallback

        if L % 2 == 1:
            half = (L - 1) // 2
            left = sample[:half]
            mid = sample[half]
            right = sample[half + 1:]

            if mid == "_" and left == right and left != "":
                new_id = left
                n_fixed += 1
            else:
                n_unchanged += 1
        else:
            n_unchanged += 1

        fout.write(new_id + "\n")

sys.stderr.write(
    f"[chr1 ID fix] {n_fixed} sample IDs de-duplicated, "
    f"{n_unchanged} left unchanged (did not match the doubled 'X_X' pattern)\n"
)

if n_unchanged > 0:
    sys.stderr.write(
        "[chr1 ID fix] WARNING: some sample IDs were left unchanged -- "
        "these will likely fail to match the rest of the cohort by IID. "
        "Inspect them manually if the match count in the R step is low.\n"
    )
PYEOF

    bcftools reheader \
        -s "${CHR1_SAMPLES_FIXED}" \
        -o "${CHR1_VCF_FIXED}" \
        "${CHR1_VCF}"

fi

require_file "${CHR1_VCF_FIXED}"

CHR1_PCA_PREFIX="${DIAG_DIR}/04_chr1_vcf_PCA"

if pfile_exists "${CHR1_PFILE}"; then

    echo "[4/5] Existing chr1 VCF pgen conversion found; skipping conversion."
    echo "      ${CHR1_PFILE}"

else

    echo "[4/5] Converting ID-fixed chr1 VCF to pgen..."

    plink2 \
        --vcf "${CHR1_VCF_FIXED}" \
        --double-id \
        --make-pgen \
        --threads "${THREADS}" \
        --out "${CHR1_PFILE}"

fi

require_file "${CHR1_PFILE}.pgen"
require_file "${CHR1_PFILE}.pvar"
require_file "${CHR1_PFILE}.psam"

if [[ -s "${CHR1_PCA_PREFIX}.eigenvec" ]]; then

    echo "[4/5] Existing chr1 VCF PCA found; skipping PCA calculation."
    echo "      ${CHR1_PCA_PREFIX}.eigenvec"

else

    echo "[4/5] Calculating PCA on chr1 VCF (with variant loadings)..."

    plink2 \
        --pfile "${CHR1_PFILE}" \
        --pca approx 10 allele-wts \
        --threads "${THREADS}" \
        --out "${CHR1_PCA_PREFIX}"

fi

require_file "${CHR1_PCA_PREFIX}.eigenvec.allele"

###############################################################################
# 4c. PCA on the chr1 VCF AFTER LD pruning (new)
#
# PCA07 above is left completely unchanged and is still the unpruned
# diagnostic. This block adds a second chr1 PCA -- PCA08 -- computed after
# excluding known high-LD/long-range-LD regions and LD-pruning the chr1
# variants, so we can tell whether the apparent case/control separation
# seen in PCA07 is being driven by LD/haplotype structure on chromosome 1
# rather than ancestry.
###############################################################################

CHR1_HIGH_LD_REGIONS="${STAGE_DIR}/high_LD_regions_hg19.txt"

CHR1_PRUNE_PREFIX="${DIAG_DIR}/08_chr1_vcf_pruned"
CHR1_PRUNE_IN="${CHR1_PRUNE_PREFIX}.prune.in"

if [[ -s "${CHR1_PRUNE_IN}" ]]; then

    echo "[4c/5] Existing chr1 LD-pruned variant list found; skipping pruning."
    echo "       ${CHR1_PRUNE_IN}"

else

    echo "[4c/5] LD-pruning chr1 VCF variants..."

    if [[ -s "${CHR1_HIGH_LD_REGIONS}" ]]; then

        plink2 \
            --pfile "${CHR1_PFILE}" \
            --exclude range "${CHR1_HIGH_LD_REGIONS}" \
            --indep-pairwise 200 50 0.2 \
            --threads "${THREADS}" \
            --out "${CHR1_PRUNE_PREFIX}"

    else

        echo "NOTE: high-LD region file not found or empty:"
        echo "  ${CHR1_HIGH_LD_REGIONS}"
        echo "Pruning chr1 variants without excluding high-LD regions first."

        plink2 \
            --pfile "${CHR1_PFILE}" \
            --indep-pairwise 200 50 0.2 \
            --threads "${THREADS}" \
            --out "${CHR1_PRUNE_PREFIX}"

    fi

    if [[ ! -s "${CHR1_PRUNE_IN}" ]]; then
        echo "ERROR: chr1 LD-pruned variant list was not created:"
        echo "  ${CHR1_PRUNE_IN}"
        exit 1
    fi

fi

require_file "${CHR1_PRUNE_IN}"

CHR1_PRUNED_PCA_PREFIX="${DIAG_DIR}/08_chr1_vcf_pruned_PCA"

if [[ -s "${CHR1_PRUNED_PCA_PREFIX}.eigenvec" ]]; then

    echo "[4c/5] Existing chr1 LD-pruned PCA found; skipping PCA calculation."
    echo "       ${CHR1_PRUNED_PCA_PREFIX}.eigenvec"

else

    echo "[4c/5] Calculating PCA on LD-pruned chr1 VCF variants..."

    plink2 \
        --pfile "${CHR1_PFILE}" \
        --extract "${CHR1_PRUNE_IN}" \
        --pca approx 10 \
        --threads "${THREADS}" \
        --out "${CHR1_PRUNED_PCA_PREFIX}"

fi

require_file "${CHR1_PRUNED_PCA_PREFIX}.eigenvec"

###############################################################################
# 4b. Identify which variants are actually driving chr1 PC1/PC2 (new)
#
# Reports the top-loading variants for PC1 and PC2 from the chr1 VCF PCA,
# and flags whether each falls inside one of the pipeline's known high-LD /
# long-range-LD regions (the same regions excluded from the production
# genome-wide PCA via HIGH_LD_REGIONS in the main pipeline script). If the
# top loadings cluster inside an excluded region (e.g. chr1:48-52Mb), the
# apparent case/control separation on this chr1-only, unpruned PCA is most
# likely driven by that LD block/inversion rather than by ancestry.
###############################################################################

CHR1_LOADINGS_TSV="${DIAG_DIR}/04_chr1_vcf_PC_top_loadings.tsv"
CHR1_LOADINGS_PLOT="${DIAG_DIR}/04_chr1_vcf_PC1_loadings_by_position.png"

# Reuse the same high-LD region file the main pipeline generates, if present.
MAIN_HIGH_LD_REGIONS="${STAGE_DIR}/high_LD_regions_hg19.txt"

if [[ -s "${CHR1_LOADINGS_TSV}" ]]; then

    echo "[4b/5] Existing chr1 PC loadings report found; skipping."
    echo "       ${CHR1_LOADINGS_TSV}"

else

    echo "[4b/5] Identifying top-loading variants for chr1 PC1/PC2..."

    Rscript - \
        "${CHR1_PCA_PREFIX}.eigenvec.allele" \
        "${MAIN_HIGH_LD_REGIONS}" \
        "${CHR1_LOADINGS_TSV}" \
        "${CHR1_LOADINGS_PLOT}" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

VAR_FILE    <- args[1]
LD_FILE     <- args[2]
OUT_TSV     <- args[3]
OUT_PLOT    <- args[4]

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

###############################################################################
# Read variant/allele loadings
#
# NOTE: --pca allele-wts (var-wts was retired in newer plink2) writes one
# row per variant for biallelic sites, or one row per non-reference allele
# for multiallelic sites -- so a multiallelic ID could appear more than
# once here. That's fine for a "what's driving PC1/PC2" ranking; it just
# means a multiallelic variant could show up twice in the top list.
###############################################################################

v <- fread(VAR_FILE)

if ("#CHROM" %in% names(v)) {
    setnames(v, "#CHROM", "CHROM")
}

if (!all(c("ID", "PC1", "PC2") %in% names(v))) {
    stop(
        "Expected ID, PC1, PC2 columns in variant-weights file.\n",
        "Found: ",
        paste(names(v), collapse = ", ")
    )
}

###############################################################################
# Parse position from ID (pipeline convention: CHR:POS:REF:ALT)
###############################################################################

id_parts <- tstrsplit(v$ID, ":", fixed = TRUE)

if (length(id_parts) >= 2) {
    v[, POS := suppressWarnings(as.numeric(id_parts[[2]]))]
} else {
    v[, POS := NA_real_]
}

if (all(is.na(v$POS))) {
    warning(
        "Could not parse POS from variant IDs (expected CHR:POS:REF:ALT). ",
        "Position-based checks will be skipped."
    )
}

###############################################################################
# Load known high-LD regions, if the file exists
###############################################################################

ld_regions <- NULL

if (file.exists(LD_FILE) && file.size(LD_FILE) > 0) {

    ld_regions <- fread(
        LD_FILE,
        header = FALSE,
        col.names = c("CHR", "START", "END")
    )

    cat(
        "\nLoaded", nrow(ld_regions),
        "known high-LD regions from:\n  ", LD_FILE, "\n"
    )

} else {

    cat(
        "\nNOTE: high-LD region file not found or empty:\n  ", LD_FILE, "\n",
        "Falling back to the single known chr1 region (48-52Mb).\n"
    )

    ld_regions <- data.table(
        CHR = "1",
        START = 48000000,
        END = 52000000
    )
}

###############################################################################
# Flag whether a chr1 position falls in an excluded high-LD region
#
# Vectorized over variants (not a per-row function call) since chr1 can
# have a large number of variants -- the loop below is only over the small
# number of high-LD regions, typically just one for chr1.
###############################################################################

chr1_ld_regions <- ld_regions[CHR %in% c("1", "chr1")]

v[, IN_KNOWN_HIGH_LD_REGION := FALSE]

if (nrow(chr1_ld_regions) > 0) {

    for (i in seq_len(nrow(chr1_ld_regions))) {

        v[
            !is.na(POS) &
                POS >= chr1_ld_regions$START[i] &
                POS <= chr1_ld_regions$END[i],
            IN_KNOWN_HIGH_LD_REGION := TRUE
        ]

    }

}

###############################################################################
# Top loadings for PC1 and PC2
###############################################################################

top_n <- 20

top_pc1 <- v[order(-abs(PC1))][seq_len(min(top_n, .N))]
top_pc1[, PC := "PC1"]
setnames(top_pc1, "PC1", "LOADING")
top_pc1[, PC2 := NULL]

top_pc2 <- v[order(-abs(PC2))][seq_len(min(top_n, .N))]
top_pc2[, PC := "PC2"]
setnames(top_pc2, "PC2", "LOADING")
top_pc2[, PC1 := NULL]

top_combined <- rbindlist(
    list(top_pc1, top_pc2),
    fill = TRUE
)

setcolorder(
    top_combined,
    intersect(
        c("PC", "CHROM", "ID", "POS", "LOADING", "IN_KNOWN_HIGH_LD_REGION"),
        names(top_combined)
    )
)

fwrite(top_combined, OUT_TSV, sep = "\t")

###############################################################################
# Console summary
###############################################################################

n_pc1_in_ld <- sum(top_pc1$IN_KNOWN_HIGH_LD_REGION, na.rm = TRUE)
n_pc2_in_ld <- sum(top_pc2$IN_KNOWN_HIGH_LD_REGION, na.rm = TRUE)

cat("\n============================================================\n")
cat("CHR1 PCA -- TOP LOADING VARIANTS\n")
cat("============================================================\n\n")

cat(
    "Top", nrow(top_pc1), "PC1-loading variants: ",
    n_pc1_in_ld, "of", nrow(top_pc1),
    "fall inside a known high-LD region.\n"
)

cat(
    "Top", nrow(top_pc2), "PC2-loading variants: ",
    n_pc2_in_ld, "of", nrow(top_pc2),
    "fall inside a known high-LD region.\n\n"
)

if (n_pc1_in_ld >= nrow(top_pc1) / 2) {
    cat(
        "==> Most of the top PC1 loadings sit inside a known high-LD/",
        "inversion region.\n    The chr1 PCA structure (and any case/",
        "control separation on it) is most likely\n    driven by that ",
        "region rather than genome-wide ancestry.\n\n"
    )
} else if (!all(is.na(v$POS))) {
    cat(
        "==> Top PC1 loadings are NOT concentrated in a known high-LD ",
        "region.\n    Worth a closer, manual look at where they DO fall ",
        "before ruling out\n    a real signal or an unlisted structural ",
        "variant / batch-sensitive region.\n\n"
    )
}

cat("Full report written to:\n  ", OUT_TSV, "\n\n", sep = "")

print(top_pc1[, .(ID, POS, LOADING, IN_KNOWN_HIGH_LD_REGION)])

###############################################################################
# Plot |PC1 loading| by position, shading known high-LD regions
###############################################################################

if (!all(is.na(v$POS))) {

    p <- ggplot(v, aes(x = POS, y = abs(PC1))) +
        geom_point(alpha = 0.4, size = 0.6)

    if (nrow(chr1_ld_regions) > 0) {
        p <- p +
            geom_rect(
                data = chr1_ld_regions,
                aes(xmin = START, xmax = END, ymin = -Inf, ymax = Inf),
                inherit.aes = FALSE,
                fill = "red",
                alpha = 0.15
            )
    }

    p <- p +
        theme_classic(base_size = 13) +
        labs(
            title = "chr1 PCA: |PC1 loading| by genomic position",
            subtitle = "Shaded band = known high-LD region excluded from production PCA",
            x = "Position (bp, hg19)",
            y = "abs(PC1 loading)"
        )

    ggsave(OUT_PLOT, p, width = 10, height = 5, dpi = 300)

    cat("Loadings-by-position plot written to:\n  ", OUT_PLOT, "\n\n", sep = "")

}

RSCRIPT

fi

###############################################################################
# Check that the diagnostic PCA files now exist
###############################################################################

require_file "${EARLY_PCA_PREFIX}.eigenvec"
require_file "${NORM_PCA_PREFIX}.eigenvec"
require_file "${PRUNED_ALL_PCA_PREFIX}.eigenvec"
require_file "${CHR1_PCA_PREFIX}.eigenvec"
require_file "${CHR1_PRUNED_PCA_PREFIX}.eigenvec"

###############################################################################
# 5. Generate all diagnostic plots in one R run.
###############################################################################

echo ""
echo "============================================================"
echo "GENERATING PCA DIAGNOSTIC PLOTS"
echo "============================================================"
echo ""

PLOT_PREFIX="${DIAG_DIR}/PCA"

Rscript - \
        "${EARLY_PCA_PREFIX}.eigenvec" \
        "${EARLY_PCA_INPUT}.psam" \
        "${NORM_PCA_PREFIX}.eigenvec" \
        "${STAGE05}.psam" \
        "${PRUNED_ALL_PCA_PREFIX}.eigenvec" \
        "${STAGE05}.psam" \
        "${PCA_UNRELATED}" \
        "${UNRELATED_KEEP}" \
        "${PCA_FULL}" \
        "${STAGE05}.psam" \
        "${FINAL_PSAM}" \
        "${CHR1_PCA_PREFIX}.eigenvec" \
        "${STAGE05}.psam" \
        "${PLOT_PREFIX}" <<'RSCRIPT'

args <- commandArgs(trailingOnly = TRUE)

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

###############################################################################
# Read PCA
###############################################################################

read_pca <- function(file) {

    x <- fread(file)

    if ("#FID" %in% names(x)) {
        setnames(x, "#FID", "FID")
    }

    if ("#IID" %in% names(x)) {
        setnames(x, "#IID", "IID")
    }

    pc_cols <- grep("^PC[0-9]+$", names(x), value = TRUE)

    if (length(pc_cols) < 2) {
        stop("Fewer than two PC columns in: ", file)
    }

    x[, FID := as.character(FID)]
    x[, IID := as.character(IID)]

    x
}

###############################################################################
# Read PSAM
###############################################################################

read_psam <- function(file) {

    x <- fread(file)

    if ("#FID" %in% names(x)) {
        setnames(x, "#FID", "FID")
    }

    if ("#IID" %in% names(x)) {
        setnames(x, "#IID", "IID")
    }

    if (!"PHENO1" %in% names(x) && ncol(x) >= 4) {
        setnames(x, names(x)[4], "PHENO1")
    }

    x[, FID := as.character(FID)]
    x[, IID := as.character(IID)]

    x
}

###############################################################################
# Add phenotype/group
###############################################################################

add_pheno <- function(pca, psam) {

    keep <- intersect(
        c("IID", "PHENO1"),
        names(psam)
    )

    if (!"PHENO1" %in% keep) {

        pca[, GROUP := "All"]

        return(pca)
    }

    # Merge on IID only (not FID+IID). Files converted from a raw VCF via
    # --double-id set FID == IID, which can differ from the FID convention
    # used elsewhere in the pipeline even when the sample (IID) matches.
    # IID alone is assumed unique within the cohort.
    m <- merge(
        pca,
        unique(psam[, ..keep], by = "IID"),
        by = "IID",
        all.x = TRUE
    )

    n_matched <- sum(!is.na(m$PHENO1))
    n_total <- nrow(m)

    if (n_matched == 0) {
        warning(
            "add_pheno(): 0 of ", n_total,
            " rows matched a PHENO1 value -- check IID formatting ",
            "between the PCA input and the psam used for phenotypes."
        )
    } else if (n_matched < n_total) {
        message(
            "add_pheno(): matched PHENO1 for ", n_matched, " of ",
            n_total, " samples."
        )
    }

    m[, GROUP := fifelse(
        PHENO1 == 2,
        "Case",
        fifelse(
            PHENO1 == 1,
            "Control",
            "Other/Unknown"
        )
    )]

    m
}

###############################################################################
# Basic PCA plot
###############################################################################

save_plot <- function(
    pca,
    file,
    title,
    subtitle = NULL
) {

    p <- ggplot(
        pca,
        aes(
            x = PC1,
            y = PC2,
            colour = GROUP
        )
    ) +
        geom_point(
            alpha = 0.65,
            size = 1.4
        ) +
        theme_classic(
            base_size = 13
        ) +
        labs(
            title = title,
            subtitle = subtitle,
            x = "PC1",
            y = "PC2",
            colour = NULL
        )

    ggsave(
        file,
        p,
        width = 8,
        height = 6,
        dpi = 300
    )
}

###############################################################################
# Case/control PCA plot
###############################################################################

save_case_control <- function(
    pca,
    psam,
    file,
    title
) {

    pca <- add_pheno(
        pca,
        psam
    )

    pca <- pca[
        GROUP %in% c(
            "Case",
            "Control"
        )
    ]

    save_plot(
        pca,
        file,
        title
    )
}

###############################################################################
# Arguments
###############################################################################

EARLY <- read_pca(args[1])
EARLY_PSAM <- read_psam(args[2])

NORM <- read_pca(args[3])
NORM_PSAM <- read_psam(args[4])

PRUNED_ALL <- read_pca(args[5])
PRUNED_PSAM <- read_psam(args[6])

UNRELATED <- read_pca(args[7])

# The unrelated ID file is retained as an input for compatibility/diagnostics.
UNRELATED_IDS <- fread(
    args[8],
    header = FALSE
)

FULL <- read_pca(args[9])
FULL_PSAM <- read_psam(args[10])

FINAL_PSAM <- read_psam(args[11])

CHR1 <- read_pca(args[12])
CHR1_PSAM <- read_psam(args[13])

prefix <- args[14]

###############################################################################
# A: Earliest available QC stage
###############################################################################

save_case_control(
    EARLY,
    EARLY_PSAM,
    paste0(
        prefix,
        "_01_",
        basename(args[2]),
        "_case_control.png"
    ),
    paste0(
        "PCA after ",
        basename(args[2]),
        ": cases vs controls"
    )
)

###############################################################################
# B: Normalized full cohort before pruning
###############################################################################

save_case_control(
    NORM,
    NORM_PSAM,
    paste0(
        prefix,
        "_02_stage05_normalized_case_control.png"
    ),
    "PCA after normalization: cases vs controls"
)

###############################################################################
# C: LD-pruned, ALL samples
###############################################################################

save_case_control(
    PRUNED_ALL,
    PRUNED_PSAM,
    paste0(
        prefix,
        "_03_pruned_all_samples_case_control.png"
    ),
    "PCA after LD pruning: all samples"
)

###############################################################################
# D: Production PCA space, unrelated subset only
#
# This is the reference PCA used for the production projection.
###############################################################################

UNRELATED_WITH_PHENO <- add_pheno(
    UNRELATED,
    FULL_PSAM
)

save_plot(
    UNRELATED_WITH_PHENO,
    paste0(
        prefix,
        "_04_unrelated_pruned_PCA.png"
    ),
    "Production PCA: unrelated + LD-pruned samples",
    "PCA space used to derive the projection/loadings"
)

###############################################################################
# E: Production projected PCA for the FULL cohort BEFORE matching
#
# IMPORTANT:
# This reads the corrected final_cohort_PCA.eigenvec.
###############################################################################

save_case_control(
    FULL,
    FULL_PSAM,
    paste0(
        prefix,
        "_05_full_cohort_projected_pre_match.png"
    ),
    "Production PCA: full cohort before ethnicity matching"
)

###############################################################################
# F: Final matched cohort
#
# Uses exactly the same projected PCA coordinates as E.
###############################################################################

save_case_control(
    FULL,
    FINAL_PSAM,
    paste0(
        prefix,
        "_06_final_matched.png"
    ),
    "Production PCA: final matched cohort"
)

###############################################################################
# G: chr1 VCF PCA (new)
#
# NOTE: single-chromosome, unpruned PCA -- expect strong LD-driven
# structure on early PCs. This is a diagnostic, not a substitute for the
# genome-wide, LD-pruned production PCA above.
###############################################################################

save_case_control(
    CHR1,
    CHR1_PSAM,
    paste0(
        prefix,
        "_07_chr1_vcf_case_control.png"
    ),
    "PCA on chr1 imputed/fixed VCF (unpruned, single chromosome)"
)

###############################################################################
# H: PC distributions by phenotype for the pre-match full cohort
###############################################################################

pre <- add_pheno(
    FULL,
    FULL_PSAM
)

pre <- pre[
    GROUP %in% c(
        "Case",
        "Control"
    )
]

for (pc in paste0("PC", 1:10)) {

    if (!pc %in% names(pre)) {
        next
    }

    p <- ggplot(
        pre,
        aes(
            x = GROUP,
            y = get(pc)
        )
    ) +
        geom_boxplot(
            outlier.alpha = 0.25
        ) +
        theme_classic(
            base_size = 13
        ) +
        labs(
            title = paste0(
                pc,
                " distribution before matching"
            ),
            x = NULL,
            y = pc
        )

    ggsave(
        paste0(
            prefix,
            "_PC_distributions_",
            pc,
            ".png"
        ),
        p,
        width = 6,
        height = 5,
        dpi = 300
    )
}

###############################################################################
# I: Case/control separation summary for PC1-PC10
###############################################################################

summary <- rbindlist(
    lapply(
        paste0("PC", 1:10),
        function(pc) {

            if (!pc %in% names(pre)) {
                return(NULL)
            }

            a <- pre[
                GROUP == "Case",
                get(pc)
            ]

            b <- pre[
                GROUP == "Control",
                get(pc)
            ]

            a <- a[
                is.finite(a)
            ]

            b <- b[
                is.finite(b)
            ]

            if (length(a) < 2 || length(b) < 2) {
                return(
                    data.table(
                        PC = pc,
                        case_mean = NA_real_,
                        control_mean = NA_real_,
                        pooled_sd = NA_real_,
                        standardized_mean_difference = NA_real_
                    )
                )
            }

            sp <- sqrt(
                (
                    (length(a) - 1) * var(a) +
                    (length(b) - 1) * var(b)
                ) /
                (
                    length(a) +
                    length(b) -
                    2
                )
            )

            smd <- (
                mean(a) -
                mean(b)
            ) / sp

            data.table(
                PC = pc,
                case_mean = mean(a),
                control_mean = mean(b),
                pooled_sd = sp,
                standardized_mean_difference = smd
            )
        }
    ),
    fill = TRUE
)

fwrite(
    summary,
    paste0(
        prefix,
        "_PC_case_control_separation.tsv"
    ),
    sep = "\t"
)

###############################################################################
# Finish
###############################################################################

cat(
    "\nDiagnostic PCA plots written to:\n",
    dirname(prefix),
    "\n",
    sep = ""
)

RSCRIPT

###############################################################################
# Final summary
###############################################################################

echo ""
echo "============================================================"
echo "PCA DIAGNOSTICS COMPLETE"
echo "============================================================"
echo ""
echo "Output directory:"
echo "  ${DIAG_DIR}"
echo ""
echo "Key plots:"
echo "  01 = early QC stage"
echo "  02 = normalized stage05"
echo "  03 = LD-pruned, all samples"
echo "  04 = production unrelated/pruned PCA"
echo "  05 = production full cohort BEFORE matching"
echo "  06 = final matched cohort"
echo "  07 = chr1 imputed/fixed VCF (single-chromosome, unpruned)"
echo "  08 = chr1 imputed/fixed VCF (single-chromosome, LD-pruned)"
echo ""
echo "chr1 LD-pruned variant list (used for PCA08 only):"
echo "  ${CHR1_PRUNE_IN}"
echo ""
echo "chr1 PC1/PC2 top-loading variants (checks against known high-LD regions):"
echo "  ${CHR1_LOADINGS_TSV}"
echo "  ${CHR1_LOADINGS_PLOT}"
echo ""
echo "The production PCA plots 05-06 used:"
echo "  ${PCA_FULL}"
echo ""
echo "No GWAS QC, normalization, KING, matching, or VCF export steps were rerun."
echo ""
echo "============================================================"