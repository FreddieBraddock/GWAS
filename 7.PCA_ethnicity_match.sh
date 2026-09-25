#!/bin/bash

set -euo pipefail

# ============================================================
# PRSice-2: POLYGENIC RISK SCORE FROM THE GENOME-WIDE CHR1-22
# MERGED/QC'D DATASET, USING THE LAST GWAS PIPELINE'S OUTPUTS
# ============================================================
#
# This reuses, rather than rebuilds, the target dataset from the
# genome-wide chr1-22 GWAS pipeline you last ran:
#   - ${GWAS_OUT_PREFIX}_merged_qc.pgen/.pvar/.psam
#       already: per-chr R2/MAF/HWE QC'd, merged genome-wide,
#       variant IDs already in chrom:pos:ref:alt format
#       (--set-all-var-ids '@:#:$r:$a' was applied per-chromosome
#       before merging), matching your harmonised base sumstats.
#   - ${PHENO}
#       FID IID PHENO, IID = "origFID_origIID" (Michigan's
#       combined sample-ID convention), PHENO already 1=control /
#       2=case.
#
# This is simpler than the notebook's separate PRSice-target-build
# loop (per-chr --set-all-var-ids + --pmerge-list again) because
# GWAS_allchr_merged_qc IS already that same genome-wide, uniquely-
# IDed pgen -- no need to redo it.
#
# It also avoids the "no phenotype present" problem from your
# earlier PRSice run: instead of exporting the bed first and then
# patching PHENO into the .fam with an awk reconstruction script,
# --pheno/--pheno-name is passed directly to the --make-bed export
# below, so the correct PHENO is baked into the .fam from the start.
#
# NOTE ON BASE SUMSTATS: this assumes GCST90013442_chrpos already
# has PRSice-recognisable column headers (SNP/CHR/BP/A1/A2/OR/P
# etc, as in your earlier harmonisation step) -- run
# `head -1 "${BASE_SUMSTATS}"` yourself first and add explicit
# --snp/--chr/--bp/--A1/--A2/--stat/--pvalue flags below if the
# headers don't match PRSice's auto-detected names.

# ------------------------------------------------------------
# Paths from the last GWAS pipeline run
# ------------------------------------------------------------

BASE_DIR="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
IMPUTATION_DIR="${BASE_DIR}/output/imputation_vcf/imputed_output"

GWAS_OUT_PREFIX="${IMPUTATION_DIR}/GWAS_allchr"
MERGED_QC="${GWAS_OUT_PREFIX}_merged_qc"
PHENO="${IMPUTATION_DIR}/phenotype_michigan.txt"

# ------------------------------------------------------------
# PRSice paths
# ------------------------------------------------------------

PRSICE_DIR="${HOME}/PRSice"
PRSICE_ZIP_URL="https://github.com/choishingwan/PRSice/releases/download/2.3.5/PRSice_linux.zip"
PRSICE_BIN="${PRSICE_DIR}/PRSice_linux"
PRSICE_R="${PRSICE_DIR}/PRSice.R"

# GWAS Catalog summary stats, already harmonised to chrom:pos:ref:alt
BASE_SUMSTATS="/home/fbraddock/nas/FreddieBraddock/GWAS/GCST90013442_chrpos"

# ------------------------------------------------------------
# Output paths (dated so repeat runs don't clobber each other)
# ------------------------------------------------------------

PRS_OUT_DIR="/home/fbraddock/nas/FreddieBraddock/GWAS/PolygenicRiskScores/sporadic_control_$(date +%Y_%m_%d)"
TARGET_BED="${PRS_OUT_DIR}/target_genomewide"
PRS_OUT_PREFIX="${PRS_OUT_DIR}/PRS_results"
PRS_BEST="${PRS_OUT_PREFIX}.best"
PRS_PLOT_PNG="${PRS_OUT_DIR}/PRS_distribution.png"

mkdir -p "${PRS_OUT_DIR}"

# ============================================================
# 0. CHECK INPUTS FROM THE LAST GWAS RUN
# ============================================================

echo ""
echo "============================================================"
echo "CHECKING INPUTS FROM THE GENOME-WIDE GWAS PIPELINE"
echo "============================================================"

for ext in pgen pvar psam; do
    if [[ ! -f "${MERGED_QC}.${ext}" ]]; then
        echo ""
        echo "ERROR: ${MERGED_QC}.${ext} not found."
        echo "This script expects the genome-wide chr1-22 GWAS pipeline"
        echo "to have already been run (it produces ${MERGED_QC}.*)."
        echo "Note the recent NAS message about /home space being moved"
        echo "to /Fastdrive3/Project/FreddieB/ -- check these files weren't"
        echo "relocated and this path is still correct."
        exit 1
    fi
done

if [[ ! -s "${PHENO}" ]]; then
    echo ""
    echo "ERROR: phenotype file not found or empty: ${PHENO}"
    exit 1
fi

if [[ ! -s "${BASE_SUMSTATS}" ]]; then
    echo ""
    echo "ERROR: base summary statistics file not found: ${BASE_SUMSTATS}"
    exit 1
fi

echo "Target pgen:      ${MERGED_QC}.pgen"
echo "Phenotype file:    ${PHENO}"
echo "Base sumstats:      ${BASE_SUMSTATS}"

echo ""
echo "Base sumstats header (verify this matches PRSice's expected columns):"
head -1 "${BASE_SUMSTATS}"

# ============================================================
# 1. EXPORT TARGET TO PLINK1 BED/BIM/FAM WITH PHENOTYPE BAKED IN
# ============================================================
# PRSice-2 (2.3.5) expects PLINK1 binary format. --pheno/--pheno-name
# here means the exported .fam's PHENO column is correct immediately --
# no separate reconstruction step needed.

echo ""
echo "============================================================"
echo "STEP 1: EXPORTING TARGET TO PLINK1 BED/BIM/FAM"
echo "============================================================"

if [[ -f "${TARGET_BED}.bed" && -f "${TARGET_BED}.bim" && -f "${TARGET_BED}.fam" ]]; then

    echo "Target bed/bim/fam already exists -- skipping export."

else

    plink2 \
        --pfile "${MERGED_QC}" \
        --pheno "${PHENO}" \
        --pheno-name PHENO \
        --make-bed \
        --out "${TARGET_BED}"

fi

echo ""
echo "Target sample count:"
wc -l "${TARGET_BED}.fam"

echo ""
echo "Target phenotype counts (should be only 1s and 2s, no -9/missing):"
awk '{print $6}' "${TARGET_BED}.fam" | sort | uniq -c

# ============================================================
# 2. GET PRSice (SKIP IF ALREADY DOWNLOADED)
# ============================================================

echo ""
echo "============================================================"
echo "STEP 2: CHECKING FOR PRSice"
echo "============================================================"

if [[ -x "${PRSICE_BIN}" && -f "${PRSICE_R}" ]]; then

    echo "PRSice already present at ${PRSICE_DIR} -- skipping download."

else

    echo "Downloading PRSice-2..."

    mkdir -p "${PRSICE_DIR}"
    cd "${PRSICE_DIR}"

    wget -q "${PRSICE_ZIP_URL}" -O PRSice_linux.zip
    unzip -o PRSice_linux.zip
    chmod +x PRSice_linux

    cd - >/dev/null

fi

# ============================================================
# 3. RUN PRSice
# ============================================================

echo ""
echo "============================================================"
echo "STEP 3: RUNNING PRSice"
echo "============================================================"

Rscript "${PRSICE_R}" \
    --prsice "${PRSICE_BIN}" \
    --base "${BASE_SUMSTATS}" \
    --target "${TARGET_BED}" \
    --binary-target T \
    --or \
    --stat OR \
    --out "${PRS_OUT_PREFIX}"

if [[ ! -f "${PRS_BEST}" ]]; then
    echo ""
    echo "ERROR: PRSice did not produce ${PRS_BEST}."
    echo "Check ${PRS_OUT_PREFIX}.log for details."
    exit 1
fi

echo ""
echo "PRSice completed:"
ls -lh "${PRS_BEST}"

# ============================================================
# 4. MERGE PRS WITH PHENOTYPE + PLOT DISTRIBUTION
# ============================================================

echo ""
echo "============================================================"
echo "STEP 4: PLOTTING PRS DISTRIBUTION (CASE VS CONTROL)"
echo "============================================================"

Rscript - <<EOF

library(data.table)
library(ggplot2)

prs_file <- "${PRS_BEST}"
fam_file <- "${TARGET_BED}.fam"
plot_file <- "${PRS_PLOT_PNG}"

# --------------------------------------------------------
# Read PRSice output + target .fam (phenotype already correct,
# baked in at export time -- no reconstruction needed here)
# --------------------------------------------------------

prs <- fread(prs_file)

fam <- fread(
    fam_file,
    header = FALSE,
    col.names = c("FID", "IID", "PID", "MID", "SEX", "PHENO")
)

prs[, FID := as.character(FID)]
prs[, IID := as.character(IID)]
fam[, FID := as.character(FID)]
fam[, IID := as.character(IID)]

cat("PRS rows:", nrow(prs), "\n")
cat("FAM rows:", nrow(fam), "\n")
cat("ID overlap:", length(intersect(prs\$IID, fam\$IID)), "\n")

# --------------------------------------------------------
# Merge PRS with phenotype
# --------------------------------------------------------

prs2 <- merge(
    prs,
    fam[, .(FID, IID, PHENO)],
    by = c("FID", "IID")
)

# Drop anything without a valid case/control code
prs2 <- prs2[PHENO %in% c(1, 2)]

cat("\nMerged rows with valid PHENO:", nrow(prs2), "\n")
cat("\nPhenotype counts:\n")
print(table(prs2\$PHENO))

if (nrow(prs2) == 0) {
    stop("No rows with matching IDs and valid PHENO -- check ID formats between PRS output and .fam.")
}

# --------------------------------------------------------
# Standardise PRS
# --------------------------------------------------------

prs2[, PRS_std := as.numeric(scale(PRS))]

cat("\nStandardised PRS check -- mean:", mean(prs2\$PRS_std, na.rm = TRUE),
    " sd:", sd(prs2\$PRS_std, na.rm = TRUE), "\n")

# --------------------------------------------------------
# Group means
# --------------------------------------------------------

means <- prs2[
    ,
    .(
        mean_prs = mean(PRS_std, na.rm = TRUE),
        n = sum(!is.na(PRS_std))
    ),
    by = PHENO
]

cat("\nGroup means:\n")
print(means)

# --------------------------------------------------------
# Density plot
# --------------------------------------------------------

prs2[, Group := factor(PHENO, levels = c(1, 2), labels = c("Control", "Case"))]
means[, Group := factor(PHENO, levels = c(1, 2), labels = c("Control", "Case"))]

p <- ggplot(
    prs2,
    aes(
        x = PRS_std,
        fill = Group,
        colour = Group
    )
) +

    geom_density(
        alpha = 0.35,
        linewidth = 1.2
    ) +

    geom_vline(
        data = means,
        aes(
            xintercept = mean_prs,
            colour = Group
        ),
        linetype = "dashed",
        linewidth = 1
    ) +

    scale_colour_manual(
        values = c("Control" = "steelblue", "Case" = "firebrick")
    ) +

    scale_fill_manual(
        values = c("Control" = "steelblue", "Case" = "firebrick")
    ) +

    labs(
        x = "Standardised Polygenic Risk Score (Z-score)",
        y = "Density",
        colour = "Group",
        fill = "Group",
        title = "PRS Distribution: Cases vs Controls (genome-wide, chr1-22)"
    ) +

    theme_classic(base_size = 14) +

    theme(
        axis.title = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = c(0.85, 0.85),
        legend.background = element_blank()
    )

ggsave(
    plot_file,
    p,
    width = 8,
    height = 6,
    dpi = 300
)

cat("\nPlot written to:", plot_file, "\n")

EOF

# ============================================================
# FINAL
# ============================================================

echo ""
echo "============================================================"
echo "COMPLETE"
echo "============================================================"

echo ""
echo "Target bed/bim/fam:"
ls -lh "${TARGET_BED}.bed" "${TARGET_BED}.bim" "${TARGET_BED}.fam"

echo ""
echo "PRSice output:"
ls -lh "${PRS_BEST}"

echo ""
echo "PRS distribution plot:"
ls -lh "${PRS_PLOT_PNG}"

echo ""
echo "DONE"