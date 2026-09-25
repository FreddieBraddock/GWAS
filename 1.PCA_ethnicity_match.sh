#!/bin/bash
set -euo pipefail

################################################################################
# 04/08/2026
# Ethnicity matching preparation
# PCA + LD pruning for PCAmatchR
################################################################################


#############################################
# Paths
#############################################

INPUT_DIR="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic/merged"

OUTPUT_DIR="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"

PCA_COMPONENTS=10


#############################################
# Create output directories
#############################################

mkdir -p \
${OUTPUT_DIR}/input \
${OUTPUT_DIR}/QC \
${OUTPUT_DIR}/output


#############################################
# Convert PLINK1 -> PLINK2
#############################################

echo "Converting PLINK files..."

plink2 \
--bfile ${INPUT_DIR} \
--make-pgen \
--out ${OUTPUT_DIR}/QC/updated_cohort



################################################################################
# Create SNP BED file
################################################################################

echo "Creating SNP BED file..."

awk '
BEGIN {OFS="\t"}
NR>1 {
print $1,$2-1,$2,$3
}
' \
${OUTPUT_DIR}/QC/updated_cohort.pvar \
> ${OUTPUT_DIR}/QC/updated_cohort_snps.bed



################################################################################
# LD pruning for PCA
################################################################################

echo "LD pruning SNPs..."

plink2 \
--pfile ${OUTPUT_DIR}/QC/updated_cohort \
\
--indep-pairwise 50 5 0.2 \
\
--maf 0.01 \
--geno 0.05 \
--max-alleles 2 \
\
--out ${OUTPUT_DIR}/QC/updated_cohort_pruned



################################################################################
# Population PCA
################################################################################

echo "Running PCA..."

plink2 \
--pfile ${OUTPUT_DIR}/QC/updated_cohort \
\
--extract ${OUTPUT_DIR}/QC/updated_cohort_pruned.prune.in \
\
--pca ${PCA_COMPONENTS} approx \
\
--threads 32 \
\
--out ${OUTPUT_DIR}/QC/updated_cohort_pca \
2>&1 | tee ${OUTPUT_DIR}/QC/updated_cohort_pca.log



################################################################################
# Prepare PCAmatchR files
################################################################################

echo ""
echo "PCA complete"
echo ""
echo "Files created:"
echo ""
echo "${OUTPUT_DIR}/QC/updated_cohort_pca.eigenvec"
echo "${OUTPUT_DIR}/QC/updated_cohort_pca.eigenval"
echo ""
echo "Use these PCA coordinates for PCAmatchR ethnicity matching."
echo ""
echo "DONE"