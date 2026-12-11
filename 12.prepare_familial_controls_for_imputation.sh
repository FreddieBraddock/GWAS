#!/bin/bash
set -euo pipefail

###############################################################################
# 12. PREPARE THE NEW (FAMILIAL-MATCHED) CONTROLS FOR MICHIGAN IMPUTATION
#
# Input : 7_familial_control_matching/new_controls_keep.txt   (script 11)
# Uses  : the SAME processed data as the original pipeline, so the new controls
#         get the same QC as the existing 3,124 samples:
#           3_PCA_ethnicity_match/stages/stage05_normalized  (all 438,146 samples:
#           SNP QC, genetic sex, unique IDs chr:pos:ref:alt, deduplicated,
#           normalised against hg19)
#
# Steps (mirrors 03.qc_matching_imputation_vcf.sh steps 9.5, 12 and 13):
#   1. KING relatedness: new controls vs each other and vs the existing
#      3,124 samples (cases + controls). New controls that are related
#      (kinship >= 0.0884, i.e. 2nd degree or closer) are removed.
#   2. Extract the remaining new controls from stage05, then final SNP QC
#      (--geno 0.05 --max-alleles 2)
#   3. Export chr1-22 VCFs with id-delim=_ (sample IDs become FID_IID, as for
#      the first imputation) and run bcftools +fixref
#   4. Write a phenotype / genetic-sex table for them
#
# They are imputed as a SEPARATE batch. The upload files are in
#   ${OUT_DIR}/imputation_vcf/fixed/chr1.vcf.gz ... chr22.vcf.gz
#
# Do NOT merge these controls into the sporadic GWAS. They were chosen to match
# the familial samples, not the sporadic cases, so adding them would change the
# sporadic case/control ancestry balance. The sporadic GWAS keeps its 284 vs 2,840.
#
# UNTESTED against your data. Read the checks it prints.
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
PCA_DIR="${BASE}/3_PCA_ethnicity_match"
STAGE_DIR="${PCA_DIR}/stages"
MATCH_DIR="${BASE}/2_PCA_ethnicity_match"
MATCH7="${BASE}/7_familial_control_matching"

STAGE05="${STAGE_DIR}/stage05_normalized"
PRUNE_IN="${STAGE_DIR}/stage06_pruned.prune.in"
MATCHED_KEEP="${MATCH_DIR}/matched_keep.txt"
NEW_KEEP="${MATCH7}/new_controls_keep.txt"
REF="/home/fbraddock/nas/FreddieBraddock/WGS/reference/hg19_nochr.fa"

OUT_DIR="${MATCH7}/batch2_prep"
VCF_DIR="${OUT_DIR}/imputation_vcf"
FIXED_DIR="${VCF_DIR}/fixed"

KING_CUTOFF="${KING_CUTOFF:-0.0884}"
THREADS=36

mkdir -p "${OUT_DIR}" "${VCF_DIR}" "${FIXED_DIR}"

for t in plink2 bcftools tabix awk; do
  command -v "$t" >/dev/null 2>&1 || { echo "ERROR: $t not found"; exit 1; }
done

for f in "${STAGE05}.pgen" "${STAGE05}.pvar" "${STAGE05}.psam" "${PRUNE_IN}" \
         "${MATCHED_KEEP}" "${NEW_KEEP}" "${REF}"; do
  [[ -s "${f}" ]] || { echo "ERROR: missing ${f}"; exit 1; }
done

N_NEW=$(wc -l < "${NEW_KEEP}")
N_OLD=$(wc -l < "${MATCHED_KEEP}")
echo "New controls: ${N_NEW} | existing matched samples: ${N_OLD} | KING cutoff: ${KING_CUTOFF}"

###############################################################################
# STEP 1: relatedness
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: KING relatedness (new controls vs everyone selected)"
echo "============================================================"

cat "${MATCHED_KEEP}" "${NEW_KEEP}" | awk '!seen[$1" "$2]++' > "${OUT_DIR}/union_keep.txt"
echo "Samples in the relatedness check: $(wc -l < "${OUT_DIR}/union_keep.txt")"

plink2 --pfile "${STAGE05}" \
  --keep "${OUT_DIR}/union_keep.txt" \
  --extract "${PRUNE_IN}" \
  --make-king-table --king-table-filter "${KING_CUTOFF}" \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/king"

KIN="${OUT_DIR}/king.kin0"
[[ -f "${KIN}" ]] || { echo "ERROR: ${KIN} was not produced"; exit 1; }

# IIDs of the new controls and of the existing samples
awk '{print $2}' "${NEW_KEEP}" > "${OUT_DIR}/new_iids.txt"
awk '{print $2}' "${MATCHED_KEEP}" > "${OUT_DIR}/old_iids.txt"

# For each related pair involving a new control:
#   new-existing -> drop the new control
#   new-new      -> drop the second one of the pair
awk -v OFS="\t" '
  FILENAME == ARGV[1] { isnew[$1] = 1; next }
  FILENAME == ARGV[2] { isold[$1] = 1; next }
  FNR == 1 {
    # header: #FID1 IID1 FID2 IID2 ... or #IID1 IID2 ...
    if ($1 == "#FID1") { a = 2; b = 4 } else { a = 1; b = 2 }
    next
  }
  {
    x = $a; y = $b
    if ((x in isnew) && (y in isold)) { drop[x] = 1; no++ }
    else if ((y in isnew) && (x in isold)) { drop[y] = 1; no++ }
    else if ((x in isnew) && (y in isnew)) { drop[y] = 1; nn++ }
  }
  END {
    for (i in drop) print i > "'"${OUT_DIR}"'/drop_related_iids.txt"
    printf "related pairs, new vs existing: %d | new vs new: %d\n", no+0, nn+0
  }' "${OUT_DIR}/new_iids.txt" "${OUT_DIR}/old_iids.txt" "${KIN}"

touch "${OUT_DIR}/drop_related_iids.txt"
N_DROP=$(sort -u "${OUT_DIR}/drop_related_iids.txt" | wc -l)
echo "New controls to drop for relatedness: ${N_DROP}"

awk 'NR==FNR { d[$1] = 1; next } !($2 in d)' \
  "${OUT_DIR}/drop_related_iids.txt" "${NEW_KEEP}" > "${OUT_DIR}/new_controls_unrelated_keep.txt"
N_KEEP=$(wc -l < "${OUT_DIR}/new_controls_unrelated_keep.txt")
echo "New controls kept: ${N_KEEP}"

if [[ "${N_DROP}" -gt 0 ]]; then
  echo "NOTE: ${N_DROP} controls dropped. Fewer than 10 per familial sample for some samples."
  echo "      Tell me and I will re-run the matching excluding them, to top the numbers back up."
fi

###############################################################################
# STEP 2: extract from stage05 + final SNP QC
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Extract the new controls and apply the final SNP QC"
echo "============================================================"

plink2 --pfile "${STAGE05}" \
  --keep "${OUT_DIR}/new_controls_unrelated_keep.txt" \
  --make-pgen \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/new_controls"

plink2 --pfile "${OUT_DIR}/new_controls" \
  --geno 0.05 --max-alleles 2 \
  --make-pgen \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/new_controls_SNP_QC"

FINAL="${OUT_DIR}/new_controls_SNP_QC"
echo "Samples: $(($(wc -l < "${FINAL}.psam") - 1)) | variants: $(grep -vc '^#' "${FINAL}.pvar")"

echo "PHENO1 values in the batch (should only be 1 = control):"
awk 'NR > 1 { print $4 }' "${FINAL}.psam" | sort | uniq -c
if awk 'NR > 1 && $4 != 1 { bad = 1 } END { exit !bad }' "${FINAL}.psam"; then
  echo "ERROR: non-control samples in the batch (PHENO1 != 1)."; exit 1
fi

###############################################################################
# STEP 3: chromosome VCFs + fixref (same settings as script 3, steps 12-13)
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Export chr1-22 VCFs and fix REF/ALT orientation"
echo "============================================================"

for chr in {1..22}; do
  VCF="${VCF_DIR}/chr${chr}.vcf.gz"
  FIXED="${FIXED_DIR}/chr${chr}.vcf.gz"

  if [[ -s "${FIXED}" && -s "${FIXED}.tbi" ]]; then
    echo "chr${chr}: fixed VCF exists, skipping"
    continue
  fi

  plink2 --pfile "${FINAL}" --chr "${chr}" \
    --export vcf bgz id-delim=_ \
    --out "${VCF_DIR}/chr${chr}"
  tabix -f -p vcf "${VCF}"

  rm -f "${FIXED}" "${FIXED}.tbi"
  bcftools +fixref "${VCF}" -Oz -o "${FIXED}" -- -f "${REF}" -m flip -d
  tabix -f -p vcf "${FIXED}"
done

###############################################################################
# STEP 4: sample table
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4: Phenotype / genetic-sex table for these controls"
echo "============================================================"

awk -v OFS="\t" 'NR == 1 { print "FID", "IID", "SEX", "PHENO1", "SAMPLE_ID"; next }
                 { print $1, $2, $3, $4, $1 "_" $2 }' "${FINAL}.psam" > "${OUT_DIR}/new_controls_samples.tsv"

echo "Sample IDs in the first VCF should match SAMPLE_ID:"
bcftools query -l "${FIXED_DIR}/chr1.vcf.gz" | head -3
awk 'NR > 1 { print $5 }' "${OUT_DIR}/new_controls_samples.tsv" | head -3

echo ""
echo "DONE."
echo "Upload to Michigan (same settings as the first batch): ${FIXED_DIR}/chr1.vcf.gz ... chr22.vcf.gz"
echo "Sample table:        ${OUT_DIR}/new_controls_samples.tsv"
echo "Relatedness table:   ${KIN}"
echo "Dropped (related):   ${OUT_DIR}/drop_related_iids.txt"