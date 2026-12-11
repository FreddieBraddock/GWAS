#!/bin/bash
set -euo pipefail

###############################################################################
# 13. ONE COMBINED IMPUTATION INPUT: sporadic + controls + familial
#
# Samples (3,751):
#   3,124  existing: 284 sporadic cases + 2,840 controls  (sporadic_harmonised)
#     569  new controls matched to the familial samples    (batch2_prep/new_controls)
#      58  familial cases, WGS genotypes at the array sites (familial_aligned)
#
# Variants: ONLY the sites present in all three datasets (the 273,829
# harmonised sites), so every sample is imputed from the same scaffold.
# Without this the groups would be imputed from different SNP sets (the first
# batch had 297k variants, the UK Biobank-only batch had 608k), and cases and
# controls would differ in imputation quality.
#
# Allele order of all three datasets is checked against sporadic_harmonised and
# the script stops on any difference. Then:
#   1. common variant list, allele-consistency check
#   2. extract each dataset on the common variants, with one PHENO1 definition
#   3. merge, final --geno 0.05, per-group missingness check
#   4. export chr1-22 VCFs (id-delim=_, so samples are FID_IID) + bcftools +fixref
#   5. groups table covering all 3,751 samples
#
# Outputs: ${OUT_DIR}/imputation_vcf/fixed/chr{1..22}.vcf.gz  <- upload these
#          ${OUT_DIR}/all_samples_groups.tsv
#
# UNTESTED against your data. Read the checks it prints.
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
INT_DIR="${BASE}/4_familial_integration_regeno"
PROJ_DIR="${BASE}/6_familial_PCA_projection"
B2_DIR="${BASE}/7_familial_control_matching/batch2_prep"

SPOR="${INT_DIR}/sporadic_harmonised"
FAM="${PROJ_DIR}/familial_aligned"
NEWC="${B2_DIR}/new_controls"
SAMPLE_GROUPS="${PROJ_DIR}/sample_groups.tsv"
NEW_SAMPLES="${B2_DIR}/new_controls_samples.tsv"
REF="/home/fbraddock/nas/FreddieBraddock/WGS/reference/hg19_nochr.fa"

OUT_DIR="${BASE}/8_combined_imputation"
VCF_DIR="${OUT_DIR}/imputation_vcf"
FIXED_DIR="${VCF_DIR}/fixed"
THREADS=36

mkdir -p "${OUT_DIR}" "${VCF_DIR}" "${FIXED_DIR}"
for t in plink2 bcftools tabix awk sort comm; do
  command -v "$t" >/dev/null 2>&1 || { echo "ERROR: $t not found"; exit 1; }
done
for f in "${SPOR}.pgen" "${SPOR}.pvar" "${SPOR}.psam" "${FAM}.pgen" "${FAM}.pvar" "${FAM}.psam" \
         "${NEWC}.pgen" "${NEWC}.pvar" "${NEWC}.psam" "${SAMPLE_GROUPS}" "${NEW_SAMPLES}" "${REF}"; do
  [[ -s "${f}" ]] || { echo "ERROR: missing ${f}"; exit 1; }
done

###############################################################################
# STEP 1: common variants + allele consistency
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: Common variant set and allele check"
echo "============================================================"

for d in SPOR FAM NEWC; do
  awk '!/^#/ { print $3 "\t" $4 "\t" $5 }' "${!d}.pvar" | sort -k1,1 > "${OUT_DIR}/ids_${d}.tsv"
  echo "${d}: $(wc -l < "${OUT_DIR}/ids_${d}.tsv") variants"
done

for d in SPOR FAM NEWC; do cut -f1 "${OUT_DIR}/ids_${d}.tsv" | sort -u > "${OUT_DIR}/idonly_${d}.txt"; done
comm -12 "${OUT_DIR}/idonly_SPOR.txt" "${OUT_DIR}/idonly_FAM.txt" | comm -12 - "${OUT_DIR}/idonly_NEWC.txt" \
  > "${OUT_DIR}/common_variant_ids.txt"
N_COMMON=$(wc -l < "${OUT_DIR}/common_variant_ids.txt")
N_SPOR=$(wc -l < "${OUT_DIR}/idonly_SPOR.txt")
echo "Variants in all three datasets: ${N_COMMON} (sporadic_harmonised has ${N_SPOR})"
if [[ "${N_COMMON}" -lt $((N_SPOR * 98 / 100)) ]]; then
  echo "ERROR: fewer than 98% of the sporadic_harmonised variants are in the new controls."
  echo "       The variant IDs in stage05 probably differ from the IDs in sporadic_harmonised."
  echo "       Send me: head -3 of ${SPOR}.pvar and ${NEWC}.pvar"
  exit 1
fi

# REF/ALT of the familial and new-control data must equal sporadic_harmonised
for d in FAM NEWC; do
  N_BAD=$(awk -F'\t' 'NR == FNR { r[$1] = $2 "/" $3; next }
                       ($1 in r) && r[$1] != $2 "/" $3 { bad++ }
                       END { print bad + 0 }' "${OUT_DIR}/ids_SPOR.tsv" "${OUT_DIR}/ids_${d}.tsv")
  echo "${d}: variants whose REF/ALT differ from sporadic_harmonised: ${N_BAD}"
  if [[ "${N_BAD}" -ne 0 ]]; then
    echo "ERROR: allele order differs for ${d}. Do not merge. Send me this output."
    exit 1
  fi
done

###############################################################################
# STEP 2: groups table + extraction with one PHENO1 definition
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Groups table and extraction"
echo "============================================================"

# sample_groups.tsv (script 10): #FID IID PHENO1 GROUP for 58 familial + 3,124 existing
# GROUP: 0 control, 1 sporadic case, 2 familial case
awk -v OFS="\t" '
  BEGIN { print "#FID", "IID", "PHENO1", "GROUP", "SET", "SAMPLE_ID" }
  FNR == 1 && FILENAME == ARGV[1] { next }
  FILENAME == ARGV[1] {
    set = ($4 == 0) ? "control_for_sporadic" : (($4 == 1) ? "sporadic_case" : "familial_case")
    print $1, $2, $3, $4, set, $1 "_" $2
    next
  }
  FNR == 1 { next }
  { print $1, $2, 1, 0, "control_for_familial", $1 "_" $2 }
' "${SAMPLE_GROUPS}" "${NEW_SAMPLES}" > "${OUT_DIR}/all_samples_groups.tsv"

echo "Samples by set:"
awk 'NR > 1 { n[$5]++ } END { for (k in n) print "  " k ": " n[k] }' "${OUT_DIR}/all_samples_groups.tsv" | sort
echo "Total samples: $(($(wc -l < "${OUT_DIR}/all_samples_groups.tsv") - 1))"
if [[ "$(awk 'NR > 1 { print $2 }' "${OUT_DIR}/all_samples_groups.tsv" | sort | uniq -d | wc -l)" -ne 0 ]]; then
  echo "ERROR: duplicate IIDs across the groups"; exit 1
fi

# plink2 phenotype file (PHENO1 only)
awk -v OFS="\t" 'NR == 1 { print "#FID", "IID", "PHENO1"; next } { print $1, $2, $3 }' \
  "${OUT_DIR}/all_samples_groups.tsv" > "${OUT_DIR}/pheno_for_plink.tsv"

for d in SPOR FAM NEWC; do
  plink2 --pfile "${!d}" \
    --extract "${OUT_DIR}/common_variant_ids.txt" \
    --pheno "${OUT_DIR}/pheno_for_plink.tsv" --pheno-name PHENO1 \
    --make-pgen --sort-vars \
    --threads "${THREADS}" \
    --out "${OUT_DIR}/part_${d}"
done

###############################################################################
# STEP 3: merge the three sample sets with bcftools + final SNP QC
#
# plink2 2.00a5.12 cannot merge filesets that share variants but have different
# samples ("Non-concatenating --pmerge is under development"), so the samples
# are merged as VCFs. All three have identical sites, so this is a plain
# column-wise merge (-m none = never combine different sites).
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Export the three parts and merge samples with bcftools"
echo "============================================================"

PART_VCF_DIR="${OUT_DIR}/part_vcf"
MERGED_DIR="${OUT_DIR}/merged_vcf"
mkdir -p "${PART_VCF_DIR}" "${MERGED_DIR}"

for d in SPOR NEWC FAM; do
  if [[ -s "${PART_VCF_DIR}/${d}.vcf.gz.tbi" ]]; then
    echo "${d}: part VCF exists, skipping"; continue
  fi
  plink2 --pfile "${OUT_DIR}/part_${d}" \
    --export vcf bgz id-delim=_ \
    --threads "${THREADS}" \
    --out "${PART_VCF_DIR}/${d}"
  tabix -f -p vcf "${PART_VCF_DIR}/${d}.vcf.gz"
done

# Same samples in the merged VCF as in the groups table, no sample in two parts
for d in SPOR NEWC FAM; do bcftools query -l "${PART_VCF_DIR}/${d}.vcf.gz"; done | sort > "${OUT_DIR}/vcf_sample_names.txt"
awk 'NR > 1 { print $6 }' "${OUT_DIR}/all_samples_groups.tsv" | sort > "${OUT_DIR}/groups_sample_names.txt"
if ! cmp -s "${OUT_DIR}/vcf_sample_names.txt" "${OUT_DIR}/groups_sample_names.txt"; then
  echo "ERROR: sample names in the part VCFs differ from the groups table (FID_IID)."
  echo "       diff vcf_sample_names.txt groups_sample_names.txt in ${OUT_DIR}"
  diff "${OUT_DIR}/vcf_sample_names.txt" "${OUT_DIR}/groups_sample_names.txt" | head
  exit 1
fi
echo "Sample names: $(wc -l < "${OUT_DIR}/vcf_sample_names.txt") in the VCFs, identical to the groups table"

###############################################################################
# STEP 4: per chromosome: merge, --geno 0.05 equivalent, fixref
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4: Per chromosome: merge, drop variants >5% missing, fix REF/ALT"
echo "============================================================"

N_VARIANTS_TOTAL=0
for chr in {1..22}; do
  MERGED="${MERGED_DIR}/chr${chr}.vcf.gz"
  FIXED="${FIXED_DIR}/chr${chr}.vcf.gz"

  if [[ -s "${FIXED}" && -s "${FIXED}.tbi" && -s "${MERGED}.tbi" ]]; then
    echo "chr${chr}: fixed VCF exists, skipping"; continue
  fi

  # merge, then keep variants with at most 5% missing genotypes (plink2 --geno 0.05)
  bcftools merge -m none -r "${chr}" \
    "${PART_VCF_DIR}/SPOR.vcf.gz" "${PART_VCF_DIR}/NEWC.vcf.gz" "${PART_VCF_DIR}/FAM.vcf.gz" \
    | bcftools view -i 'F_MISSING<=0.05' -Oz -o "${MERGED}"
  tabix -f -p vcf "${MERGED}"

  rm -f "${FIXED}" "${FIXED}.tbi"
  bcftools +fixref "${MERGED}" -Oz -o "${FIXED}" -- -f "${REF}" -m flip -d
  tabix -f -p vcf "${FIXED}"

  echo "chr${chr}: $(bcftools index -n "${FIXED}") variants"
done

###############################################################################
# STEP 5: checks
###############################################################################

echo ""
echo "============================================================"
echo "STEP 5: Checks"
echo "============================================================"

echo "Variants per chromosome and total:"
TOTAL=0
for chr in {1..22}; do
  n=$(bcftools index -n "${FIXED_DIR}/chr${chr}.vcf.gz"); TOTAL=$((TOTAL + n))
done
echo "  total variants after the missingness filter: ${TOTAL} (of ${N_COMMON} common)"
echo "  samples in chr1: $(bcftools query -l "${FIXED_DIR}/chr1.vcf.gz" | wc -l) (expected 3751)"

echo ""
echo "Per-sample missingness by set (familial WGS samples should not be higher than the array samples):"
for chr in {1..22}; do
  plink2 --vcf "${MERGED_DIR}/chr${chr}.vcf.gz" --double-id \
    --missing sample-only \
    --threads "${THREADS}" --out "${OUT_DIR}/miss_chr${chr}" >/dev/null
done
awk -v OFS="\t" '
  FILENAME == ARGV[1] { if (FNR > 1) set[$6] = $5; next }
  FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "IID" || $i == "#IID") iid = i
                                          if ($i == "MISSING_CT") mc = i
                                          if ($i == "OBS_CT") oc = i }
             next }
  { m[$iid] += $mc; o[$iid] += $oc }
  END {
    for (s in m) { f = m[s] / (m[s] + o[s]); g = set[s]; n[g]++; sum[g] += f; if (f > mx[g]) mx[g] = f }
    for (g in n) printf "  %-22s n=%-5d mean missing=%.4f  max=%.4f\n", g, n[g], sum[g] / n[g], mx[g]
  }' "${OUT_DIR}/all_samples_groups.tsv" "${OUT_DIR}"/miss_chr*.smiss | sort

echo ""
echo "fixref stats on the FIXED chr22 (swapped should now be ~0):"
bcftools +fixref "${FIXED_DIR}/chr22.vcf.gz" -- -f "${REF}" 2>/dev/null | grep -E "^NS" || true

echo ""
echo "DONE."
echo "Upload to Michigan: ${FIXED_DIR}/chr1.vcf.gz ... chr22.vcf.gz"
echo "Groups table (all samples): ${OUT_DIR}/all_samples_groups.tsv"