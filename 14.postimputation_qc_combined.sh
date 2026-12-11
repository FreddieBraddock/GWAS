#!/bin/bash
set -euo pipefail

###############################################################################
# 14. POST-IMPUTATION QC + MERGE for the combined imputation (3,751 samples)
#
# NOTE: this imputation was run on the TOPMed server, so the output is hg38
# (the input arrays were hg19; the server lifts over). Variant IDs here are
# hg38 chr:pos:ref:alt and are NOT comparable with the hg19 IDs of the array data.
#
# Same filters as the GWAS script (6.*): R2 >= 0.8 from chr{N}.info.gz,
# MAF >= 0.01, HWE p >= 1e-6 (controls only because case/control PHENO is
# loaded), duplicate IDs removed. Run AFTER unzipping the Michigan results
# (script 5 pointed at the new job).
#
# Expects:  ${IMPUTE_DIR}/unzipped/chr{1..22}.dose.vcf.gz and chr{N}.info.gz
#           (set IMPUTE_DIR if you downloaded somewhere else)
#
# Outputs (in ${IMPUTE_DIR}):
#   all_samples_pheno.txt, all_samples_sex.txt   (FID 0, IID = FID_IID)
#   combined_qc.{pgen,pvar,psam}                 all 3,751 samples, chr1-22
#   analysis_sets/sporadic_gwas_keep.txt         284 sporadic cases + 2,840 controls
#   analysis_sets/familial_keep.txt              58 familial + 569 matched controls
#   analysis_sets/sporadic_gwas_set.*, familial_set.*  pfiles for each analysis
#
# UNTESTED against your data. Read the counts it prints.
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
COMBINED_DIR="${BASE}/8_combined_imputation"
# All outputs of this script go to IMPUTE_DIR (on rdss, not the NAS). The files it
# READS from the NAS (all_samples_groups.tsv, part_*.psam) are inputs only.
IMPUTE_DIR="${IMPUTE_DIR:-/home/fbraddock/rdss_KC/KC_GWAS/imputed_output}"
GROUPS_TSV="${COMBINED_DIR}/all_samples_groups.tsv"

RSQ_THRESHOLD=0.8
MAF_THRESHOLD=0.01
HWE_THRESHOLD=1e-6
HARD_CALL_THRESHOLD=0.4999
THREADS=36

command -v plink2 >/dev/null 2>&1 || { echo "ERROR: plink2 not found"; exit 1; }
[[ -s "${GROUPS_TSV}" ]] || { echo "ERROR: missing ${GROUPS_TSV}"; exit 1; }
[[ -d "${IMPUTE_DIR}/unzipped" ]] || { echo "ERROR: missing ${IMPUTE_DIR}/unzipped (unzip the Michigan results first)"; exit 1; }

PHENO="${IMPUTE_DIR}/all_samples_pheno.txt"
SEX_FILE="${IMPUTE_DIR}/all_samples_sex.txt"
SET_DIR="${IMPUTE_DIR}/analysis_sets"
mkdir -p "${SET_DIR}"

###############################################################################
# STEP 0: phenotype + sex files (IID = FID_IID, FID = 0, as in the first GWAS)
###############################################################################

echo ""
echo "============================================================"
echo "STEP 0: Phenotype and sex files"
echo "============================================================"

# PHENO1: 1 = control, 2 = case (familial cases are 2). Used only for the HWE test
# here; each analysis picks its own samples with the keep files below.
awk -v OFS="\t" 'BEGIN { print "FID", "IID", "PHENO" } NR > 1 { print 0, $6, $3 }' "${GROUPS_TSV}" > "${PHENO}"

# Genetic sex from the three parts (0 = unknown; the familial samples have none)
awk -v OFS="\t" '
  BEGIN { print "FID", "IID", "GENETIC_SEX" }
  FNR == 1 { next }
  { s = ($3 == 1 || $3 == 2) ? $3 : 0; print 0, $1 "_" $2, s }
' "${COMBINED_DIR}/part_SPOR.psam" "${COMBINED_DIR}/part_NEWC.psam" "${COMBINED_DIR}/part_FAM.psam" > "${SEX_FILE}"

echo "Phenotype rows: $(($(wc -l < "${PHENO}") - 1)) | sex rows: $(($(wc -l < "${SEX_FILE}") - 1))"
echo "Sex coding (0 = unknown):"
awk 'NR > 1 { print $3 }' "${SEX_FILE}" | sort | uniq -c

###############################################################################
# STEP 1: per chromosome R2 keep-list -> import -> MAF/HWE QC
###############################################################################

QCD=()
for CHR in $(seq 1 22); do
  VCF="${IMPUTE_DIR}/unzipped/chr${CHR}.dose.vcf.gz"
  INFO="${IMPUTE_DIR}/unzipped/chr${CHR}.info.gz"
  P="${IMPUTE_DIR}/chr${CHR}"
  KEEP="${P}_rsq_keep.snplist"
  S1="${P}_step1_rsq"
  S2="${P}_step2_qc"

  if [[ ! -f "${VCF}" || ! -f "${INFO}" ]]; then
    echo "SKIPPED chr${CHR}: missing VCF or info file"; continue
  fi
  if [[ -s "${S2}.pgen" ]]; then
    echo "chr${CHR}: QC'd pgen exists, skipping"; QCD+=("${S2}"); continue
  fi

  echo ""
  echo "===== chr${CHR}: R2 >= ${RSQ_THRESHOLD} keep-list ====="
  # Handles both info layouts: VCF-like (INFO field with R2=) and the older
  # "SNP REF(0) ALT(1) ... Rsq" table. "chr" prefixes are removed so the IDs
  # equal what plink2 writes ('@:#:$r:$a' gives 1:pos:ref:alt, no chr).
  zcat "${INFO}" | awk -F'\t' -v thr="${RSQ_THRESHOLD}" '
    /^##/ { next }
    mode == "" {
      if ($1 == "SNP") { mode = "old"; for (i = 1; i <= NF; i++) if ($i == "Rsq") rc = i; next }
      mode = "vcf"
      if ($1 == "#CHROM") next
    }
    mode == "old" {
      id = $1; n = split(id, a, ":"); sub(/^chr/, "", id)
      if (n == 2) id = id ":" $2 ":" $3
      if (rc != "" && $rc != "" && $rc + 0 >= thr) print id
      next
    }
    mode == "vcf" {
      chrom = $1; sub(/^chr/, "", chrom)
      r2 = ""; m = split($8, f, ";")
      for (i = 1; i <= m; i++) if (f[i] ~ /^R2=/) { split(f[i], kv, "="); r2 = kv[2] }
      if (r2 != "" && r2 + 0 >= thr) print chrom ":" $2 ":" $4 ":" $5
    }' > "${KEEP}"
  echo "chr${CHR}: variants with R2 >= ${RSQ_THRESHOLD}: $(wc -l < "${KEEP}")  (first IDs: $(head -2 "${KEEP}" | tr '\n' ' '))"
  [[ -s "${KEEP}" ]] || { echo "SKIPPED chr${CHR}: no variants pass R2"; continue; }

  plink2 --vcf "${VCF}" dosage=DS \
    --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 100 missing \
    --extract "${KEEP}" \
    --hard-call-threshold "${HARD_CALL_THRESHOLD}" \
    --make-pgen --threads "${THREADS}" --out "${S1}"

  plink2 --pfile "${S1}" \
    --pheno "${PHENO}" --pheno-name PHENO \
    --rm-dup exclude-all --maf "${MAF_THRESHOLD}" --hwe "${HWE_THRESHOLD}" \
    --make-pgen --threads "${THREADS}" --out "${S2}"

  [[ -s "${S2}.pgen" ]] || { echo "ERROR: QC failed for chr${CHR}"; tail -30 "${S2}.log"; exit 1; }
  echo "chr${CHR}: variants after QC: $(grep -vc '^#' "${S2}.pvar")"
  QCD+=("${S2}")
done

[[ "${#QCD[@]}" -gt 0 ]] || { echo "ERROR: no chromosome produced output"; exit 1; }
echo ""
echo "Chromosomes with QC'd output: ${#QCD[@]} / 22"
if [[ "${#QCD[@]}" -ne 22 ]]; then echo "WARNING: not all 22 chromosomes are present."; fi

###############################################################################
# STEP 2: merge chromosomes (same samples, different variants = concatenation)
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Merge chr1-22"
echo "============================================================"

MERGE_LIST="${IMPUTE_DIR}/combined_merge_list.txt"
printf '%s\n' "${QCD[@]}" > "${MERGE_LIST}"

if [[ "${#QCD[@]}" -eq 1 ]]; then
  plink2 --pfile "${QCD[0]}" --make-pgen --out "${IMPUTE_DIR}/combined_qc"
else
  plink2 --pmerge-list "${MERGE_LIST}" --make-pgen --threads "${THREADS}" --out "${IMPUTE_DIR}/combined_qc"
fi
[[ -s "${IMPUTE_DIR}/combined_qc.pgen" ]] || { echo "ERROR: merge failed"; exit 1; }

echo "Combined: $(($(wc -l < "${IMPUTE_DIR}/combined_qc.psam") - 1)) samples, $(grep -vc '^#' "${IMPUTE_DIR}/combined_qc.pvar") variants"

###############################################################################
# STEP 3: sample sets for each analysis
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Analysis sample sets"
echo "============================================================"

# SET column (5) of all_samples_groups.tsv; IID = column 6 (FID_IID), FID = 0
awk -v OFS="\t" 'NR > 1 && ($5 == "sporadic_case" || $5 == "control_for_sporadic") { print 0, $6 }' "${GROUPS_TSV}" > "${SET_DIR}/sporadic_gwas_keep.txt"
awk -v OFS="\t" 'NR > 1 && ($5 == "familial_case" || $5 == "control_for_familial") { print 0, $6 }' "${GROUPS_TSV}" > "${SET_DIR}/familial_keep.txt"
echo "sporadic GWAS set: $(wc -l < "${SET_DIR}/sporadic_gwas_keep.txt") (expected 3124)"
echo "familial set:      $(wc -l < "${SET_DIR}/familial_keep.txt") (expected 627 = 58 + 569)"

for s in sporadic_gwas familial; do
  plink2 --pfile "${IMPUTE_DIR}/combined_qc" \
    --keep "${SET_DIR}/${s}_keep.txt" \
    --pheno "${PHENO}" --pheno-name PHENO \
    --make-pgen --threads "${THREADS}" \
    --out "${SET_DIR}/${s}_set"
  echo "${s}: $(($(wc -l < "${SET_DIR}/${s}_set.psam") - 1)) samples; PHENO counts (1 = control, 2 = case):"
  awk 'NR > 1 { print $NF }' "${SET_DIR}/${s}_set.psam" | sort | uniq -c
done

echo ""
echo "DONE."
echo "Combined QC'd data:  ${IMPUTE_DIR}/combined_qc"
echo "Analysis sets:       ${SET_DIR}/"