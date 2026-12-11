#!/bin/bash
set -euo pipefail

###############################################################################
# 8. RE-GENOTYPE THE FAMILIAL WGS SAMPLES AT THE ARRAY SITES, FROM THE gVCFs
#
# Why: the existing 59-sample merged VCF has no 0/0 genotypes at all (hom-ref
# calls were turned into ./.), so ~66% of genotypes at array SNPs are missing.
# The 59 gVCFs themselves are fine (~32x, proper reference blocks), so we
# re-genotype only the array SNP positions from them.
#
# What this does:
#   1. Takes the sporadic/control array SNVs (hg19) from the final cohort
#   2. Lifts those positions hg19 -> hg38 (the gVCFs are hg38)
#   3. GATK GenomicsDBImport + GenotypeGVCFs --include-non-variant-sites on
#      just those positions, per chromosome (59 samples)
#   4. Splits multiallelics, keeps the record whose alleles match the array
#      pair, writes it back with the ARRAY's hg19 chrom/pos/ID
#   5. Converts to PLINK1 (familial_KC_arraysites.{bed,bim,fam})
#
# Then run 09.integrate_familial_kc.sh on the new bfile:
#   FAM_BFILE=<REGEN_DIR>/familial_KC_arraysites \
#   OUT_DIR=<BASE>/4_familial_integration_regeno \
#   bash 09.integrate_familial_kc.sh
#
# Resumable per chromosome (skips chromosomes whose GATK output exists).
# UNTESTED against your data. Run it in tmux/screen, it will take a while.
###############################################################################

###############################################################################
# PATHS
###############################################################################

WGS_DIR="/home/fbraddock/nas/FreddieBraddock/WGS"
GVCF_DIR="${WGS_DIR}/0_VCF"
HG38_REF="${WGS_DIR}/reference/hg38.fa"

CHAIN_19TO38="${WGS_DIR}/reference/hg19ToHg38.over.chain.gz"
CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
SPOR_PREFIX="${BASE}/3_PCA_ethnicity_match/final_ethnicity_matched_SNP_QC"

REGEN_DIR="${BASE}/5_familial_regenotyped"

# GenomicsDB workspaces are I/O heavy: keep them on LOCAL disk, not the NAS
WORK_DIR="${HOME}/regenotype_work"

###############################################################################
# OPTIONS
###############################################################################

THREADS=16
JAVA_MEM="48g"
BATCH_SIZE=30

CONDA_SH="${HOME}/miniconda3/etc/profile.d/conda.sh"
GATK_ENV="GATK"
LIFTOVER_ENV="liftover_env"

###############################################################################
# SETUP
###############################################################################

mkdir -p "${REGEN_DIR}/gatk" "${REGEN_DIR}/intervals" "${WORK_DIR}/tmp"

use_env() {
  set +u
  # shellcheck disable=SC1090
  source "${CONDA_SH}"
  conda activate "$1"
  set -u
}

command -v plink2    >/dev/null 2>&1 || { echo "ERROR: plink2 not found";    exit 1; }
# remember the full path now: activating the GATK conda env later hides it
PLINK2="$(command -v plink2)"
command -v bcftools  >/dev/null 2>&1 || { echo "ERROR: bcftools not found";  exit 1; }

[[ -s "${HG38_REF}" ]] || { echo "ERROR: missing ${HG38_REF}"; exit 1; }

if [[ -s "${SPOR_PREFIX}.pgen" ]]; then
  SPOR_FLAG=(--pfile "${SPOR_PREFIX}")
elif [[ -s "${SPOR_PREFIX}.bed" ]]; then
  SPOR_FLAG=(--bfile "${SPOR_PREFIX}")
else
  echo "ERROR: no .pgen or .bed found for ${SPOR_PREFIX}"
  exit 1
fi

###############################################################################
# STEP 1: array SNV sites (hg19) -> BED, name = ID|REF|ALT
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: Array SNV sites"
echo "============================================================"

if [[ ! -s "${REGEN_DIR}/sites_hg19.bed" ]]; then
  plink2 "${SPOR_FLAG[@]}" --make-just-pvar \
    --threads "${THREADS}" --out "${REGEN_DIR}/sporadic_variants"

  awk 'BEGIN{OFS="\t"}
       /^#/ {next}
       ($1 ~ /^[0-9]+$/) && ($1+0 >= 1) && ($1+0 <= 22) &&
       ($4 ~ /^[ACGT]$/) && ($5 ~ /^[ACGT]$/) {
         print "chr"$1, $2-1, $2, $3"|"$4"|"$5
       }' "${REGEN_DIR}/sporadic_variants.pvar" > "${REGEN_DIR}/sites_hg19.bed"
fi
echo "Array SNV sites (hg19): $(wc -l < "${REGEN_DIR}/sites_hg19.bed")"

###############################################################################
# STEP 2: liftover hg19 -> hg38
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Liftover hg19 -> hg38"
echo "============================================================"

if [[ ! -s "${CHAIN_19TO38}" ]]; then
  echo "Chain file not found; trying to download:"
  echo "  ${CHAIN_URL}"
  if command -v wget >/dev/null 2>&1; then
    wget -O "${CHAIN_19TO38}" "${CHAIN_URL}"
  else
    curl -L -o "${CHAIN_19TO38}" "${CHAIN_URL}"
  fi
fi
[[ -s "${CHAIN_19TO38}" ]] || { echo "ERROR: no chain file at ${CHAIN_19TO38}"; exit 1; }

if [[ ! -s "${REGEN_DIR}/sites_hg38.raw.bed" ]]; then
  use_env "${LIFTOVER_ENV}"

  if command -v liftOver >/dev/null 2>&1; then
    liftOver "${REGEN_DIR}/sites_hg19.bed" "${CHAIN_19TO38}" \
      "${REGEN_DIR}/sites_hg38.raw.bed" "${REGEN_DIR}/sites_unmapped.bed"
  elif command -v CrossMap >/dev/null 2>&1; then
    CrossMap bed "${CHAIN_19TO38}" "${REGEN_DIR}/sites_hg19.bed" \
      "${REGEN_DIR}/sites_hg38.crossmap.txt"
    # Some CrossMap versions write "orig -> lifted" lines, others write the
    # lifted BED directly. Handle both; unmapped sites go to <out>.unmap.
    if grep -qF -m1 -- $'\t->\t' "${REGEN_DIR}/sites_hg38.crossmap.txt"; then
      awk 'BEGIN{FS=OFS="\t"} $5=="->" {print $6,$7,$8,$9}' \
        "${REGEN_DIR}/sites_hg38.crossmap.txt" > "${REGEN_DIR}/sites_hg38.raw.bed"
    else
      awk 'BEGIN{FS=OFS="\t"} NF>=4 && $2 ~ /^[0-9]+$/ {print $1,$2,$3,$4}' \
        "${REGEN_DIR}/sites_hg38.crossmap.txt" > "${REGEN_DIR}/sites_hg38.raw.bed"
    fi
  else
    echo "ERROR: neither liftOver nor CrossMap found in env ${LIFTOVER_ENV}"
    exit 1
  fi
fi
if [[ ! -s "${REGEN_DIR}/sites_hg38.raw.bed" ]]; then
  echo "ERROR: liftover produced no sites. First lines of what was written:"
  echo "--- sites_hg19.bed (input)";           head -n 3 "${REGEN_DIR}/sites_hg19.bed"
  echo "--- sites_hg38.crossmap.txt (output)"; head -n 3 "${REGEN_DIR}/sites_hg38.crossmap.txt" 2>/dev/null || true
  echo "--- unmapped";                         head -n 3 "${REGEN_DIR}/sites_hg38.crossmap.txt.unmap" "${REGEN_DIR}/sites_unmapped.bed" 2>/dev/null || true
  exit 1
fi
echo "Lifted sites: $(wc -l < "${REGEN_DIR}/sites_hg38.raw.bed")"

###############################################################################
# STEP 3: clean the lifted sites, build the site map and per-chr intervals
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Site map + intervals"
echo "============================================================"

# keep single-base sites that stayed on the same chromosome;
# drop hg38 positions that more than one array site lifted to
awk 'BEGIN{FS=OFS="\t"}
     {
       split($4, a, "|"); split(a[1], b, ":")
       if (($3 - $2) == 1 && $1 == "chr" b[1]) {
         key = $1 ":" $3
         n[key]++
         line[key] = $1 OFS $3 OFS b[1] OFS b[2] OFS a[1] OFS a[2] OFS a[3]
       } else {
         bad++
       }
     }
     END {
       for (k in n) { if (n[k] == 1) print line[k]; else dup++ }
       printf("Dropped (multi-base / chrom change): %d; dropped (hg38 position shared): %d\n",
              bad+0, dup+0) > "/dev/stderr"
     }' "${REGEN_DIR}/sites_hg38.raw.bed" \
  | sort -k1,1V -k2,2n > "${REGEN_DIR}/site_map.tsv"
# site_map.tsv columns:
#   1 hg38chr  2 hg38pos  3 hg19chr  4 hg19pos  5 arrayID  6 arrayREF  7 arrayALT

[[ -s "${REGEN_DIR}/site_map.tsv" ]] || { echo "ERROR: site map is empty"; exit 1; }
echo "Sites in map: $(wc -l < "${REGEN_DIR}/site_map.tsv")"

for c in {1..22}; do
  awk -v c="chr${c}" 'BEGIN{FS=OFS="\t"} $1==c {print $1, $2-1, $2}' \
    "${REGEN_DIR}/site_map.tsv" > "${REGEN_DIR}/intervals/chr${c}.bed"
done

###############################################################################
# STEP 4: sample map for ALL gVCFs
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4: Sample map"
echo "============================================================"

SAMPLE_MAP="${REGEN_DIR}/sample_map_all.txt"

if [[ ! -s "${SAMPLE_MAP}" ]]; then
  : > "${SAMPLE_MAP}"
  for f in "${GVCF_DIR}"/*.final.g.vcf.gz; do
    [[ -s "${f}.tbi" ]] || { echo "ERROR: missing index ${f}.tbi"; exit 1; }
    s=$(bcftools query -l "${f}")
    printf "%s\t%s\n" "${s}" "${f}" >> "${SAMPLE_MAP}"
  done
fi
echo "Samples in map: $(wc -l < "${SAMPLE_MAP}")"
if [[ -n "$(cut -f1 "${SAMPLE_MAP}" | sort | uniq -d | head -n 1)" ]]; then
  echo "ERROR: duplicate sample names in ${SAMPLE_MAP}"
  exit 1
fi

###############################################################################
# STEP 5: GATK, per chromosome, array positions only
###############################################################################

###############################################################################
# STEP 4b: subset every gVCF to the array positions (tabix random access)
#
# Reading whole-chromosome gVCFs from the NAS was far too slow (chr1 ran 3h
# without finishing batch 1). Here each gVCF is cut down to just the records
# overlapping the array sites, in parallel, and GATK then imports the small
# files. A damaged compressed block only causes a failure if it holds one of
# our sites, and the failing sample is named.
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4b: Subset gVCFs to array positions"
echo "============================================================"

SUBSET_DIR="${REGEN_DIR}/subset"
SUBSET_PAR=8
mkdir -p "${SUBSET_DIR}"

awk 'BEGIN{FS=OFS="\t"} {print $1, $2}' "${REGEN_DIR}/site_map.tsv" \
  > "${REGEN_DIR}/sites_hg38.regions.tsv"

subset_one() {
  local s="$1" f="$2"
  local out="${SUBSET_DIR}/${s}.g.vcf.gz"
  if [[ -s "${out}.tbi" ]]; then echo "OK ${s} (already done)"; return 0; fi
  if bcftools view -R "${REGEN_DIR}/sites_hg38.regions.tsv" -Oz -o "${out}.tmp" "${f}" 2> "${out}.err" \
     && bgzip -t "${out}.tmp" \
     && mv -f "${out}.tmp" "${out}" \
     && bcftools index -t -f "${out}"; then
    rm -f "${out}.err"
    echo "OK ${s}"
  else
    rm -f "${out}.tmp" "${out}"
    echo "FAIL ${s}"
  fi
}
export -f subset_one
export SUBSET_DIR REGEN_DIR

while IFS=$'\t' read -r s f; do
  printf '%s\0%s\0' "${s}" "${f}"
done < "${SAMPLE_MAP}" \
  | xargs -0 -n2 -P "${SUBSET_PAR}" bash -c 'subset_one "$0" "$1"' \
  | tee "${REGEN_DIR}/subset_status.txt"

if grep -q '^FAIL' "${REGEN_DIR}/subset_status.txt"; then
  echo ""
  echo "ERROR: these gVCFs could not be read at the array positions (corrupt or truncated):"
  grep '^FAIL' "${REGEN_DIR}/subset_status.txt"
  echo "Error text is in ${SUBSET_DIR}/<sample>.g.vcf.gz.err"
  echo "Re-copy or regenerate those gVCFs, then re-run (finished samples are skipped)."
  exit 1
fi

SUBSET_MAP="${REGEN_DIR}/sample_map_subset.txt"
awk -v d="${SUBSET_DIR}" 'BEGIN{FS=OFS="\t"} {print $1, d "/" $1 ".g.vcf.gz"}' \
  "${SAMPLE_MAP}" > "${SUBSET_MAP}"
echo "Subset samples: $(wc -l < "${SUBSET_MAP}")"

echo ""
echo "============================================================"
echo "STEP 5: GenomicsDBImport + GenotypeGVCFs (all-sites)"
echo "============================================================"

use_env "${GATK_ENV}"
command -v gatk >/dev/null 2>&1 || { echo "ERROR: gatk not found in env ${GATK_ENV}"; exit 1; }

for c in {1..22}; do
  OUT="${REGEN_DIR}/gatk/chr${c}.vcf.gz"
  BED="${REGEN_DIR}/intervals/chr${c}.bed"
  WS="${WORK_DIR}/gdb_chr${c}"

  if [[ -s "${OUT}.tbi" ]]; then
    echo "chr${c}: already done, skipping"
    continue
  fi
  if [[ ! -s "${BED}" ]]; then
    echo "chr${c}: no sites, skipping"
    continue
  fi

  echo "---- chr${c}: $(wc -l < "${BED}") sites, started $(date) ----"
  rm -rf "${WS}"

  gatk --java-options "-Xmx${JAVA_MEM} -Xms${JAVA_MEM}" GenomicsDBImport \
    --genomicsdb-workspace-path "${WS}" \
    --sample-name-map "${SUBSET_MAP}" \
    -L "${BED}" \
    --merge-input-intervals \
    --reader-threads 8 \
    --batch-size "${BATCH_SIZE}" \
    --tmp-dir "${WORK_DIR}/tmp"

  gatk --java-options "-Xmx${JAVA_MEM} -Xms${JAVA_MEM}" GenotypeGVCFs \
    -R "${HG38_REF}" \
    -V "gendb://${WS}" \
    -L "${BED}" \
    --include-non-variant-sites \
    --tmp-dir "${WORK_DIR}/tmp" \
    -O "${OUT}"

  rm -rf "${WS}"
done

###############################################################################
# STEP 6: assemble, split multiallelics, keep the record matching the array
#         alleles, write back with the array's hg19 chrom/pos/ID
###############################################################################

echo ""
echo "============================================================"
echo "STEP 6: Assemble VCF with array IDs"
echo "============================================================"

CHR_LIST="${REGEN_DIR}/gatk/concat_list.txt"
: > "${CHR_LIST}"
for c in {1..22}; do
  [[ -s "${REGEN_DIR}/gatk/chr${c}.vcf.gz" ]] && echo "${REGEN_DIR}/gatk/chr${c}.vcf.gz" >> "${CHR_LIST}"
done

bcftools concat -f "${CHR_LIST}" -Ou \
  | bcftools annotate -x 'INFO,^FORMAT/GT' -Ou \
  | bcftools norm -m -any -f "${HG38_REF}" -c w -Ov \
  | awk -v MAP="${REGEN_DIR}/site_map.tsv" '
      BEGIN {
        FS = OFS = "\t"
        while ((getline line < MAP) > 0) {
          split(line, m, "\t")
          key = m[1] ":" m[2]
          id[key] = m[5]; ra[key] = m[6]; aa[key] = m[7]
          c19[key] = m[3]; p19[key] = m[4]
          nmap++
        }
      }
      /^##contig/ || /^##reference/ { next }
      /^#/ { print; next }
      {
        key = $1 ":" $2
        if (!(key in id)) { nokey++; next }
        ref = $4; alt = $5
        if (alt == ".") {
          # monomorphic in the 59 samples: set ALT to the array allele
          if      (ref == ra[key]) alt = aa[key]
          else if (ref == aa[key]) alt = ra[key]
          else { noallele++; next }
          mono++
        } else {
          p1 = (ref < alt) ? ref "/" alt : alt "/" ref
          p2 = (ra[key] < aa[key]) ? ra[key] "/" aa[key] : aa[key] "/" ra[key]
          if (p1 != p2) { nopair++; next }
        }
        if (seen[id[key]]++) { dup++; next }
        $1 = c19[key]; $2 = p19[key]; $3 = id[key]; $4 = ref; $5 = alt
        # genotypes are GT-only; any allele index >= 2 is invalid here
        for (i = 10; i <= NF; i++) { g = $i; gsub(/[2-9]/, ".", g); $i = g }
        print
        kept++
      }
      END {
        printf("Array sites in map:                 %d\n", nmap)        > "/dev/stderr"
        printf("Records kept:                       %d\n", kept)        > "/dev/stderr"
        printf("  of which monomorphic in familial: %d\n", mono + 0)    > "/dev/stderr"
        printf("Skipped, position not in map:       %d\n", nokey + 0)   > "/dev/stderr"
        printf("Skipped, allele pair mismatch:      %d\n", nopair + 0)  > "/dev/stderr"
        printf("Skipped, REF not in array pair:     %d\n", noallele + 0)> "/dev/stderr"
        printf("Skipped, duplicate ID:              %d\n", dup + 0)     > "/dev/stderr"
      }' \
  > "${REGEN_DIR}/familial_array_sites.vcf" \
  2> "${REGEN_DIR}/assemble_report.txt"

cat "${REGEN_DIR}/assemble_report.txt"

###############################################################################
# STEP 7: PLINK1 bfile + missingness check
###############################################################################

echo ""
echo "============================================================"
echo "STEP 7: PLINK conversion"
echo "============================================================"

"${PLINK2}" \
  --vcf "${REGEN_DIR}/familial_array_sites.vcf" \
  --double-id \
  --vcf-half-call missing \
  --max-alleles 2 \
  --make-bed \
  --threads "${THREADS}" \
  --out "${REGEN_DIR}/familial_KC_arraysites"

"${PLINK2}" \
  --bfile "${REGEN_DIR}/familial_KC_arraysites" \
  --missing \
  --threads "${THREADS}" \
  --out "${REGEN_DIR}/familial_KC_arraysites_miss"

echo ""
echo "Per-variant missingness (F_MISS) in bins of 0.1:"
awk 'NR>1{b=int($5*10); if(b>9)b=9; c[b]++} END{for(i=0;i<=9;i++) print i/10, c[i]+0}' \
  "${REGEN_DIR}/familial_KC_arraysites_miss.vmiss"

echo ""
echo "Per-sample missingness, worst 5:"
sort -k5,5gr "${REGEN_DIR}/familial_KC_arraysites_miss.smiss" | head -n 5

echo ""
echo "DONE. bfile: ${REGEN_DIR}/familial_KC_arraysites"
echo "Next: FAM_BFILE=${REGEN_DIR}/familial_KC_arraysites OUT_DIR=${BASE}/4_familial_integration_regeno bash 9integrate_familial_KC.sh"