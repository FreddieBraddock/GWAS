#!/bin/bash
set -euo pipefail

###############################################################################
# 9. INTEGRATE FAMILIAL KC (WGS, hg19) WITH SPORADIC KC + UKB CONTROLS (ARRAY)
#
# Aim: harmonise the familial WGS PLINK dataset to the existing sporadic/control
# dataset and keep ONLY the variants present in both, so that all three groups
# (familial, sporadic, controls) can be scored with the same variants.
#
# Conventions inherited from the existing pipeline (03.qc_matching_imputation_vcf.sh):
#   - hg19, bare chromosome names (1..22, no "chr")
#   - variant IDs are CHR:POS:REF:ALT
#   - the sporadic/control dataset is NOT modified: its IDs are the reference
#     naming, so any existing base GWAS / score files keyed to them still work
#
# What this script does:
#   1. Writes variant tables (CHROM POS ID REF ALT) for both datasets
#   2. Matches variants on CHROM:POS + the UNORDERED allele pair, so a REF/ALT
#      swap between WGS and array does not lose the variant
#   3. Excludes: strand-ambiguous SNPs (optional), strand flips, allele
#      mismatches, positions duplicated within either dataset
#   4. Extracts the matched variants from the familial data, applies a variant
#      missingness filter, and renames familial IDs to the sporadic IDs
#   5. Extracts exactly the surviving variants from the sporadic/control data
#   6. Checks both outputs have identical variant ID sets
#   7. (optional) scores all three groups with one score file
#
# Outputs (in OUT_DIR):
#   familial_harmonised.{pgen,pvar,psam}
#   sporadic_harmonised.{pgen,pvar,psam}
#   harmonisation_report.txt, excluded_*.tsv
#
# UNTESTED against your data. Run it, then read harmonisation_report.txt before
# using the outputs.
###############################################################################

###############################################################################
# PATHS
###############################################################################

WGS_DIR="/home/fbraddock/nas/FreddieBraddock/WGS"
# Override from the shell, e.g. FAM_BFILE=/path/familial_KC_arraysites bash 8...sh
FAM_BFILE="${FAM_BFILE:-${WGS_DIR}/7_plink_merged_wgs_hg19/familial_KC}"

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"

# Sporadic + UKB controls: final ethnicity-matched, SNP-QC'd cohort from step 3.
# Change this if the dataset you score is a different one (e.g. an imputed set).
SPOR_PREFIX="${BASE}/3_PCA_ethnicity_match/final_ethnicity_matched_SNP_QC"

OUT_DIR="${OUT_DIR:-${BASE}/4_familial_integration}"

###############################################################################
# OPTIONS
###############################################################################

THREADS=36
MEMORY=64000          # MB

SNVS_ONLY=true        # true = only single-base SNVs (recommended for PRS)
DROP_AMBIGUOUS=true   # true = drop A/T and C/G SNPs (strand cannot be verified)
FAM_GENO=0.05         # familial variant missingness filter (no MAF filter:
                      # the familial samples are related, so MAF is unreliable)

# Optional PRS scoring with ONE score file on all three groups.
# Leave SCORE_FILE empty to skip. Assumes a delimited file WITH a header line.
SCORE_FILE=""
SCORE_ID_COL=1        # variant ID column (must be CHR:POS:REF:ALT as in sporadic)
SCORE_A1_COL=2        # effect allele column
SCORE_BETA_COL=3      # effect size column

###############################################################################
# SETUP
###############################################################################

mkdir -p "${OUT_DIR}"

echo "Settings in use:"
echo "  FAM_BFILE  = ${FAM_BFILE}"
echo "  FAM_REMOVE = ${FAM_REMOVE:-<none>}"
echo "  SPOR_PREFIX= ${SPOR_PREFIX}"
echo "  OUT_DIR    = ${OUT_DIR}"

command -v plink2 >/dev/null 2>&1 || { echo "ERROR: plink2 not found"; exit 1; }
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not found"; exit 1; }

for ext in bed bim fam; do
  [[ -s "${FAM_BFILE}.${ext}" ]] || { echo "ERROR: missing ${FAM_BFILE}.${ext}"; exit 1; }
done

if [[ -s "${SPOR_PREFIX}.pgen" ]]; then
  SPOR_FLAG=(--pfile "${SPOR_PREFIX}")
elif [[ -s "${SPOR_PREFIX}.bed" ]]; then
  SPOR_FLAG=(--bfile "${SPOR_PREFIX}")
else
  echo "ERROR: no .pgen or .bed found for ${SPOR_PREFIX}"
  exit 1
fi

FAM_VARS="${OUT_DIR}/familial_variants_in"
SPOR_VARS="${OUT_DIR}/sporadic_variants_in"

###############################################################################
# STEP 1: variant tables
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: Variant tables"
echo "============================================================"

plink2 --bfile "${FAM_BFILE}" --make-just-pvar --out "${FAM_VARS}" --threads "${THREADS}"
plink2 "${SPOR_FLAG[@]}"      --make-just-pvar --out "${SPOR_VARS}" --threads "${THREADS}"

###############################################################################
# STEP 2: match variants (chr:pos + unordered allele pair)
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Harmonise variant sets"
echo "============================================================"

Rscript - \
  "${FAM_VARS}.pvar" \
  "${SPOR_VARS}.pvar" \
  "${OUT_DIR}" \
  "${SNVS_ONLY}" \
  "${DROP_AMBIGUOUS}" <<'RSCRIPT'

suppressPackageStartupMessages(library(data.table))

args      <- commandArgs(trailingOnly = TRUE)
fam_file  <- args[1]
spor_file <- args[2]
out_dir   <- args[3]
snvs_only <- tolower(args[4]) == "true"
drop_amb  <- tolower(args[5]) == "true"

read_pvar <- function(f) {
  x <- fread(f, skip = "#CHROM", select = 1:5, colClasses = "character")
  setnames(x, c("CHROM", "POS", "ID", "REF", "ALT"))
  x[, CHROM := sub("^chr", "", CHROM)]
  x[, POS := as.integer(POS)]
  x
}

fam  <- read_pvar(fam_file)
spor <- read_pvar(spor_file)

report <- character()
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  report <<- c(report, msg)
}

say("Familial variants in:  ", nrow(fam))
say("Sporadic variants in:  ", nrow(spor))

# keep autosomes only
aut <- as.character(1:22)
fam  <- fam[CHROM %in% aut]
spor <- spor[CHROM %in% aut]

# restrict to SNVs (or at least biallelic)
is_snv <- function(d) nchar(d$REF) == 1 & nchar(d$ALT) == 1 &
  d$REF %in% c("A","C","G","T") & d$ALT %in% c("A","C","G","T")
if (snvs_only) {
  fam  <- fam[is_snv(fam)]
  spor <- spor[is_snv(spor)]
} else {
  fam  <- fam[!grepl(",", ALT, fixed = TRUE)]
  spor <- spor[!grepl(",", ALT, fixed = TRUE)]
}
say("After autosome/", ifelse(snvs_only, "SNV", "biallelic"),
    " filter: familial ", nrow(fam), ", sporadic ", nrow(spor))

# drop positions that appear more than once within a dataset (ambiguous match)
drop_dup_pos <- function(d, label) {
  d[, key := paste(CHROM, POS, sep = ":")]
  dup <- duplicated(d$key) | duplicated(d$key, fromLast = TRUE)
  say("Positions duplicated within ", label, " (dropped): ", sum(dup))
  d[!dup]
}
fam  <- drop_dup_pos(fam,  "familial")
spor <- drop_dup_pos(spor, "sporadic")

# unordered allele pair
pair <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "/")
comp <- function(x) chartr("ACGT", "TGCA", x)
fam[,  pair := pair(REF, ALT)]
spor[, pair := pair(REF, ALT)]

m <- merge(fam, spor, by = c("CHROM", "POS"), suffixes = c(".fam", ".spor"))
say("Shared chr:pos: ", nrow(m))

# classify
m[, same_pair := pair.fam == pair.spor]
m[, flip_pair := !same_pair & snvs_only &
    pair(comp(REF.fam), comp(ALT.fam)) == pair.spor]
m[, ambiguous := pair.fam %in% c("A/T", "C/G")]

excl_mismatch <- m[!same_pair & !flip_pair]
excl_flip     <- m[(flip_pair)]
excl_ambig    <- m[same_pair & ambiguous]
keep          <- m[(same_pair)]
if (drop_amb) keep <- keep[ambiguous == FALSE]

say("Allele-set mismatch (excluded): ", nrow(excl_mismatch))
say("Strand flips (excluded, would need --flip): ", nrow(excl_flip))
say("Strand-ambiguous A/T, C/G among matches: ", nrow(excl_ambig),
    ifelse(drop_amb, " (excluded)", " (kept)"))
say("REF/ALT order swapped between datasets (kept, handled by ID rename): ",
    nrow(keep[REF.fam != REF.spor]))
say("Variants kept after harmonisation: ", nrow(keep))

if (nrow(excl_flip) > 0.01 * nrow(m)) {
  say("WARNING: >1% of shared positions look like strand flips. ",
      "Check the array strand before trusting the intersection.")
}

fwrite(excl_mismatch[, .(CHROM, POS, ID.fam, ID.spor)],
       file.path(out_dir, "excluded_allele_mismatch.tsv"), sep = "\t")
fwrite(excl_flip[, .(CHROM, POS, ID.fam, ID.spor)],
       file.path(out_dir, "excluded_strand_flip.tsv"), sep = "\t")

fwrite(keep[, .(ID.fam)], file.path(out_dir, "fam_keep_ids.txt"),
       col.names = FALSE)
fwrite(keep[ID.fam != ID.spor, .(ID.fam, ID.spor)],
       file.path(out_dir, "fam_rename_ids.txt"), sep = "\t", col.names = FALSE)
fwrite(keep[, .(ID.fam, ID.spor)],
       file.path(out_dir, "harmonised_id_map.tsv"), sep = "\t")

writeLines(report, file.path(out_dir, "harmonisation_report.txt"))
RSCRIPT

[[ -s "${OUT_DIR}/fam_keep_ids.txt" ]] || { echo "ERROR: no variants survived harmonisation"; exit 1; }

###############################################################################
# STEP 3: familial: extract matched variants, missingness filter, rename IDs
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Familial dataset"
echo "============================================================"

plink2 \
  --bfile "${FAM_BFILE}" \
  ${FAM_REMOVE:+--remove "${FAM_REMOVE}"} \
  --extract "${OUT_DIR}/fam_keep_ids.txt" \
  --geno "${FAM_GENO}" \
  --make-pgen \
  --threads "${THREADS}" --memory "${MEMORY}" \
  --out "${OUT_DIR}/familial_step1"

if [[ -s "${OUT_DIR}/fam_rename_ids.txt" ]]; then
  # file columns: old ID, new ID  ->  new ID col 2, old ID col 1
  plink2 \
    --pfile "${OUT_DIR}/familial_step1" \
    --update-name "${OUT_DIR}/fam_rename_ids.txt" 2 1 \
    --make-pgen \
    --threads "${THREADS}" --memory "${MEMORY}" \
    --out "${OUT_DIR}/familial_harmonised"
else
  plink2 \
    --pfile "${OUT_DIR}/familial_step1" \
    --make-pgen \
    --threads "${THREADS}" --memory "${MEMORY}" \
    --out "${OUT_DIR}/familial_harmonised"
fi

###############################################################################
# STEP 4: sporadic + controls: extract exactly the surviving variants
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4: Sporadic + control dataset"
echo "============================================================"

awk '!/^#/ {print $3}' "${OUT_DIR}/familial_harmonised.pvar" > "${OUT_DIR}/final_intersect_ids.txt"

plink2 \
  "${SPOR_FLAG[@]}" \
  --extract "${OUT_DIR}/final_intersect_ids.txt" \
  --make-pgen \
  --threads "${THREADS}" --memory "${MEMORY}" \
  --out "${OUT_DIR}/sporadic_harmonised"

###############################################################################
# STEP 5: checks
###############################################################################

echo ""
echo "============================================================"
echo "STEP 5: Checks"
echo "============================================================"

awk '!/^#/ {print $3}' "${OUT_DIR}/familial_harmonised.pvar" | sort > "${OUT_DIR}/.ids_fam.sorted"
awk '!/^#/ {print $3}' "${OUT_DIR}/sporadic_harmonised.pvar" | sort > "${OUT_DIR}/.ids_spor.sorted"

if ! diff -q "${OUT_DIR}/.ids_fam.sorted" "${OUT_DIR}/.ids_spor.sorted" >/dev/null; then
  echo "ERROR: variant ID sets differ between the two harmonised datasets"
  exit 1
fi

if [[ -n "$(uniq -d "${OUT_DIR}/.ids_fam.sorted" | head -n 1)" ]]; then
  echo "ERROR: duplicate variant IDs in the harmonised datasets"
  exit 1
fi

N_VAR=$(wc -l < "${OUT_DIR}/.ids_fam.sorted")
N_FAM=$(($(wc -l < "${OUT_DIR}/familial_harmonised.psam") - 1))
N_SPOR=$(($(wc -l < "${OUT_DIR}/sporadic_harmonised.psam") - 1))
rm -f "${OUT_DIR}/.ids_fam.sorted" "${OUT_DIR}/.ids_spor.sorted"

{
  echo "Final intersected variants: ${N_VAR}"
  echo "Familial samples:           ${N_FAM}"
  echo "Sporadic + control samples: ${N_SPOR}"
} | tee -a "${OUT_DIR}/harmonisation_report.txt"

###############################################################################
# STEP 6 (optional): score all three groups with the same variants
###############################################################################

if [[ -n "${SCORE_FILE}" ]]; then
  echo ""
  echo "============================================================"
  echo "STEP 6: PRS scoring"
  echo "============================================================"

  [[ -s "${SCORE_FILE}" ]] || { echo "ERROR: score file not found: ${SCORE_FILE}"; exit 1; }

  # restrict the score file to the intersected variants (keeps header)
  awk -v c="${SCORE_ID_COL}" '
    NR==FNR {ids[$1]; next}
    FNR==1  {print; next}
    ($c in ids) {print}
  ' "${OUT_DIR}/final_intersect_ids.txt" "${SCORE_FILE}" > "${OUT_DIR}/score_intersect.txt"

  echo "Score variants in file:        $(($(wc -l < "${SCORE_FILE}") - 1))"
  echo "Score variants in intersection: $(($(wc -l < "${OUT_DIR}/score_intersect.txt") - 1))"

  for GROUP in familial sporadic; do
    plink2 \
      --pfile "${OUT_DIR}/${GROUP}_harmonised" \
      --score "${OUT_DIR}/score_intersect.txt" \
        "${SCORE_ID_COL}" "${SCORE_A1_COL}" "${SCORE_BETA_COL}" header cols=+scoresums \
      --threads "${THREADS}" --memory "${MEMORY}" \
      --out "${OUT_DIR}/prs_${GROUP}"
  done
fi

echo ""
echo "DONE. Read ${OUT_DIR}/harmonisation_report.txt"