#!/bin/bash
set -euo pipefail

###############################################################################
# 16. PRS: score the FAMILIAL set (58 cases + 569 matched controls) and the
#     SPORADIC set (284 cases + 2,840 controls) with the SAME variants/weights.
#
# Uses PRSice-2 (clumping + p-value thresholds) on the hg38 TOPMed-imputed data.
#
# Base GWAS: set BASE_GWAS (path to GCST90013442_chrpos). The script prints its
# header and looks for common column names; override with env vars if needed:
#   B_CHR B_POS B_EA B_OA B_BETA (or B_OR) B_P   (column NAMES in the base file)
#   BASE_BUILD=hg19|hg38   (default hg19; hg19 is lifted to hg38 with UCSC liftOver.
#                           Needs liftOver on PATH; the chain file is downloaded
#                           or given with CHAIN=<hg19ToHg38.over.chain.gz>)
#
# Matching base variants to the target is done on chr:pos + alleles (either
# orientation; A/T and C/G variants dropped). The script stops if < 50% of the
# base variants match, which is what a build mismatch looks like.
#
# Outputs: ${IMPUTE_DIR}/prs/  (base_matched.txt, <set>/PRSice.*, summary.txt)
# UNTESTED against your data. Read the checks it prints.
###############################################################################

IMPUTE_DIR="${IMPUTE_DIR:-/home/fbraddock/rdss_KC/KC_GWAS/imputed_output}"
SETS_DIR="${IMPUTE_DIR}/analysis_sets"
OUT_DIR="${IMPUTE_DIR}/prs"
BASE_BUILD="${BASE_BUILD:-hg19}"

# Default base GWAS (hg19 / GRCh37; can still be overridden with BASE_GWAS=...)
BASE_GWAS="${BASE_GWAS:-/home/fbraddock/nas/FreddieBraddock/GWAS/GCST90013442_buildGRCh37.tsv}"

# If that file does not exist, look for GCST90013442* on rdss and the NAS
if [[ ! -s "${BASE_GWAS}" ]]; then
  echo "BASE_GWAS not set: searching for GCST90013442* ..."
  mapfile -t FOUND < <(find /home/fbraddock/rdss_KC /home/fbraddock/nas/FreddieBraddock \
    -name "GCST90013442*.tsv*" -type f ! -name "*.md5" ! -name "*.tbi" ! -name "*yaml" ! -path "*/rdss_KC/*/imputed_output/*" 2>/dev/null | sort)
  # the top-level GWAS/ copy first (the PolygenicRiskScores/ one is the same file)
  if [[ "${#FOUND[@]}" -gt 1 ]]; then
    mapfile -t TOP < <(printf '%s\n' "${FOUND[@]}" | grep -v '/PolygenicRiskScores/')
    [[ "${#TOP[@]}" -eq 1 ]] && FOUND=("${TOP[@]}")
  fi
  if [[ "${#FOUND[@]}" -eq 1 ]]; then
    BASE_GWAS="${FOUND[0]}"; echo "Found: ${BASE_GWAS}"
  else
    echo "ERROR: found ${#FOUND[@]} candidate files. Set BASE_GWAS=<one of these>:"
    printf '  %s\n' "${FOUND[@]}"
    exit 1
  fi
fi
THREADS=36
NUM_PCS=10
mkdir -p "${OUT_DIR}"

# Locate PRSice-2 (PRSICE=/path/to/PRSice_linux overrides). Needs PRSice.R next to it.
PRSICE_DIR="${PRSICE_DIR:-${HOME}/PRSice}"
[[ -z "${PRSICE:-}" && -x "${PRSICE_DIR}/PRSice_linux" ]] && PRSICE="${PRSICE_DIR}/PRSice_linux"
if [[ -z "${PRSICE:-}" ]]; then
  for c in PRSice_linux PRSice; do command -v "$c" >/dev/null 2>&1 && { PRSICE="$(command -v "$c")"; break; }; done
fi
if [[ -z "${PRSICE:-}" ]]; then
  PRSICE="$(find /home/fbraddock/projects /home/fbraddock/nas/FreddieBraddock /home/fbraddock/rdss_KC /home/fbraddock/software /home/fbraddock/bin \
    -maxdepth 6 -type f -name 'PRSice_linux' 2>/dev/null | head -1)"
fi
[[ -n "${PRSICE}" && -x "${PRSICE}" ]] || { echo "ERROR: PRSice_linux not found. Set PRSICE=/path/to/PRSice_linux"
  echo "       (find it with: find ~ -name PRSice_linux 2>/dev/null; or download PRSice_linux.zip from https://choishingwan.github.io/PRSice/)"; exit 1; }
[[ -f "$(dirname "${PRSICE}")/PRSice.R" ]] || echo "WARNING: PRSice.R not next to ${PRSICE}; PRSice needs it (--prsice is set from the same folder)."
echo "PRSice: ${PRSICE}"
for t in plink2 Rscript; do
  command -v "$t" >/dev/null 2>&1 || { echo "ERROR: $t not found on PATH"; exit 1; }
done
[[ -s "${BASE_GWAS}" ]] || { echo "ERROR: missing ${BASE_GWAS}"; exit 1; }
for s in familial sporadic_gwas; do
  [[ -s "${SETS_DIR}/${s}_set.pgen" ]] || { echo "ERROR: missing ${SETS_DIR}/${s}_set.pgen (run script 14)"; exit 1; }
done

###############################################################################
# STEP 1: base GWAS columns
###############################################################################
echo ""; echo "============================================================"
echo "STEP 1: Base GWAS header"
echo "============================================================"
if [[ "${BASE_GWAS}" == *.gz ]]; then CAT="zcat"; else CAT="cat"; fi
SEP=$({ ${CAT} "${BASE_GWAS}" || true; } | head -1 | awk '{ print (index($0, "\t") ? "\t" : " ") }')
{ ${CAT} "${BASE_GWAS}" || true; } | head -3
HEADER=$({ ${CAT} "${BASE_GWAS}" || true; } | head -1)

pick() { # first existing column name from the candidates (case-insensitive)
  local want="$1"; shift
  [[ -n "${want}" ]] && { echo "${want}"; return; }
  for c in "$@"; do
    if echo "${HEADER}" | tr "${SEP}" '\n' | grep -qix "${c}"; then echo "${c}"; return; fi
  done
  echo ""
}
CHR_C=$(pick "${B_CHR:-}" chromosome chr CHR '#CHROM' hm_chrom)
POS_C=$(pick "${B_POS:-}" base_pair_location pos position BP hm_pos)
EA_C=$(pick "${B_EA:-}" effect_allele A1 ALT hm_effect_allele)
OA_C=$(pick "${B_OA:-}" other_allele A2 REF hm_other_allele)
BETA_C=$(pick "${B_BETA:-}" beta BETA effect_size hm_beta)
OR_C=$(pick "${B_OR:-}" odds_ratio OR hm_odds_ratio)
P_C=$(pick "${B_P:-}" p_value P pval PVALUE p-value)
echo "Columns used: chr=${CHR_C} pos=${POS_C} effect=${EA_C} other=${OA_C} beta=${BETA_C} or=${OR_C} p=${P_C}"
for v in "${CHR_C}" "${POS_C}" "${EA_C}" "${OA_C}" "${P_C}"; do
  [[ -n "${v}" ]] || { echo "ERROR: could not find a column; set B_CHR B_POS B_EA B_OA B_BETA|B_OR B_P"; exit 1; }
done
[[ -n "${BETA_C}" || -n "${OR_C}" ]] || { echo "ERROR: no beta or odds-ratio column"; exit 1; }

###############################################################################
# STEP 1b: lift the base GWAS to hg38 if it is hg19/GRCh37 (the imputed data are hg38)
###############################################################################
if [[ "${BASE_BUILD}" != "hg38" ]]; then
  LIFTED="${OUT_DIR}/base_lifted_hg38.tsv"
  if [[ -s "${LIFTED}" && "${LIFTED}" -nt "${BASE_GWAS}" && -z "${FORCE_LIFT:-}" ]]; then
    echo ""; echo "Lifted base GWAS already exists, reusing: ${LIFTED}  (FORCE_LIFT=1 to redo)"
  else
    echo ""; echo "Base GWAS is ${BASE_BUILD}: lifting chr/pos to hg38 with UCSC liftOver"
    # liftOver: PATH, then ~/bin, else download the single binary to ~/bin (done once)
    export PATH="${HOME}/bin:${PATH}"
    if ! command -v liftOver >/dev/null 2>&1; then
      echo "liftOver not found: downloading to ${HOME}/bin ..."
      mkdir -p "${HOME}/bin"
      URL="https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver"
      { wget -q -O "${HOME}/bin/liftOver" "${URL}" || curl -sSL -o "${HOME}/bin/liftOver" "${URL}"; } || true
      chmod +x "${HOME}/bin/liftOver" 2>/dev/null || true
    fi
    LO_OUT="$(liftOver 2>&1 || true)"
    command -v liftOver >/dev/null 2>&1 && grep -qi usage <<< "${LO_OUT}" || {
      echo "ERROR: liftOver unavailable (download failed?). Download it on your Mac from"
      echo "       https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver, copy it to ~/bin, chmod +x, rerun."
      rm -f "${HOME}/bin/liftOver"; exit 1; }
    CHAIN="${CHAIN:-${OUT_DIR}/hg19ToHg38.over.chain.gz}"
    if [[ ! -s "${CHAIN}" ]]; then
      echo "Downloading chain file to ${CHAIN} ..."
      { wget -q -O "${CHAIN}" https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz \
        || curl -sSL -o "${CHAIN}" https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz; } || true
    fi
    [[ -s "${CHAIN}" ]] || { rm -f "${CHAIN}"; echo "ERROR: no chain file. Download hg19ToHg38.over.chain.gz and set CHAIN=<path>."; exit 1; }
    ${CAT} "${BASE_GWAS}" | awk -F"${SEP}" -v OFS="\t" -v cc="${CHR_C}" -v pc="${POS_C}" '
      NR == 1 { for (i=1;i<=NF;i++) { if (tolower($i)==tolower(cc)) C=i; if (tolower($i)==tolower(pc)) P=i } next }
      { ch=$C; sub(/^chr/, "", ch); print "chr" ch, $P-1, $P, NR }' > "${OUT_DIR}/base_hg19.bed"
    liftOver "${OUT_DIR}/base_hg19.bed" "${CHAIN}" "${OUT_DIR}/base_hg38.bed" "${OUT_DIR}/base_unlifted.bed" 2> "${OUT_DIR}/liftOver.log"
    echo "Lifted: $(wc -l < "${OUT_DIR}/base_hg38.bed") | failed to lift: $(grep -vc '^#' "${OUT_DIR}/base_unlifted.bed")"
    ${CAT} "${BASE_GWAS}" | awk -F"${SEP}" -v OFS="\t" -v cc="${CHR_C}" -v pc="${POS_C}" '
      FILENAME == ARGV[1] { nc = $1; sub(/^chr/, "", nc); m[$4] = nc "\t" $3; next }
      FNR == 1 { for (i=1;i<=NF;i++) { if (tolower($i)==tolower(cc)) C=i; if (tolower($i)==tolower(pc)) P=i }; print; next }
      (FNR in m) { split(m[FNR], x, "\t"); $C = x[1]; $P = x[2]; print }' \
      "${OUT_DIR}/base_hg38.bed" - > "${LIFTED}.tmp" && mv "${LIFTED}.tmp" "${LIFTED}"
    echo "Lifted base GWAS: ${LIFTED}"
  fi
  BASE_GWAS="${LIFTED}"; CAT="cat"; SEP=$'\t'
fi

###############################################################################
# STEP 2: match base variants to the imputed variants (chr:pos + alleles)
###############################################################################
echo ""; echo "============================================================"
echo "STEP 2: Match base GWAS to imputed variants"
echo "============================================================"
BASE_MATCHED="${OUT_DIR}/base_matched.txt"

if [[ -s "${BASE_MATCHED}" && "${BASE_MATCHED}" -nt "${BASE_GWAS}" && "${BASE_MATCHED}" -nt "${IMPUTE_DIR}/combined_qc.pvar" && -z "${FORCE:-}" ]]; then
  echo "Matched base file already exists, reusing: ${BASE_MATCHED}  ($(( $(wc -l < "${BASE_MATCHED}") - 1 )) variants; FORCE=1 to redo)"
else
  # target variants (identical in both sets because both come from combined_qc)
  awk -F'\t' '!/^#/ { print $3 }' "${IMPUTE_DIR}/combined_qc.pvar" > "${OUT_DIR}/target_ids.txt"
  echo "Imputed variants available: $(wc -l < "${OUT_DIR}/target_ids.txt")"

  ${CAT} "${BASE_GWAS}" | awk -F"${SEP}" -v OFS="\t" \
    -v cc="${CHR_C}" -v pc="${POS_C}" -v ec="${EA_C}" -v oc="${OA_C}" \
    -v bc="${BETA_C}" -v rc="${OR_C}" -v xc="${P_C}" '
    function comp(a) { return a=="A"?"T":a=="T"?"A":a=="C"?"G":"C" }
    FILENAME == ARGV[1] { split($1, t, ":"); key = t[1] ":" t[2]; tid[key] = tid[key] " " $1; next }
    FNR == 1 { for (i=1;i<=NF;i++) { h=tolower($i); if (h==tolower(cc)) C=i; if (h==tolower(pc)) P=i;
                if (h==tolower(ec)) E=i; if (h==tolower(oc)) O=i; if (bc!="" && h==tolower(bc)) B=i;
                if (rc!="" && h==tolower(rc)) R=i; if (h==tolower(xc)) X=i }
               print "SNP", "A1", "BETA", "P"; next }
    {
      chrom=$C; sub(/^chr/, "", chrom); ea=toupper($E); oa=toupper($O)
      if (length(ea)!=1 || length(oa)!=1) next
      if ((ea=="A"&&oa=="T")||(ea=="T"&&oa=="A")||(ea=="C"&&oa=="G")||(ea=="G"&&oa=="C")) next
      key = chrom ":" $P
      if (!(key in tid)) next
      n = split(tid[key], ids, " ")
      for (k=1;k<=n;k++) {
        split(ids[k], a, ":")
        if ((a[3]==ea && a[4]==oa) || (a[3]==oa && a[4]==ea)) {
          beta = (B!="") ? $B : log($R)
          print ids[k], ea, beta, $X; break
        }
      }
    }' "${OUT_DIR}/target_ids.txt" - > "${BASE_MATCHED}.tmp"

  N_BASE=$(${CAT} "${BASE_GWAS}" | wc -l)
  N_MATCH=$(( $(wc -l < "${BASE_MATCHED}.tmp") - 1 ))
  echo "Base variants: $((N_BASE - 1)) | matched to imputed data (unambiguous SNPs): ${N_MATCH}"
  awk -v m="${N_MATCH}" -v b="$((N_BASE - 1))" 'BEGIN { exit !(m / b >= 0.5) }' || {
    echo "ERROR: < 50% of base variants matched. Almost certainly a genome-build mismatch"
    echo "       (base is not hg38) or a different chromosome/position column."
    rm -f "${BASE_MATCHED}.tmp"; exit 1; }
  mv "${BASE_MATCHED}.tmp" "${BASE_MATCHED}"
fi

###############################################################################
# STEP 3: per set: bed files, PCs, PRSice
###############################################################################
for S in familial sporadic_gwas; do
  echo ""; echo "============================================================"
  echo "STEP 3 (${S}): bed + PCs + PRSice"
  echo "============================================================"
  D="${OUT_DIR}/${S}"; mkdir -p "${D}"
  SET="${SETS_DIR}/${S}_set"

  # PRSice reads bed. Keep only matched variants, hard calls.
  if [[ ! -s "${D}/target.bed" ]]; then
    awk 'NR > 1 { print $1 }' "${BASE_MATCHED}" > "${D}/matched_ids.txt"
    plink2 --pfile "${SET}" --extract "${D}/matched_ids.txt" --maf 0.01 \
      --pheno "${IMPUTE_DIR}/all_samples_pheno.txt" --pheno-name PHENO \
      --make-bed --threads "${THREADS}" --out "${D}/target"
  fi

  # PCs within this set (LD-pruned). Relatives among the familial samples will
  # influence their own PCs; this is noted in the summary.
  if [[ ! -s "${D}/pca.eigenvec" ]]; then
    plink2 --bfile "${D}/target" --maf 0.05 --indep-pairwise 200 50 0.2 --out "${D}/prune"
    plink2 --bfile "${D}/target" --extract "${D}/prune.prune.in" --pca "${NUM_PCS}" \
      --threads "${THREADS}" --out "${D}/pca"
  fi
  # PRSice phenotype/covariate files: FID IID + values (binary 0/1 not needed: 1/2 ok)
  awk 'BEGIN { OFS="\t"; print "FID","IID","PHENO" } NR > 1 { print $1, $2, $NF }' "${D}/target.psam" 2>/dev/null > "${D}/pheno.txt" || true
  if [[ ! -s "${D}/target.psam" ]]; then
    awk 'BEGIN { OFS="\t"; print "FID","IID","PHENO" } { print $1, $2, $6 }' "${D}/target.fam" > "${D}/pheno.txt"
  fi
  sed '1s/^#//' "${D}/pca.eigenvec" > "${D}/cov.txt"

  if [[ -s "${D}/PRSice.all_score" && -z "${FORCE:-}" ]]; then
    echo "PRSice already run for ${S}: reusing ${D}/PRSice.all_score (FORCE=1 to redo)"
  else
    "${PRSICE}" \
      --base "${BASE_MATCHED}" --snp SNP --a1 A1 --stat BETA --beta --pvalue P \
      --target "${D}/target" --type bed \
      --pheno "${D}/pheno.txt" --pheno-col PHENO --binary-target T \
      --cov "${D}/cov.txt" --cov-col "@PC[1-${NUM_PCS}]" \
      --clump-kb 250 --clump-r2 0.1 --clump-p 1 \
      --bar-levels 0.001,0.01,0.05,0.1,0.5,1 --fastscore \
      --all-score --num-auto 22 --thread "${THREADS}" \
      --out "${D}/PRSice"
  fi
done

###############################################################################
# STEP 4: shared PCs (all 3,751 samples) + summary
#   The PRS is strongly correlated with ancestry PCs (PC1-10 explained 66-78% of its
#   variance in the first run). So the PRS is also tested after removing the part of
#   it that is explained by ancestry: regress the PRS on PC1-10 in the CONTROLS of
#   each set, subtract the prediction from everybody, then standardise to the
#   controls' SD ("ancestry-residualised PRS"). PCs come from ONE PCA on all samples,
#   so both sets share the same ancestry axes.
###############################################################################
echo ""; echo "============================================================"
echo "STEP 4a: reference PCA on the unrelated sporadic set, then project EVERYONE"
echo "============================================================"
# The first shared PCA (all 3,751 samples) let the 58 related familial cases create their own
# axes, which separated them from the controls. So the PCs are defined on the sporadic set
# (284 cases + 2,840 controls) only, and all samples (including the familial ones) are projected
# onto them, with the same --score recipe as script 10.
PCA_REF="${OUT_DIR}/pca_ref"; mkdir -p "${PCA_REF}"
PRUNE_IN_ALL="${OUT_DIR}/pca_combined/prune.prune.in"
if [[ ! -s "${PRUNE_IN_ALL}" ]]; then
  mkdir -p "${OUT_DIR}/pca_combined"
  plink2 --pfile "${IMPUTE_DIR}/combined_qc" --maf 0.05 --indep-pairwise 200 50 0.2 \
    --threads "${THREADS}" --out "${OUT_DIR}/pca_combined/prune"
fi
if [[ ! -s "${PCA_REF}/proj.sscore" ]]; then
  if [[ ! -s "${PCA_REF}/ref.eigenvec.allele" || ! -s "${PCA_REF}/ref.acount" ]]; then
    plink2 --pfile "${IMPUTE_DIR}/combined_qc" \
      --keep "${SETS_DIR}/sporadic_gwas_keep.txt" --extract "${PRUNE_IN_ALL}" \
      --freq counts --pca "${NUM_PCS}" allele-wts \
      --threads "${THREADS}" --out "${PCA_REF}/ref"
  else
    echo "Reference PCA exists, reusing ${PCA_REF}/ref.*"
  fi
  [[ -s "${PCA_REF}/ref.eigenvec.allele" && -s "${PCA_REF}/ref.acount" ]] || { echo "ERROR: reference PCA files missing"; exit 1; }
  # find the columns by NAME (the layout differs between plink2 builds)
  echo "Allele-weight header: $(head -1 "${PCA_REF}/ref.eigenvec.allele")"
  read -r ID_COL A1_COL PC1_COL PCN_COL < <(awk -v n="${NUM_PCS}" 'NR==1 {
      for (i=1;i<=NF;i++) { if ($i=="ID") id=i; if ($i=="A1") a1=i; if ($i=="PC1") p1=i; if ($i=="PC" n) pn=i }
      print id+0, a1+0, p1+0, pn+0; exit }' "${PCA_REF}/ref.eigenvec.allele")
  echo "Columns: ID=${ID_COL} A1=${A1_COL} PC1=${PC1_COL} PC${NUM_PCS}=${PCN_COL}"
  if [[ "${ID_COL}" -eq 0 || "${A1_COL}" -eq 0 || "${PC1_COL}" -eq 0 || "$((PCN_COL - PC1_COL + 1))" -ne "${NUM_PCS}" ]]; then
    echo "ERROR: could not find ID / A1 / PC1..PC${NUM_PCS} columns in the allele-weight header above."; exit 1
  fi
  plink2 --pfile "${IMPUTE_DIR}/combined_qc" \
    --read-freq "${PCA_REF}/ref.acount" \
    --score "${PCA_REF}/ref.eigenvec.allele" "${ID_COL}" "${A1_COL}" header-read no-mean-imputation variance-standardize \
    --score-col-nums "${PC1_COL}-${PCN_COL}" \
    --threads "${THREADS}" --out "${PCA_REF}/proj"
  [[ -s "${PCA_REF}/proj.sscore" ]] || { echo "ERROR: projection failed"; exit 1; }
else
  echo "Projected PCs exist, reusing ${PCA_REF}/proj.sscore"
fi

echo ""; echo "============================================================"
echo "STEP 4a-2: relatedness (KING) among the familial-set samples"
echo "============================================================"
# Optional: FAMILY_FILE=<csv/tsv, col 1 = sample ID e.g. KC24, col 2 = family ID> overrides the
# kinship-based families below.
REL_DIR="${OUT_DIR}/relatedness"; mkdir -p "${REL_DIR}"
if [[ ! -s "${REL_DIR}/king.kin0" ]]; then
  plink2 --pfile "${IMPUTE_DIR}/combined_qc" \
    --keep "${SETS_DIR}/familial_keep.txt" --extract "${PRUNE_IN_ALL}" \
    --make-king-table --king-table-filter 0.0442 \
    --threads "${THREADS}" --out "${REL_DIR}/king"
  # --make-king-table writes nothing if no pair passes the filter; keep a header-only file
  [[ -s "${REL_DIR}/king.kin0" ]] || printf '#IID1\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n' > "${REL_DIR}/king.kin0"
else
  echo "KING table exists, reusing ${REL_DIR}/king.kin0"
fi
echo "Related pairs (kinship >= 0.0442) in the familial set: $(( $(wc -l < "${REL_DIR}/king.kin0") - 1 ))"

echo ""; echo "============================================================"
echo "STEP 4b: Summary"
echo "============================================================"
Rscript - "${OUT_DIR}" "${NUM_PCS}" "${FAMILY_FILE:-}" <<'RSCRIPT'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE); out <- args[1]; npc <- as.integer(args[2])
pcs <- paste0("PC", 1:npc)
auc <- function(y, s) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
orci <- function(m, term) { co <- summary(m)$coefficients[term, ]
  c(OR = unname(exp(co[1])), lo = unname(exp(co[1] - 1.96 * co[2])), hi = unname(exp(co[1] + 1.96 * co[2])), P = unname(co[4])) }

# ancestry-residualised, control-standardised score (fit on controls only)
resid_z <- function(df, th) {
  df$x <- df[[th]]
  fit <- lm(reformulate(pcs, "x"), data = df[df$y == 0, ])
  xr <- df$x - predict(fit, newdata = df)
  xr / sd(xr[df$y == 0])
}

pc <- fread(file.path(out, "pca_ref", "proj.sscore"))
setnames(pc, sub("^#", "", names(pc)))
if (!"FID" %in% names(pc)) pc[, FID := 0L]
avg <- grep("^PC[0-9]+_AVG$", names(pc), value = TRUE)
setnames(pc, avg, sub("_AVG$", "", avg))
pc <- pc[, c("FID", "IID", pcs), with = FALSE]

res <- list(); store <- list()
for (S in c("familial", "sporadic_gwas")) {
  d <- file.path(out, S)
  sc <- fread(file.path(d, "PRSice.all_score")); ph <- fread(file.path(d, "pheno.txt"))
  dat <- merge(merge(sc, ph, by = c("FID", "IID")), pc, by = c("FID", "IID"))
  dat[, y := as.integer(PHENO == 2)]
  df <- as.data.frame(dat); store[[S]] <- df
  for (th in setdiff(names(sc), c("FID", "IID"))) {
    df$z <- as.numeric(scale(df[[th]])); df$zr <- resid_z(df, th); df$x <- df[[th]]
    a <- orci(glm(y ~ z, data = df, family = binomial), "z")                          # PRS only
    b <- orci(glm(reformulate(c("z", pcs), "y"), data = df, family = binomial), "z")  # PRS + PCs
    cr <- orci(glm(y ~ zr, data = df, family = binomial), "zr")                        # ancestry-residualised
    r2 <- summary(lm(reformulate(pcs, "x"), data = df[df$y == 0, ]))$r.squared
    res[[length(res) + 1]] <- data.table(set = S, threshold = th, n_case = sum(df$y), n_ctrl = sum(1 - df$y),
      OR_PRSonly = a["OR"], P_PRSonly = a["P"], AUC_PRSonly = auc(df$y, df$z),
      OR_PCadj = b["OR"], OR_resid = cr["OR"], CI_low_resid = cr["lo"], CI_high_resid = cr["hi"], P_resid = cr["P"],
      AUC_resid = auc(df$y, df$zr), PRS_var_explained_by_PCs_in_controls = r2)
  }
}
r <- rbindlist(res)
fwrite(r, file.path(out, "summary.txt"), sep = "\t")
cat("\n=== All thresholds (OR per SD) ===\n"); print(r, digits = 3)

best <- r[set == "sporadic_gwas"][order(P_resid)][1, threshold]
cat("\nThreshold used below (best in sporadic, ancestry-residualised):", best, "\n")
cat("\n=== Correlation of the raw PRS with PCs (controls only) ===\n")
for (S in names(store)) { d <- store[[S]]; x <- d[[best]][d$y == 0]
  cc <- sapply(pcs, function(p) cor(x, d[[p]][d$y == 0]))
  cat(S, ":", paste(sprintf("%s %.2f", pcs, cc), collapse = "  "), "\n") }

# Density plot of the ancestry-residualised PRS (z vs controls of the same set)
pl <- rbindlist(lapply(names(store), function(S) {
  d <- store[[S]]
  lab <- if (S == "familial") c("Controls (matched to familial)", "Familial cases") else c("Controls (sporadic)", "Sporadic cases")
  data.table(set = S, FID = d$FID, IID = d$IID, z = resid_z(d, best), group = lab[d$y + 1L])
}))
pl[, group := factor(group, levels = c("Controls (sporadic)", "Controls (matched to familial)", "Sporadic cases", "Familial cases"))]
cat("\nMean / SD of the residualised z by group:\n"); print(pl[, .(n = .N, mean_z = mean(z), sd_z = sd(z)), by = group])
fwrite(pl, file.path(out, "prs_density_data.tsv"), sep = "\t")
g <- ggplot(pl, aes(z, colour = group, fill = group, linetype = group)) +
  geom_density(alpha = 0.12, linewidth = 0.9, adjust = 1.2) +
  scale_colour_manual(values = c("grey40", "grey70", "steelblue", "darkorange")) +
  scale_fill_manual(values = c("grey40", "grey70", "steelblue", "darkorange")) +
  scale_linetype_manual(values = c("solid", "dashed", "solid", "solid")) +
  labs(x = paste0("Ancestry-adjusted PRS (z vs. controls of the same set; ", best, ")"), y = "Density",
       title = "Keratoconus PRS distribution (ancestry-adjusted)", colour = NULL, fill = NULL, linetype = NULL) +
  theme_classic() + theme(legend.position = "top", plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out, "PRS_density_ancestry_adjusted.png"), g, width = 8, height = 5.5, dpi = 200)

# Outliers on the adjusted score, with the shared PC1-PC4
ol <- merge(pl[abs(z) > 3], pc[, c("FID", "IID", pcs[1:4]), with = FALSE], by = c("FID", "IID"))[order(set, z)]
fwrite(ol, file.path(out, "prs_outliers.tsv"), sep = "\t")
cat("\nOutliers (|adjusted z| > 3):\n"); print(ol[, .N, by = .(set, group)])
cat("\nPlot: ", file.path(out, "PRS_density_ancestry_adjusted.png"), "\n")
# ---- Relatedness among the familial cases -> families -> family-level tests ----
cat("\n=== Relatedness among the familial cases ===\n")
components <- function(ids, a, b) {
  parent <- setNames(ids, ids)
  find <- function(x) { while (parent[[x]] != x) x <- parent[[x]]; x }
  for (i in seq_along(a)) { ra <- find(a[i]); rb <- find(b[i]); if (ra != rb) parent[[rb]] <- ra }
  vapply(ids, find, character(1))
}
cases <- pl[set == "familial" & group == "Familial cases"]
ctrl_z <- pl[set == "familial" & group == "Controls (matched to familial)", z]
ff <- if (length(args) >= 3 && nzchar(args[3]) && file.exists(args[3])) args[3] else NA_character_
kf <- file.path(out, "relatedness", "king.kin0")
fam <- NULL
if (!is.na(ff)) {
  fm <- fread(ff); setnames(fm, 1:2, c("ID", "FAMILY")); fm[, ID := as.character(ID)]
  fm[, IID := ifelse(ID %in% cases$IID, ID, paste0(ID, "_", ID))]
  fam <- merge(cases[, .(IID, z)], fm[, .(IID, FAMILY = as.character(FAMILY))], by = "IID", all.x = TRUE)
  cat("Using the supplied family file:", ff, "\n")
  if (anyNA(fam$FAMILY)) {
    cat(sum(is.na(fam$FAMILY)), "cases are not in the file: each is treated as its own family\n")
    fam[is.na(FAMILY), FAMILY := paste0("single_", IID)]
  }
} else if (file.exists(kf)) {
  k <- fread(kf); setnames(k, sub("^#", "", names(k)))
  if (!all(c("IID1", "IID2", "KINSHIP") %in% names(k))) stop("unexpected KING table columns: ", paste(names(k), collapse = " "))
  rel <- k[, .(a = as.character(IID1), b = as.character(IID2), kin = KINSHIP)]
  cc <- rel[a %in% cases$IID & b %in% cases$IID]
  cat(sprintf("Case-case pairs: %d  (1st degree >= 0.177: %d | 2nd degree 0.0884-0.177: %d | 3rd degree 0.0442-0.0884: %d)\n",
              nrow(cc), sum(cc$kin >= 0.177), sum(cc$kin >= 0.0884 & cc$kin < 0.177), sum(cc$kin < 0.0884)))
  cn <- rel[(a %in% cases$IID) != (b %in% cases$IID) & kin >= 0.0884]
  cat("Case-control pairs related at 2nd degree or closer:", nrow(cn), "\n")
  e <- cc[kin >= 0.0884]
  root <- components(cases$IID, e$a, e$b)
  fam <- data.table(IID = cases$IID, FAMILY = paste0("fam_", match(root, unique(root))), z = cases$z)
  cat("Families = connected groups of cases with kinship >= 0.0884 (2nd degree or closer).\n")
}
if (!is.null(fam)) {
  ft <- fam[, .(n_cases = .N, mean_z = mean(z), min_z = min(z), max_z = max(z)), by = FAMILY][order(-mean_z)]
  cat(sprintf("\n%d independent families among %d familial cases:\n", nrow(ft), nrow(fam))); print(ft, digits = 3)
  fwrite(fam[order(FAMILY)], file.path(out, "familial_case_families.tsv"), sep = "\t")
  fwrite(ft, file.path(out, "familial_family_summary.tsv"), sep = "\t")
  if (nrow(ft) >= 3) {
    w <- wilcox.test(ft$mean_z, mu = 0)
    cat(sprintf("\nFamily-level test: median family-mean adjusted z = %.2f (controls = 0), Wilcoxon P = %.3g, %d of %d families above 0\n",
                median(ft$mean_z), w$p.value, sum(ft$mean_z > 0), nrow(ft)))
  }
  # one random case per family, 1000 times: AUC and mean z against the matched controls
  set.seed(1)
  rs <- t(replicate(1000, { pick <- fam[, .SD[sample(.N, 1)], by = FAMILY]$z
    c(auc = mean(outer(pick, ctrl_z, ">")) + 0.5 * mean(outer(pick, ctrl_z, "==")), mz = mean(pick)) }))
  cat(sprintf("One case per family (1000 resamples): AUC median %.2f (95%% range %.2f-%.2f); mean z median %.2f (%.2f-%.2f)\n",
      median(rs[, "auc"]), quantile(rs[, "auc"], 0.025), quantile(rs[, "auc"], 0.975),
      median(rs[, "mz"]), quantile(rs[, "mz"], 0.025), quantile(rs[, "mz"], 0.975)))
  cat("Files: familial_case_families.tsv, familial_family_summary.tsv\n")
}
# ---- PC-cluster calibration check + within-cluster standardised PRS ---------------------------
# The PCs form a few tight clusters (populations / batches), so a linear PC adjustment can be
# mis-centred in some of them. Here: (1) k-means clusters on PC1-PC4 of the sporadic set, everyone
# assigned to the nearest centre; (2) mean adjusted z per cluster and group (controls should be ~0);
# (3) the PRS standardised WITHIN each cluster against that set's controls in the cluster.
cat("\n=== PC clusters (k-means on PC1-PC4, fitted on the sporadic set) ===\n")
K <- as.integer(Sys.getenv("CLUSTER_K", "6"))
ref <- pc[IID %in% store[["sporadic_gwas"]]$IID]
set.seed(1)
km <- kmeans(as.matrix(ref[, pcs[1:4], with = FALSE]), centers = K, nstart = 25)
X <- as.matrix(pc[, pcs[1:4], with = FALSE])
dd <- sapply(seq_len(K), function(j) rowSums((X - matrix(km$centers[j, ], nrow(X), 4, byrow = TRUE))^2))
pc[, cl_raw := max.col(-dd, ties.method = "first")]
ord <- pc[, .N, by = cl_raw][order(-N)]
pc[, cluster := paste0("C", match(cl_raw, ord$cl_raw))]
cen <- as.data.table(round(km$centers, 3)); cen[, cluster := paste0("C", match(seq_len(K), ord$cl_raw))]
cat("Cluster centres (PC1-PC4) and number of samples (all 3,751) -- CLUSTER_K =", K, "\n")
print(merge(cen, pc[, .(n_all = .N), by = cluster], by = "cluster")[order(-n_all)])

cz <- rbindlist(lapply(names(store), function(S) {
  d <- store[[S]]; d$x <- d[[best]]
  d$zlin <- resid_z(d, best)
  d$cluster <- pc$cluster[match(d$IID, pc$IID)]
  d$zw <- NA_real_
  for (cl in unique(d$cluster)) {
    i <- d$cluster == cl; ct <- i & d$y == 0
    if (sum(ct) >= 15) d$zw[i] <- (d$x[i] - mean(d$x[ct])) / sd(d$x[ct])
  }
  data.table(set = S, IID = d$IID, y = d$y, cluster = d$cluster, zlin = d$zlin, zw = d$zw)
}))
cz[, group := fifelse(set == "familial", fifelse(y == 1, "familial cases", "controls (familial set)"),
                                         fifelse(y == 1, "sporadic cases", "controls (sporadic set)"))]
fwrite(cz, file.path(out, "prs_by_cluster.tsv"), sep = "\t")
cat("\nMean linear-adjusted z by cluster and group. The CONTROL rows should be ~0 if the PC adjustment is calibrated;\n",
    "a control mean far from 0 in a cluster means the adjusted z is biased there. (zw = within-cluster z, 0 for controls by design;\n",
    "NaN = fewer than 15 controls in that cluster for that set.)\n", sep = "")
print(cz[, .(n = .N, mean_adj_z = round(mean(zlin), 2), mean_within_cluster_z = round(mean(zw, na.rm = TRUE), 2)),
         by = .(cluster, group)][order(cluster, group)])

cat("\n=== Cases vs controls using the within-cluster standardised PRS ===\n")
for (S in names(store)) for (sub in c("all clusters", "largest cluster (C1) only")) {
  d <- cz[set == S & !is.na(zw)]
  if (sub != "all clusters") d <- d[cluster == "C1"]
  if (sum(d$y) < 5) next
  m <- glm(y ~ zw, data = d, family = binomial); co <- summary(m)$coefficients["zw", ]
  cat(sprintf("%-14s %-26s cases %3d controls %4d  OR/SD %.2f (%.2f-%.2f)  AUC %.2f\n", S, sub, sum(d$y), sum(1 - d$y),
      exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), auc(d$y, d$zw)))
}

if (!is.null(fam)) {
  fam2 <- merge(fam[, .(IID, FAMILY)], cz[set == "familial", .(IID, cluster, zlin, zw)], by = "IID")
  ft2 <- fam2[, .(n_cases = .N, cluster = paste(sort(unique(cluster)), collapse = "/"),
                  mean_adj_z = round(mean(zlin), 2), mean_within_cluster_z = round(mean(zw, na.rm = TRUE), 2)),
              by = FAMILY][order(-mean_adj_z)]
  cat("\nFamilies: linear-adjusted z vs within-cluster z\n"); print(ft2)
  fwrite(ft2, file.path(out, "familial_family_summary_by_cluster.tsv"), sep = "\t")
  fm2 <- ft2[!is.nan(mean_within_cluster_z) & !is.na(mean_within_cluster_z)]
  if (nrow(fm2) >= 3) {
    w <- wilcox.test(fm2$mean_within_cluster_z, mu = 0)
    cat(sprintf("Family-level (within-cluster z): %d families, median %.2f, Wilcoxon P = %.3g, %d above 0\n",
                nrow(fm2), median(fm2$mean_within_cluster_z), w$p.value, sum(fm2$mean_within_cluster_z > 0)))
  }
  fz <- fam2[!is.na(zw)]
  cz_ctrl <- cz[set == "familial" & y == 0 & !is.na(zw), zw]
  set.seed(2)
  rs2 <- t(replicate(1000, { pick <- fz[, .SD[sample(.N, 1)], by = FAMILY]$zw
    c(auc = mean(outer(pick, cz_ctrl, ">")) + 0.5 * mean(outer(pick, cz_ctrl, "==")), mz = mean(pick)) }))
  cat(sprintf("One case per family, within-cluster z (1000 resamples): AUC median %.2f (%.2f-%.2f); mean z median %.2f (%.2f-%.2f)\n",
      median(rs2[, "auc"]), quantile(rs2[, "auc"], 0.025), quantile(rs2[, "auc"], 0.975),
      median(rs2[, "mz"]), quantile(rs2[, "mz"], 0.025), quantile(rs2[, "mz"], 0.975)))
}
cat("Files: prs_by_cluster.tsv, familial_family_summary_by_cluster.tsv\n")
# Density plot of the within-cluster standardised PRS (each sample scaled against the controls of its own PC cluster and set)
pw <- cz[!is.na(zw)]
lv <- c("controls (sporadic set)", "controls (familial set)", "sporadic cases", "familial cases")
pw[, group := factor(group, levels = lv)]
cols <- setNames(c("grey40", "grey70", "steelblue", "darkorange"), lv)
g2 <- ggplot(pw, aes(zw, colour = group, fill = group, linetype = group)) +
  geom_density(alpha = 0.12, linewidth = 0.9, adjust = 1.2) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "solid", "solid"), lv)) +
  labs(x = paste0("Within-cluster PRS (z vs. controls of the same PC cluster and set; ", best, ")"), y = "Density",
       title = "Keratoconus PRS distribution (within-cluster standardised)", colour = NULL, fill = NULL, linetype = NULL) +
  theme_classic() + theme(legend.position = "top", plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out, "PRS_density_within_cluster.png"), g2, width = 8, height = 5.5, dpi = 200)
cat("Plot:", file.path(out, "PRS_density_within_cluster.png"), "\n")
# ---- One dot per sample -------------------------------------------------------------------------
# (1) all groups: controls as a violin with faint dots, every case as a dot
set.seed(3)
pd <- copy(pw)
g3 <- ggplot(pd, aes(group, zw)) +
  geom_violin(data = pd[y == 0], fill = "grey88", colour = NA, scale = "width") +
  geom_jitter(data = pd[y == 0], colour = "grey55", size = 0.4, alpha = 0.25, width = 0.25) +
  geom_jitter(data = pd[y == 1], aes(colour = group), size = 1.9, alpha = 0.85, width = 0.18) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = NULL, y = paste0("Within-cluster PRS (z vs. controls of the same cluster and set; ", best, ")"),
       title = "PRS per sample (each dot = one case)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out, "PRS_dots_all_groups.png"), g3, width = 8, height = 6, dpi = 200)
cat("Plot:", file.path(out, "PRS_dots_all_groups.png"), "\n")

# (2) familial cases, one dot per case, grouped by family (families ordered by mean score)
if (!is.null(fam)) {
  fd <- merge(fam[, .(IID, FAMILY)], cz[set == "familial" & !is.na(zw), .(IID, zw)], by = "IID")
  fo <- fd[, .(m = mean(zw), n = .N), by = FAMILY][order(-m)]
  fo[, lab := paste0(FAMILY, "\n(n=", n, ")")]
  fd[, FAMILY := factor(FAMILY, levels = fo$FAMILY)]
  g4 <- ggplot(fd, aes(FAMILY, zw)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -2, ymax = 2, fill = "grey85", alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_jitter(width = 0.12, height = 0, size = 2.8, colour = "darkorange") +
    stat_summary(fun = mean, geom = "errorbar", aes(ymin = after_stat(y), ymax = after_stat(y)), width = 0.6, linewidth = 0.5) +
    scale_x_discrete(labels = setNames(fo$lab, fo$FAMILY)) +
    labs(x = "Family (kinship >= 0.0884); bar = family mean", y = "Within-cluster PRS (z vs. matched controls)",
         title = "Familial cases: one dot per case, by family",
         subtitle = "Grey band = z of -2 to 2 (where most controls lie)") +
    theme_classic() + theme(plot.title = element_text(hjust = 0.5, face = "bold"),
                            plot.subtitle = element_text(hjust = 0.5), axis.text.x = element_text(size = 7))
  ggsave(file.path(out, "PRS_dots_by_family.png"), g4, width = 11, height = 5.5, dpi = 200)
  cat("Plot:", file.path(out, "PRS_dots_by_family.png"), "\n")
}
RSCRIPT

echo ""
echo "DONE. ${OUT_DIR}/summary.txt and ${OUT_DIR}/PRS_density_ancestry_adjusted.png"
echo "Caveats: (1) the familial cases are WGS and the controls are arrays, so the score"
echo "distribution can shift by platform; compare against the sporadic set, which is all array."
echo "(2) Familial cases are related, so the P-value in the familial set is anti-conservative;"
echo "use AUC / effect size descriptively or a permutation/mixed model."
echo "(3) If the base GWAS included UK Biobank, the controls overlap the base and inflate the PRS."