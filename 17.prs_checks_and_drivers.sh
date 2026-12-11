#!/bin/bash
set -euo pipefail

###############################################################################
# 17. WHICH VARIANTS DRIVE THE PRS IN THE FAMILIES?
#
# Usage:
#   bash 17.prs_checks_and_drivers.sh                 all families (default): one summary table
#   FAMILY=fam_13 bash 17.prs_checks_and_drivers.sh   one family in detail (top variants, 1-Mb windows)
#   MODE=platform bash 17.prs_checks_and_drivers.sh   WGS-vs-array check (typed-only score, heterozygosity, batch)
#   MODE=c2 bash 17.prs_checks_and_drivers.sh         local (nearest-control) standardisation: does the family grouping hold?
#   MODE=data bash 17.prs_checks_and_drivers.sh       duplicates, kinship groups vs your family IDs, sex
#
# The PRS is (an average of) beta_i x [effect-allele count_i] over the clumped variants.
# So a family's excess score over its controls splits exactly into per-variant parts:
#
#     contribution_i = beta_i x 2 x (effect-allele frequency in the family
#                                    - effect-allele frequency in the controls)
#
# Controls = all controls (sporadic + familial sets, both arrays) in the SAME PC cluster as the
# family. Variants = the ones PRSice kept after clumping at the P <= 1 threshold.
#
# ALL-FAMILIES mode also splits each family's excess into COMMON variants (MAF >= COMMON_MAF,
# default 0.05, in the matched controls) and RARER variants, and reports how concentrated it is.
#   - mostly COMMON  -> a genuine common-variant load
#   - mostly RARE    -> a lottery of shared rare alleles with large, noisy weights: least trustworthy
# SINGLE-FAMILY mode lists the top variants, 1-Mb windows and chromosomes. A few windows with a
# large share = one region / haplotype; a flat spread = genome-wide (polygenic or a technical offset).
#
# Needs script 16 outputs (base_matched.txt, familial_case_families.tsv, prs_by_cluster.tsv,
# familial_family_summary_by_cluster.tsv, familial/target.bed). Everything is written to rdss_KC
# (${PRS_DIR}/drivers_all/ or drivers_<family>/). UNTESTED against your data. Read the checks it prints.
###############################################################################

FAMILY="${FAMILY:-all}"
IMPUTE_DIR="${IMPUTE_DIR:-/home/fbraddock/rdss_KC/KC_GWAS/imputed_output}"
PRS_DIR="${IMPUTE_DIR}/prs"
COMMON_MAF="${COMMON_MAF:-0.05}"
THREADS=36
BASE_MATCHED="${PRS_DIR}/base_matched.txt"
FAM_TSV="${PRS_DIR}/familial_case_families.tsv"
CLUSTER_TSV="${PRS_DIR}/prs_by_cluster.tsv"
FAMSUM="${PRS_DIR}/familial_family_summary_by_cluster.tsv"
if [[ "${FAMILY}" == "all" ]]; then OUT_DIR="${PRS_DIR}/drivers_all"; else OUT_DIR="${PRS_DIR}/drivers_${FAMILY}"; fi
mkdir -p "${OUT_DIR}/freq"

PRSICE_DIR="${PRSICE_DIR:-${HOME}/PRSice}"
PRSICE="${PRSICE:-${PRSICE_DIR}/PRSice_linux}"
command -v plink2 >/dev/null 2>&1 || { echo "ERROR: plink2 not found"; exit 1; }
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not found"; exit 1; }
for f in "${BASE_MATCHED}" "${FAM_TSV}" "${CLUSTER_TSV}" "${FAMSUM}" "${PRS_DIR}/familial/target.bed" "${IMPUTE_DIR}/combined_qc.pgen"; do
  [[ -s "${f}" ]] || { echo "ERROR: missing ${f} (run script 16 first)"; exit 1; }
done
###############################################################################
# MODE=platform : IS THE FAMILIAL ELEVATION A WGS-vs-ARRAY ARTEFACT?
#   MODE=platform bash 17.prs_checks_and_drivers.sh
#   (optional) BATCH_FILE=<tsv: IID <tab> batch>  tests whether the high families share a sequencing batch
#
# Background: the 58 familial WGS samples were re-genotyped at the array sites from the gVCFs (script 9)
# and imputed TOGETHER with the controls from the same 273,829-site scaffold (script 13), and every
# variant already passed R2 >= 0.8 (script 14). So "INFO >= 0.8" alone would test nothing new. Instead:
#   P1  Score using ONLY directly typed scaffold variants (TOPMed info "Genotyped"/TYPED), no imputed
#       variants at all, for BOTH sets, through the same clumping/threshold/cluster-z pipeline. If the
#       familial excess survives, imputation differences between WGS and array cannot explain it.
#   P2  Sample-level QC by group (heterozygosity F): do familial cases differ from controls, and does
#       adjusting for F move the familial case-vs-control difference?
#   P3  Sequencing batch: writes a case table (family, group) to fill in; with BATCH_FILE it tests batch
#       against the high-scoring families and against the score.
# Outputs in ${PRS_DIR}/platform/.  UNTESTED against your data. Read the checks it prints.
###############################################################################
MODE="${MODE:-drivers}"
if [[ "${MODE}" == "platform" ]]; then
  PLAT_DIR="${PRS_DIR}/platform"; mkdir -p "${PLAT_DIR}"
  INFO_DIR="${INFO_DIR:-${IMPUTE_DIR}/unzipped}"
  PRUNE_IN_ALL="${PRS_DIR}/pca_combined/prune.prune.in"
  NUM_PCS=10
  [[ -x "${PRSICE}" ]] || { echo "ERROR: PRSice not found (set PRSICE=/path/to/PRSice_linux)"; exit 1; }
  for f in "${PRS_DIR}/summary.txt" "${PRS_DIR}/familial/pheno.txt" "${PRS_DIR}/sporadic_gwas/pheno.txt" \
           "${PRS_DIR}/familial/cov.txt" "${PRS_DIR}/sporadic_gwas/cov.txt" "${PRUNE_IN_ALL}"; do
    [[ -s "${f}" ]] || { echo "ERROR: missing ${f} (run script 16 first)"; exit 1; }
  done

  echo ""; echo "============================================================"
  echo "P1a: directly typed variants (from the TOPMed info files in ${INFO_DIR})"
  echo "============================================================"
  TYPED_ALL="${PLAT_DIR}/typed_ids_all.txt"
  if [[ ! -s "${TYPED_ALL}" ]]; then
    : > "${TYPED_ALL}.tmp"
    for CHR in $(seq 1 22); do
      INFO="${INFO_DIR}/chr${CHR}.info.gz"
      [[ -s "${INFO}" ]] || { echo "SKIPPED chr${CHR}: no ${INFO}"; continue; }
      # same two info layouts and ID format (chr:pos:ref:alt, no "chr") as script 14
      zcat "${INFO}" | awk -F'\t' '
        /^##/ { next }
        mode == "" {
          if ($1 == "SNP") { mode = "old"; for (i = 1; i <= NF; i++) if ($i == "Genotyped") gc = i; next }
          mode = "vcf"; if ($1 == "#CHROM") next
        }
        mode == "old" {
          id = $1; n = split(id, a, ":"); sub(/^chr/, "", id); if (n == 2) id = id ":" $2 ":" $3
          g = tolower($gc); if (gc != "" && g ~ /^(genotyped|typed)/) print id
          next
        }
        mode == "vcf" {
          chrom = $1; sub(/^chr/, "", chrom)
          if ($8 ~ /(^|;)TYPED(;|$)/ || $8 ~ /(^|;)TYPED_ONLY(;|$)/) print chrom ":" $2 ":" $4 ":" $5
        }' >> "${TYPED_ALL}.tmp"
    done
    mv "${TYPED_ALL}.tmp" "${TYPED_ALL}"
  fi
  echo "Typed variants flagged in the info files: $(wc -l < "${TYPED_ALL}")  (the scaffold had 273,829 sites; some drop at QC)"
  [[ -s "${TYPED_ALL}" ]] || { echo "ERROR: no typed variants found. Check the info layout: zcat ${INFO_DIR}/chr22.info.gz | head -3"; exit 1; }
  TYPED_BASE="${PLAT_DIR}/typed_in_base.txt"
  awk 'NR == FNR { t[$1] = 1; next } FNR > 1 && ($1 in t) { print $1 }' "${TYPED_ALL}" "${BASE_MATCHED}" > "${TYPED_BASE}"
  echo "Typed variants that are also in the matched base GWAS: $(wc -l < "${TYPED_BASE}")"
  [[ -s "${TYPED_BASE}" ]] || { echo "ERROR: no overlap between typed IDs and base_matched.txt (ID format?)"; exit 1; }

  echo ""; echo "============================================================"
  echo "P1b: PRSice on typed variants only (both sets, same settings as script 16)"
  echo "============================================================"
  for S in familial sporadic_gwas; do
    D="${PRS_DIR}/${S}"; PD="${PLAT_DIR}/${S}"; mkdir -p "${PD}"
    if [[ -s "${PD}/PRSice.all_score" && -z "${FORCE:-}" ]]; then
      echo "${S}: typed-only PRSice already run, reusing (FORCE=1 to redo)"
    else
      "${PRSICE}" \
        --base "${BASE_MATCHED}" --snp SNP --a1 A1 --stat BETA --beta --pvalue P \
        --target "${D}/target" --type bed --extract "${TYPED_BASE}" \
        --pheno "${D}/pheno.txt" --pheno-col PHENO --binary-target T \
        --cov "${D}/cov.txt" --cov-col "@PC[1-${NUM_PCS}]" \
        --clump-kb 250 --clump-r2 0.1 --clump-p 1 \
        --bar-levels 0.001,0.01,0.05,0.1,0.5,1 --fastscore \
        --all-score --num-auto 22 --thread "${THREADS}" \
        --out "${PD}/PRSice"
    fi
    [[ -s "${PD}/PRSice.all_score" ]] || { echo "ERROR: ${PD}/PRSice.all_score missing"; exit 1; }
  done

  echo ""; echo "============================================================"
  echo "P2: per-sample heterozygosity (LD-pruned common variants)"
  echo "============================================================"
  if [[ ! -s "${PLAT_DIR}/het.het" ]]; then
    plink2 --pfile "${IMPUTE_DIR}/combined_qc" --extract "${PRUNE_IN_ALL}" --het \
      --threads "${THREADS}" --out "${PLAT_DIR}/het"
  fi
  [[ -s "${PLAT_DIR}/het.het" ]] || { echo "ERROR: het file missing"; exit 1; }

  echo ""; echo "============================================================"
  echo "P3: summary"
  echo "============================================================"
  Rscript - "${PRS_DIR}" "${PLAT_DIR}" "${BATCH_FILE:-}" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); prs <- args[1]; plat <- args[2]; batchf <- args[3]
auc <- function(y, s) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
rd <- function(f) { x <- fread(f); setnames(x, sub("^#", "", names(x))); x }
cz <- fread(file.path(prs, "prs_by_cluster.tsv"))          # set IID y cluster zlin zw group
sm <- fread(file.path(prs, "summary.txt"))
best <- sm[set == "sporadic_gwas"][order(P_resid)][1, threshold]
cat("Score threshold (same as the main analysis):", best, "\n")

# typed-only score, then the SAME within-cluster standardisation (controls of the same set and cluster, >= 15)
ty <- rbindlist(lapply(c("familial", "sporadic_gwas"), function(S) {
  sc <- fread(file.path(plat, S, "PRSice.all_score")); ph <- fread(file.path(prs, S, "pheno.txt"))
  if (!best %in% names(sc)) stop("threshold column ", best, " not in typed-only all_score: ", paste(names(sc), collapse = " "))
  d <- merge(sc[, c("FID", "IID", best), with = FALSE], ph, by = c("FID", "IID"))
  data.table(set = S, IID = d$IID, y = as.integer(d$PHENO == 2), x = d[[best]])
}))
d <- merge(cz[, .(set, IID, y, cluster, group, zw_full = zw)], ty, by = c("set", "IID", "y"), all.x = TRUE)
d[, zw_typed := NA_real_]
for (S in unique(d$set)) for (cl in unique(d[set == S, cluster])) {
  i <- d$set == S & d$cluster == cl; ct <- i & d$y == 0
  if (sum(ct) >= 15) d[i, zw_typed := (x - mean(d$x[ct])) / sd(d$x[ct])]
}
d <- d[!is.na(zw_full) & !is.na(zw_typed)]

cat("\n=== P1: full score (imputed + typed) vs typed-variants-only score ===\n")
rows <- lapply(c("familial", "sporadic_gwas"), function(S) { e <- d[set == S]
  data.table(set = S, n_case = sum(e$y), n_ctrl = sum(1 - e$y),
    mean_case_z_full = round(mean(e[y == 1, zw_full]), 2), mean_case_z_typed = round(mean(e[y == 1, zw_typed]), 2),
    AUC_full = round(auc(e$y, e$zw_full), 3), AUC_typed = round(auc(e$y, e$zw_typed), 3),
    OR_per_SD_full = round(exp(coef(glm(y ~ zw_full, data = e, family = binomial))[2]), 2),
    OR_per_SD_typed = round(exp(coef(glm(y ~ zw_typed, data = e, family = binomial))[2]), 2),
    cor_full_vs_typed = round(cor(e$zw_full, e$zw_typed), 2)) })
print(rbindlist(rows))
cat("Same direction and similar size in typed-only = the excess does not depend on imputed variants.\n",
    "A much smaller familial effect than the sporadic effect (relative to the full score) = imputation/platform contribution.\n", sep = "")

# families
fam <- fread(file.path(prs, "familial_case_families.tsv"))
fc <- merge(fam[, .(IID, FAMILY)], d[set == "familial" & y == 1, .(IID, zw_full, zw_typed)], by = "IID")
fm <- fc[, .(n = .N, mean_full = round(mean(zw_full), 2), mean_typed = round(mean(zw_typed), 2)), by = FAMILY][order(-mean_full)]
sp <- d[set == "sporadic_gwas" & y == 1]
thr_full <- mean(sp$zw_full) + 2 * sd(sp$zw_full); thr_typed <- mean(sp$zw_typed) + 2 * sd(sp$zw_typed)
fm[, group_full := fifelse(mean_full >= thr_full, "high", fifelse(mean_full > 0, "mid", "low"))]
fm[, group_typed := fifelse(mean_typed >= thr_typed, "high", fifelse(mean_typed > 0, "mid", "low"))]
fwrite(fm, file.path(plat, "family_full_vs_typed.tsv"), sep = "\t")
cat(sprintf("\n=== Families (high = mean z >= sporadic mean + 2 SD: %.2f full, %.2f typed-only) ===\n", thr_full, thr_typed))
print(fm)
cat(sprintf("\nFamilies above the control mean: full %d of %d, typed-only %d of %d\n",
    sum(fm$mean_full > 0), nrow(fm), sum(fm$mean_typed > 0), nrow(fm)))
cat(sprintf("Families called high: full %d, typed-only %d; called high in BOTH: %d\n",
    sum(fm$group_full == "high"), sum(fm$group_typed == "high"), sum(fm$group_full == "high" & fm$group_typed == "high")))
cat(sprintf("Spearman correlation of family means (full vs typed-only): %.2f\n", cor(fm$mean_full, fm$mean_typed, method = "spearman")))
set.seed(1)
rs <- replicate(1000, { p <- fc[, .SD[sample(.N, 1)], by = FAMILY]
  auc(c(rep(1, nrow(p)), rep(0, nrow(d[set == "familial" & y == 0]))), c(p$zw_typed, d[set == "familial" & y == 0, zw_typed])) })
cat(sprintf("AUC, one case per family, typed-only: median %.2f (2.5-97.5%%: %.2f-%.2f)\n", median(rs), quantile(rs, .025), quantile(rs, .975)))

# heterozygosity
cat("\n=== P2: heterozygosity F by group (WGS-derived vs array-derived samples) ===\n")
h <- rd(file.path(plat, "het.het")); h <- h[, .(IID, F = F)]
e <- merge(d, h, by = "IID")
print(e[, .(n = .N, mean_F = round(mean(F), 4), sd_F = round(sd(F), 4), cor_F_vs_score = round(cor(F, zw_full), 2)), by = group][order(group)])
ef <- e[set == "familial"]
m0 <- lm(zw_full ~ y, data = ef); m1 <- lm(zw_full ~ y + F, data = ef)
cat(sprintf("Familial set: case-vs-control difference in z = %.2f without F, %.2f after adjusting for F\n", coef(m0)["y"], coef(m1)["y"]))
cat("A big change after adjusting for F, or a clear F offset between familial cases and their controls, = sample-level technical difference.\n")

# batch
fm2 <- fm[, .(FAMILY, group_full)]
tab <- merge(fc, fm2, by = "FAMILY")[, .(IID, FAMILY, group = group_full, zw_full = round(zw_full, 2))][order(group, FAMILY)]
tab[, batch := ""]
fwrite(tab, file.path(plat, "familial_cases_for_batch.tsv"), sep = "\t")
cat("\n=== P3: sequencing batch ===\nWrote", file.path(plat, "familial_cases_for_batch.tsv"), "(fill the batch column: Novogene delivery / sequencing run / flowcell).\n")
if (nzchar(batchf) && file.exists(batchf)) {
  b <- fread(batchf, header = FALSE); setnames(b, c("IID", "batch")[seq_len(ncol(b))])
  t2 <- merge(tab[, !"batch"], b, by = "IID"); t2[, high := group == "high"]
  cat("Batch x high-scoring-family table (cases):\n"); print(table(batch = t2$batch, high = t2$high))
  if (length(unique(t2$batch)) > 1 && any(t2$high) && any(!t2$high)) {
    cat(sprintf("Fisher exact P (batch vs high family): %.3f\n", fisher.test(table(t2$batch, t2$high), simulate.p.value = TRUE)$p.value))
    cat(sprintf("Kruskal-Wallis P (z by batch): %.3f\n", kruskal.test(zw_full ~ factor(batch), data = t2)$p.value))
  }
  cat("Caution: batch can coincide with family (whole families sequenced together), so a clean batch result is reassuring but a")
  cat(" shared batch cannot be separated from family.\n")
} else cat("No BATCH_FILE given: re-run with BATCH_FILE=<IID<tab>batch> once the batch column is known.\n")
RSCRIPT

  echo ""; echo "DONE. ${PLAT_DIR}/family_full_vs_typed.tsv and familial_cases_for_batch.tsv"
  exit 0
fi

###############################################################################
# MODE=c2 : DOES THE FAMILY CLASSIFICATION DEPEND ON HOW CLUSTER C2 IS STANDARDISED?
#   MODE=c2 bash 17.prs_checks_and_drivers.sh      (optional: K_FAM=50 K_SPOR=100 KNN_PCS=10)
# The within-cluster z compares a case with ALL controls of its cluster. In a cluster where the score
# varies a lot with ancestry (C2), that SD is too wide and z is compressed. This mode instead compares
# each sample with its K NEAREST controls in PC space (same set; a control never counts itself), which
# is a local, ancestry-matched standardisation, and re-does the family comparison. It also reports how
# far each family sits from its nearest controls (support_ratio), the AUC/OR for both scores and the
# 15-of-18 / high-mid-low counts with and without C2. Outputs in ${PRS_DIR}/c2_check/.
# UNTESTED against your data (tested on simulated data). Read the checks it prints.
###############################################################################
if [[ "${MODE}" == "c2" ]]; then
  for f in "${PRS_DIR}/summary.txt" "${PRS_DIR}/prs_by_cluster.tsv" "${PRS_DIR}/pca_ref/proj.sscore" "${FAM_TSV}" \
           "${PRS_DIR}/familial/PRSice.all_score" "${PRS_DIR}/sporadic_gwas/PRSice.all_score" \
           "${PRS_DIR}/familial/pheno.txt" "${PRS_DIR}/sporadic_gwas/pheno.txt"; do
    [[ -s "${f}" ]] || { echo "ERROR: missing ${f} (run script 16 first)"; exit 1; }
  done
  Rscript - "${PRS_DIR}" "${KNN_PCS:-10}" "${K_FAM:-50}" "${K_SPOR:-100}" <<'RSC2'
suppressPackageStartupMessages({ library(data.table) })
options(width = 200)
args <- commandArgs(trailingOnly = TRUE); prs <- args[1]; npc <- as.integer(args[2]); kf <- as.integer(args[3]); ks <- as.integer(args[4])
out <- file.path(prs, "c2_check"); dir.create(out, showWarnings = FALSE)
auc <- function(y, s) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
cz <- fread(file.path(prs, "prs_by_cluster.tsv"))
sm <- fread(file.path(prs, "summary.txt"))
best <- sm[set == "sporadic_gwas"][order(P_resid)][1, threshold]
cat("Score threshold (same as the main analysis):", best, "| k nearest controls: familial", kf, ", sporadic", ks, "| PCs used:", npc, "\n")
pc <- fread(file.path(prs, "pca_ref", "proj.sscore")); setnames(pc, sub("^#", "", names(pc)))
avg <- grep("^PC[0-9]+_AVG$", names(pc), value = TRUE); setnames(pc, avg, sub("_AVG$", "", avg))
pcn <- paste0("PC", seq_len(npc)); stopifnot(all(pcn %in% names(pc)))
res <- list()
for (S in c("familial", "sporadic_gwas")) {
  sc <- fread(file.path(prs, S, "PRSice.all_score")); ph <- fread(file.path(prs, S, "pheno.txt"))
  d <- merge(merge(sc[, c("FID", "IID", best), with = FALSE], ph, by = c("FID", "IID")), pc[, c("IID", pcn), with = FALSE], by = "IID")
  d[, y := as.integer(PHENO == 2)]; setnames(d, best, "x")
  d <- merge(d, cz[set == S, .(IID, cluster, zw)], by = "IID")
  X <- as.matrix(d[, ..pcn]); ci <- which(d$y == 0); Y <- X[ci, , drop = FALSE]
  k <- if (S == "familial") kf else ks; k <- min(k, length(ci) - 1)
  d2 <- outer(rowSums(X^2), rowSums(Y^2), "+") - 2 * X %*% t(Y); d2[d2 < 0] <- 0
  d2[cbind(ci, seq_along(ci))] <- Inf                       # a control is never its own neighbour
  nn <- t(apply(d2, 1, function(r) order(r)[seq_len(k)]))   # k nearest controls (columns of Y)
  xc <- d$x[ci]
  d[, zlocal := sapply(seq_len(.N), function(i) { v <- xc[nn[i, ]]; (x[i] - mean(v)) / sd(v) })]
  dist_nn <- sapply(seq_len(nrow(d)), function(i) mean(sqrt(d2[i, nn[i, ]])))
  d[, nn_dist := dist_nn]; d[, support := nn_dist / median(nn_dist[y == 0])]
  d[, set := S]; res[[S]] <- d[, .(set, IID, y, cluster, x, zw, zlocal, support)]
}
d <- rbindlist(res)

cat("\n=== Diagnostics: why a cluster-wide z can be too wide ===\n")
sdset <- d[y == 0, .(sd_set = sd(x)), by = set]
dg <- merge(d[y == 0, .(n_ctrl = .N, ctrl_SD = sd(x), ctrl_zlocal_mean = round(mean(zlocal), 2), ctrl_zlocal_SD = round(sd(zlocal), 2)), by = .(set, cluster)], sdset, by = "set")
dg[, `:=`(ctrl_SD_rel = round(ctrl_SD / sd_set, 2), ctrl_SD = NULL, sd_set = NULL)]
dg <- merge(dg, d[y == 1, .(n_case = .N), by = .(set, cluster)], by = c("set", "cluster"), all.x = TRUE)[order(set, cluster)]
dg[, calibrated := fifelse(abs(ctrl_zlocal_mean) <= 0.2 & ctrl_zlocal_SD >= 0.85 & ctrl_zlocal_SD <= 1.15, "yes", "NO")]
print(dg)
cat("ctrl_SD_rel = spread of the raw score among a cluster's controls relative to all controls of that set (>1 = the score varies more within it).\n",
    "ctrl_zlocal mean/SD should be ~0/1; calibrated = NO means the local z is unreliable in that cluster (sparse controls, steep ancestry gradient): do not use it there.\n", sep = "")

cat("\n=== Cluster z (zw) vs local z (zlocal) ===\n")
rows <- lapply(c("familial", "sporadic_gwas"), function(S) { e <- d[set == S]
  data.table(set = S, n_case = sum(e$y), mean_case_zw = round(mean(e[y == 1, zw]), 2), mean_case_zlocal = round(mean(e[y == 1, zlocal]), 2),
    AUC_zw = round(auc(e$y, e$zw), 3), AUC_zlocal = round(auc(e$y, e$zlocal), 3),
    OR_zw = round(exp(coef(glm(y ~ zw, data = e, family = binomial))[2]), 2),
    OR_zlocal = round(exp(coef(glm(y ~ zlocal, data = e, family = binomial))[2]), 2)) })
print(rbindlist(rows))

fam <- fread(file.path(prs, "familial_case_families.tsv"))
fc <- merge(fam[, .(IID, FAMILY)], d[set == "familial" & y == 1], by = "IID")
fm <- fc[, .(n = .N, cluster = names(which.max(table(cluster))), mean_zw = round(mean(zw), 2), mean_zlocal = round(mean(zlocal), 2),
             support_ratio = round(median(support), 2)), by = FAMILY]
sp <- d[set == "sporadic_gwas" & y == 1]
thr_w <- mean(sp$zw) + 2 * sd(sp$zw); thr_l <- mean(sp$zlocal) + 2 * sd(sp$zlocal)
grp <- function(m, t) fifelse(m >= t, "high", fifelse(m > 0, "mid", "low"))
fm[, group_zw := grp(mean_zw, thr_w)][, group_zlocal := grp(mean_zlocal, thr_l)][, changed := group_zw != group_zlocal]
fm <- fm[order(-mean_zw)]; fwrite(fm, file.path(out, "family_zw_vs_zlocal.tsv"), sep = "\t")
cat(sprintf("\n=== Families (high = mean z >= sporadic mean + 2 SD: zw %.2f, zlocal %.2f) ===\n", thr_w, thr_l)); print(fm)
cat(sprintf("\nAbove the control mean: zw %d of %d | zlocal %d of %d\n", sum(fm$mean_zw > 0), nrow(fm), sum(fm$mean_zlocal > 0), nrow(fm)))
cat(sprintf("high / mid / low  zw: %d / %d / %d   zlocal: %d / %d / %d\n", sum(fm$group_zw == "high"), sum(fm$group_zw == "mid"), sum(fm$group_zw == "low"),
    sum(fm$group_zlocal == "high"), sum(fm$group_zlocal == "mid"), sum(fm$group_zlocal == "low")))
cat(sprintf("Families whose group changes: %d (%s)\n", sum(fm$changed), paste(fm[changed == TRUE, FAMILY], collapse = ", ")))
cat(sprintf("Spearman correlation of family means (zw vs zlocal): %.2f\n", cor(fm$mean_zw, fm$mean_zlocal, method = "spearman")))
cat("support_ratio = how far a family's members sit from their nearest controls in PC space relative to a typical control (1 = typical).\n",
    "Above ~1.5 means the family lies outside the control cloud, so its z is an extrapolation and should be treated with caution.\n", sep = "")
nc2 <- fm[cluster != "C2"]
cat(sprintf("\nExcluding C2 families: %d families; above control mean (zw) %d, (zlocal) %d; high (zw) %d, (zlocal) %d\n", nrow(nc2),
    sum(nc2$mean_zw > 0), sum(nc2$mean_zlocal > 0), sum(nc2$group_zw == "high"), sum(nc2$group_zlocal == "high")))
set.seed(1); ctl <- d[set == "familial" & y == 0, zlocal]
rs <- replicate(1000, { p <- fc[, .SD[sample(.N, 1)], by = FAMILY]; auc(c(rep(1, nrow(p)), rep(0, length(ctl))), c(p$zlocal, ctl)) })
cat(sprintf("AUC, one case per family, zlocal: median %.2f (2.5-97.5%%: %.2f-%.2f)\n", median(rs), quantile(rs, .025), quantile(rs, .975)))
fwrite(d, file.path(out, "prs_zlocal_per_sample.tsv"), sep = "\t")
cat("\nFiles in", out, ": family_zw_vs_zlocal.tsv, prs_zlocal_per_sample.tsv\n")
RSC2
  exit 0
fi

###############################################################################
# MODE=data : DATA CLEAN-UP CHECKS (duplicates, families vs your records, sex)
#   MODE=data bash 17.prs_checks_and_drivers.sh
#   (optional) FAMILY_FILE=<tsv: sample IID <tab> your family ID>   compares kinship groups with your pedigrees
#   (optional) SEX_FILE=<tsv: sample IID <tab> sex 1=male 2=female>  if combined_qc.psam has no sex
# D1 KING on ALL 3,751 samples: duplicates / twins (kinship >= 0.354) within and BETWEEN groups
# D2 related pairs (>= 0.0884) by group combination: e.g. a sporadic case related to a familial case
# D3 kinship-defined family groups among the 58 familial cases, compared with your own family IDs
# D4 sex by group, and the PRS odds ratio with and without sex as a covariate
# Outputs in ${PRS_DIR}/data_checks/. UNTESTED against your data (tested on simulated data).
###############################################################################
if [[ "${MODE}" == "data" ]]; then
  DC_DIR="${PRS_DIR}/data_checks"; mkdir -p "${DC_DIR}"
  PRUNE_IN_ALL="${PRS_DIR}/pca_combined/prune.prune.in"
  for f in "${PRS_DIR}/prs_by_cluster.tsv" "${PRUNE_IN_ALL}" "${IMPUTE_DIR}/combined_qc.psam"; do
    [[ -s "${f}" ]] || { echo "ERROR: missing ${f} (run script 16 first)"; exit 1; }
  done
  if [[ ! -s "${DC_DIR}/king_all.kin0" ]]; then
    plink2 --pfile "${IMPUTE_DIR}/combined_qc" --extract "${PRUNE_IN_ALL}" \
      --make-king-table --king-table-filter 0.0884 --threads "${THREADS}" --out "${DC_DIR}/king_all"
  fi
  [[ -s "${DC_DIR}/king_all.kin0" ]] || { echo "ERROR: KING table missing"; exit 1; }
  Rscript - "${PRS_DIR}" "${DC_DIR}/king_all.kin0" "${IMPUTE_DIR}/combined_qc.psam" "${FAMILY_FILE:-}" "${SEX_FILE:-}" <<'RSDATA'
suppressPackageStartupMessages(library(data.table))
options(width = 200)
args <- commandArgs(trailingOnly = TRUE); prs <- args[1]; kingf <- args[2]; psamf <- args[3]; famfile <- args[4]; sexfile <- args[5]
out <- file.path(prs, "data_checks"); dir.create(out, showWarnings = FALSE)
cz <- fread(file.path(prs, "prs_by_cluster.tsv"))                     # set IID y cluster zlin zw group
grp <- setNames(cz$group, cz$IID)
k <- fread(kingf); setnames(k, sub("^#", "", names(k)))
kc <- intersect(c("KINSHIP", "PI_HAT"), names(k))[1]; stopifnot(!is.na(kc)); setnames(k, kc, "kin")
k[, `:=`(g1 = grp[IID1], g2 = grp[IID2])]
cat("=== D1: near-identical samples (kinship >= 0.354: duplicates / monozygotic twins), whole dataset ===\n")
dup <- k[kin >= 0.354][order(-kin)]
if (nrow(dup) == 0) cat("None.\n") else { print(dup[, .(IID1, g1, IID2, g2, kinship = round(kin, 3))]); fwrite(dup, file.path(out, "near_identical_pairs.tsv"), sep = "\t") }
cat("\n=== D2: all related pairs (kinship >= 0.0884) by group combination ===\n")
rel <- k[kin >= 0.0884]; rel[, combo := paste(pmin(g1, g2), "<->", pmax(g1, g2))]
print(rel[, .(pairs = .N, max_kinship = round(max(kin), 3)), by = combo][order(-pairs)])
cat("Related pairs involving a CONTROL or a SPORADIC case and a familial case need explaining (shared samples across groups).\n")
x <- rel[grepl("familial cases", combo) & combo != "familial cases <-> familial cases"]
if (nrow(x)) { cat("\nFamilial cases related to samples outside the familial cases:\n"); print(x[, .(IID1, g1, IID2, g2, kinship = round(kin, 3))]); fwrite(x, file.path(out, "cross_group_related.tsv"), sep = "\t") }

cat("\n=== D3: families among the familial cases (kinship >= 0.0884, connected components) vs your family IDs ===\n")
fc <- cz[group == "familial cases", IID]
e <- rel[IID1 %in% fc & IID2 %in% fc]
par <- setNames(fc, fc); find <- function(a) { while (par[[a]] != a) a <- par[[a]]; a }
for (i in seq_len(nrow(e))) { a <- find(e$IID1[i]); b <- find(e$IID2[i]); if (a != b) par[[b]] <- a }
comp <- data.table(IID = fc, component = vapply(fc, find, ""))
comp[, comp_id := paste0("K", match(component, unique(component)))]
cat(sprintf("Kinship-defined groups among %d familial cases: %d (sizes: %s)\n", length(fc), uniqueN(comp$comp_id),
            paste(sort(comp[, .N, by = comp_id]$N, decreasing = TRUE), collapse = ", ")))
if (nzchar(famfile) && file.exists(famfile)) {
  uf <- fread(famfile, header = FALSE); setnames(uf, c("IID", "USER_FAMILY")[seq_len(min(2, ncol(uf)))])
  m <- merge(comp, uf[, .(IID, USER_FAMILY)], by = "IID", all.x = TRUE)
  cat(sprintf("Familial cases found in your family file: %d of %d\n", sum(!is.na(m$USER_FAMILY)), nrow(m)))
  cat(sprintf("Your families: %d | kinship groups: %d\n", uniqueN(m$USER_FAMILY, na.rm = TRUE), uniqueN(m$comp_id)))
  split <- m[!is.na(USER_FAMILY), .(n_groups = uniqueN(comp_id), groups = paste(unique(comp_id), collapse = ",")), by = USER_FAMILY][n_groups > 1]
  merged <- m[!is.na(USER_FAMILY), .(n_fam = uniqueN(USER_FAMILY), fams = paste(unique(USER_FAMILY), collapse = ",")), by = comp_id][n_fam > 1]
  cat("\nYour families split across several kinship groups (the kinship cut-off did not link them):\n"); if (nrow(split)) print(split) else cat("none\n")
  cat("Kinship groups containing more than one of your families (cases from different families look related):\n"); if (nrow(merged)) print(merged) else cat("none\n")
  fwrite(m, file.path(out, "kinship_group_vs_user_family.tsv"), sep = "\t")
} else cat("No FAMILY_FILE given. Re-run with FAMILY_FILE=<tsv: sample IID <tab> your family ID> to compare with your records.\n")

cat("\n=== D4: sex ===\n")
ps <- fread(psamf); setnames(ps, sub("^#", "", names(ps)))
sx <- if ("SEX" %in% names(ps)) ps[, .(IID, sex = as.integer(SEX))] else data.table(IID = character(), sex = integer())
if (nzchar(sexfile) && file.exists(sexfile)) { s2 <- fread(sexfile, header = FALSE); setnames(s2, c("IID", "sex")[seq_len(2)]); sx <- s2[, .(IID, sex = as.integer(sex))]; cat("Using", sexfile, "\n") }
sx[!sex %in% 1:2, sex := NA_integer_]
dd <- merge(cz, sx, by = "IID", all.x = TRUE)
print(dd[, .(n = .N, with_sex = sum(!is.na(sex)), pct_male = round(100 * mean(sex == 1, na.rm = TRUE), 1)), by = group][order(group)])
for (S in unique(dd$set)) { e2 <- dd[set == S & !is.na(sex) & !is.na(zw)]
  if (nrow(e2) < 0.9 * nrow(dd[set == S]) || uniqueN(e2$sex) < 2) { cat(S, ": sex missing for too many samples; skipped (give SEX_FILE=<IID tab sex 1/2>)\n"); next }
  a <- glm(y ~ zw, data = e2, family = binomial); b <- glm(y ~ zw + factor(sex), data = e2, family = binomial)
  cat(sprintf("%s: OR per SD (within-cluster z) %.2f without sex, %.2f with sex; case %% male %.0f vs control %.0f\n", S, exp(coef(a)[2]), exp(coef(b)[2]),
      100 * mean(e2[y == 1, sex == 1]), 100 * mean(e2[y == 0, sex == 1]))) }
cat("\nFiles in", out, "\n")
RSDATA
  exit 0
fi

echo "Mode: ${FAMILY}   Output: ${OUT_DIR}"

if [[ "${FAMILY}" == "all" ]]; then

###############################################################################
# STEP 1: clumped variants at P <= 1
###############################################################################
echo ""; echo "============================================================"
echo "STEP 1: Clumped variants used in the score"
echo "============================================================"
CL="${PRS_DIR}/familial/clump_pt1"
if [[ ! -s "${CL}.snp" ]]; then
  [[ -x "${PRSICE}" ]] || { echo "ERROR: PRSice not found (set PRSICE=/path/to/PRSice_linux)"; exit 1; }
  "${PRSICE}" \
    --base "${BASE_MATCHED}" --snp SNP --a1 A1 --stat BETA --beta --pvalue P \
    --target "${PRS_DIR}/familial/target" --type bed \
    --no-regress --clump-kb 250 --clump-r2 0.1 --clump-p 1 \
    --bar-levels 1 --fastscore --print-snp --thread "${THREADS}" \
    --out "${CL}"
fi
[[ -s "${CL}.snp" ]] || { echo "ERROR: ${CL}.snp missing"; exit 1; }
awk 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "SNP") c = i; if (!c) { print "ERROR: no SNP column" > "/dev/stderr"; exit 1 } next } { print $c }' \
  "${CL}.snp" | sort -u > "${OUT_DIR}/clumped_snps.txt"
echo "Clumped variants: $(wc -l < "${OUT_DIR}/clumped_snps.txt")"

###############################################################################
# STEP 2: keep lists (members per family, controls per PC cluster)
###############################################################################
echo ""; echo "============================================================"
echo "STEP 2: Keep lists"
echo "============================================================"
rm -f "${OUT_DIR}"/keep_fam_*.txt "${OUT_DIR}"/keep_ctl_*.txt
# familial_case_families.tsv: IID FAMILY z
awk -F'\t' -v d="${OUT_DIR}" 'NR > 1 { print 0 "\t" $1 > (d "/keep_fam_" $2 ".txt") }' "${FAM_TSV}"
# prs_by_cluster.tsv: set IID y cluster zlin zw group  (controls of BOTH sets, y == 0)
awk -F'\t' -v d="${OUT_DIR}" 'NR > 1 && $3 == 0 { print 0 "\t" $2 > (d "/keep_ctl_" $4 ".txt") }' "${CLUSTER_TSV}"
echo "Families: $(ls "${OUT_DIR}"/keep_fam_*.txt | wc -l) | clusters with controls: $(ls "${OUT_DIR}"/keep_ctl_*.txt | wc -l)"

###############################################################################
# STEP 3: allele frequencies (each family, each control cluster) - cached
###############################################################################
echo ""; echo "============================================================"
echo "STEP 3: Allele frequencies"
echo "============================================================"
freq() { # <keep file> <out prefix>
  [[ -s "$2.afreq" ]] || plink2 --pfile "${IMPUTE_DIR}/combined_qc" \
    --extract "${OUT_DIR}/clumped_snps.txt" --keep "$1" --freq \
    --threads "${THREADS}" --out "$2" > /dev/null
  [[ -s "$2.afreq" ]] || { echo "ERROR: no frequencies for $1"; exit 1; }
}
for k in "${OUT_DIR}"/keep_ctl_*.txt; do
  c=$(basename "${k}" .txt); c=${c#keep_ctl_}
  echo "controls in ${c}: $(wc -l < "${k}") samples"; freq "${k}" "${OUT_DIR}/freq/ctl_${c}"
done
for k in "${OUT_DIR}"/keep_fam_*.txt; do
  f=$(basename "${k}" .txt); f=${f#keep_fam_}
  echo "${f}: $(wc -l < "${k}") members"; freq "${k}" "${OUT_DIR}/freq/fam_${f}"
done

###############################################################################
# STEP 4: contributions, common vs rare split, concentration
###############################################################################
echo ""; echo "============================================================"
echo "STEP 4: Summary"
echo "============================================================"
Rscript - "${OUT_DIR}" "${BASE_MATCHED}" "${FAM_TSV}" "${CLUSTER_TSV}" "${FAMSUM}" "${COMMON_MAF}" <<'RSCRIPT'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]; base <- args[2]; famf <- args[3]; clf <- args[4]; sumf <- args[5]; cmaf <- as.numeric(args[6])
rd <- function(f) { x <- fread(f); setnames(x, sub("^#", "", names(x))); x }
b <- fread(base)[, .(ID = SNP, A1, BETA)]
fam <- fread(famf); cl <- fread(clf); fs <- fread(sumf)

# the cluster of each family = the cluster most of its members are in
fc <- merge(fam[, .(IID, FAMILY)], cl[set == "familial", .(IID, cluster)], by = "IID")
famcl <- fc[, .N, by = .(FAMILY, cluster)][order(FAMILY, -N)][, .SD[1], by = FAMILY][, .(FAMILY, cluster)]
n_mem <- fam[, .(n = .N), by = FAMILY]

res <- list(); top <- list()
for (i in seq_len(nrow(famcl))) {
  f <- famcl$FAMILY[i]; cc <- famcl$cluster[i]
  a <- rd(file.path(out, "freq", paste0("fam_", f, ".afreq")))
  k <- rd(file.path(out, "freq", paste0("ctl_", cc, ".afreq")))
  d <- merge(merge(a[, .(ID, REF, ALT, f_fam = ALT_FREQS)], k[, .(ID, f_ctl = ALT_FREQS)], by = "ID"), b, by = "ID")
  d <- d[A1 == ALT | A1 == REF]
  d[, flip := A1 == REF]
  d[, `:=`(ef_fam = ifelse(flip, 1 - f_fam, f_fam), ef_ctl = ifelse(flip, 1 - f_ctl, f_ctl))]
  d[, contribution := BETA * 2 * (ef_fam - ef_ctl)]
  d[, common := pmin(ef_ctl, 1 - ef_ctl) >= cmaf]
  tot <- sum(d$contribution)
  parts <- strsplit(d$ID, ":", fixed = TRUE)
  d[, `:=`(CHR = as.integer(sapply(parts, `[`, 1)), POS = as.numeric(sapply(parts, `[`, 2)))]
  d[, win := paste(CHR, floor(POS / 1e6))]
  lw <- d[, .(s = sum(contribution)), by = win][order(-s)]
  setorder(d, -contribution)
  pos <- d[contribution > 0]; cs <- cumsum(pos$contribution) / sum(pos$contribution)
  res[[f]] <- data.table(FAMILY = f, n_members = n_mem[FAMILY == f, n], cluster = cc, n_var = nrow(d),
    net_excess = tot, net_common = sum(d[common == TRUE, contribution]), net_rare = sum(d[common == FALSE, contribution]),
    pct_variants_rare = round(100 * mean(!d$common), 1),
    top_window_pct_of_positive = round(100 * lw[1, s] / sum(pos$contribution), 2),
    variants_for_half_of_positive = which(cs >= 0.5)[1])
  top[[f]] <- d[1:3, .(FAMILY = f, ID, effect_allele = A1, BETA = round(BETA, 2), freq_family = round(ef_fam, 2), freq_controls = round(ef_ctl, 2))]
}
r <- rbindlist(res)
r <- merge(r, fs[, .(FAMILY, mean_within_cluster_z)], by = "FAMILY")
r[, common_share_of_net := round(net_common / net_excess, 2)]
setorder(r, -mean_within_cluster_z)
num <- c("net_excess", "net_common", "net_rare"); r[, (num) := lapply(.SD, round, 2), .SDcols = num]
fwrite(r, file.path(out, "driver_summary_all_families.tsv"), sep = "\t")
fwrite(rbindlist(top), file.path(out, "top3_variants_per_family.tsv"), sep = "\t")

cat("\nFamilies ordered by within-cluster mean z.\n")
cat("net_common / net_rare = the family's net excess from common (MAF >=", cmaf, "in controls) and rarer variants\n")
cat("(same arbitrary units for every family; compare within a column, and note controls differ by cluster).\n\n")
print(r[, .(FAMILY, n = n_members, cluster, mean_z = round(mean_within_cluster_z, 2), net_excess, net_common, net_rare,
            common_share_of_net, top_window_pct = top_window_pct_of_positive, variants_for_half = variants_for_half_of_positive)])
cat("\nCorrelation between the family's decomposed net excess and its within-cluster mean z: ",
    round(cor(r$net_excess, r$mean_within_cluster_z), 2), "\n", sep = "")
cat("Correlation of mean z with the COMMON-only excess: ", round(cor(r$net_common, r$mean_within_cluster_z), 2),
    " | with the RARE-only excess: ", round(cor(r$net_rare, r$mean_within_cluster_z), 2), "\n", sep = "")

# stacked bars per family: net common vs net rare excess
pl <- melt(r, id.vars = c("FAMILY", "mean_within_cluster_z"), measure.vars = c("net_common", "net_rare"),
           variable.name = "part", value.name = "excess")
pl[, FAMILY := factor(FAMILY, levels = r$FAMILY)]
pl[, part := factor(part, levels = c("net_common", "net_rare"), labels = c("common variants (MAF >= 5% in controls)", "rarer variants"))]
g <- ggplot(pl, aes(FAMILY, excess, fill = part)) + geom_col(width = 0.7) + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c("darkorange", "grey55")) +
  labs(x = "Family (ordered by within-cluster mean z, highest first)", y = "Net excess over matched controls (arbitrary units)",
       fill = NULL, title = "Where each family's PRS excess comes from") +
  theme_classic() + theme(legend.position = "top", axis.text.x = element_text(angle = 60, hjust = 1),
                          plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out, "driver_common_vs_rare.png"), g, width = 10, height = 5.5, dpi = 200)
cat("\nFiles: driver_summary_all_families.tsv, top3_variants_per_family.tsv, driver_common_vs_rare.png\n")
RSCRIPT

echo ""
echo "DONE. ${OUT_DIR}/"


else

###############################################################################
# STEP 1: family members, their cluster, matched controls
###############################################################################
echo ""; echo "============================================================"
echo "STEP 1: ${FAMILY}: members and matched controls"
echo "============================================================"

# members: familial_case_families.tsv = IID, FAMILY, z
awk -F'\t' -v f="${FAMILY}" 'NR > 1 && $2 == f { print $1 }' "${FAM_TSV}" > "${OUT_DIR}/members.txt"
N_MEM=$(wc -l < "${OUT_DIR}/members.txt")
[[ "${N_MEM}" -gt 0 ]] || { echo "ERROR: no members found for ${FAMILY} in ${FAM_TSV}"; exit 1; }
echo "Members (${N_MEM}): $(tr '\n' ' ' < "${OUT_DIR}/members.txt")"

# prs_by_cluster.tsv columns: set IID y cluster zlin zw group
CLUSTER=$(awk -F'\t' 'NR == FNR { m[$1] = 1; next } FNR > 1 && ($2 in m) && $1 == "familial" { n[$4]++ }
                      END { best = ""; for (c in n) if (best == "" || n[c] > n[best]) best = c; print best }' \
          "${OUT_DIR}/members.txt" "${CLUSTER_TSV}")
echo "Main PC cluster of the family: ${CLUSTER}"
awk -F'\t' -v c="${CLUSTER}" 'NR > 1 && $3 == 0 && $4 == c { print $2 }' "${CLUSTER_TSV}" > "${OUT_DIR}/controls.txt"
echo "Controls in ${CLUSTER} (sporadic + familial sets): $(wc -l < "${OUT_DIR}/controls.txt")"

awk 'BEGIN { OFS = "\t" } { print 0, $1 }' "${OUT_DIR}/members.txt"  > "${OUT_DIR}/keep_members.txt"
awk 'BEGIN { OFS = "\t" } { print 0, $1 }' "${OUT_DIR}/controls.txt" > "${OUT_DIR}/keep_controls.txt"

###############################################################################
# STEP 2: the clumped variants at P <= 1 (ask PRSice which ones it used)
###############################################################################
echo ""; echo "============================================================"
echo "STEP 2: Clumped variants used in the score"
echo "============================================================"
CL="${PRS_DIR}/familial/clump_pt1"
if [[ ! -s "${CL}.snp" ]]; then
  "${PRSICE}" \
    --base "${BASE_MATCHED}" --snp SNP --a1 A1 --stat BETA --beta --pvalue P \
    --target "${PRS_DIR}/familial/target" --type bed \
    --no-regress --clump-kb 250 --clump-r2 0.1 --clump-p 1 \
    --bar-levels 1 --fastscore --print-snp --thread "${THREADS}" \
    --out "${CL}"
fi
[[ -s "${CL}.snp" ]] || { echo "ERROR: PRSice did not write ${CL}.snp"; exit 1; }
echo "PRSice .snp header: $(head -1 "${CL}.snp")"
awk 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "SNP") c = i; if (!c) { print "ERROR: no SNP column" > "/dev/stderr"; exit 1 } next } { print $c }' \
  "${CL}.snp" | sort -u > "${OUT_DIR}/clumped_snps.txt"
echo "Clumped variants in the score: $(wc -l < "${OUT_DIR}/clumped_snps.txt")"

###############################################################################
# STEP 3: allele frequencies in the family and in the matched controls
###############################################################################
echo ""; echo "============================================================"
echo "STEP 3: Allele frequencies (family vs controls)"
echo "============================================================"
for g in members controls; do
  [[ -s "${OUT_DIR}/freq_${g}.afreq" ]] || plink2 --pfile "${IMPUTE_DIR}/combined_qc" \
    --extract "${OUT_DIR}/clumped_snps.txt" --keep "${OUT_DIR}/keep_${g}.txt" \
    --freq --threads "${THREADS}" --out "${OUT_DIR}/freq_${g}"
done

###############################################################################
# STEP 4: contributions
###############################################################################
echo ""; echo "============================================================"
echo "STEP 4: Contributions"
echo "============================================================"
Rscript - "${OUT_DIR}" "${BASE_MATCHED}" "${FAMILY}" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); out <- args[1]; base <- args[2]; fam <- args[3]
rd <- function(f) { x <- fread(f); setnames(x, sub("^#", "", names(x))); x }
fm <- rd(file.path(out, "freq_members.afreq")); fc <- rd(file.path(out, "freq_controls.afreq"))
b <- fread(base)   # SNP A1 BETA P
d <- merge(merge(fm[, .(ID, REF, ALT, f_fam = ALT_FREQS, n_fam = OBS_CT)],
                 fc[, .(ID, f_ctl = ALT_FREQS, n_ctl = OBS_CT)], by = "ID"),
           b[, .(ID = SNP, A1, BETA)], by = "ID")
cat("Variants with frequencies and weights:", nrow(d), "\n")
# frequency of the EFFECT allele (A1 in the base file) in each group
d[, flip := A1 == REF]
d <- d[A1 == ALT | A1 == REF]
d[, `:=`(ef_fam = ifelse(flip, 1 - f_fam, f_fam), ef_ctl = ifelse(flip, 1 - f_ctl, f_ctl))]
d[, contribution := BETA * 2 * (ef_fam - ef_ctl)]
tot <- sum(d$contribution)
cat(sprintf("\nTotal excess (sum of contributions, raw score units x number of variants): %.4f\n", tot))
if (tot <= 0) cat("NOTE: the family has no net excess over its controls.\n")
d[, share := contribution / tot]
parts <- strsplit(d$ID, ":", fixed = TRUE)
d[, `:=`(CHR = as.integer(sapply(parts, `[`, 1)), POS = as.numeric(sapply(parts, `[`, 2)))]
setorder(d, -contribution)
fwrite(d[, .(ID, CHR, POS, effect_allele = A1, BETA, ef_fam = round(ef_fam, 3), ef_ctl = round(ef_ctl, 3),
             contribution, share = round(share, 5))], file.path(out, "variant_contributions.tsv"), sep = "\t")

# concentration: how many variants are needed for half of the excess?
pos <- d[contribution > 0]
cs <- cumsum(pos$contribution) / tot
cat(sprintf("Variants with a positive contribution: %d of %d (negative ones offset %.0f%% of the positive sum)\n",
            nrow(pos), nrow(d), 100 * (1 - tot / sum(pos$contribution))))
for (p in c(0.25, 0.5, 0.75)) cat(sprintf("  variants needed for %d%% of the net excess: %d\n", 100 * p, which(cs >= p)[1]))

cat("\nTop 15 variants:\n")
print(d[1:15, .(ID, effect_allele = A1, BETA = round(BETA, 3), freq_family = round(ef_fam, 2), freq_controls = round(ef_ctl, 2),
                share_pct = round(100 * share, 2))])

# 1 Mb windows and chromosomes
d[, win := floor(POS / 1e6)]
lw <- d[, .(n_var = .N, contribution = sum(contribution), share_pct = round(100 * sum(contribution) / tot, 2)), by = .(CHR, win)][order(-contribution)]
lw[, region := sprintf("chr%d:%d-%d Mb", CHR, win, win + 1)]
fwrite(lw, file.path(out, "locus_contributions.tsv"), sep = "\t")
cat("\nTop 12 1-Mb windows:\n"); print(lw[1:12, .(region, n_var, share_pct)])
ch <- d[, .(n_var = .N, share_pct = round(100 * sum(contribution) / tot, 2)), by = CHR][order(CHR)]
fwrite(ch, file.path(out, "chromosome_contributions.tsv"), sep = "\t")
cat("\nBy chromosome (share of the net excess, %):\n"); print(ch)
top <- lw[1, share_pct]
cat(sprintf("\nReading: the single biggest window (%s) carries %.1f%% of the excess; the top 5 windows carry %.1f%%.\n",
            lw[1, region], top, sum(lw[1:5, share_pct])))
cat("A few windows with large shares point to a shared haplotype / one region (check that region);\n",
    "a flat spread over many chromosomes points to a genome-wide cause (polygenic load, or a technical offset).\n", sep = "")
RSCRIPT

echo ""
echo "DONE. ${OUT_DIR}/variant_contributions.tsv, locus_contributions.tsv, chromosome_contributions.tsv"


fi