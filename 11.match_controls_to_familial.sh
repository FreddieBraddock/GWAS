#!/bin/bash
set -euo pipefail

###############################################################################
# 11. SELECT ANCESTRY-MATCHED CONTROLS FOR THE FAMILIAL SAMPLES
#
# Problem: the 2,840 controls were matched to the 284 sporadic cases on PC1/PC2
# (2.PCA_ethnicity_match.r), so they sit around the sporadic cases. Several
# familial samples lie where there are almost no selected controls.
#
# What this does (same logic as script 2, but for the familial samples):
#   1. Projects EVERY sample of QC/updated_cohort (the whole control pool) onto
#      the same PCs the familial samples were projected onto (script 10 recipe),
#      so pool controls and familial samples share one coordinate system.
#   2. Checks that projection reproduces final_cohort_PCA.eigenvec for the
#      already-matched samples (stops if r < 0.99).
#   3. Candidate controls = PHENO1 == 1 in updated_cohort.psam that were NOT
#      already chosen for the sporadic cases (matched_keep.txt).
#   4. For each familial sample, takes its RATIO nearest unused candidates
#      (standardised Euclidean distance on PC1..NPC), no replacement. The
#      familial sample with the poorest nearest-control coverage goes first so
#      the hard ones are not left with leftovers.
#   5. Compares familial match distances with the sporadic match distances
#      measured in the same space, and plots everything.
#
# Settings (environment variables):
#   NPC=4     number of PCs to match on (script 2 used 2; PC3/PC4 differ for
#             the familial samples, so 4 is the default)
#   RATIO=10  controls per familial sample
#
# The NEW controls are not in the imputed dataset. They would need imputing
# before use in anything that relies on imputed dosages.
#
# UNTESTED against your data. Read the checks it prints.
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
QC_DIR="${BASE}/QC"
PCA_DIR="${BASE}/3_PCA_ethnicity_match"
MATCH_DIR="${BASE}/2_PCA_ethnicity_match"
PROJ_DIR="${BASE}/6_familial_PCA_projection"
OUT_DIR="${BASE}/7_familial_control_matching"

POOL="${QC_DIR}/updated_cohort"
ACOUNT="${PCA_DIR}/unrelated_subset_PCA.acount"
ALLELE="${PCA_DIR}/unrelated_subset_PCA.eigenvec.allele"
ORIG_EIGENVEC="${PCA_DIR}/final_cohort_PCA.eigenvec"
MATCHED_KEEP="${MATCH_DIR}/matched_keep.txt"
OLD_MATCHES="${MATCH_DIR}/case_control_matches.tsv"
FAM_SSCORE="${PROJ_DIR}/proj_familial.sscore"

NPC="${NPC:-4}"
RATIO="${RATIO:-10}"
THREADS=36
MEMORY=64000

mkdir -p "${OUT_DIR}"
command -v plink2  >/dev/null 2>&1 || { echo "ERROR: plink2 not found";  exit 1; }
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not found"; exit 1; }

for f in "${POOL}.pgen" "${POOL}.pvar" "${POOL}.psam" "${ACOUNT}" "${ALLELE}" \
         "${ORIG_EIGENVEC}" "${MATCHED_KEEP}" "${OLD_MATCHES}" "${FAM_SSCORE}"; do
  [[ -s "${f}" ]] || { echo "ERROR: missing ${f}"; exit 1; }
done

echo "Settings: NPC=${NPC}  RATIO=${RATIO}  output=${OUT_DIR}"

###############################################################################
# STEP 1: project the whole cohort (controls pool + cases) onto the PCs
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: Project all of QC/updated_cohort onto the existing PCs"
echo "============================================================"

plink2 --pfile "${POOL}" \
  --read-freq "${ACOUNT}" \
  --score "${ALLELE}" 2 6 header-read no-mean-imputation variance-standardize \
  --score-col-nums 7-16 \
  --memory "${MEMORY}" --threads "${THREADS}" \
  --out "${OUT_DIR}/proj_pool"

N_SCORED=$(grep -o -- '--score: [0-9]* variants processed' "${OUT_DIR}/proj_pool.log" | awk '{print $2}')
echo "Variants used in the pool projection: ${N_SCORED} (script 10 used 111117)"
if [[ -z "${N_SCORED}" || "${N_SCORED}" -lt 100000 ]]; then
  echo "ERROR: far fewer variants than in the familial projection."
  echo "       The variant IDs or alleles in QC/updated_cohort probably differ from the ones"
  echo "       in unrelated_subset_PCA.eigenvec.allele. Send me head of both .pvar/.allele files."
  exit 1
fi

###############################################################################
# STEP 2-5: match in R
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Calibrate, match and plot"
echo "============================================================"

Rscript - \
  "${OUT_DIR}/proj_pool.sscore" \
  "${POOL}.psam" \
  "${MATCHED_KEEP}" \
  "${OLD_MATCHES}" \
  "${FAM_SSCORE}" \
  "${ORIG_EIGENVEC}" \
  "${OUT_DIR}" \
  "${NPC}" "${RATIO}" <<'RSCRIPT'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args    <- commandArgs(trailingOnly = TRUE)
out_dir <- args[7]; npc <- as.integer(args[8]); ratio <- as.integer(args[9])
clean <- function(x) { setnames(x, sub("^#", "", names(x))); x }
pcs   <- paste0("PC", 1:npc)

read_proj <- function(f) {
  x <- clean(fread(f)); x[, IID := as.character(IID)]
  if (!"FID" %in% names(x)) x[, FID := IID]
  x[, FID := as.character(FID)]
  cols <- paste0("PC", 1:10, "_AVG")
  if (!all(cols %in% names(x))) stop("Missing PCn_AVG columns in ", f)
  y <- x[, c("FID", "IID", cols), with = FALSE]
  setnames(y, cols, paste0("PC", 1:10))
  y[, key := paste(FID, IID)]
  y
}

pool_all <- read_proj(args[1])
psam <- clean(fread(args[2])); psam[, `:=`(FID = as.character(FID), IID = as.character(IID))]
if (!"PHENO1" %in% names(psam)) stop("No PHENO1 in updated_cohort.psam")
pool_all <- merge(pool_all, psam[, .(FID, IID, PHENO1)], by = c("FID", "IID"))
cat("Cohort projected: ", nrow(pool_all), " samples | PHENO1 table:\n"); print(table(pool_all$PHENO1))

keep <- fread(args[3], header = FALSE); keep[, key := paste(as.character(V1), as.character(V2))]
used <- keep$key
cat("Already selected for the sporadic cases (cases + controls):", length(used), "\n")

## ---- calibration against the existing PCs -----------------------------------
orig <- clean(fread(args[6])); orig[, IID := as.character(IID)]
cal  <- merge(pool_all[key %in% used], orig, by = "IID", suffixes = c(".p", ".o"))
cat("\nCalibration on", nrow(cal), "already-matched samples (projection vs final_cohort_PCA):\n")
worst <- 1
for (k in 1:4) {
  r <- cor(cal[[paste0("PC", k, ".p")]], cal[[paste0("PC", k, ".o")]])
  cat(sprintf("  PC%d: r = %.4f\n", k, r)); worst <- min(worst, r)
}
if (nrow(cal) < 1000 || worst < 0.99) stop("Pool projection does not reproduce the existing PCs. Stop.")

## ---- candidates -------------------------------------------------------------
controls_all <- pool_all[PHENO1 == 1]
cand <- controls_all[!(key %in% used)]
cat("\nControls in cohort:", nrow(controls_all),
    "| already used:", sum(controls_all$key %in% used),
    "| available candidates:", nrow(cand), "\n")

fam <- read_proj(args[5])
cat("Familial samples:", nrow(fam), "\n")
need <- ratio * nrow(fam)
cat("Controls required:", need, "\n")
if (nrow(cand) < need) stop("Not enough unused controls for ", ratio, ":1 without replacement.")
if (anyNA(cand[, ..pcs]) || anyNA(fam[, ..pcs])) stop("Missing PC values")

mu <- sapply(controls_all[, ..pcs], mean); sdv <- sapply(controls_all[, ..pcs], sd)
z  <- function(d) as.matrix(sweep(sweep(as.matrix(d[, ..pcs]), 2, mu, "-"), 2, sdv, "/"))
Zc <- z(cand); Zf <- z(fam)

## ---- greedy matching, hardest familial sample first ------------------------
nn <- sapply(seq_len(nrow(Zf)), function(i) min(sqrt(rowSums((Zc - rep(Zf[i, ], each = nrow(Zc)))^2))))
ord <- order(nn, decreasing = TRUE)
avail <- rep(TRUE, nrow(Zc)); res <- vector("list", nrow(Zf))
for (i in ord) {
  idx_av <- which(avail)
  d <- sqrt(rowSums((Zc[idx_av, , drop = FALSE] - rep(Zf[i, ], each = length(idx_av)))^2))
  o <- order(d)[1:ratio]; sel <- idx_av[o]
  res[[i]] <- data.table(FAM_FID = fam$FID[i], FAM_IID = fam$IID[i],
                         CTRL_FID = cand$FID[sel], CTRL_IID = cand$IID[sel],
                         MATCH_RANK = seq_len(ratio), DISTANCE = d[o])
  avail[sel] <- FALSE
}
mt <- rbindlist(res)
if (uniqueN(mt$CTRL_IID) != nrow(mt)) stop("A control was assigned twice")
fwrite(mt, file.path(out_dir, "familial_control_matches.tsv"), sep = "\t")

new_ctrl <- unique(mt[, .(FID = CTRL_FID, IID = CTRL_IID)])
fwrite(new_ctrl, file.path(out_dir, "new_controls_keep.txt"), sep = "\t", col.names = FALSE)
old_ctrl <- controls_all[key %in% used, .(FID, IID)]
fwrite(rbind(old_ctrl, new_ctrl), file.path(out_dir, "all_controls_keep.txt"), sep = "\t", col.names = FALSE)
cat("\nNew controls selected:", nrow(new_ctrl), "| previous controls:", nrow(old_ctrl),
    "| total:", nrow(old_ctrl) + nrow(new_ctrl), "\n")

## ---- match quality: familial vs the original sporadic matching, same space ---
oldm <- fread(args[4])
Zall <- z(pool_all); rownames(Zall) <- pool_all$key
ok <- paste(oldm$CASE_FID, oldm$CASE_IID) %in% rownames(Zall) & paste(oldm$CTRL_FID, oldm$CTRL_IID) %in% rownames(Zall)
oldm <- oldm[ok]
d_old <- sqrt(rowSums((Zall[paste(oldm$CASE_FID, oldm$CASE_IID), , drop = FALSE] -
                       Zall[paste(oldm$CTRL_FID, oldm$CTRL_IID), , drop = FALSE])^2))
q <- function(x) round(quantile(x, c(.5, .9, 1)), 3)
cat(sprintf("\nMatch distance on PC1-PC%d (standardised units): median / 90th pct / max\n", npc))
cat("  sporadic cases -> existing controls: ", q(d_old), "\n")
cat("  familial       -> NEW controls:      ", q(mt$DISTANCE), "\n")
cat("  familial       -> EXISTING controls (nearest 10, for comparison):\n")
Zo <- Zall[old_ctrl[, paste(FID, IID)], , drop = FALSE]
d_fe <- unlist(lapply(seq_len(nrow(Zf)), function(i)
  sort(sqrt(rowSums((Zo - rep(Zf[i, ], each = nrow(Zo)))^2)))[1:ratio]))
cat("                                       ", q(d_fe), "\n")
if (quantile(mt$DISTANCE, .9) > 2 * quantile(d_old, .9))
  cat("WARNING: familial matches are much looser than the sporadic ones; check the plots.\n")

## ---- plots -----------------------------------------------------------------
pd <- rbind(
  cand[!(key %in% new_ctrl[, paste(FID, IID)]), c("PC1","PC2","PC3","PC4")][, grp := "unused pool control"],
  controls_all[key %in% used, c("PC1","PC2","PC3","PC4")][, grp := "existing control (sporadic)"],
  cand[key %in% new_ctrl[, paste(FID, IID)], c("PC1","PC2","PC3","PC4")][, grp := "NEW control (familial)"],
  fam[, c("PC1","PC2","PC3","PC4")][, grp := "familial"])
lv <- c("unused pool control", "existing control (sporadic)", "NEW control (familial)", "familial")
pd[, grp := factor(grp, lv)]
cols <- c("grey85", "#1f77b4", "#2ca02c", "#d95f02")
mk <- function(x, y, f) {
  ggplot(pd[order(grp)], aes(.data[[x]], .data[[y]], colour = grp, size = grp)) +
    geom_point(alpha = 0.8) +
    scale_colour_manual(values = setNames(cols, lv)) +
    scale_size_manual(values = setNames(c(0.6, 0.9, 1.2, 2.4), lv)) +
    labs(colour = NULL, size = NULL, title = paste(x, "vs", y, ": familial and their matched controls")) +
    theme_classic()
}
ggsave(file.path(out_dir, "matched_PC1_PC2.png"), mk("PC1", "PC2"), width = 9, height = 6.5, dpi = 200)
ggsave(file.path(out_dir, "matched_PC3_PC4.png"), mk("PC3", "PC4"), width = 9, height = 6.5, dpi = 200)

cat("\nOutputs in", out_dir, ":\n  familial_control_matches.tsv, new_controls_keep.txt, all_controls_keep.txt,\n  matched_PC1_PC2.png, matched_PC3_PC4.png\nDONE\n")
RSCRIPT