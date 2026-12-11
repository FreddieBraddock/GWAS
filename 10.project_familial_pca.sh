#!/bin/bash
set -euo pipefail

###############################################################################
# 10. PROJECT THE FAMILIAL SAMPLES ONTO THE EXISTING ANCESTRY PCs
#
# Why projection and not a re-run of 01b.pca_ld_prune_for_matching.sh:
#   - the controls were matched on PC1/PC2 and the matched cohort was imputed;
#     re-running the PCA with familial samples in it would change the PCs and
#     the matching, which would mean re-imputing new controls
#   - the familial samples are related; related samples distort a PCA computed
#     on them, so (as in 03.qc_matching_imputation_vcf.sh) PCs come from the unrelated
#     reference and everyone else is projected with --score
#
# What this does:
#   1. Aligns the familial REF/ALT order to the sporadic/control data
#      (the IDs already match; the allele ORDER differs at ~15% of variants)
#   2. Checks the alignment by comparing allele frequencies with the controls
#   3. Builds sample_groups.tsv:  #FID IID PHENO1 GROUP
#        PHENO1: 1 = control, 2 = case (familial cases are 2)
#        GROUP : 0 = control, 1 = sporadic case, 2 = familial case
#      (keep PHENO1 as the case/control column for plink2 and PRSice; plink2
#       reads 0 as MISSING, so GROUP must never be used as the phenotype)
#   4. Projects familial AND sporadic/control samples with the identical
#      --score recipe used in 03.qc_matching_imputation_vcf.sh (step 6.6c), on the
#      variants both datasets share
#   5. Checks the projection reproduces your existing PCs for the controls,
#      then plots familial vs sporadic vs controls
#
# Needs from earlier steps:
#   4_familial_integration_regeno/{familial,sporadic}_harmonised.{pgen,pvar,psam}
#   3_PCA_ethnicity_match/unrelated_subset_PCA.{acount,eigenvec.allele}
#   3_PCA_ethnicity_match/final_cohort_PCA.eigenvec
#
# UNTESTED against your data. Read the checks it prints before using the PCs.
###############################################################################

###############################################################################
# PATHS
###############################################################################

BASE="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"
INT_DIR="${BASE}/4_familial_integration_regeno"
PCA_DIR="${BASE}/3_PCA_ethnicity_match"
OUT_DIR="${BASE}/6_familial_PCA_projection"

FAM="${INT_DIR}/familial_harmonised"
SPOR="${INT_DIR}/sporadic_harmonised"

ACOUNT="${PCA_DIR}/unrelated_subset_PCA.acount"
ALLELE="${PCA_DIR}/unrelated_subset_PCA.eigenvec.allele"
ORIG_EIGENVEC="${PCA_DIR}/final_cohort_PCA.eigenvec"

THREADS=36
MEMORY=64000

###############################################################################
# SETUP
###############################################################################

mkdir -p "${OUT_DIR}"

command -v plink2   >/dev/null 2>&1 || { echo "ERROR: plink2 not found";   exit 1; }
command -v Rscript  >/dev/null 2>&1 || { echo "ERROR: Rscript not found";  exit 1; }

for f in "${FAM}.pgen" "${FAM}.pvar" "${FAM}.psam" \
         "${SPOR}.pgen" "${SPOR}.pvar" "${SPOR}.psam" \
         "${ACOUNT}" "${ALLELE}" "${ORIG_EIGENVEC}"; do
  [[ -s "${f}" ]] || { echo "ERROR: missing ${f}"; exit 1; }
done

###############################################################################
# STEP 1: align familial REF/ALT order to the sporadic/control data
###############################################################################

echo ""
echo "============================================================"
echo "STEP 1: Align familial REF/ALT to sporadic/control"
echo "============================================================"

# ID <tab> REF, taken from the sporadic/control pvar
awk 'BEGIN{OFS="\t"} !/^#/ {print $3, $4}' "${SPOR}.pvar" > "${OUT_DIR}/spor_ref_alleles.txt"

plink2 \
  --pfile "${FAM}" \
  --ref-allele "${OUT_DIR}/spor_ref_alleles.txt" 2 1 \
  --make-pgen \
  --threads "${THREADS}" --memory "${MEMORY}" \
  --out "${OUT_DIR}/familial_aligned"

# every variant must now have the same REF and ALT as the sporadic/control data
read -r N_BAD N_TOT < <(
  awk 'NR==FNR { if ($0 !~ /^#/) { r[$3]=$4; a[$3]=$5 } next }
       $0 !~ /^#/ { n++; if (!($3 in r) || r[$3]!=$4 || a[$3]!=$5) bad++ }
       END { print bad+0, n+0 }' \
    "${SPOR}.pvar" "${OUT_DIR}/familial_aligned.pvar"
)
echo "REF/ALT mismatches after alignment: ${N_BAD} of ${N_TOT}"
if [[ "${N_BAD}" -ne 0 ]]; then
  echo "ERROR: alignment did not make REF/ALT identical. Stop and check the plink2 --ref-allele behaviour."
  exit 1
fi

###############################################################################
# STEP 2: validate the alignment with allele frequencies (no re-alignment)
###############################################################################

echo ""
echo "============================================================"
echo "STEP 2: Check the alignment (before/after) and compare with controls"
echo "============================================================"

plink2 --pfile "${FAM}" --freq \
  --threads "${THREADS}" --out "${OUT_DIR}/fam_before_freq"

plink2 --pfile "${OUT_DIR}/familial_aligned" --freq \
  --threads "${THREADS}" --out "${OUT_DIR}/fam_aligned_freq"

plink2 --pfile "${SPOR}" --keep-if PHENO1 == 1 --freq \
  --threads "${THREADS}" --out "${OUT_DIR}/ctrl_freq"

Rscript - \
  "${OUT_DIR}/fam_before_freq.afreq" \
  "${OUT_DIR}/fam_aligned_freq.afreq" \
  "${OUT_DIR}/ctrl_freq.afreq" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
rd <- function(f) { x <- fread(f); setnames(x, sub("^#", "", names(x))); x }
b <- rd(args[1]); a <- rd(args[2]); s <- rd(args[3])
m <- merge(b[, .(ID, REF.b = REF, f.b = ALT_FREQS)],
           a[, .(ID, REF.a = REF, ALT.a = ALT, f.a = ALT_FREQS)], by = "ID")
m <- merge(m, s[, .(ID, REF.s = REF, ALT.s = ALT, f.s = ALT_FREQS)], by = "ID")
m[, rot := REF.b != REF.a]

# the real test: a correct allele rotation flips the ALT frequency exactly
bad_rot   <- m[rot == TRUE  & abs(f.a - (1 - f.b)) > 1e-6, .N]
bad_unrot <- m[rot == FALSE & abs(f.a - f.b) > 1e-6, .N]
n_same    <- m[REF.a == REF.s & ALT.a == ALT.s, .N]

cat("variants compared:                              ", nrow(m), "\n")
cat("rotated by the alignment:                       ", sum(m$rot), "\n")
cat("rotated but NOT an exact flip (should be 0):    ", bad_rot, "\n")
cat("unrotated but changed (should be 0):            ", bad_unrot, "\n")
cat("REF/ALT identical to the controls:              ", n_same, "of", nrow(m), "\n")
if (bad_rot > 0 || bad_unrot > 0 || n_same != nrow(m)) {
  cat("ERROR: the allele alignment is not exact. Stop.\n")
  quit(status = 1)
}

# information only: how similar are familial and control frequencies?
cat("\nALT-frequency correlation with controls (information only):\n")
cat("  all variants:       ", round(cor(m$f.a, m$f.s), 4), "\n")
cat("  unrotated variants: ", round(m[rot == FALSE, cor(f.a, f.s)], 4), "\n")
cat("  rotated variants:   ", round(m[rot == TRUE,  cor(f.a, f.s)], 4), "\n")
if (cor(m$f.a, m$f.s) < 0.9) {
  cat("WARNING: below 0.9. Check the ancestry projection plots before using these samples.\n")
}
RSCRIPT

###############################################################################
# STEP 3: validate the PCA allele-weight file layout (same checks as script 3)
###############################################################################

echo ""
echo "============================================================"
echo "STEP 3: Check PCA allele-weight layout"
echo "============================================================"

awk 'NR==1 {
       for (i=1; i<=NF; i++) { if ($i=="ID") id=i; if ($i=="A1") a1=i; if ($i=="PC1") p1=i; if ($i=="PC10") p10=i }
       if (id!=2 || a1!=6 || p1!=7 || p10!=16) {
         printf("ERROR: unexpected layout: ID=%s A1=%s PC1=%s PC10=%s (expected 2,6,7,16)\n", id, a1, p1, p10)
         exit 1
       }
       print "layout OK: ID col 2, A1 col 6, PC1-PC10 cols 7-16"
       exit 0
     }' "${ALLELE}"

###############################################################################
# STEP 4: project both datasets with the identical recipe
###############################################################################

echo ""
echo "============================================================"
echo "STEP 4: Project familial and sporadic/control samples"
echo "============================================================"

project() {
  local pfx="$1" name="$2"
  plink2 \
    --pfile "${pfx}" \
    --read-freq "${ACOUNT}" \
    --score "${ALLELE}" 2 6 header-read no-mean-imputation variance-standardize \
    --score-col-nums 7-16 \
    --threads "${THREADS}" --memory "${MEMORY}" \
    --out "${OUT_DIR}/proj_${name}"
  [[ -s "${OUT_DIR}/proj_${name}.sscore" ]] || { echo "ERROR: no .sscore for ${name}"; exit 1; }
}

project "${OUT_DIR}/familial_aligned" familial
project "${SPOR}"                     sporadic

echo ""
echo "Variants used in each projection:"
grep -H "variants processed\|score" "${OUT_DIR}/proj_familial.log" "${OUT_DIR}/proj_sporadic.log" | grep -i "processed" || true

###############################################################################
# STEP 5: groups file, calibration check, summary and plots
###############################################################################

echo ""
echo "============================================================"
echo "STEP 5: Groups, checks and plots"
echo "============================================================"

Rscript - \
  "${FAM}.psam" \
  "${SPOR}.psam" \
  "${OUT_DIR}/proj_familial.sscore" \
  "${OUT_DIR}/proj_sporadic.sscore" \
  "${ORIG_EIGENVEC}" \
  "${ALLELE}" \
  "${FAM}.pvar" \
  "${SPOR}.pvar" \
  "${OUT_DIR}" <<'RSCRIPT'

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args    <- commandArgs(trailingOnly = TRUE)
out_dir <- args[9]

clean <- function(x) { setnames(x, sub("^#", "", names(x))); x }

## ---- sample groups ---------------------------------------------------------
read_psam <- function(f) {
  x <- clean(fread(f))
  x[, IID := as.character(IID)]
  if (!"FID" %in% names(x)) x[, FID := IID]
  x[, FID := as.character(FID)]
  x
}
fp <- read_psam(args[1]); sp <- read_psam(args[2])

if (!"PHENO1" %in% names(sp)) stop("No PHENO1 column in the sporadic/control psam")
if (any(fp$IID %in% sp$IID)) stop("Some IIDs occur in both the familial and sporadic/control data")

sp[, GROUP := fifelse(PHENO1 == 2, 1L, fifelse(PHENO1 == 1, 0L, NA_integer_))]
if (anyNA(sp$GROUP)) stop("Sporadic/control PHENO1 contains values other than 1 and 2")
fp[, `:=`(PHENO1 = 2L, GROUP = 2L)]

groups <- rbind(sp[, .(FID, IID, PHENO1 = as.integer(PHENO1), GROUP)],
                fp[, .(FID, IID, PHENO1, GROUP)])
cat("Samples by group (0 = control, 1 = sporadic, 2 = familial):\n")
print(groups[, .N, by = GROUP][order(GROUP)])
g_out <- copy(groups); setnames(g_out, "FID", "#FID")
fwrite(g_out, file.path(out_dir, "sample_groups.tsv"), sep = "\t")

## ---- projected PCs ---------------------------------------------------------
read_proj <- function(f) {
  x <- clean(fread(f)); x[, IID := as.character(IID)]
  cols <- paste0("PC", 1:10, "_AVG")
  if (!all(cols %in% names(x))) stop("Missing PCn_AVG columns in ", f)
  y <- x[, c("IID", cols), with = FALSE]
  setnames(y, cols, paste0("PC", 1:10))
  y
}
pf <- read_proj(args[3]); ps <- read_proj(args[4])

## ---- coverage of the PCA variants -------------------------------------------
al   <- clean(fread(args[6]))
ids  <- function(f) fread(f, skip = "#CHROM", select = "ID")$ID
cat(sprintf("\nPCA loadings variants: %d | present in familial: %d | present in sporadic/control: %d\n",
            nrow(al), sum(al$ID %in% ids(args[7])), sum(al$ID %in% ids(args[8]))))

## ---- does the projection reproduce your existing PCs? -----------------------
orig <- clean(fread(args[5])); orig[, IID := as.character(IID)]
mm <- merge(ps, orig, by = "IID", suffixes = c(".new", ".orig"))
cat("\nCalibration: projection on shared variants vs your existing final_cohort_PCA\n")
for (k in 1:4) {
  r <- cor(mm[[paste0("PC", k, ".new")]], mm[[paste0("PC", k, ".orig")]])
  cat(sprintf("  PC%d: r = %.4f (n = %d)%s\n", k, r, nrow(mm),
              ifelse(abs(r) < 0.95, "   <-- LOW", "")))
}

## ---- combined table, summary, plots ----------------------------------------
pcs <- rbind(ps, pf)
pcs <- merge(pcs, groups[, .(IID, GROUP, PHENO1)], by = "IID")
pcs[, GROUP_LABEL := factor(GROUP, levels = c(0, 1, 2),
                            labels = c("control", "sporadic", "familial"))]
fwrite(pcs, file.path(out_dir, "projected_PCs.tsv"), sep = "\t")

cat("\nMean (SD) of PC1-PC4 by group:\n")
print(pcs[, .(n = .N,
              PC1 = sprintf("%.3f (%.3f)", mean(PC1), sd(PC1)),
              PC2 = sprintf("%.3f (%.3f)", mean(PC2), sd(PC2)),
              PC3 = sprintf("%.3f (%.3f)", mean(PC3), sd(PC3)),
              PC4 = sprintf("%.3f (%.3f)", mean(PC4), sd(PC4))),
          by = GROUP_LABEL][order(GROUP_LABEL)])

ctl <- pcs[GROUP == 0]
z <- sapply(1:4, function(k) {
  v <- pcs[[paste0("PC", k)]]; (v - mean(ctl[[paste0("PC", k)]])) / sd(ctl[[paste0("PC", k)]])
})
colnames(z) <- paste0("z", 1:4)
pcs <- cbind(pcs, z)
fam <- pcs[GROUP == 2]
out_any <- sum(apply(abs(as.matrix(fam[, paste0("z", 1:4), with = FALSE])), 1, max) > 3)
cat(sprintf("\nFamilial samples with any |z| > 3 on PC1-PC4 (vs controls): %d of %d\n",
            out_any, nrow(fam)))
fam_tab <- fam[, c("IID", paste0("z", 1:4)), with = FALSE]
fwrite(fam_tab, file.path(out_dir, "familial_PC_zscores_vs_controls.tsv"), sep = "\t")

pal <- c(control = "grey70", sporadic = "#1b6ca8", familial = "#d95f02")
plot_pair <- function(x, y, file) {
  d <- pcs[order(GROUP)]
  p <- ggplot(d, aes(.data[[x]], .data[[y]], colour = GROUP_LABEL)) +
    geom_point(data = d[GROUP == 0], alpha = 0.4, size = 1.2) +
    geom_point(data = d[GROUP == 1], alpha = 0.8, size = 1.6) +
    geom_point(data = d[GROUP == 2], alpha = 0.95, size = 2.6) +
    scale_colour_manual(values = pal, name = NULL) +
    theme_classic(base_size = 13) +
    labs(title = paste(x, "vs", y, ": familial projected onto the existing PCs"))
  ggsave(file, p, width = 8, height = 6, dpi = 300)
}
plot_pair("PC1", "PC2", file.path(out_dir, "PCA_projection_PC1_PC2.png"))
plot_pair("PC3", "PC4", file.path(out_dir, "PCA_projection_PC3_PC4.png"))
cat("\nWrote plots and tables to", out_dir, "\n")
RSCRIPT

echo ""
echo "DONE. Outputs in ${OUT_DIR}:"
echo "  sample_groups.tsv                     (#FID IID PHENO1 GROUP)"
echo "  projected_PCs.tsv                     (PC1-PC10 for all 3,182 samples)"
echo "  familial_PC_zscores_vs_controls.tsv"
echo "  PCA_projection_PC1_PC2.png, PCA_projection_PC3_PC4.png"