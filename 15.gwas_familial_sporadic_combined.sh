#!/bin/bash
set -euo pipefail

###############################################################################
# 15. SPORADIC GWAS on the combined (TOPMed, hg38) imputation
#
# Samples: analysis_sets/sporadic_gwas_set = 284 sporadic cases + 2,840 controls
#          (the familial samples and their 569 matched controls are NOT in this GWAS)
# Steps:   LD prune (genome-wide, imputed) -> PCA (10 PCs) -> sex-covariate check
#          -> plink2 --glm (PC1-PC10 [+ sex]) -> lambda GC, top hits, Manhattan, QQ
#
# Same method as 6.* (the chr1-22 GWAS script). Differences:
#   - data are hg38 (TOPMed)
#   - GENETIC_SEX is only used if it is known for >= 95% of BOTH cases and
#     controls. Otherwise it would be a proxy for case status (unknown-sex
#     samples are all cases) and is left out.
#   - everything is written to rdss_KC
#
# UNTESTED against your data. Read the checks it prints.
###############################################################################

IMPUTE_DIR="${IMPUTE_DIR:-/home/fbraddock/rdss_KC/KC_GWAS/imputed_output}"
SET="${IMPUTE_DIR}/analysis_sets/sporadic_gwas_set"
PHENO="${IMPUTE_DIR}/all_samples_pheno.txt"
SEX_FILE="${IMPUTE_DIR}/all_samples_sex.txt"

OUT_DIR="${IMPUTE_DIR}/gwas_sporadic"
PRUNE_OUT="${OUT_DIR}/prune"
PCA_OUT="${OUT_DIR}/pca"
OUT="${OUT_DIR}/GWAS_sporadic"
RESULT="${OUT}.PHENO.glm.logistic.hybrid"

PCA_MAF=0.05; PRUNE_WINDOW=200; PRUNE_STEP=50; PRUNE_R2=0.2
NUM_PCS=10; THREADS=36

mkdir -p "${OUT_DIR}"
command -v plink2 >/dev/null 2>&1 || { echo "ERROR: plink2 not found"; exit 1; }
for f in "${SET}.pgen" "${SET}.pvar" "${SET}.psam" "${PHENO}" "${SEX_FILE}"; do
  [[ -s "${f}" ]] || { echo "ERROR: missing ${f}"; exit 1; }
done

###############################################################################
# STEP 1: LD pruning + PCA
###############################################################################

echo ""; echo "============================================================"
echo "STEP 1: LD pruning and PCA (${NUM_PCS} PCs)"
echo "============================================================"

if [[ ! -s "${PRUNE_OUT}.prune.in" ]]; then
  plink2 --pfile "${SET}" --maf "${PCA_MAF}" \
    --indep-pairwise "${PRUNE_WINDOW}" "${PRUNE_STEP}" "${PRUNE_R2}" \
    --threads "${THREADS}" --out "${PRUNE_OUT}"
fi
echo "Pruned variants: $(wc -l < "${PRUNE_OUT}.prune.in")"

if [[ ! -s "${PCA_OUT}.eigenvec" ]]; then
  plink2 --pfile "${SET}" --extract "${PRUNE_OUT}.prune.in" \
    --pca "${NUM_PCS}" --threads "${THREADS}" --out "${PCA_OUT}"
fi
# strip the leading '#' so --covar reads the header as column names
sed -i '1s/^#//' "${PCA_OUT}.eigenvec"
echo "PCs written: ${PCA_OUT}.eigenvec"

###############################################################################
# STEP 2: is genetic sex usable as a covariate?
###############################################################################

echo ""; echo "============================================================"
echo "STEP 2: Sex covariate check (cases vs controls)"
echo "============================================================"

# sex known = 1 or 2; PHENO from the phenotype file, joined on IID
read -r CASE_N CASE_KNOWN CTRL_N CTRL_KNOWN < <(
  awk 'NR == FNR { if (FNR > 1) sex[$2] = $3; next }
       FNR == 1 { next }
       {
         known = (sex[$2] == 1 || sex[$2] == 2)
         if ($3 == 2) { cn++; if (known) ck++ } else { tn++; if (known) tk++ }
       }
       END { print cn + 0, ck + 0, tn + 0, tk + 0 }' \
    "${SEX_FILE}" \
    <(awk 'NR == FNR { k[$1] = 1; next } FNR == 1 || ($2 in k)' \
        <(awk 'NR == 1 { c = ($1 == "#FID") ? 2 : 1; next } { print $c }' "${SET}.psam") "${PHENO}")
)
echo "Cases:    ${CASE_N} (sex known: ${CASE_KNOWN})"
echo "Controls: ${CTRL_N} (sex known: ${CTRL_KNOWN})"

USE_SEX=0
if [[ "${CASE_N}" -gt 0 && "${CTRL_N}" -gt 0 ]] && \
   awk -v a="${CASE_KNOWN}" -v b="${CASE_N}" -v c="${CTRL_KNOWN}" -v d="${CTRL_N}" \
     'BEGIN { exit !(a / b >= 0.95 && c / d >= 0.95) }'; then
  USE_SEX=1
fi
if [[ "${USE_SEX}" -eq 1 ]]; then
  echo "Sex is known for >= 95% of both groups: GENETIC_SEX WILL be used as a covariate."
else
  echo "Sex is NOT known for most cases and/or controls: GENETIC_SEX is NOT used (it would"
  echo "act as a proxy for case status). The model uses PC1-PC${NUM_PCS} only."
fi

###############################################################################
# STEP 3: GWAS
###############################################################################

echo ""; echo "============================================================"
echo "STEP 3: GWAS (plink2 --glm, firth-fallback)"
echo "============================================================"

COVAR_ARGS=(--covar "${PCA_OUT}.eigenvec" --covar-name "PC1-PC${NUM_PCS}")
if [[ "${USE_SEX}" -eq 1 ]]; then
  COVAR_ARGS=(--covar "${PCA_OUT}.eigenvec" --covar-name "PC1-PC${NUM_PCS}" \
              --covar "${SEX_FILE}" --covar-name GENETIC_SEX)
fi

plink2 --pfile "${SET}" \
  --pheno "${PHENO}" --pheno-name PHENO \
  "${COVAR_ARGS[@]}" \
  --covar-variance-standardize \
  --glm hide-covar firth-fallback \
  --threads "${THREADS}" --out "${OUT}"

[[ -f "${RESULT}" ]] || { echo "ERROR: GWAS output not created"; tail -30 "${OUT}.log"; exit 1; }
echo "GWAS result: ${RESULT}"

###############################################################################
# STEP 4: lambda GC, top hits, Manhattan, QQ
###############################################################################

echo ""; echo "============================================================"
echo "STEP 4: Summary and plots"
echo "============================================================"

Rscript - "${RESULT}" "${OUT_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE); res <- args[1]; out_dir <- args[2]

g <- fread(res, na.strings = c(".", "NA", ""))
if ("#CHROM" %in% names(g)) setnames(g, "#CHROM", "CHROM")
g[, `:=`(P = as.numeric(P), POS = as.numeric(POS))]
g <- g[TEST == "ADD" & is.finite(P) & P > 0 & P <= 1 & !is.na(POS)]

lambda <- median(qchisq(1 - g$P, df = 1)) / qchisq(0.5, df = 1)
cat(sprintf("\nVariants: %d | lambda GC: %.3f\n", nrow(g), lambda))
cat(sprintf("P < 5e-8: %d | P < 1e-6: %d | P < 1e-4: %d\n", sum(g$P < 5e-8), sum(g$P < 1e-6), sum(g$P < 1e-4)))
cols <- intersect(c("CHROM", "POS", "ID", "REF", "ALT", "A1_FREQ", "OBS_CT", "OR", "Z_STAT", "P"), names(g))
cat("\nTop 20 associations:\n"); print(g[order(P)][1:min(20, .N), ..cols])
fwrite(g[order(P)][1:min(1000, .N), ..cols], file.path(out_dir, "top1000_hits.tsv"), sep = "\t")

# Manhattan
g[, CHROM := as.integer(sub("^chr", "", CHROM))]; g <- g[!is.na(CHROM)]
setorder(g, CHROM, POS)
cl <- g[, .(len = max(POS)), by = CHROM][, off := cumsum(shift(len, fill = 0))]
g <- merge(g, cl[, .(CHROM, off)], by = "CHROM", sort = FALSE)
g[, `:=`(BPcum = POS + off, logP = -log10(P))]
ax <- g[, .(center = (min(BPcum) + max(BPcum)) / 2), by = CHROM]
p <- ggplot(g, aes(BPcum, logP, colour = factor(CHROM %% 2))) + geom_point(size = 0.5, alpha = 0.7) +
  scale_colour_manual(values = c("grey30", "steelblue"), guide = "none") +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed") +
  scale_x_continuous(breaks = ax$center, labels = ax$CHROM) +
  labs(x = "Chromosome (hg38)", y = expression(-log[10](P)), title = "Sporadic KC GWAS (284 cases vs 2,840 controls)") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out_dir, "Manhattan.png"), p, width = 12, height = 6, dpi = 200)

# QQ
n <- nrow(g)
qq <- data.table(obs = sort(-log10(g$P)), exp = sort(-log10(ppoints(n))))
q <- ggplot(qq, aes(exp, obs)) + geom_point(size = 0.5, alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, label = sprintf("lambda[GC] == %.3f", lambda), parse = TRUE) +
  labs(x = expression(Expected ~ -log[10](P)), y = expression(Observed ~ -log[10](P)), title = "QQ plot") + theme_classic()
ggsave(file.path(out_dir, "QQ.png"), q, width = 6, height = 6, dpi = 200)
cat("\nPlots written to", out_dir, "\n")
RSCRIPT

echo ""
echo "DONE. Results in ${OUT_DIR}"