library(data.table)
library(ggplot2)

################################################################################
# PCA + ethnicity matching: 10 controls per case
#
# Matching is based ONLY on standardized PC1 + PC2.
# Controls are selected without replacement.
################################################################################

################################################################################
# Paths
################################################################################

BASE_DIR <- "/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic"

# All outputs from this analysis go here
OUTPUT_DIR <- file.path(
    BASE_DIR,
    "2_PCA_ethnicity_match"
)

# Create output directory if it does not already exist
dir.create(
    OUTPUT_DIR,
    recursive = TRUE,
    showWarnings = FALSE
)

# Input files remain in the existing QC directory
PCA_FILE <- file.path(
    BASE_DIR,
    "QC",
    "updated_cohort_pca.eigenvec"
)

PSAM_FILE <- file.path(
    BASE_DIR,
    "QC",
    "updated_cohort.psam"
)

# Output files
MATCH_FILE <- file.path(
    OUTPUT_DIR,
    "case_control_matches.tsv"
)

KEEP_FILE <- file.path(
    OUTPUT_DIR,
    "matched_keep.txt"
)

PCA_COORD_FILE <- file.path(
    OUTPUT_DIR,
    "matched_cohort_PCA_coordinates.tsv"
)

PRE_FILTER_PLOT <- file.path(
    OUTPUT_DIR,
    "PCA_cases_controls_PC1_PC2_PRE_FILTER.png"
)

POST_FILTER_PLOT <- file.path(
    OUTPUT_DIR,
    "PCA_cases_matched_controls_PC1_PC2_POST_FILTER.png"
)

################################################################################
# Save a copy of the exact script being run
#
# This file is intended to document the code used for this analysis.
################################################################################

CODE_FILE <- file.path(
    OUTPUT_DIR,
    "run_PCAPethnicity_match.R"
)

# If this script is being run from a saved .R file, copy that file into the
# output directory. Otherwise, this section can be omitted when running
# interactively.
if (!interactive() && length(commandArgs(trailingOnly = FALSE)) > 0) {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)

    if (length(file_arg) == 1) {
        script_source <- sub("^--file=", "", file_arg)
        if (file.exists(script_source)) {
            file.copy(
                script_source,
                CODE_FILE,
                overwrite = TRUE
            )
        }
    }
}

################################################################################
# Read PCA
################################################################################

pca <- fread(PCA_FILE)

# PLINK2 .eigenvec may use #FID as first column
if ("#FID" %in% names(pca)) {
    setnames(pca, "#FID", "FID")
}

################################################################################
# Read PSAM
################################################################################

psam <- fread(PSAM_FILE)

if ("#FID" %in% names(psam)) {
    setnames(psam, "#FID", "FID")
}

################################################################################
# Check required columns
################################################################################

if (!"PHENO1" %in% names(psam)) {
    stop("PHENO1 not found in updated_cohort.psam")
}

if (!all(c("FID", "IID") %in% names(pca))) {
    stop("FID and IID not both present in PCA file")
}

if (!all(c("FID", "IID") %in% names(psam))) {
    stop("FID and IID not both present in PSAM file")
}

################################################################################
# Merge PCA with phenotype
################################################################################

dat <- merge(
    pca,
    psam[, .(FID, IID, PHENO1)],
    by = c("FID", "IID"),
    all.x = FALSE
)

################################################################################
# Define cases and controls
################################################################################

cases <- dat[PHENO1 == 2]
controls <- dat[PHENO1 == 1]

cat("\n")
cat("COHORT\n")
cat("------\n")
cat("Cases:", nrow(cases), "\n")
cat("Controls:", nrow(controls), "\n")

################################################################################
# PCA columns
#
# MATCHING IS BASED ONLY ON PC1 AND PC2
################################################################################

pc.cols <- c(
    "PC1",
    "PC2"
)

if (!all(pc.cols %in% names(dat))) {
    stop("PC1 and PC2 not both present in PCA file")
}

################################################################################
# Check that enough controls exist
################################################################################

required_controls <- nrow(cases) * 10

cat(
    "Controls required:",
    required_controls,
    "\n"
)

if (nrow(controls) < required_controls) {
    stop(
        paste0(
            "Not enough controls for 10:1 matching without replacement.\n",
            "Cases: ", nrow(cases), "\n",
            "Controls available: ", nrow(controls), "\n",
            "Controls required: ", required_controls
        )
    )
}

################################################################################
# Standardize PC1 and PC2 using CONTROL distribution
################################################################################

cat("\n")
cat("============================================================\n")
cat("STANDARDIZING PC1 AND PC2 USING CONTROL DISTRIBUTION\n")
cat("============================================================\n")

control_means <- sapply(
    controls[, ..pc.cols],
    mean,
    na.rm = TRUE
)

control_sds <- sapply(
    controls[, ..pc.cols],
    sd,
    na.rm = TRUE
)

cat("\nControl PC means:\n")
print(control_means)

cat("\nControl PC SDs:\n")
print(control_sds)

if (any(!is.finite(control_sds) | control_sds <= 0)) {
    stop("PC1 or PC2 has zero/non-finite SD")
}

################################################################################
# Add standardized PC values
################################################################################

cases_std <- copy(cases)
controls_std <- copy(controls)

cases_std[
    ,
    PC1_Z := (PC1 - control_means["PC1"]) /
             control_sds["PC1"]
]

cases_std[
    ,
    PC2_Z := (PC2 - control_means["PC2"]) /
             control_sds["PC2"]
]

controls_std[
    ,
    PC1_Z := (PC1 - control_means["PC1"]) /
             control_sds["PC1"]
]

controls_std[
    ,
    PC2_Z := (PC2 - control_means["PC2"]) /
             control_sds["PC2"]
]

################################################################################
# Check for missing PC values
################################################################################

if (anyNA(cases_std[, ..pc.cols])) {
    stop("Missing PC1/PC2 values found among cases")
}

if (anyNA(controls_std[, ..pc.cols])) {
    stop("Missing PC1/PC2 values found among controls")
}

################################################################################
# Select 10 closest controls per case WITHOUT replacement
#
# Distance is based ONLY on standardized PC1 + PC2.
#
# This is greedy sequential matching:
# each case receives its 10 closest currently available controls,
# then those controls are removed before the next case is processed.
################################################################################

cat("\n")
cat("============================================================\n")
cat("SELECTING 10 CLOSEST CONTROLS USING PC1 + PC2\n")
cat("============================================================\n")

available_controls <- copy(controls_std)

matched_list <- vector(
    "list",
    nrow(cases_std)
)

for (i in seq_len(nrow(cases_std))) {

    case_pc1 <- cases_std$PC1_Z[i]
    case_pc2 <- cases_std$PC2_Z[i]

    # Euclidean distance in standardized PC1/PC2 space
    d <- sqrt(
        (available_controls$PC1_Z - case_pc1)^2 +
        (available_controls$PC2_Z - case_pc2)^2
    )

    # Ten closest currently available controls
    idx <- order(d)[1:10]

    selected <- available_controls[idx]

    matched_list[[i]] <- data.table(
        CASE_FID = cases_std$FID[i],
        CASE_IID = cases_std$IID[i],
        CTRL_FID = selected$FID,
        CTRL_IID = selected$IID,
        MATCH_RANK = 1:10,
        DISTANCE = d[idx]
    )

    # Remove selected controls so they cannot be reused
    available_controls <- available_controls[-idx]

    if (i %% 10 == 0 || i == nrow(cases_std)) {

        cat(
            "Matched",
            i,
            "of",
            nrow(cases_std),
            "cases | Controls remaining:",
            nrow(available_controls),
            "\n"
        )
    }
}

matched <- rbindlist(matched_list)

################################################################################
# Check matching
################################################################################

cat("\n")
cat("MATCHING SUMMARY\n")
cat("----------------\n")

cat(
    "Cases matched:",
    uniqueN(matched$CASE_FID),
    "\n"
)

cat(
    "Total matches:",
    nrow(matched),
    "\n"
)

cat(
    "Unique controls selected:",
    uniqueN(matched$CTRL_FID),
    "\n"
)

################################################################################
# Check every case has exactly 10 controls
################################################################################

case_counts <- matched[
    ,
    .N,
    by = CASE_FID
]

if (any(case_counts$N != 10)) {
    stop(
        "ERROR: One or more cases does not have exactly 10 controls."
    )
}

################################################################################
# Check no control has been reused
################################################################################

control_counts <- matched[
    ,
    .N,
    by = CTRL_FID
]

if (any(control_counts$N > 1)) {

    stop(
        "ERROR: A control has been assigned to more than one case."
    )

}

cat("Every case has exactly 10 controls.\n")
cat("Every selected control is unique.\n")

################################################################################
# Distance summary
################################################################################

cat("\n")
cat("PCA PC1-PC2 distance summary:\n")

print(
    summary(
        matched$DISTANCE
    )
)

################################################################################
# Create selected sample list
################################################################################

case_ids <- unique(
    matched$CASE_FID
)

control_ids <- unique(
    matched$CTRL_FID
)

selected_fid <- unique(
    c(
        case_ids,
        control_ids
    )
)

################################################################################
# Create PLINK FID/IID keep file
################################################################################

keep <- psam[
    FID %in% selected_fid,
    .(FID, IID)
]

################################################################################
# Check final sample numbers
################################################################################

cat("\n")
cat("FINAL COHORT\n")
cat("------------\n")

cat(
    "Cases:",
    length(case_ids),
    "\n"
)

cat(
    "Controls:",
    length(control_ids),
    "\n"
)

cat(
    "Total:",
    nrow(keep),
    "\n"
)

################################################################################
# Write matching files
################################################################################

fwrite(
    matched,
    MATCH_FILE,
    sep = "\t"
)

fwrite(
    keep,
    KEEP_FILE,
    sep = "\t",
    col.names = FALSE
)

################################################################################
# Final phenotype check
################################################################################

cat("\n")
cat("Phenotype counts in final cohort:\n")

print(
    table(
        psam[
            FID %in% selected_fid,
            PHENO1
        ]
    )
)

################################################################################
# PCA plots: pre-filter and post-filter
################################################################################

pca_plot <- copy(dat)

pca_plot[
    ,
    Group := fifelse(
        PHENO1 == 2,
        "Case",
        fifelse(
            PHENO1 == 1,
            "Control",
            NA_character_
        )
    )
]

pca_plot <- pca_plot[
    !is.na(Group)
]

################################################################################
# PRE-FILTER PCA
################################################################################

cat("\n")
cat("Creating pre-filter PCA plot...\n")

pre_filter_plot <- ggplot(
    pca_plot,
    aes(
        x = PC1,
        y = PC2,
        colour = Group
    )
) +
    geom_point(
        alpha = 0.25,
        size = 0.5
    ) +
    theme_classic() +
    labs(
        title = "PCA: Cases vs Controls - Pre-filter",
        x = "PC1",
        y = "PC2",
        colour = "Group"
    )

print(pre_filter_plot)

ggsave(
    PRE_FILTER_PLOT,
    pre_filter_plot,
    width = 8,
    height = 6,
    dpi = 300
)

################################################################################
# Identify selected controls and cases
################################################################################

selected_control_ids <- unique(
    matched$CTRL_FID
)

selected_case_ids <- unique(
    matched$CASE_FID
)

################################################################################
# Create post-filter dataset
################################################################################

post_filter <- pca_plot[
    FID %in% c(
        selected_case_ids,
        selected_control_ids
    )
]

################################################################################
# Check post-filter numbers
################################################################################

cat("\n")
cat("POST-FILTER PCA COHORT\n")
cat("----------------------\n")

cat(
    "Cases:",
    post_filter[Group == "Case", .N],
    "\n"
)

cat(
    "Controls:",
    post_filter[Group == "Control", .N],
    "\n"
)

cat(
    "Total:",
    nrow(post_filter),
    "\n"
)

################################################################################
# POST-FILTER PCA
################################################################################

cat("\n")
cat("Creating post-filter PCA plot...\n")

post_filter_plot <- ggplot(
    post_filter,
    aes(
        x = PC1,
        y = PC2,
        colour = Group
    )
) +
    geom_point(
        alpha = 0.5,
        size = 0.7
    ) +
    theme_classic() +
    labs(
        title = "PCA: Cases vs Matched Controls - Post-filter",
        subtitle = "Matching based on standardized PC1 + PC2",
        x = "PC1",
        y = "PC2",
        colour = "Group"
    )

print(post_filter_plot)

ggsave(
    POST_FILTER_PLOT,
    post_filter_plot,
    width = 8,
    height = 6,
    dpi = 300
)

################################################################################
# Save PCA coordinates for final cohort
################################################################################

required_output_pcs <- paste0("PC", 1:10)

if (!all(required_output_pcs %in% names(post_filter))) {
    stop("PC1-PC10 are not all present in the PCA file")
}

fwrite(
    post_filter[
        ,
        c(
            "FID",
            "IID",
            "Group",
            required_output_pcs
        ),
        with = FALSE
    ],
    PCA_COORD_FILE,
    sep = "\t"
)

################################################################################
# Final output summary
################################################################################

cat("\n")
cat("OUTPUT FILES\n")
cat("------------\n")

cat(MATCH_FILE, "\n")
cat(KEEP_FILE, "\n")
cat(PCA_COORD_FILE, "\n")
cat(PRE_FILTER_PLOT, "\n")
cat(POST_FILTER_PLOT, "\n")
cat(CODE_FILE, "\n")

cat("\n")
cat("Matching based on standardized PC1 + PC2 only.\n")
cat("Controls selected without replacement.\n")
cat("All outputs written to:\n")
cat(OUTPUT_DIR, "\n")
cat("\nDONE\n")
