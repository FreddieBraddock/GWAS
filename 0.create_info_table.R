#Install packages if unvailable
packages <- c("data.table", "stringr", "lubridate")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}



################################################################################
# Load necesary files
b1 <- fread("/media/pontikos_nas2/FreddieBraddock/GWAS/gwas_2025/gwas_sample_list_2024.csv")




################################################################################
# create main table
dt = data.table(
    samplename =  character(),
    category =  character(),
    plate_id =  character(),
    well_id =  character(), 
    cohort_site =  character(),
    dna_id =  character(),
    patient_id =  character(),
    diagnosis =  character(),
    fraposa_ethnicity = character()
)

dt <- b1[, .(samplename, category, plate_id, well_id, cohort_site, dna_id, patient_id, diagnosis, fraposa_ethnicity)]
dt[, batch := "batch0"]

b1_add <- data.table(samplename = b1$sample, category = "FECD", plate_id = b1$plate, well_id = b1$well, cohort_site = b1$site, dna_id = as.integer(NA), patient_id = b1$Patient_ID, diagnosis = as.character(NA), fraposa_ethnicity = as.character(NA))
b1_add[, batch := "batch1"]

dt[, plate_id := as.character(plate_id)]

dt <- rbindlist(list(dt, b1_add), use.names = TRUE)

#Check for duplicated sample name
dups <- dt[, samplename][duplicated(dt[, samplename])]

# Show the duplicates or a message if there are none
if (length(dups) == 0) {
  cat(":) No duplicate samplenames found.\n")
} else {
  cat(":( Duplicate samplenames found:\n")
  print(dups)
}


################################################################################
# add ancestry
ancestry[, samplename := lapply(V1, function(x) unlist(strsplit(x, "_"))[5])]
ancestry[, samplename := str_remove_all(samplename, fixed(".CEL"))]
