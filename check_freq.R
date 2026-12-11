library(data.table)
f <- fread("fam_freq.afreq"); s <- fread("ctrl_freq.afreq")
m <- merge(f, s, by="ID", suffixes=c(".f",".s"))
m[, ctrl_aligned := ifelse(ALT.f == ALT.s, ALT_FREQS.s, 1 - ALT_FREQS.s)]
cat("alleles inconsistent:", sum(!((m$REF.f==m$REF.s & m$ALT.f==m$ALT.s) | (m$REF.f==m$ALT.s & m$ALT.f==m$REF.s))), "\n")
cat("correlation:", cor(m$ALT_FREQS.f, m$ctrl_aligned), "\n")
cat("variants differing by >0.3:", m[abs(ALT_FREQS.f - ctrl_aligned) > 0.3, .N], "\n")