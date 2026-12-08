#!/usr/bin/env Rscript
# Table 1 - dataset summary by environment.
# Sampling effort and detected richness per environment category, observed and
# rarefied, so the table shows what was sampled and what was found in one place.

OUT <- "table1_dataset_summary.tsv"

meta <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rc   <- read.delim("biosample_read_counts.tsv", stringsAsFactors = FALSE)
names(rc)[1] <- "BioSample"
meta <- merge(meta, rc, by = "BioSample", all.x = TRUE)

find1 <- function(pats, optional = FALSE) {
  for (p in pats) { h <- Sys.glob(p); if (length(h)) return(h[1]) }
  if (optional) return(NA_character_)
  stop("no file matched any of: ", paste(pats, collapse = ", "))
}

PRES <- list(
  GCF  = find1("gcf_biosample_presence_gcf0.5_r0.5_f300.0.tsv.gz"),
  vOTU = find1("votu_biosample_presence_r0.5_f300.0.tsv.gz"),
  MAG  = find1(c("mag_biosample_presence_r0.5_f300.0.tsv.gz",
                 "MAG_biosample_presence_r0.5_f300.0.tsv.gz"))
)
RARE <- list(
  GCF  = find1("gcf_biosample_presence_gcf0.5_r0.5_f300.0_rare.tsv.gz", TRUE),
  vOTU = find1("votu_rare_biosample_presence_r0.5_f300.0.tsv.gz", TRUE)
)

richness <- function(f) {
  if (is.na(f)) return(NULL)
  x <- as.matrix(read.delim(gzfile(f), row.names = 1, check.names = FALSE))
  r <- colSums(x > 0)
  attr(r, "nfeat") <- nrow(x)
  r
}
obs  <- lapply(PRES, richness)
rare <- lapply(RARE, richness)

for (n in names(obs))
  cat(sprintf("observed %-5s features = %5d   BioSamples = %d   zero-detection samples = %d\n",
              n, attr(obs[[n]], "nfeat"), length(obs[[n]]), sum(obs[[n]] == 0)))

# BioSamples in the matrices with no metadata row: the paper states 643
# BioSamples and 1,051 runs, so a mismatch here has to be resolved, not rounded
in_mat <- Reduce(intersect, lapply(obs, names))
orphan <- setdiff(in_mat, meta$BioSample)
if (length(orphan))
  cat("NOTE:", length(orphan), "BioSample(s) in the matrices but absent from the",
      "metadata:", paste(orphan, collapse = ", "), "\n")
cat("metadata rows:", nrow(meta),
    " with Environment:", sum(!is.na(meta$Environment) & meta$Environment != ""),
    " missing read counts:", sum(is.na(meta$reads)), "\n")

med <- function(v, ids) {
  if (is.null(v)) return(NA_real_)
  w <- v[intersect(ids, names(v))]
  if (!length(w)) return(NA_real_)
  round(median(w), 0)
}

envs <- sort(unique(meta$Environment))
rows <- lapply(c(envs, "__TOTAL__"), function(e) {
  sub <- if (e == "__TOTAL__") meta else meta[meta$Environment == e, ]
  ids <- sub$BioSample
  data.frame(
    Environment      = if (e == "__TOTAL__") "Total" else e,
    BioSamples       = nrow(sub),
    Sites            = length(unique(sub$Site[!is.na(sub$Site) & sub$Site != ""])),
    Runs             = sum(sub$N_runs, na.rm = TRUE),
    Total_Gb         = round(sum(sub$Total_Gb, na.rm = TRUE), 1),
    Median_reads_M   = round(median(sub$reads, na.rm = TRUE) / 1e6, 1),
    With_coords      = sum(!is.na(sub$Latitude) & !is.na(sub$Longitude)),
    GCF_median       = med(obs$GCF,  ids),
    vOTU_median      = med(obs$vOTU, ids),
    MAG_median       = med(obs$MAG,  ids),
    GCF_median_rare  = med(rare$GCF,  ids),
    vOTU_median_rare = med(rare$vOTU, ids),
    stringsAsFactors = FALSE)
})
out <- do.call(rbind, rows)
out <- out[order(-out$BioSamples * (out$Environment != "Total")), ]

write.table(out, OUT, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("\nwrote", OUT, "\n\n")
print(out, row.names = FALSE)

# catalogue totals for the caption, counted rather than quoted from memory
cat("\n--- catalogue sizes (for the caption) ---\n")
for (n in names(PRES)) {
  x <- read.delim(gzfile(PRES[[n]]), row.names = 1, check.names = FALSE)
  cat(sprintf("%-5s features = %d   BioSamples = %d\n", n, nrow(x), ncol(x)))
}
if (file.exists("bgc_regions_metadata.tsv")) {
  b <- read.delim("bgc_regions_metadata.tsv", stringsAsFactors = FALSE)
  cat("BGC regions =", nrow(b), "  coassemblies =", length(unique(b$assembly)), "\n")
}
if (file.exists("mag_taxonomy_r232.tsv")) {
  m <- read.delim("mag_taxonomy_r232.tsv", stringsAsFactors = FALSE)
  cat("MAGs with taxonomy =", nrow(m), " (",
      paste(sprintf("%s %d", names(table(m$domain)), table(m$domain)),
            collapse = ", "), ")\n")
}
