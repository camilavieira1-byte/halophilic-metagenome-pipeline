#!/usr/bin/env Rscript
# Repertoire-level phylogenetic signal: Mantel correlation between patristic
# distance and Jaccard distance on BGC class presence, for each domain and for
# every bacterial phylum holding at least 30 genomes that carry a cluster.
# Genomes with no BGC at all have undefined Jaccard distance and are excluded;
# the D-statistic analysis in phylo_signal.R keeps them as genuine zeros, which
# is correct there and impossible here.
suppressPackageStartupMessages({
  library(ape); library(phangorn); library(vegan)
})
BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)
set.seed(1)
PERM   <- 999
MINGEN <- 30

C <- as.matrix(read.delim(gzfile("mag_class_counts.tsv.gz"), row.names = 1,
                          check.names = FALSE)) > 0

gt  <- function(f) { x <- read.delim(f); setNames(x$classification, x$user_genome) }
bac <- gt("mag_phylogeny/gtdbtk_r232/gtdbtk.bac120.summary.tsv")
arc <- gt("mag_phylogeny/gtdbtk_r232/gtdbtk.ar53.summary.tsv")
phy <- function(v) sub(".*;p__([^;]*).*", "\\1", v)

load_tree <- function(f) {
  tr <- read.tree(f); tr$node.label <- NULL
  multi2di(midpoint(tr))
}

mantel_on <- function(tr, genomes, label, scope) {
  tips <- intersect(tr$tip.label, genomes)
  if (length(tips) < 10) return(NULL)
  P  <- matrix(FALSE, nrow(C), length(tips), dimnames = list(rownames(C), tips))
  sh <- intersect(colnames(C), tips); P[, sh] <- C[, sh]
  keep <- tips[colSums(P) > 0]
  if (length(keep) < 10) return(NULL)
  sub <- keep.tip(tr, keep)
  pat <- as.dist(cophenetic(sub)[keep, keep])
  jac <- vegdist(t(P[, keep, drop = FALSE]), method = "jaccard", binary = TRUE)
  m   <- mantel(jac, pat, method = "spearman", permutations = PERM)
  data.frame(scope = scope, group = label, total_genomes = length(tips),
             n_no_bgc_dropped = length(tips) - length(keep),
             n_genomes = length(keep),
             mantel_r = round(m$statistic, 4), p = m$signif)
}

tb <- load_tree("mag_phylogeny/trees_all/tree_bac120.treefile")
ta <- load_tree("mag_phylogeny/trees_all/tree_ar53.treefile")

rows <- list(mantel_on(tb, names(bac), "All Bacteria", "whole tree"))
pb   <- phy(bac)
for (p in sort(unique(pb))) {
  rows[[length(rows) + 1]] <- mantel_on(tb, names(bac)[pb == p], p, "bacterial phylum")
}
rows[[length(rows) + 1]] <- mantel_on(ta, names(arc), "All Archaea", "whole tree")
out <- do.call(rbind, rows)

# the threshold applies to genomes actually analysed, not to genomes before the
# no-BGC exclusion, so a phylum that loses most of its genomes is not tested
is_ph  <- out$scope == "bacterial phylum"
tested <- is_ph & out$n_genomes >= MINGEN
out$p_adj_BH <- NA_real_
out$p_adj_BH[tested] <- round(p.adjust(out$p[tested], "BH"), 4)
out$scope[is_ph & !tested] <- paste0("bacterial phylum, under ", MINGEN,
                                     " genomes: not tested")

out <- out[order(!grepl("^All Bacteria$", out$group), -out$n_genomes * tested,
                 -out$mantel_r), ]
write.table(out, "Table_S8_repertoire_mantel.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
cat(sprintf("\nphyla tested: %d | significant after BH: %d\n",
            sum(tested), sum(out$p_adj_BH < 0.05, na.rm = TRUE)))
print(out, row.names = FALSE)
