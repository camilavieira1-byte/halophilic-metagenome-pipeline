#!/usr/bin/env Rscript
# ============================================================================
# figure5.R  --  Figure 5: what structures these communities
#
# No ordination panels. PCoA puts 57/56/75% of BioSamples into a central
# cluster spanning ten of eleven habitats, and NMDS either places one sample
# two orders of magnitude from the rest (GCF, vOTU) or fails to converge at
# stress 0.241 (MAG). Habitat structure is shown directly instead.
#
#   a  variance partition, three layers at two levels of replication
#   b  within- against between-habitat Bray-Curtis distance
#   c  agreement between layers: GCF against vOTU pairwise distance
#
# Needs bray_GCF.rds / bray_vOTU.rds / bray_MAG.rds from nmds_three.R.
# Writes: Figure5.png, figure5_panelb.tsv, figure5_mantel.tsv
# ============================================================================

suppressPackageStartupMessages(library(vegan))
need <- c("ggplot2", "dplyr", "tidyr", "patchwork")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { cat("MISSING:", paste(miss, collapse=", "), "\n"); quit(status=1) }
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)
T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
      as.numeric(difftime(Sys.time(), T0, units = "secs")), paste0(...)))
  flush.console()
}

SETS <- c("GCF", "vOTU", "MAG")
RDS  <- sprintf("bray_%s.rds", SETS); names(RDS) <- SETS
if (!all(file.exists(RDS))) {
  cat("missing:", paste(RDS[!file.exists(RDS)], collapse = ", "),
      "\nrun nmds_three.R first\n"); quit(status = 1)
}
D <- lapply(RDS, readRDS)
step("loaded three Bray matrices, n = ", attr(D[[1]], "Size"))

META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
ids <- labels(D[["GCF"]])
stopifnot(identical(ids, labels(D[["vOTU"]])), identical(ids, labels(D[["MAG"]])))
hab <- META[ids, "Environment"]
step(length(ids), " samples, ", length(unique(hab)), " habitats")

BASE_PT <- 9; ANN_PT <- 8; TICK_PT <- 7
GREY <- "grey35"
theme_fig <- function() {
  theme_classic(base_size = BASE_PT) +
    theme(axis.title = element_text(size = BASE_PT),
          axis.text  = element_text(size = TICK_PT, colour = "black"),
          legend.text = element_text(size = ANN_PT),
          legend.title = element_text(size = ANN_PT),
          legend.key.size = unit(3, "mm"),
          plot.title = element_text(size = BASE_PT, hjust = 0, face = "plain"),
          plot.tag   = element_text(size = BASE_PT + 1, face = "bold"),
          axis.ticks = element_line(colour = "black", linewidth = 0.3),
          axis.line  = element_line(colour = "black", linewidth = 0.3),
          plot.margin = margin(2, 6, 2, 2))
}

# ---- panel a: variance partition -------------------------------------------
# Site level is read from varpart_sites_both.tsv so it tracks any refit.
# BioSample level exists only in the varpart_all.R job log (that script writes
# no file); values below are from logs/varpart_57122802.out, Bray partition.
VP <- read.delim("varpart_sites_both.tsv")
vs <- subset(VP, grouping == "label" & response == "bray")
gf <- function(ds, key) 100 * vs$adj_r2[vs$dataset == ds & startsWith(as.character(vs$fraction), key)][1]
gn <- function(ds) vs$n_pcnm[vs$dataset == ds][1]

A <- bind_rows(
  data.frame(level = "638 BioSamples", set = SETS,
             habitat = c(12.472, 10.004, 11.655),
             shared  = c(13.457, 11.036, 12.261),
             space   = c(21.363, 19.973, 20.935),
             depth   = c(0.736, 1.037, 0.540),
             resid   = c(49.150, 55.399, 52.296),
             pcnm    = c(37, 41, 38)),
  data.frame(level = "121 sites", set = SETS,
             habitat = sapply(SETS, gf, "[a]"),
             shared  = sapply(SETS, gf, "[d]"),
             space   = sapply(SETS, gf, "[b]"),
             depth   = sapply(SETS, gf, "[c]"),
             resid   = sapply(SETS, gf, "[h]"),
             pcnm    = sapply(SETS, gn)))
print(A, row.names = FALSE, digits = 4)

A$pos <- c(1, 2, 3, 4.8, 5.8, 6.8)   # geom_text layers below read A, not AL
AL <- A |>
  tidyr::pivot_longer(c(habitat, shared, space, depth),
                      names_to = "frac", values_to = "pct")
AL$frac <- factor(AL$frac, levels = c("habitat", "shared", "space", "depth"),
                  labels = c("Habitat", "Shared", "Space", "Depth"))
FC <- c(Habitat = "#1f78b4", Shared = "#c6c6c6", Space = "#ff7f00", Depth = GREY)

pa <- ggplot(AL, aes(pos, pct, fill = frac)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.3,
           position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = FC, name = NULL) +
  geom_text(data = A, aes(pos, habitat + shared + space + depth + 0.8,
                          label = sprintf("%.0f", resid)),
            inherit.aes = FALSE, size = TICK_PT / .pt, colour = GREY, vjust = 0) +
  geom_text(data = A, aes(pos, -1.4, label = set),
            inherit.aes = FALSE, size = TICK_PT / .pt, vjust = 1) +
  geom_text(data = A, aes(pos, -4.6, label = pcnm),
            inherit.aes = FALSE, size = TICK_PT / .pt, vjust = 1,
            colour = "#ff7f00") +
  annotate("text", x = c(2, 5.8), y = -8.6, size = ANN_PT / .pt, vjust = 1,
           label = c("638 BioSamples", "121 sites")) +
  scale_y_continuous("Variation explained (adj. R², %)", limits = c(-11.5, 52)) +
  scale_x_continuous(NULL, limits = c(0.1, 7.4), breaks = NULL) +
  labs(title = "Habitat and space fractions,\ntwo levels of replication") +
  theme_fig() +
  theme(axis.line.x = element_blank(), legend.position = "top",
        legend.margin = margin(0, 0, 0, 0))

# ---- panel b: within vs between habitat ------------------------------------
same <- outer(hab, hab, "==")[lower.tri(matrix(0, length(hab), length(hab)))]
qs <- function(v) {
  q <- quantile(v, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)
  data.frame(lo = q[1], q1 = q[2], md = q[3], q3 = q[4], hi = q[5])
}
B <- bind_rows(lapply(SETS, function(nm) {
  v <- as.vector(D[[nm]])
  bind_rows(cbind(set = nm, comp = "Same habitat",      qs(v[same])),
            cbind(set = nm, comp = "Different habitat", qs(v[!same])))
}))
B$set  <- factor(B$set, levels = SETS)
B$comp <- factor(B$comp, levels = c("Same habitat", "Different habitat"))
write.table(B, "figure5_panelb.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(B, row.names = FALSE, digits = 3)

R2 <- data.frame(set = factor(SETS, levels = SETS),
                 r2 = c(0.270, 0.222, 0.250))   # Table 2, habitat marginal R2

pb <- ggplot(B, aes(set, fill = comp)) +
  geom_boxplot(aes(ymin = lo, lower = q1, middle = md, upper = q3, ymax = hi),
               stat = "identity", width = 0.65, linewidth = 0.3,
               position = position_dodge(0.72), outlier.shape = NA) +
  scale_fill_manual(values = c("Same habitat" = "#1f78b4",
                               "Different habitat" = "grey80"), name = NULL) +
  scale_y_continuous("Bray-Curtis distance", limits = c(0.25, 1.01)) +
  scale_x_discrete(NULL, labels = sprintf("%s\nhabitat R² %.2f",
                                          SETS, R2$r2)) +
  labs(title = "Within- and between-habitat distance") +
  theme_fig() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- panel c: agreement between layers -------------------------------------
# Spearman of the two distance vectors is the Mantel statistic itself;
# the permutation only supplies the p value, which Table 2 reports as 0.001.
cmb <- list(c("GCF", "vOTU"), c("GCF", "MAG"), c("vOTU", "MAG"))
MT <- bind_rows(lapply(cmb, function(p) data.frame(
  pair = paste(p, collapse = "–"),
  rho  = cor(as.vector(D[[p[1]]]), as.vector(D[[p[2]]]), method = "spearman"))))
write.table(MT, "figure5_mantel.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(MT, row.names = FALSE, digits = 4)
cat("expect 0.706 / 0.737 / 0.659\n")

xy <- data.frame(x = as.vector(D[["GCF"]]), y = as.vector(D[["vOTU"]]))
NB <- 80
xr <- range(xy$x); yr <- range(xy$y)
H <- xy |>
  mutate(xb = pmin(NB, 1 + floor((x - xr[1]) / diff(xr) * NB)),
         yb = pmin(NB, 1 + floor((y - yr[1]) / diff(yr) * NB))) |>
  count(xb, yb) |>
  mutate(xc = xr[1] + (xb - 0.5) * diff(xr) / NB,
         yc = yr[1] + (yb - 0.5) * diff(yr) / NB)
stopifnot(sum(H$n) == nrow(xy))

lab <- paste(sprintf("%s  %.3f", MT$pair, MT$rho), collapse = "\n")
pc <- ggplot(H, aes(xc, yc)) +
  geom_tile(aes(fill = n), width = diff(xr)/NB, height = diff(yr)/NB) +
  scale_fill_gradient(low = "grey90", high = "grey30", trans = "log10",
                      guide = "none") +
  annotate("text", x = xr[1], y = yr[2], hjust = 0, vjust = 1,
           size = ANN_PT / .pt, colour = GREY, lineheight = 1.05,
           label = paste0("Spearman rho\n", lab)) +
  scale_x_continuous("Gene cluster family distance") +
  scale_y_continuous("Viral population distance") +
  labs(title = "Pairwise distance, gene clusters against viruses") +
  theme_fig()

fig <- (pa | (pb / pc)) +
  plot_layout(widths = c(1.05, 1)) +
  plot_annotation(tag_levels = list(c("a", "b", "c")))

ggsave("Figure5.png", fig, width = 7.2, height = 5.4, dpi = 400, bg = "white")
step("wrote Figure5.png")
