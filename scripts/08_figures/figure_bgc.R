suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(patchwork)
  library(igraph);  library(vegan); library(scales)
})

CLASSES <- c("terpene","RiPP","other","NRPS","PKS","saccharide","hybrid")
# terpene / RiPP / NRPS keep the exact hexes used for the same classes in the
# phylogeny figure. PKS, hybrid and saccharide avoid #D95F02, #66A61E and
# #E7298A, which denote ectoine, terpene-precursor and thioamitides there.
CPAL <- c(terpene="#1B9E77", RiPP="#E6AB02", other="#999999", NRPS="#7570B3",
          PKS="#A63603", saccharide="#810F7C", hybrid="#5C4033")
MIBIG_COL <- "#B10026"

simplify_bin <- function(b) {
  b <- as.character(b)
  ifelse(is.na(b), "other", ifelse(grepl("\\.", b), "hybrid",
         ifelse(b %in% CLASSES, b, "other")))
}

# ---------- A + C: family composition and novelty ---------------------------
FS <- read.delim("family_stats_c0.5.tsv")
FS <- FS %>% filter(n_ours > 0) %>%
  mutate(cls = factor(simplify_bin(bin_label), levels = CLASSES))

byc <- FS %>% group_by(cls) %>%
  summarise(families = n(), bgcs = sum(n_ours),
            novel = sum(n_mibig == 0), .groups = "drop") %>%
  mutate(pct_novel = 100*novel/families) %>% arrange(desc(families))
byc$cls <- factor(byc$cls, levels = rev(byc$cls))
overall <- 100*sum(FS$n_mibig == 0)/nrow(FS)
cat(sprintf("families %d | BGCs %d | overall novelty %.1f%%\n",
            nrow(FS), sum(FS$n_ours), overall))

pA <- ggplot(byc, aes(families, cls, fill = cls)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%s fam / %s BGC",
                                comma(families), comma(bgcs))),
            hjust = -0.05, size = 2.6, colour = "#333333") +
  scale_fill_manual(values = CPAL, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(x = NULL, y = NULL, title = "Gene cluster families by class",
       subtitle = sprintf("%s families from %s BGC regions (cutoff 0.5)",
                          comma(nrow(FS)), comma(sum(FS$n_ours)))) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(),
        plot.title = element_text(face = "bold", size = 10))

pC <- ggplot(byc, aes(pct_novel, cls, colour = cls)) +
  geom_vline(xintercept = overall, linetype = 2, colour = "#999999", linewidth = 0.4) +
  geom_segment(aes(x = 90, xend = pct_novel, yend = cls), linewidth = 0.5) +
  geom_point(size = 2.6) +
  geom_text(aes(label = sprintf("%.1f%%", pct_novel)), hjust = -0.35,
            size = 2.6, colour = "#333333") +
  annotate("text", x = overall, y = 0.6, label = sprintf("all: %.1f%%", overall),
           size = 2.5, colour = "#777777", hjust = 1.1) +
  scale_colour_manual(values = CPAL, guide = "none") +
  scale_x_continuous(limits = c(90, 101.5), breaks = seq(90, 100, 2)) +
  labs(x = "Families with no MIBiG 4.0 member (%)", y = NULL,
       title = "Novelty by class") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 10))

# ---------- B: accumulation over assemblies (discovery, not detection) -----
# NOTE: accumulating BioSamples against the fixed GCF catalogue is circular -
# every family is detected somewhere by construction. The unit of discovery is
# the coassembly, so the curve below accumulates the 95 coassemblies.
P <- as.matrix(read.delim(gzfile("assembly_gcf_presence_c0.5.tsv.gz"),
                          row.names = 1, check.names = FALSE))
set.seed(1)
sa <- specaccum(P > 0, method = "random", permutations = 200)
ACC <- data.frame(sites = sa$sites, rich = sa$richness, sd = sa$sd)
tail10 <- max(ACC$rich) - ACC$rich[round(0.9*nrow(ACC))]
cat(sprintf("accumulation: %d assemblies -> %.0f GCFs; last 10%% of assemblies adds %.0f (%.1f%%)\n",
            max(ACC$sites), max(ACC$rich), tail10, 100*tail10/max(ACC$rich)))

pB <- ggplot(ACC, aes(sites, rich)) +
  geom_ribbon(aes(ymin = rich - sd, ymax = rich + sd), fill = "#4575B4", alpha = 0.25) +
  geom_line(colour = "#4575B4", linewidth = 0.8) +
  scale_y_continuous(labels = comma) +
  labs(x = "Coassemblies", y = "GCFs discovered",
       title = "Catalogue accumulation",
       subtitle = sprintf("%d coassemblies, random order, 200 permutations; final 10%% still adds %s families",
                          max(ACC$sites), comma(round(tail10)))) +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 7.5, colour = "#555555"))

# ---------- D: network ------------------------------------------------------
E <- read.delim(gzfile("bigscape_cluster/edges_lt0.5.tsv.gz"))
N <- read.delim("bgc_network_nodes.tsv")
N$cls <- factor(simplify_bin(N$category), levels = CLASSES)

g <- graph_from_data_frame(E[, c("a","b")], directed = FALSE,
                           vertices = N[, c("id","cls","mibig")])
cat(sprintf("graph: %s nodes, %s edges, %s components\n",
            comma(vcount(g)), comma(ecount(g)), comma(count_components(g))))

# ---------- D: how environment-specific are GCFs? ---------------------------
ENVPAL <- c("Lake"="#4E79A7","Subsurface"="#7570B3","Soil"="#9C755F","Marine"="#08519C",
            "Halite"="#E7298A","Estuary"="#76B7B2","Hydrothermal vent"="#E15759",
            "Arid"="#B6992D","Brine"="#F28E2B","Spring"="#59A14F","Desert"="#F1CE63")
ENVLV <- names(ENVPAL)

G  <- as.matrix(read.delim(gzfile("gcf_biosample_presence_gcf0.5_r0.5_f300.0.tsv.gz"),
                           row.names = 1, check.names = FALSE)) > 0
MD <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(MD) <- MD$BioSample
env <- MD[colnames(G), "Environment"]
ok  <- !is.na(env); G <- G[, ok]; env <- env[ok]
NPER <- 200
NSUB <- min(table(env))
cat(sprintf("GCF x biosample: %d x %d | equal effort = %d biosamples per environment\n",
            nrow(G), ncol(G), NSUB))

set.seed(1)
tot <- exc <- matrix(0, NPER, length(ENVLV), dimnames = list(NULL, ENVLV))
occ <- numeric(length(ENVLV))
for (p in seq_len(NPER)) {
  pick <- unlist(lapply(ENVLV, function(e) sample(which(env == e), NSUB)))
  sub  <- G[, pick, drop = FALSE]
  se   <- env[pick]
  pres <- sapply(ENVLV, function(e) rowSums(sub[, se == e, drop = FALSE]) > 0)
  k    <- rowSums(pres)
  tot[p, ] <- colSums(pres)
  exc[p, ] <- colSums(pres & k == 1)
  occ <- occ + tabulate(k[k > 0], nbins = length(ENVLV))
}
occ <- occ / NPER
D <- data.frame(env = factor(ENVLV, levels = rev(ENVLV)),
                total = colMeans(tot), exclusive = colMeans(exc))
D$shared <- D$total - D$exclusive
D$pct <- 100 * D$exclusive / D$total
cat("\nmean GCFs at equal effort:\n"); print(D[order(-D$total), c("env","total","exclusive","pct")], row.names = FALSE)
cat(sprintf("\nGCFs in exactly one environment: %.0f of %.0f (%.1f%%)\n",
            occ[1], sum(occ), 100*occ[1]/sum(occ)))

DL <- rbind(data.frame(env = D$env, n = D$exclusive, part = "exclusive to this environment"),
            data.frame(env = D$env, n = D$shared,    part = "shared with others"))
DL$part <- factor(DL$part, levels = c("exclusive to this environment","shared with others"))

pD <- ggplot(DL, aes(n, env, fill = env, alpha = part)) +
  geom_col(width = 0.72) +
  geom_text(data = D, aes(x = total, y = env, label = sprintf("%.0f%% excl.", pct)),
            inherit.aes = FALSE, hjust = -0.15, size = 2.7, colour = "#333333") +
  scale_fill_manual(values = ENVPAL, guide = "none") +
  scale_alpha_manual(values = c(1, 0.32), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x = sprintf("GCFs detected (mean of %d draws of %d biosamples per environment)", NPER, NSUB),
       y = NULL, title = "Environmental specificity of gene cluster families",
       subtitle = sprintf("%.0f%% of detected families occur in a single environment at equal sampling effort",
                          100*occ[1]/sum(occ))) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", legend.text = element_text(size = 7.5),
        legend.key.size = unit(0.35, "cm"),
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 8, colour = "#555555"))

fig <- ((pA / pB / pC) | pD) +
  plot_layout(widths = c(1, 1.15)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave("figure_bgc_catalogue.pdf", fig, width = 12.5, height = 9.5, device = cairo_pdf, limitsize = FALSE)
ggsave("figure_bgc_catalogue.png", fig, width = 12.5, height = 9.5, dpi = 300, bg = "white")
cat("wrote figure_bgc_catalogue.pdf / .png\n")
print(byc)

# ---- supplementary check: equal SITES rather than equal biosamples ---------
# Two designs. Under the 121 curated site labels Halite has only 2 sites, so
# the original "4 sites per environment" cannot include it, and the old
# NS <- min(nsite) would have silently dropped every environment to 2.
site <- MD[colnames(G), "Site"]
sdf  <- data.frame(col = seq_len(ncol(G)), env = env, site = site)
nsite <- tapply(sdf$site, sdf$env, function(x) length(unique(x)))
cat(sprintf("\nsites per environment: %s\n",
            paste(sprintf("%s %d", names(nsite), nsite), collapse = ", ")))

equal_site <- function(NS, envs, nper = 200, seed = 1) {
  set.seed(seed)
  tot2 <- exc2 <- matrix(0, nper, length(envs), dimnames = list(NULL, envs))
  for (p in 1:nper) {
    pick <- unlist(lapply(envs, function(e) {
      pool <- unique(sdf$site[sdf$env == e])
      ss <- pool[sample.int(length(pool), NS)]
      sapply(ss, function(x) {
        cc <- sdf$col[sdf$env == e & sdf$site == x]
        cc[sample.int(length(cc), 1)]
      })
    }))
    sub <- G[, pick, drop = FALSE]; se <- env[pick]
    pres <- sapply(envs, function(e) rowSums(sub[, se == e, drop = FALSE]) > 0)
    k <- rowSums(pres); tot2[p, ] <- colSums(pres); exc2[p, ] <- colSums(pres & k == 1)
  }
  S <- data.frame(env = envs, n_sites = NS,
                  total = colMeans(tot2), exclusive = colMeans(exc2))
  S$pct <- 100 * S$exclusive / S$total
  S[order(-S$total), ]
}

# design A, reported: 4 sites per environment, environments below 4 left out
envA <- ENVLV[nsite[ENVLV] >= 4]
gone <- setdiff(ENVLV, envA)
cat(sprintf("\n[A] 4 sites per environment, %d of %d environments%s\n",
            length(envA), length(ENVLV),
            if (length(gone)) paste0("; left out: ", paste(gone, collapse = ", ")) else ""))
SA <- equal_site(4, envA)
print(SA, row.names = FALSE, digits = 4)

# design B, sensitivity: every environment kept, at the smallest site count
NSB <- min(nsite[ENVLV])
cat(sprintf("\n[B] %d sites per environment, all %d environments\n", NSB, length(ENVLV)))
SB <- equal_site(NSB, ENVLV)
print(SB, row.names = FALSE, digits = 4)

# the claim in the text is that the RANKING transfers, so test exactly that
cmp <- merge(SA[, c("env", "pct")], SB[, c("env", "pct")], by = "env",
             suffixes = c("_A", "_B"))
cat(sprintf("\nSpearman rho of exclusivity between designs: %.3f over %d shared environments\n",
            cor(cmp$pct_A, cmp$pct_B, method = "spearman"), nrow(cmp)))
print(cmp[order(-cmp$pct_A), ], row.names = FALSE, digits = 3)

out <- rbind(transform(SA, design = "A_4sites"),
             transform(SB, design = paste0("B_", NSB, "sites")))
write.table(out, "equal_site_specificity.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\nwrote equal_site_specificity.tsv\n")
