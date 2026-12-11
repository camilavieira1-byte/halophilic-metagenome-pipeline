#!/usr/bin/env Rscript
# ============================================================================
# figure3.R -- Figure 3: what structures these communities
#
# Merges the three distance-decay panels (was Figure 1b-d) with the three
# structure panels (was Figure 5), because decay and variance partitioning
# are one argument: how much of community composition geography accounts for,
# and what happens to that answer when each place is counted once.
#
#   a-c  distance-decay, gene cluster families / viral populations / genomes
#   d    variance partition, three layers at two levels of replication
#   e    within- against between-habitat Bray-Curtis distance
#   f    agreement between layers: gene cluster against viral distance
#
# No ordination panel. PCoA puts 57/56/75% of BioSamples into one central
# cluster spanning ten of eleven habitats, and NMDS either places one sample
# two orders of magnitude from the rest (GCF, vOTU) or fails at stress 0.241.
#
# Reads  figure1_pairs.tsv.gz + figure1_fits.tsv (recomputed if absent),
#        bray_{GCF,vOTU,MAG}.rds, varpart_sites_both.tsv, the metadata table
# Writes Figure3.png, figure3_panele.tsv, figure3_mantel.tsv
# ============================================================================

need <- c("ggplot2", "dplyr", "patchwork")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { cat("MISSING:", paste(miss, collapse=", "), "\n"); quit(status=1) }
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

# SALINE_BASE as in the other scripts; the default is the cluster path this ran on
BASE <- Sys.getenv("SALINE_BASE", "/ibex/project/c2233/phages_camila"); setwd(BASE)
T0 <- Sys.time()
step <- function(...) { cat(sprintf("[%6.1fs] %s\n",
  as.numeric(difftime(Sys.time(), T0, units="secs")), paste0(...))); flush.console() }

SETS <- c("GCF", "vOTU", "MAG")
META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample

# ---- decay pairs: computed here and cached. The two cache files are named
#      for the layout in which these panels were Figure 1b-d; figure1.R has
#      not written them since the panels moved here. -------------------------
if (file.exists("figure1_pairs.tsv.gz") && file.exists("figure1_fits.tsv")) {
  P   <- read.delim(gzfile("figure1_pairs.tsv.gz"))
  FIT <- read.delim("figure1_fits.tsv")
  step("read ", nrow(P), " pairs from cache")
} else {
  step("no pair cache; recomputing")
  suppressPackageStartupMessages(library(vegan))
  RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample
  FILES <- list(GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
                vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
                MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")
  MATS <- list(); KEEP <- NULL
  for (nm in SETS) {
    X <- as.matrix(read.delim(gzfile(FILES[[nm]]), row.names = 1, check.names = FALSE))
    MATS[[nm]] <- X
    s <- colnames(X)[colSums(X) > 0]
    s <- s[s %in% rownames(META) & s %in% rownames(RC)]
    s <- s[!is.na(META[s,"Latitude"]) & !is.na(META[s,"Longitude"]) & RC[s,"reads"] > 0]
    KEEP <- if (is.null(KEEP)) s else intersect(KEEP, s)
  }
  m <- META[KEEP, ]
  SITE <- ifelse(is.na(m$Site) | m$Site == "",
                 paste0("__nosite_", seq_len(nrow(m))), m$Site)
  hav <- function(la1, lo1, la2, lo2, r = 6378.137) {
    p <- pi/180
    a <- sin((la2-la1)*p/2)^2 + cos(la1*p)*cos(la2*p)*sin((lo2-lo1)*p/2)^2
    2*r*asin(pmin(1, sqrt(a)))
  }
  geo_km <- function(lat, lon) {
    n <- length(lat); G <- matrix(0, n, n)
    for (i in seq_len(n)) G[i, ] <- hav(lat[i], lon[i], lat, lon)
    as.dist(G)
  }
  pairs_for <- function(nm) {
    Y <- decostand(t(MATS[[nm]][, KEEP, drop = FALSE]), "hellinger")
    d_bs <- geo_km(m$Latitude, m$Longitude); s_bs <- 1 - vegdist(Y, "bray")
    ok <- as.vector(d_bs) > 0
    bs <- data.frame(dataset = nm, level = "BioSample",
                     km = as.vector(d_bs)[ok], sim = as.vector(s_bs)[ok])
    Ys <- rowsum(Y, SITE) / as.vector(table(SITE)[rownames(rowsum(Y, SITE))])
    sm <- data.frame(Site = SITE, lat = m$Latitude, lon = m$Longitude) |>
          group_by(Site) |> summarise(lat = mean(lat), lon = mean(lon), .groups="drop")
    sm <- sm[match(rownames(Ys), sm$Site), ]
    d_s <- geo_km(sm$lat, sm$lon); s_s <- 1 - vegdist(Ys, "bray")
    oks <- as.vector(d_s) > 0
    bind_rows(bs, data.frame(dataset = nm, level = "Site",
                             km = as.vector(d_s)[oks], sim = as.vector(s_s)[oks]))
  }
  P <- bind_rows(lapply(SETS, function(nm) { step("pairs: ", nm); pairs_for(nm) }))
  P$nofeat <- P$sim <= 0
  P$x <- log(P$km)                      # natural log on BOTH axes
  P$y <- ifelse(P$nofeat, NA_real_, log(P$sim))
  write.table(P, gzfile("figure1_pairs.tsv.gz"), sep="\t", quote=FALSE, row.names=FALSE)
  FIT <- P |> group_by(dataset, level) |>
    summarise(n_all = n(), pct_floor = 100*mean(nofeat), n_fit = sum(!nofeat),
              slope = coef(lm(y[!nofeat] ~ x[!nofeat]))[2],
              r2 = summary(lm(y[!nofeat] ~ x[!nofeat]))$r.squared, .groups="drop")
  write.table(FIT, "figure1_fits.tsv", sep="\t", quote=FALSE, row.names=FALSE)
}
P$dataset   <- factor(P$dataset, levels = SETS)
FIT$dataset <- factor(FIT$dataset, levels = SETS)
print(as.data.frame(FIT), digits = 4)
cat("expect BioSample slopes -0.2941 / -0.4539 / -0.3173",
    "\n       Site      slopes -0.3947 / -0.4962 / -0.3989",
    "\n       pct_floor BioSample 2.04 / 14.77 / 2.69\n\n")

# ---- Bray matrices for panels e and f --------------------------------------
RDS <- sprintf("bray_%s.rds", SETS); names(RDS) <- SETS
if (!all(file.exists(RDS))) {
  cat("missing:", paste(RDS[!file.exists(RDS)], collapse=", "),
      "\nrun nmds_three.R first\n"); quit(status=1)
}
D <- lapply(RDS, readRDS)
ids <- labels(D[["GCF"]])
stopifnot(identical(ids, labels(D[["vOTU"]])), identical(ids, labels(D[["MAG"]])))
hab <- META[ids, "Environment"]
step(length(ids), " samples in the Bray matrices, ", length(unique(hab)), " habitats")

BASE_PT <- 9; ANN_PT <- 8; TICK_PT <- 7
GREY <- "grey35"; RED <- "#e31a1c"; BLUE <- "#1f78b4"

theme_fig <- function() {
  theme_classic(base_size = BASE_PT) +
    theme(axis.title = element_text(size = BASE_PT),
          axis.text  = element_text(size = TICK_PT, colour = "black"),
          plot.title = element_text(size = BASE_PT, hjust = 0, face = "plain"),
          plot.subtitle = element_text(size = TICK_PT, colour = GREY,
                                       lineheight = 1.05, hjust = 0),
          plot.tag   = element_text(size = BASE_PT + 1, face = "bold"),
          axis.ticks = element_line(colour = "black", linewidth = 0.3),
          axis.line  = element_line(colour = "black", linewidth = 0.3),
          plot.margin = margin(2, 6, 2, 2))
}

# ---- panels a-c: distance-decay --------------------------------------------
LAB <- c(GCF = "Gene cluster families", vOTU = "Viral populations",
         MAG = "Genomes (MAGs)")
XB <- log(c(0.1, 1, 10, 100, 1000, 10000))
XL <- c("0.1", "1", "10", "100", "1k", "10k")
BSALL <- filter(P, level == "BioSample", !nofeat)
XR <- range(BSALL$x); YR <- range(BSALL$y); NB <- 70

decay_panel <- function(nm, first) {
  bs <- filter(P, dataset == nm, level == "BioSample", !nofeat)
  st <- filter(P, dataset == nm, level == "Site", !nofeat)
  fb <- filter(FIT, dataset == nm, level == "BioSample")
  fs <- filter(FIT, dataset == nm, level == "Site")
  H <- bs |>
    mutate(xb = pmin(NB, 1 + floor((x - XR[1])/diff(XR)*NB)),
           yb = pmin(NB, 1 + floor((y - YR[1])/diff(YR)*NB))) |>
    count(xb, yb) |>
    mutate(xc = XR[1] + (xb - 0.5)*diff(XR)/NB,
           yc = YR[1] + (yb - 0.5)*diff(YR)/NB)
  stopifnot(sum(H$n) == nrow(bs))
  sub <- sprintf("pairs %.3f  R\u00b2 %.2f\nsites %.3f  R\u00b2 %.2f   %.1f%% share nothing",
                 fb$slope, fb$r2, fs$slope, fs$r2, fb$pct_floor)
  ggplot() +
    geom_tile(data = H, aes(xc, yc, fill = n),
              width = diff(XR)/NB, height = diff(YR)/NB) +
    scale_fill_gradient(low = "grey90", high = "grey30", trans = "log10",
                        guide = "none") +
    geom_smooth(data = bs, aes(x, y, colour = "BioSample pairs"),
                method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6) +
    geom_smooth(data = st, aes(x, y, colour = "121 site averages"),
                method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6,
                linetype = "22") +
    scale_colour_manual(values = c("BioSample pairs" = RED,
                                   "121 site averages" = BLUE), name = NULL) +
    scale_x_continuous("Distance (km)", breaks = XB, labels = XL) +
    scale_y_continuous(if (first) "log Bray-Curtis similarity" else NULL) +
    coord_cartesian(xlim = XR, ylim = YR) +
    labs(title = LAB[[nm]], subtitle = sub) +
    theme_fig()
}
p1 <- decay_panel("GCF", TRUE); p2 <- decay_panel("vOTU", FALSE)
p3 <- decay_panel("MAG", FALSE)

# ---- panel d: variance partition -------------------------------------------
# Site level from varpart_sites_both.tsv so it tracks any refit. BioSample
# level exists only in logs/varpart_57122802.out (varpart_all.R writes no file).
VP <- read.delim("varpart_sites_both.tsv")
vs <- subset(VP, grouping == "label" & response == "bray")
gf <- function(ds, key) 100*vs$adj_r2[vs$dataset == ds &
                                      startsWith(as.character(vs$fraction), key)][1]
gn <- function(ds) vs$n_pcnm[vs$dataset == ds][1]
A <- bind_rows(
  data.frame(level = "638 BioSamples", set = SETS,
             habitat = c(12.472, 10.004, 11.655), shared = c(13.457, 11.036, 12.261),
             space = c(21.363, 19.973, 20.935), depth = c(0.736, 1.037, 0.540),
             resid = c(49.150, 55.399, 52.296), pcnm = c(37, 41, 38)),
  data.frame(level = "121 sites", set = SETS,
             habitat = sapply(SETS, gf, "[a]"), shared = sapply(SETS, gf, "[d]"),
             space = sapply(SETS, gf, "[b]"), depth = sapply(SETS, gf, "[c]"),
             resid = sapply(SETS, gf, "[h]"), pcnm = sapply(SETS, gn)))
print(A, row.names = FALSE, digits = 4)
A$pos <- c(1, 2.3, 3.6, 6.0, 7.3, 8.6)       # the geom_text layers read A, not AL
FRACS <- c("habitat","shared","space","depth")
AL <- do.call(rbind, lapply(FRACS, function(f)
  data.frame(level = A$level, set = A$set, pos = A$pos, frac = f, pct = A[[f]])))
AL$frac <- factor(AL$frac, levels = FRACS,
                  labels = c("Habitat","Shared","Space","Depth"))
FC <- c(Habitat = "#1f78b4", Shared = "#c6c6c6", Space = "#ff7f00", Depth = GREY)

pd <- ggplot(AL, aes(pos, pct, fill = frac)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.3,
           position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = FC, name = NULL) +
  geom_text(data = A, aes(pos, habitat+shared+space+depth+0.8,
                          label = sprintf("%.0f", resid)), inherit.aes = FALSE,
            size = TICK_PT/.pt, colour = GREY, vjust = 0) +
  geom_text(data = A, aes(pos, -1.4, label = set), inherit.aes = FALSE,
            size = TICK_PT/.pt, vjust = 1) +
  geom_text(data = A, aes(pos, -4.6, label = pcnm), inherit.aes = FALSE,
            size = TICK_PT/.pt, vjust = 1, colour = "#ff7f00") +
  annotate("text", x = c(2.3, 7.3), y = -8.6, size = TICK_PT/.pt, vjust = 1,
           label = c("638 BioSamples", "121 sites")) +
  scale_y_continuous("Variation explained (adj. R\u00b2, %)", limits = c(-11.5, 52)) +
  scale_x_continuous(NULL, limits = c(0.2, 9.4), breaks = NULL) +
  labs(title = "Habitat and space fractions") +
  theme_fig() +
  theme(axis.line.x = element_blank())

# ---- panel e: within vs between habitat ------------------------------------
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
write.table(B, "figure3_panele.tsv", sep="\t", quote=FALSE, row.names=FALSE)
print(B, row.names = FALSE, digits = 3)
R2 <- data.frame(set = factor(SETS, levels = SETS), r2 = c(0.270, 0.222, 0.250))

pe <- ggplot(B, aes(set, fill = comp)) +
  geom_boxplot(aes(ymin = lo, lower = q1, middle = md, upper = q3, ymax = hi),
               stat = "identity", width = 0.65, linewidth = 0.3,
               position = position_dodge(0.72), outlier.shape = NA) +
  scale_fill_manual(values = c("Same habitat" = "#1f78b4",
                               "Different habitat" = "grey80"), name = NULL) +
  scale_y_continuous("Bray-Curtis distance", limits = c(0.25, 1.01)) +
  scale_x_discrete(NULL, labels = sprintf("%s\nR\u00b2 %.2f", SETS, R2$r2)) +
  labs(title = "Within- and between-habitat distance") +
  theme_fig()

# ---- panel f: agreement between layers -------------------------------------
# Spearman of the two distance vectors IS the Mantel statistic; the
# permutation only supplies the p value, reported as 0.001 in Table 2.
cmb <- list(c("GCF","vOTU"), c("GCF","MAG"), c("vOTU","MAG"))
MT <- bind_rows(lapply(cmb, function(p) data.frame(
  pair = paste(p, collapse = "\u2013"),
  rho  = cor(as.vector(D[[p[1]]]), as.vector(D[[p[2]]]), method = "spearman"))))
write.table(MT, "figure3_mantel.tsv", sep="\t", quote=FALSE, row.names=FALSE)
print(MT, row.names = FALSE, digits = 4)
cat("expect 0.706 / 0.737 / 0.658\n")

xy <- data.frame(x = as.vector(D[["GCF"]]), y = as.vector(D[["vOTU"]]))
NB2 <- 80; xr <- range(xy$x); yr <- range(xy$y)
H2 <- xy |>
  mutate(xb = pmin(NB2, 1 + floor((x-xr[1])/diff(xr)*NB2)),
         yb = pmin(NB2, 1 + floor((y-yr[1])/diff(yr)*NB2))) |>
  count(xb, yb) |>
  mutate(xc = xr[1] + (xb-0.5)*diff(xr)/NB2, yc = yr[1] + (yb-0.5)*diff(yr)/NB2)
stopifnot(sum(H2$n) == nrow(xy))

pf <- ggplot(H2, aes(xc, yc)) +
  geom_tile(aes(fill = n), width = diff(xr)/NB2, height = diff(yr)/NB2) +
  scale_fill_gradient(low = "grey90", high = "grey30", trans = "log10",
                      guide = "none") +
  labs(title = "Gene clusters against viruses",
       subtitle = sprintf("Spearman rho:  %s %.3f\n%s %.3f   %s %.3f",
                          MT$pair[1], MT$rho[1], MT$pair[2], MT$rho[2],
                          MT$pair[3], MT$rho[3])) +
  scale_x_continuous("Gene cluster family distance") +
  scale_y_continuous("Viral population distance") +
  theme_fig()

# Methods: Figure3.png
# 1. Decay panels regress log Bray-Curtis similarity on log distance in km,
#    natural log on both axes, over the 638 BioSamples and again over the 121
#    curated sites, each site contributing one Hellinger-averaged community.
# 2. Pairs sharing no features have undefined log similarity and are left out
#    of the fit; their frequency is the "share nothing" figure in the subtitle.
# 3. Grey shading is a count of BioSample pairs per rectangular bin, 70 by 70,
#    on a log colour scale; the site cloud is not drawn, only its fit.
# 4. Panel d is adjusted R² from the Bray-Curtis variance partition; orange
#    numerals beneath each bar are the PCNM vectors selected, grey numerals
#    above are the residual fraction.
# 5. Panel e shows the 5th, 25th, 50th, 75th and 95th percentiles of pairwise
#    distance, split by whether the two samples share a habitat.
# 6. Panel f bins the same pairs 80 by 80; rho is Spearman between the two
#    full distance vectors, which is the Mantel statistic itself.

# Panel letters beside each title rather than out at the cell corner. The
# fractions differ per panel because the y-axis labels differ in width; they
# were measured off the rendered figure.
p1 <- p1 + theme(plot.tag.position = c(0.09, 1))
p2 <- p2 + theme(plot.tag.position = c(0.09, 1))
p3 <- p3 + theme(plot.tag.position = c(0.11, 1))
pd <- pd + theme(plot.tag.position = c(0.32, 1))
pe <- pe + theme(plot.tag.position = c(0.30, 1))
pf <- pf + theme(plot.tag.position = c(0.31, 1))

fig <- p1 + p2 + p3 + pd + pe + pf +
  plot_layout(nrow = 2, heights = c(1, 1.15), widths = c(1.2, 1, 1),
              guides = "collect") +
  plot_annotation(tag_levels = list(c("A","B","C","D","E","F"))) &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.text = element_text(size = ANN_PT),
        legend.key.size = unit(3.2, "mm"), legend.margin = margin(0,0,0,0))

ggsave("Figure3.png", fig, width = 7.2, height = 6.2, dpi = 400, bg = "white")
step("wrote Figure3.png (183 mm wide)")
