#!/usr/bin/env Rscript
# ============================================================================
# figure1.R -- Figure 1: global sampling and its unevenness
#
# v6: the three distance-decay panels move to Figure 3, beside the variance
# partition, because decay and partitioning are one argument. Figure 1 now
# carries sampling alone -- which is what the rest of the paper rests on:
#   a  map, 121 sites, point area proportional to BioSamples per site
#   b  how concentrated that effort is (cumulative share, sites ranked)
#   c  BioSamples against distinct sites per environment: the redundancy
#      that confounds habitat with space
#
# Caches the common filter in analysis_keep_638.txt so later figures skip
# reloading the three matrices.
#
# Writes: figure1_sites.tsv  figure1_effort.tsv  Figure1.png
# ============================================================================

need <- c("ggplot2", "dplyr", "sf", "rnaturalearth", "patchwork", "scales")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { cat("MISSING PACKAGES:", paste(miss, collapse=", "), "\n"); quit(status=1) }
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(sf); library(rnaturalearth); library(patchwork)
})

# SALINE_BASE as in the other scripts; the default is the cluster path this ran on
BASE <- Sys.getenv("SALINE_BASE", "/ibex/project/c2233/phages_camila"); setwd(BASE)
T0 <- Sys.time()
step <- function(...) { cat(sprintf("[%6.1fs] %s\n",
  as.numeric(difftime(Sys.time(), T0, units="secs")), paste0(...))); flush.console() }

META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample

# ---- the 638-sample analysis set, cached ----------------------------------
KEEPFILE <- "analysis_keep_638.txt"
if (file.exists(KEEPFILE)) {
  KEEP <- readLines(KEEPFILE)
  step("read ", length(KEEP), " BioSamples from ", KEEPFILE)
} else {
  SETS <- c("gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
            "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
            "mag_biosample_abundance_r0.5_f300.0.tsv.gz")
  KEEP <- NULL
  for (f in SETS) {
    X <- as.matrix(read.delim(gzfile(f), row.names = 1, check.names = FALSE))
    s <- colnames(X)[colSums(X) > 0]
    s <- s[s %in% rownames(META) & s %in% rownames(RC)]
    s <- s[!is.na(META[s,"Latitude"]) & !is.na(META[s,"Longitude"]) & RC[s,"reads"] > 0]
    KEEP <- if (is.null(KEEP)) s else intersect(KEEP, s)
    step("after ", f, ": ", length(KEEP))
    rm(X); gc()
  }
  writeLines(KEEP, KEEPFILE)
}

m <- META[KEEP, ]
SITE <- ifelse(is.na(m$Site) | m$Site == "",
               paste0("__nosite_", seq_len(nrow(m))), m$Site)
step(length(KEEP), " BioSamples (expect 638), ", length(unique(SITE)), " sites (expect 121)")
cat("  for reference, BioSamples with coordinates in the full table: ",
    sum(!is.na(META$Latitude) & !is.na(META$Longitude)), " (Table 1 reports 642)\n", sep="")

BASE_PT <- 9; ANN_PT <- 8; TICK_PT <- 7
GREY <- "grey35"; RED <- "#e31a1c"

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

ENV_LEV <- c("Lake","Subsurface","Soil","Marine","Halite","Estuary",
             "Hydrothermal vent","Arid","Brine","Spring","Desert")
ENV_COL <- c(Lake="#1f78b4", Subsurface="#6a3d9a", Soil="#b15928",
             Marine="#33a02c", Halite="#e31a1c", Estuary="#ff7f00",
             `Hydrothermal vent`="#a6cee3", Arid="#fdbf6f", Brine="#cab2d6",
             Spring="#b2df8a", Desert="#fb9a99")

# ---- panel a: the map ------------------------------------------------------
sites <- data.frame(Site = SITE, lat = m$Latitude, lon = m$Longitude,
                    env = m$Environment) |>
  group_by(Site) |>
  summarise(lat = mean(lat), lon = mean(lon), n = n(),
            env = names(sort(table(env), decreasing = TRUE))[1], .groups = "drop")
sites$env <- factor(sites$env, levels = ENV_LEV)
write.table(sites, "figure1_sites.tsv", sep="\t", quote=FALSE, row.names=FALSE)
stopifnot(sum(sites$n) == length(KEEP))
step(nrow(sites), " sites; largest ", max(sites$n), " BioSamples (expect 75)")

EQ <- "+proj=eqearth +datum=WGS84 +units=m +no_defs"
world <- ne_countries(scale = "small", returnclass = "sf") |> st_transform(EQ)
pts   <- st_as_sf(sites, coords = c("lon","lat"), crs = 4326) |> st_transform(EQ)

pa <- ggplot() +
  geom_sf(data = world, fill = "grey93", colour = "white", linewidth = 0.15) +
  geom_sf(data = pts, aes(size = n, fill = env), shape = 21,
          colour = "grey20", stroke = 0.2, alpha = 0.85) +
  scale_fill_manual(values = ENV_COL, drop = FALSE, name = NULL) +
  scale_size_area(max_size = 9, breaks = c(1, 5, 20, 50, 75),
                  name = "BioSamples\nper site") +
  guides(fill = guide_legend(order = 1, ncol = 2, override.aes = list(size = 2.4)),
         size = guide_legend(order = 2)) +
  labs(title = "Sampling sites, sized by BioSamples per site") +
  theme_void(base_size = BASE_PT) +
  theme(legend.text = element_text(size = ANN_PT),
        legend.title = element_text(size = ANN_PT),
        legend.position = "right", legend.key.size = unit(3.2, "mm"),
        plot.title = element_text(size = BASE_PT, hjust = 0),
        plot.tag = element_text(size = BASE_PT + 1, face = "bold"))

# ---- panel b: how concentrated the effort is ------------------------------
EFF <- sites[order(-sites$n), ]
EFF$rank <- seq_len(nrow(EFF))
EFF$cum  <- 100 * cumsum(EFF$n) / sum(EFF$n)
gini <- function(x) { x <- sort(x); n <- length(x)
                      2*sum(seq_len(n)*x)/(n*sum(x)) - (n+1)/n }
g      <- gini(sites$n)
nhalf  <- min(EFF$rank[EFF$cum >= 50])
cum3   <- EFF$cum[3]
ns     <- nrow(EFF)

pb <- ggplot(EFF, aes(rank, cum)) +
  geom_abline(intercept = 0, slope = 100/ns, linetype = "22",
              colour = GREY, linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = nhalf, y = 50, yend = 50),
               linetype = "11", colour = GREY, linewidth = 0.25) +
  geom_segment(aes(x = nhalf, xend = nhalf, y = 0, yend = 50),
               linetype = "11", colour = GREY, linewidth = 0.25) +
  geom_line(colour = RED, linewidth = 0.6) +
  scale_x_continuous("Sites, ranked by BioSamples", expand = expansion(c(0, 0.02))) +
  scale_y_continuous("Cumulative BioSamples (%)", limits = c(0, 100),
                     expand = expansion(c(0, 0.02))) +
  labs(title = "Concentration of sampling effort",
       subtitle = sprintf("Gini %.2f;  top 3 sites carry %.0f%%\nhalf the BioSamples come from %d of %d sites",
                          g, cum3, nhalf, ns)) +
  theme_fig()

# ---- panel c: samples against sites, per environment ----------------------
ENVSUM <- data.frame(env = m$Environment, site = SITE, stringsAsFactors = FALSE) |>
  group_by(env) |>
  summarise(bios = n(), nsite = n_distinct(site), .groups = "drop") |>
  mutate(ratio = bios / nsite) |>
  arrange(ratio)
write.table(ENVSUM, "figure1_effort.tsv", sep="\t", quote=FALSE, row.names=FALSE)
print(as.data.frame(ENVSUM), digits = 3)

ENVSUM$env <- factor(ENVSUM$env, levels = ENVSUM$env)
EL <- rbind(
  data.frame(env = ENVSUM$env, what = "Distinct sites", v = ENVSUM$nsite),
  data.frame(env = ENVSUM$env, what = "BioSamples",     v = ENVSUM$bios))
EL$what <- factor(EL$what, levels = c("Distinct sites", "BioSamples"))
hi <- ENVSUM[nrow(ENVSUM), ]; lo <- ENVSUM[1, ]

pc <- ggplot() +
  geom_segment(data = ENVSUM, aes(y = env, yend = env, x = nsite, xend = bios),
               colour = GREY, linewidth = 0.35) +
  geom_point(data = EL, aes(v, env, fill = what), shape = 21, size = 2,
             colour = "grey20", stroke = 0.25) +
  scale_fill_manual(values = c(`Distinct sites` = "white",
                               BioSamples = "grey30"), name = NULL) +
  scale_x_log10("Count per environment", breaks = c(1, 2, 5, 10, 20, 50, 100, 200)) +
  scale_y_discrete(NULL) +
  labs(title = "Sample and site counts per environment",
       subtitle = sprintf("%s: %d BioSamples from %d sites\n%s: %d from %d",
                          hi$env, hi$bios, hi$nsite, lo$env, lo$bios, lo$nsite)) +
  theme_fig() +
  theme(legend.position = "bottom", legend.text = element_text(size = ANN_PT),
        legend.key.size = unit(3.2, "mm"), legend.margin = margin(0,0,0,0),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2))

# Methods: Figure1.png
# 1. Restricted to the 638 BioSamples with coordinates, read counts and a
#    non-zero total in all three abundance matrices; cached in
#    analysis_keep_638.txt so every figure uses the same set.
# 2. Sites are the 121 curated Site labels; coordinates per site are the mean
#    of its BioSamples', and its environment the commonest among them.
# 3. Panel a projects on Equal Earth; point area is proportional to BioSamples
#    per site, so area, not radius, encodes count.
# 4. Panel b ranks sites by BioSamples and plots the cumulative share; the
#    dashed diagonal is what even sampling would give. Gini is on site counts.
# 5. Panel c counts BioSamples and distinct sites per environment from the
#    BioSample table, so a site spanning two environments counts in both;
#    rows are ordered by BioSamples per site.

# Panel letters beside each title rather than out at the cell corner; panel c's
# y-axis carries long environment names, so it needs the largest offset.
pa <- pa + theme(plot.tag.position = c(0.05, 1))
pb <- pb + theme(plot.tag.position = c(0.15, 1))
pc <- pc + theme(plot.tag.position = c(0.16, 1))

fig <- (pa / (pb | pc)) +
  plot_layout(heights = c(1.25, 1)) +
  plot_annotation(tag_levels = list(c("A","B","C")))

ggsave("Figure1.png", fig, width = 7.2, height = 6.0, dpi = 400, bg = "white")
step("wrote Figure1.png (183 mm wide)")
