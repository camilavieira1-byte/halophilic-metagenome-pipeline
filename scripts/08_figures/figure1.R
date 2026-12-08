#!/usr/bin/env Rscript
# ============================================================================
# figure1_v4.R  --  Figure 1: global sampling and distance-decay
#
# v3 changes:
#   * pairs sharing no features are EXCLUDED from the fit and the display.
#     log(sim + 1e-6) put them ~7 log units below the lowest real value, and
#     the viral slope moved from -0.401 to -0.648 as that constant moved from
#     1e-3 to 1e-8. How often pairs overlap is reported as its own number.
#   * v4: stats moved into panel subtitles (annotations collided and were
#     clipped); the site point cloud dropped (7,260 blue points buried
#     193,553 grey tiles) leaving only its fit line; shared axes and one
#     collected legend.
#   * no hexbin dependency; geom_tile with explicit cell size.
#
# Writes: figure1_pairs.tsv.gz  figure1_sites.tsv  figure1_fits.tsv  Figure1.png
# ============================================================================

suppressPackageStartupMessages(library(vegan))

need <- c("ggplot2", "dplyr", "sf", "rnaturalearth", "patchwork", "scales")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  cat("MISSING PACKAGES:", paste(miss, collapse = ", "), "\n")
  quit(status = 1)
}
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(sf)
  library(rnaturalearth); library(patchwork)
})

BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)

T0 <- Sys.time()
step <- function(...) {
  cat(sprintf("[%7.1fs] %s\n",
      as.numeric(difftime(Sys.time(), T0, units = "secs")), paste0(...)))
  flush.console()
}

hav <- function(la1, lo1, la2, lo2, r = 6378.137) {
  p <- pi / 180
  a <- sin((la2 - la1) * p / 2)^2 +
       cos(la1 * p) * cos(la2 * p) * sin((lo2 - lo1) * p / 2)^2
  2 * r * asin(pmin(1, sqrt(a)))
}
geo_km <- function(lat, lon) {
  n <- length(lat); G <- matrix(0, n, n)
  for (i in seq_len(n)) G[i, ] <- hav(lat[i], lon[i], lat, lon)
  as.dist(G)
}

META <- read.csv("analysis_metadata_v4_biosamples.csv", stringsAsFactors = FALSE)
rownames(META) <- META$BioSample
RC <- read.delim("biosample_read_counts.tsv"); rownames(RC) <- RC$BioSample
SETS <- list(GCF  = "gcf_biosample_abundance_gcf0.5_r0.5_f300.0.tsv.gz",
             vOTU = "votu_biosample_abundance_r0.5_f300.0.tsv.gz",
             MAG  = "mag_biosample_abundance_r0.5_f300.0.tsv.gz")

MATS <- list(); KEEP <- NULL
for (nm in names(SETS)) {
  X <- as.matrix(read.delim(gzfile(SETS[[nm]]), row.names = 1, check.names = FALSE))
  MATS[[nm]] <- X
  s <- colnames(X)[colSums(X) > 0]
  s <- s[s %in% rownames(META) & s %in% rownames(RC)]
  s <- s[!is.na(META[s, "Latitude"]) & !is.na(META[s, "Longitude"]) & RC[s, "reads"] > 0]
  KEEP <- if (is.null(KEEP)) s else intersect(KEEP, s)
}
m <- META[KEEP, ]
step(length(KEEP), " BioSamples pass the common filter (expect 638)")
SITE <- ifelse(is.na(m$Site) | m$Site == "",
               paste0("__nosite_", seq_len(nrow(m))), m$Site)
step(length(unique(SITE)), " sites (expect 121)")

pairs_for <- function(nm) {
  Y <- decostand(t(MATS[[nm]][, KEEP, drop = FALSE]), "hellinger")
  d_bs <- geo_km(m$Latitude, m$Longitude); s_bs <- 1 - vegdist(Y, "bray")
  ok <- as.vector(d_bs) > 0
  bs <- data.frame(dataset = nm, level = "BioSample",
                   km = as.vector(d_bs)[ok], sim = as.vector(s_bs)[ok])
  Ys <- rowsum(Y, SITE) / as.vector(table(SITE)[rownames(rowsum(Y, SITE))])
  sm <- data.frame(Site = SITE, lat = m$Latitude, lon = m$Longitude) |>
        group_by(Site) |> summarise(lat = mean(lat), lon = mean(lon), .groups = "drop")
  sm <- sm[match(rownames(Ys), sm$Site), ]
  d_s <- geo_km(sm$lat, sm$lon); s_s <- 1 - vegdist(Ys, "bray")
  oks <- as.vector(d_s) > 0
  st <- data.frame(dataset = nm, level = "Site",
                   km = as.vector(d_s)[oks], sim = as.vector(s_s)[oks])
  bind_rows(bs, st)
}

P <- bind_rows(lapply(names(SETS), function(nm) { step("pairs: ", nm); pairs_for(nm) }))
P$nofeat <- P$sim <= 0                     # share nothing: log undefined
P$x <- log(P$km)
P$y <- ifelse(P$nofeat, NA_real_, log(P$sim))
P$dataset <- factor(P$dataset, levels = names(SETS))
write.table(P, gzfile("figure1_pairs.tsv.gz"), sep = "\t",
            quote = FALSE, row.names = FALSE)

FIT <- P |>
  group_by(dataset, level) |>
  summarise(n_all = n(), pct_floor = 100 * mean(nofeat),
            n_fit = sum(!nofeat),
            slope = coef(lm(y[!nofeat] ~ x[!nofeat]))[2],
            r2    = summary(lm(y[!nofeat] ~ x[!nofeat]))$r.squared,
            .groups = "drop")
write.table(FIT, "figure1_fits.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(FIT), digits = 4)
cat("\nexpect BioSample slopes -0.2941 / -0.4539 / -0.3173",
    "\n       Site      slopes -0.3947 / -0.4962 / -0.3989",
    "\n       pct_floor BioSample 2.04 / 14.77 / 2.69\n\n")

BASE_PT <- 9; ANN_PT <- 8; TICK_PT <- 7
GREY <- "grey35"; RED <- "#e31a1c"; BLUE <- "#1f78b4"

theme_fig <- function() {
  theme_classic(base_size = BASE_PT) +
    theme(axis.title = element_text(size = BASE_PT),
          axis.text  = element_text(size = TICK_PT, colour = "black"),
          plot.title = element_text(size = BASE_PT, hjust = 0, face = "plain"),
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

sites <- data.frame(Site = SITE, lat = m$Latitude, lon = m$Longitude,
                    env = m$Environment) |>
  group_by(Site) |>
  summarise(lat = mean(lat), lon = mean(lon), n = n(),
            env = names(sort(table(env), decreasing = TRUE))[1], .groups = "drop")
sites$env <- factor(sites$env, levels = ENV_LEV)
write.table(sites, "figure1_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
step(nrow(sites), " sites plotted; largest ", max(sites$n), " BioSamples")

EQ <- "+proj=eqearth +datum=WGS84 +units=m +no_defs"
world <- ne_countries(scale = "small", returnclass = "sf") |> st_transform(EQ)
pts   <- st_as_sf(sites, coords = c("lon", "lat"), crs = 4326) |> st_transform(EQ)

pa <- ggplot() +
  geom_sf(data = world, fill = "grey93", colour = "white", linewidth = 0.15) +
  geom_sf(data = pts, aes(size = n, fill = env), shape = 21,
          colour = "grey20", stroke = 0.2, alpha = 0.85) +
  scale_fill_manual(values = ENV_COL, drop = FALSE, name = NULL) +
  scale_size_area(max_size = 6, breaks = c(1, 5, 20, 75),
                  name = "BioSamples\nper site") +
  guides(fill = guide_legend(order = 1, ncol = 2, override.aes = list(size = 2.4)),
         size = guide_legend(order = 2)) +
  labs(title = "Sampling sites, sized by BioSamples per site") +
  theme_void(base_size = BASE_PT) +
  theme(legend.text = element_text(size = ANN_PT),
        legend.title = element_text(size = ANN_PT),
        legend.position = "right", legend.key.size = unit(3, "mm"),
        plot.title = element_text(size = BASE_PT, hjust = 0),
        plot.tag = element_text(size = BASE_PT + 1, face = "bold"))

LAB <- c(GCF = "Gene cluster families", vOTU = "Viral populations",
         MAG = "Genomes (MAGs)")
XB <- log(c(0.1, 1, 10, 100, 1000, 10000))
XL <- c("0.1", "1", "10", "100", "1k", "10k")

BSALL <- filter(P, level == "BioSample", !nofeat)
XR <- range(BSALL$x); YR <- range(BSALL$y)
NB <- 70

decay_panel <- function(nm, first) {
  bs <- filter(P, dataset == nm, level == "BioSample", !nofeat)
  st <- filter(P, dataset == nm, level == "Site", !nofeat)
  fb <- filter(FIT, dataset == nm, level == "BioSample")
  fs <- filter(FIT, dataset == nm, level == "Site")

  H <- bs |>
    mutate(xb = pmin(NB, 1 + floor((x - XR[1]) / diff(XR) * NB)),
           yb = pmin(NB, 1 + floor((y - YR[1]) / diff(YR) * NB))) |>
    count(xb, yb) |>
    mutate(xc = XR[1] + (xb - 0.5) * diff(XR) / NB,
           yc = YR[1] + (yb - 0.5) * diff(YR) / NB)
  stopifnot(sum(H$n) == nrow(bs))

  sub <- sprintf("pairs  %.3f   R² %.2f\nsites  %.3f   R² %.2f\n%.1f%% share nothing",
                 fb$slope, fb$r2, fs$slope, fs$r2, fb$pct_floor)

  ggplot() +
    geom_tile(data = H, aes(xc, yc, fill = n),
              width = diff(XR) / NB, height = diff(YR) / NB) +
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
    theme_fig() +
    theme(plot.subtitle = element_text(size = TICK_PT, colour = GREY,
                                       lineheight = 1.05, hjust = 0))
}

pb <- wrap_plots(lapply(seq_along(SETS),
        function(i) decay_panel(names(SETS)[i], i == 1)), nrow = 1) +
      plot_layout(guides = "collect") &
      theme(legend.position = "bottom", legend.text = element_text(size = ANN_PT),
            legend.key.size = unit(4, "mm"), legend.margin = margin(0, 0, 0, 0))

fig <- (pa / pb) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "d")))

ggsave("Figure1.png", fig, width = 7.2, height = 6.4, dpi = 400, bg = "white")
step("wrote Figure1.png (183 mm wide)")
