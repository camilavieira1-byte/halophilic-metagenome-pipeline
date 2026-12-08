suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork); library(scales) })
BASE <- Sys.getenv("SALINE_BASE", unset = "."); setwd(BASE)

D <- read.delim("d_statistic_bac120.tsv")
E <- read.delim("domain_enrichment_firth.tsv")

# ---- A: phylogenetic signal -------------------------------------------------
stopifnot(all(c("p_brownian_BH","p_random_BH") %in% names(D)))
D$mode <- with(D, ifelse(p_brownian_BH >= 0.05, "indistinguishable from Brownian",
                  ifelse(p_random_BH  >= 0.05, "indistinguishable from random",
                                               "between the two")))
D$mode <- factor(D$mode, levels = c("indistinguishable from Brownian",
                                    "between the two",
                                    "indistinguishable from random"))
MPAL <- c("indistinguishable from Brownian" = "#1B9E77",
          "between the two"                 = "#7570B3",
          "indistinguishable from random"   = "#E15759")
D <- D[order(D$D), ]; D$class <- factor(D$class, levels = D$class)

pA <- ggplot(D, aes(D, class, colour = mode)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#F5F5F2") +
  geom_vline(xintercept = c(0, 1), linetype = 2, colour = "#999999", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = D, yend = class), linewidth = 0.4) +
  geom_point(aes(size = n_mags)) +
  annotate("text", x = 0, y = nrow(D) + 0.9, label = "0 = Brownian", size = 2.6,
           colour = "#666666", hjust = -0.05) +
  annotate("text", x = 1, y = nrow(D) + 0.9, label = "1 = random", size = 2.6,
           colour = "#666666", hjust = -0.05) +
  scale_colour_manual(values = MPAL, name = NULL) +
  scale_size_area(max_size = 5, name = "MAGs", breaks = c(50, 250, 1000)) +
  scale_x_continuous(breaks = seq(-0.5, 1, 0.25)) +
  coord_cartesian(clip = "off", ylim = c(1, nrow(D) + 1.6)) +
  labs(x = "D (Fritz & Purvis)", y = NULL,
       title = "Phylogenetic signal in BGC class presence",
       subtitle = sprintf("%d classes across %s bacterial MAGs\n10,000 permutations per null from a fixed seed, Benjamini-Hochberg across classes",
                          nrow(D), comma(D$n_tips[1]))) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = unit(0.02, "cm"), legend.margin = margin(0,0,0,0),
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 8, colour = "#555555"))

# ---- B: domain enrichment, load-adjusted ------------------------------------
E <- E[!is.na(E$OR_adj), ]
E$sig <- ifelse(E$p_adj_BH < 0.05, "BH p < 0.05", "not significant")
E <- E[order(E$OR_adj), ]; E$class <- factor(E$class, levels = E$class)
E$lo_adj <- pmax(E$lo_adj, 1e-3); E$hi_adj <- pmin(E$hi_adj, 1e3)
E$OR_u   <- pmin(pmax(E$OR, 1e-3), 1e3)
nsig <- sum(E$p_adj_BH < 0.05)

pB <- ggplot(E, aes(OR_adj, class)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "#999999", linewidth = 0.4) +
  geom_segment(aes(x = OR_u, xend = OR_adj, yend = class),
               colour = "#D8D8D8", linewidth = 0.35) +
  geom_point(aes(x = OR_u), colour = "#C0C0C0", size = 1.2, shape = 1) +
  geom_errorbarh(aes(xmin = lo_adj, xmax = hi_adj, colour = sig),
                 height = 0, linewidth = 0.4) +
  geom_point(aes(colour = sig), size = 1.9) +
  scale_colour_manual(values = c("BH p < 0.05" = "#08519C",
                                 "not significant" = "#BBBBBB"), name = NULL) +
  scale_x_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01","0.1","1","10")) +
  labs(x = "odds ratio, Archaea relative to Bacteria (log scale)", y = NULL,
       title = "Domain enrichment, adjusted for cluster load",
       subtitle = sprintf("Firth-penalised logistic regression, log BGC load as covariate, 95%% profile CI\nBH across %d classes, %d significant. Open grey points: the same class unadjusted.",
                          nrow(E), nsig)) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 7, colour = "#555555"))

fig <- (pA | pB) + plot_layout(widths = c(1, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

h <- max(5.5, 0.17 * max(nrow(D), nrow(E)) + 2.2)
ggsave("figure_phylosignal.pdf", fig, width = 11, height = h, device = cairo_pdf)
ggsave("figure_phylosignal.png", fig, width = 11, height = h, dpi = 350, bg = "white")
cat(sprintf("wrote figure_phylosignal.pdf / .png  (%d classes for D, %d for enrichment)\n",
            nrow(D), nrow(E)))
cat(sprintf("\nenriched in Archaea after load adjustment: %s\n", paste(E$class[E$p_adj_BH < 0.05 & E$OR_adj > 1], collapse = ", ")))
cat("\ninherited (Brownian not rejected after BH):\n"); print(D[D$mode == "indistinguishable from Brownian", c("class","n_mags","D")], row.names = FALSE)
cat("\nmobile (random not rejected after BH):\n");       print(D[D$mode == "indistinguishable from random",  c("class","n_mags","D")], row.names = FALSE)
