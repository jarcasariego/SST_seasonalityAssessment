#!/usr/bin/env Rscript
# Figure S5 -- changepoint year distributions: three histogram panels for
# daily residual autocorrelation, annual residual variance, and seasonal
# amplitude.
source("theme_supp.R")
suppressPackageStartupMessages(library(patchwork))

t2 <- read.csv(here_root("submission", "tables", "Table_S2_site_metrics.csv"), stringsAsFactors = FALSE)
bins <- c(1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020, 2025)

make_hist <- function(col, title, letter) {
  ggplot(t2, aes(x = .data[[col]])) +
    geom_histogram(breaks = bins, fill = BLUE, colour = "white", linewidth = 0.2) +
    scale_x_continuous(breaks = bins) +
    labs(x = "changepoint year", y = "n sites", tag = letter, subtitle = title) +
    theme(plot.subtitle = element_text(size = MIN_PT, face = "bold"), axis.text.x = element_text(angle = 45, hjust = 1))
}

p1 <- make_hist("cp_lag1_ac", "daily residual lag-1 AC", "A")
p2 <- make_hist("cp_resid_var", "annual residual variance", "B")
p3 <- make_hist("cp_A1", "seasonal amplitude", "C")

final <- p1 + p2 + p3 + plot_layout(nrow = 1)

ggsave(here_root("submission", "figures", "supplementary", "figures", "FigureS5_changepoint_histograms.png"),
       final, width = 169, height = 75, units = "mm", dpi = 300)
ggsave(here_root("submission", "figures", "supplementary", "figures", "FigureS5_changepoint_histograms.pdf"),
       final, width = 169, height = 75, units = "mm")
cat("Wrote FigureS5_changepoint_histograms.png/.pdf\n")
