#!/usr/bin/env Rscript
# Figure S2 -- global map of timing precision: all 81 sites by longitude
# and latitude, coloured by circular SD of thermal peak timing.
source("theme_supp.R")

t2 <- read.csv(here_root("submission", "tables", "Table_S2_site_metrics.csv"), stringsAsFactors = FALSE)
t2$lon180 <- ifelse(t2$lon > 180, t2$lon - 360, t2$lon)

world <- map_data("world")

p <- ggplot() +
  geom_polygon(data = world, aes(long, lat, group = group), fill = "grey92", colour = "grey80", linewidth = 0.1) +
  geom_point(data = t2, aes(lon180, lat, colour = phase_sd_days), size = 2.2) +
  scale_colour_viridis_c(name = "circular SD\n(days)", option = "magma", direction = -1, trans = "log10",
                          breaks = c(3, 6, 12, 24, 48)) +
  coord_quickmap(xlim = c(-180, 180), ylim = c(-45, 45)) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_line(colour = "grey95", linewidth = 0.2), legend.position = "right")

ggsave(here_root("submission", "figures", "supplementary", "figures", "FigureS2_global_map_timing_precision.png"),
       p, width = 169, height = 95, units = "mm", dpi = 300)
ggsave(here_root("submission", "figures", "supplementary", "figures", "FigureS2_global_map_timing_precision.pdf"),
       p, width = 169, height = 95, units = "mm")
cat("Wrote FigureS2_global_map_timing_precision.png/.pdf\n")
