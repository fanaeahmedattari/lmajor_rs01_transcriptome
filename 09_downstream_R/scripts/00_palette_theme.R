# Categorical variables: Okabe-Ito (colour-blind safe).
suppressPackageStartupMessages({library(ggplot2); library(scales)})
oi <- c(orange = "#E69F00", sky = "#56B4E9", green = "#009E73", yellow = "#F0E442",
        blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7")
grey_dark <- "#4D4D4D"; grey_mid <- "#999999"; grey_light <- "#D9D9D9"
bar_edge <- "grey20"
txt <- 6 / .pt
mako_range <- c(begin = 0.15, end = 0.85)
pal <- list(
  accent          = oi[["vermillion"]],
  replicate       = c(oi[["green"]], oi[["purple"]], oi[["orange"]]),
  replicate_shape = c(21, 22, 24),
  compartment = c(Genic = oi[["blue"]], "Non-genic" = oi[["sky"]], Unaligned = grey_light),
  strand      = c("mRNA strand" = oi[["blue"]], "Opposite strand" = oi[["vermillion"]]),
  tier        = setNames(viridis_pal(option = "mako", begin = mako_range[["begin"]], end = mako_range[["end"]])(length(TIER_LABELS)),
                         TIER_LABELS),
  biotype     = c(protein_coding = grey_dark, ncRNA = oi[["purple"]], pseudogene = oi[["green"]], rRNA_tRNA = oi[["orange"]]),
  annotation  = setNames(c(grey_light, oi[["yellow"]]), c(LABEL_CHARACTERIZED, GROUP_UNCHAR)),
  group       = setNames(c(oi[["yellow"]], oi[["purple"]], oi[["blue"]]), c(GROUP_UNCHAR, GROUP_NONCODING, "Other"))
)
scale_fill_tier <- function(...) scale_fill_manual(values = pal$tier, ...)
seq_fill   <- function(...) scale_fill_viridis_c(option = "mako", direction = -1, begin = mako_range[["begin"]], end = mako_range[["end"]], ...)
seq_colour <- function(...) scale_colour_viridis_c(option = "mako", direction = -1, begin = mako_range[["begin"]], end = mako_range[["end"]], ...)
contrast_text <- function(v) ifelse(v > mean(range(v)), "white", "black")
theme_nature <- function(base_size = 7, base_family = FIG_FONT) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1.5, "pt"),
          axis.text = element_text(colour = "black", size = rel(0.85)),
          axis.title = element_text(colour = "black"),
          legend.key.size = unit(7, "pt"), legend.text = element_text(size = rel(0.85)),
          legend.title = element_text(size = rel(0.9)), legend.background = element_blank(),
          strip.background = element_rect(fill = "grey93", colour = NA),
          strip.text = element_text(face = "bold", colour = "black"),
          plot.tag = element_text(face = "bold", size = 8, hjust = 0, vjust = 1),
          plot.margin = margin(4, 6, 4, 4))
}
theme_set(theme_nature())
for (g in list(ggplot2::GeomText, ggplot2::GeomLabel, ggrepel::GeomTextRepel, ggrepel::GeomLabelRepel)) update_geom_defaults(g, list(family = FIG_FONT))
save_figure <- function(name, plot, height_mm, width_mm = FIG_WIDTH_MM) {
  for (ext in c("pdf", "svg", "png"))
    ggsave(file.path(FIG_DIR, paste0(name, ".", ext)), plot, width = width_mm, height = height_mm,
           units = "mm", dpi = 300, device = if (ext == "pdf") cairo_pdf else NULL)
}