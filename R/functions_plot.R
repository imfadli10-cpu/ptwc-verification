# functions_plot.R
# Shared colours, theme and saving for all figures (180 mm wide, 300 dpi, PNG and PDF).

ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
col_main <- "#257de0"; col_second <- "#f47230"; col_grey <- "#9c9c9c"
cat_labels <- c("< 0.3 m", "0.3–1 m", "1–3 m", "> 3 m")
cat_cols <- c("< 0.3 m" = "#9c9c9c", "0.3–1 m" = "#257de0", "1–3 m" = "#f47230", "> 3 m" = "#c0392b")
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

theme_paper <- function(base = 8.5) {
  theme_minimal(base_size = base) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink2, size = base - 1.5),
          axis.title = element_text(colour = ink2),
          strip.text = element_text(colour = ink, face = "bold", size = base - 0.5),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          panel.grid.minor = element_blank(),
          legend.text = element_text(colour = ink2, size = base - 1.5),
          legend.title = element_text(colour = ink2, size = base - 1),
          plot.title = element_text(colour = ink, face = "bold", size = base + 0.5),
          plot.tag = element_text(colour = ink, face = "bold", size = base + 1.5),
          plot.background = element_rect(fill = "white", colour = NA))
}

save_fig <- function(p, name, width, height, fig_dir) {
  out <- file.path(fig_dir, name)
  ggsave(paste0(out, ".png"), p, width = width, height = height, units = "mm", dpi = 300, bg = "white")
  ggsave(paste0(out, ".pdf"), p, width = width, height = height, units = "mm", device = cairo_pdf, bg = "white")
  message("Saved ", out, ".png/.pdf")
}
