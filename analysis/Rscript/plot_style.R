# 04·05·06에서 같이 쓰는 그림 스타일과 표시 형식 (AGENTS.md 7·8절)

font_family <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"

group_colors <- c(HC = "#4477AA", HS = "#CC3311", HSL = "#CC3311", HSN = "#EE7733", HSU = "#AA3377")
study_colors <- c(Schneider_2020 = "#332288", Naik_2020 = "#88CCEE", Lam_2021 = "#44AA99",
                  McCarthy_2022 = "#CC6677", Hsu_2022 = "#DDCC77")

theme_pub <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size, base_family = font_family) +
    ggplot2::theme(text = ggplot2::element_text(colour = "black"),
                   axis.text = ggplot2::element_text(colour = "black", size = ggplot2::rel(0.9)),
                   axis.line = ggplot2::element_line(linewidth = 0.4),
                   axis.ticks = ggplot2::element_line(linewidth = 0.4),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom", legend.title = ggplot2::element_blank(),
                   legend.key.size = ggplot2::unit(0.4, "cm"),
                   plot.tag = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.3)),
                   plot.margin = ggplot2::margin(6, 8, 6, 6))
}

# p, q 표시: 소수 4자리, 0.0001 이하는 <0.0001
fmt_p <- function(x) dplyr::case_when(is.na(x) ~ "NA", x <= 0.0001 ~ "<0.0001",
                                      TRUE ~ sub("[.]?0+$", "", formatC(x, format = "f", digits = 4)))

# q 기준 별표: 유의하지 않으면 빈칸
q_stars <- function(q) dplyr::case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")

# PNG(300 dpi) + PDF 저장
save_figure <- function(plot, dir, name, width, height) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300,
                  bg = "white", device = ragg::agg_png)
  ggplot2::ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width, height = height, bg = "white",
                  device = grDevices::cairo_pdf)
}
