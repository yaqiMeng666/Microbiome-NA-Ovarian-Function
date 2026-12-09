# Figure 5D–G, I–K, M–O; Figure S8A
local({
source("Source_data_reader.R", local = TRUE)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(emmeans)
})

file_path <- source_file
out_dir <- output_folder("Figure5_S8")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

COL <- c(
  "Ctrl"         = "#AEB4B8",
  "siCtrl"       = "#8F979C",
  "siNAPRT"      = "#C9584C",
  "siCtrl+NMN"   = "#91AFC5",
  "siNAPRT+NMN"  = "#D19B4C",
  "siCtrl+NAM"   = "#B9A3C8",
  "siNAPRT+NAM"  = "#B87873",
  "siCtrl+NA"    = "#90A9B5",
  "siNAPRT+NA"   = "#A95458",
  "siNAPRT+SRT"  = "#3F6694",
  "siCtrl+SRT"   = "#9DB1C9",
  "siCtrl+Ex527" = "#76598F"
)

DISPLAY <- c(
  "Ctrl"         = "Control",
  "siCtrl"       = "siCtrl",
  "siNAPRT"      = "siNAPRT",
  "siCtrl+NMN"   = "siCtrl + NMN",
  "siNAPRT+NMN"  = "siNAPRT + NMN",
  "siCtrl+NAM"   = "siCtrl + NAM",
  "siNAPRT+NAM"  = "siNAPRT + NAM",
  "siCtrl+NA"    = "siCtrl + NA",
  "siNAPRT+NA"   = "siNAPRT + NA",
  "siNAPRT+SRT"  = "siNAPRT + SRT2104",
  "siCtrl+SRT"   = "siCtrl + SRT2104",
  "siCtrl+Ex527" = "siCtrl + EX527"
)

PANEL_TITLE <- c(
  "NAPRT-qpcr"     = "NAPRT mRNA",
  "NAPRT-WB"       = "NAPRT protein",
  "NAPRT-activity" = "NAPRT activity",
  "NAPRT-NAD"      = "Cellular NAD+",
  "rescue-NAD"     = "NAD+ content",
  "rescue-SIRT1"   = "SIRT1 activity",
  "sirt1-activity" = "SIRT1 activity",
  "sirt1-wb"       = "SIRT1 protein",
  "sirt1-wb2"      = "p-CREB/CREB",
  "sirt1-star"     = "Star mRNA",
  "sirt1-Cyp11a1"  = "Cyp11a1 mRNA",
  "sirt1-P"        = "Progesterone",
  "sirt1-cck8"     = "CCK-8 metabolic activity"
)

YLABEL_OVERRIDE <- c(
  "NAPRT-qpcr"     = "Relative expression",
  "NAPRT-WB"       = "Relative abundance",
  "NAPRT-activity" = "NAPRT activity (IU/mg protein)",
  "NAPRT-NAD"      = "NAD+ (pmol/10^4 cells)",
  "rescue-NAD"     = "NAD+ (nmol/10^4 cells)",
  "rescue-SIRT1"   = "SIRT1 activity (U/g protein)",
  "sirt1-activity" = "SIRT1 activity (U/g protein)",
  "sirt1-wb"       = "Relative abundance",
  "sirt1-wb2"      = "p-CREB/CREB",
  "sirt1-star"     = "Relative expression",
  "sirt1-Cyp11a1"  = "Relative expression",
  "sirt1-P"        = "Progesterone (pmol/L)",
  "sirt1-cck8"     = "CCK-8 signal"
)

theme_cell <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.65, colour = "#222222"),
      axis.ticks = element_line(linewidth = 0.55, colour = "#222222"),
      axis.ticks.length = grid::unit(1.7, "mm"),
      axis.text = element_text(colour = "#222222"),
      axis.title = element_text(colour = "#222222"),
      plot.title = element_text(
        face = "bold", size = base_size + 1.2,
        hjust = 0, margin = margin(b = 6)
      ),
      plot.margin = margin(7, 10, 7, 7),
      legend.title = element_blank(),
      legend.key.height = grid::unit(3.3, "mm"),
      legend.key.width = grid::unit(3.3, "mm")
    )
}

save_pdf <- function(plot, filename, width, height) {
  ggsave(
    filename = file.path(out_dir, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white",
    limitsize = FALSE
  )
}

read_sheet_long <- function(sheet) {
  input <- sd_block(cell_blocks[[sheet]])
  names(input)[1] <- "Group"
  input <- tidyr::pivot_longer(input,-Group,names_to="Replicate",values_to="Value")
  input <- input[is.finite(input$Value), ]
  input$Group <- dplyr::recode(input$Group, "Control" = "Ctrl", .default = input$Group)
  groups <- unique(input$Group)
  counts <- table(input$Group)
  mat <- matrix(NA_real_, nrow = max(counts), ncol = length(groups))
  for (j in seq_along(groups)) {
    vals <- input$Value[input$Group == groups[j]]
    mat[seq_along(vals), j] <- vals
  }
  raw <- as.data.frame(rbind(cell_units[[sheet]], groups, mat), stringsAsFactors = FALSE)
  if (nrow(raw) < 3) stop("Sheet has fewer than three rows: ", sheet)
  y_label <- as.character(raw[[1]][1])
  headers <- trimws(as.character(unlist(raw[2, ], use.names = FALSE)))
  keep <- which(!is.na(headers) & nzchar(headers))
  if (!length(keep)) stop("No group headers in row 2: ", sheet)
  groups <- headers[keep]

  normalize_group <- function(x) {
    x <- gsub("[[:space:]]+", "", x)
    x <- gsub("＋", "+", x, fixed = TRUE)
    aliases <- c(
      "NC" = "siCtrl", "NC+DMSO" = "siCtrl",
      "siCtrl+DMSO" = "siCtrl", "siRNA" = "siNAPRT",
      "siRNA+DMSO" = "siNAPRT", "siNAPRT+DMSO" = "siNAPRT",
      "NC+SRT2104" = "siCtrl+SRT", "NC+SRT" = "siCtrl+SRT",
      "siCtrl+SRT2104" = "siCtrl+SRT",
      "siRNA+SRT2104" = "siNAPRT+SRT", "siRNA+SRT" = "siNAPRT+SRT",
      "siNAPRT+SRT2104" = "siNAPRT+SRT",
      "NC+EX527" = "siCtrl+Ex527", "NC+Ex527" = "siCtrl+Ex527",
      "siCtrl+EX527" = "siCtrl+Ex527"
    )
    hit <- match(tolower(x), tolower(names(aliases)))
    x[!is.na(hit)] <- unname(aliases[hit[!is.na(hit)]])
    x
  }
  groups <- normalize_group(groups)
  unknown <- setdiff(groups, names(COL))
  if (length(unknown)) stop("Unknown groups in ", sheet, ": ", paste(unknown, collapse = ", "))
  if (anyDuplicated(groups)) stop("Duplicate group columns after name mapping: ", sheet)
  dat <- raw[-c(1, 2), keep, drop = FALSE]
  names(dat) <- groups

  dat[] <- lapply(dat, function(x) {
    txt <- trimws(as.character(x))
    val <- suppressWarnings(as.numeric(txt))
    bad <- !is.na(txt) & nzchar(txt) & !is.finite(val)
    if (any(bad)) stop("Non-numeric measurement in ", sheet, ": ", paste(unique(txt[bad]), collapse = ", "))
    val
  })
  long <- dat |>
    tidyr::pivot_longer(dplyr::everything(), names_to = "group", values_to = "value") |>
    dplyr::mutate(group = factor(group, levels = names(COL))) |>
    dplyr::filter(is.finite(value)) |>
    droplevels()
  counts <- table(long$group)
  if (length(counts) < 2 || any(counts < 2))
    stop("At least two groups and two independent replicates per group are required: ", sheet)
  if (sheet == "sirt1-cck8") {

    if (!is.na(y_label) && nzchar(trimws(y_label)))
      YLABEL_OVERRIDE["sirt1-cck8"] <<- y_label
  }

  list(y_label = y_label, data = long)
}

cmp_part1 <- list(
  c("siCtrl", "siNAPRT"),
  c("Ctrl", "siNAPRT")
)

cmp_part2 <- list(
  c("siCtrl", "siNAPRT"),
  c("siNAPRT", "siNAPRT+NMN"),
  c("siNAPRT", "siNAPRT+NAM"),
  c("siNAPRT", "siNAPRT+NA"),
  c("siCtrl+NA", "siNAPRT+NA"),
  c("siCtrl+NAM", "siNAPRT+NAM"),
  c("siCtrl+NMN", "siNAPRT+NMN")
)

cmp_part3 <- list(
  c("siCtrl", "siNAPRT"),
  c("siCtrl", "siCtrl+SRT"),
  c("siCtrl", "siCtrl+Ex527"),
  c("siNAPRT", "siNAPRT+SRT"),
  c("siNAPRT+SRT", "siCtrl+SRT")
)

get_p_table <- function(df, comps, sheet_name) {
  lev <- levels(df$group)
  comps <- comps[vapply(comps, function(z) all(z %in% lev), logical(1))]

  if (!length(comps)) stop("No planned comparisons match sheet: ", sheet_name)
  fit <- lm(value ~ group, data = df)
  emm <- emmeans::emmeans(fit, ~ group)

  make_vec <- function(pair) {
    v <- rep(0, length(lev))
    v[match(pair[1], lev)] <- 1
    v[match(pair[2], lev)] <- -1
    v
  }

  contrast_list <- lapply(comps, make_vec)
  names(contrast_list) <- vapply(comps, paste, collapse = " vs ", FUN.VALUE = character(1))

  contrast_test <- emmeans::contrast(emm, method = contrast_list)
  emmeans_bh <- as.data.frame(
    summary(contrast_test, adjust = "BH")
  )$p.value

  as.data.frame(summary(contrast_test, adjust = "none")) |>
    dplyr::mutate(
      sheet = sheet_name,
      group1 = vapply(strsplit(contrast, " vs ", fixed = TRUE), `[`, "", 1),
      group2 = vapply(strsplit(contrast, " vs ", fixed = TRUE), `[`, "", 2),
      p_raw = p.value,
      p_BH = stats::p.adjust(p_raw, method = "BH"),
      p_BH_emmeans = emmeans_bh,
      BH_check_difference = p_BH - p_BH_emmeans,
      label = dplyr::case_when(
        p_BH < 0.001 ~ "***",
        p_BH < 0.01  ~ "**",
        p_BH < 0.05  ~ "*",
        TRUE            ~ "ns"
      )
    ) |>
    dplyr::rename(df_residual = df) |>
    dplyr::select(
      sheet, group1, group2,
      estimate, SE, df_residual,
      p_raw, p_BH, p_BH_emmeans, BH_check_difference, label
    )
}

prepare_brackets <- function(stats_df, df, show_ns = FALSE) {
  out <- stats_df
  if (!show_ns) out <- dplyr::filter(out, p_BH < 0.05)
  if (nrow(out) == 0) return(out)

  group_levels <- levels(df$group)
  ymax <- max(df$value, na.rm = TRUE)
  ymin <- min(c(0, df$value), na.rm = TRUE)
  span <- ymax - ymin

  out |>
    dplyr::mutate(
      x1 = match(group1, group_levels),
      x2 = match(group2, group_levels),
      y = ymax + span * (0.13 + 0.13 * (dplyr::row_number() - 1)),
      tick = span * 0.025
    )
}

add_brackets <- function(p, bracket_df) {
  if (nrow(bracket_df) == 0) return(p)

  p +
    geom_segment(
      data = bracket_df,
      aes(x = x1, xend = x2, y = y, yend = y),
      inherit.aes = FALSE, linewidth = 0.55, colour = "#303030"
    ) +
    geom_segment(
      data = bracket_df,
      aes(x = x1, xend = x1, y = y, yend = y - tick),
      inherit.aes = FALSE, linewidth = 0.55, colour = "#303030"
    ) +
    geom_segment(
      data = bracket_df,
      aes(x = x2, xend = x2, y = y, yend = y - tick),
      inherit.aes = FALSE, linewidth = 0.55, colour = "#303030"
    ) +
    geom_text(
      data = bracket_df,
      aes(x = (x1 + x2) / 2, y = y + tick * 0.45, label = label),
      inherit.aes = FALSE, size = 3.1, fontface = "bold", vjust = 0
    )
}

plot_validation <- function(df, sheet, stats_df) {
  title_text <- unname(PANEL_TITLE[sheet])
  y_text <- unname(YLABEL_OVERRIDE[sheet])
  bracket_df <- prepare_brackets(stats_df, df)

  mean_upper <- df |>
    dplyr::group_by(group) |>
    dplyr::summarise(top = mean(value) + sd(value) / sqrt(dplyr::n()), .groups = "drop")
  upper <- max(c(df$value, mean_upper$top, bracket_df$y + bracket_df$tick * 2), na.rm = TRUE)
  lower <- min(c(0, df$value), na.rm = TRUE)

  p <- ggplot(df, aes(x = group, y = value, colour = group)) +
    stat_summary(
      aes(fill = group),
      fun = mean, geom = "bar",
      width = 0.58, colour = NA, alpha = 0.42
    ) +
    stat_summary(
      fun = mean, geom = "bar",
      width = 0.58, fill = NA, linewidth = 0.7
    ) +
    geom_point(
      position = position_jitter(width = 0.075, height = 0, seed = 2026),
      size = 1.65, shape = 16, alpha = 0.72
    ) +
    stat_summary(
      fun.data = mean_se, geom = "errorbar",
      width = 0.15, linewidth = 0.75
    ) +
    scale_fill_manual(values = COL, drop = FALSE) +
    scale_colour_manual(values = COL, drop = FALSE) +
    scale_x_discrete(labels = DISPLAY) +
    scale_y_continuous(
      limits = c(0, upper * 1.04),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(x = NULL, y = y_text, title = title_text) +
    theme_cell(9) +
    theme(
      axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1),
      legend.position = "none"
    )

  add_brackets(p, bracket_df)
}

plot_bypass <- function(df, sheet, stats_df) {
  pairs <- tibble::tribble(
    ~substrate, ~control_group, ~kd_group,
    "Vehicle", "siCtrl",     "siNAPRT",
    "NMN",     "siCtrl+NMN", "siNAPRT+NMN",
    "NAM",     "siCtrl+NAM", "siNAPRT+NAM",
    "NA",      "siCtrl+NA",  "siNAPRT+NA"
  )

  raw_plot <- df |>
    dplyr::mutate(
      substrate = dplyr::case_when(
        group %in% c("siCtrl", "siNAPRT") ~ "Vehicle",
        grepl("NMN", group) ~ "NMN",
        grepl("NAM", group) ~ "NAM",
        grepl("\\+NA$", group) ~ "NA",
        TRUE ~ NA_character_
      ),
      genotype = factor(
        ifelse(grepl("siNAPRT", group), "siNAPRT", "siCtrl"),
        levels = c("siCtrl", "siNAPRT")
      ),
      substrate = factor(substrate, levels = c("Vehicle", "NMN", "NAM", "NA"))
    )

  within_stats <- pairs |>
    dplyr::mutate(
      substrate = factor(substrate, levels = c("Vehicle", "NMN", "NAM", "NA"))
    ) |>
    dplyr::mutate(
      label = vapply(seq_len(n()), function(i) {
        z <- stats_df |>
          dplyr::filter(
            (group1 == control_group[i] & group2 == kd_group[i]) |
              (group2 == control_group[i] & group1 == kd_group[i])
          )
        if (nrow(z) == 0 || z$p_BH[1] >= 0.05) "" else z$label[1]
      }, character(1))
    )

  y_max <- max(df$value, na.rm = TRUE)
  y_min <- min(df$value, na.rm = TRUE)
  span <- y_max - y_min

  rescue_stats <- stats_df |>
    dplyr::filter(
      group1 == "siNAPRT",
      group2 %in% c("siNAPRT+NMN", "siNAPRT+NAM", "siNAPRT+NA"),
      p_BH < 0.05
    ) |>
    dplyr::mutate(
      x1 = 1,
      x2 = match(group2, c("siNAPRT", "siNAPRT+NMN", "siNAPRT+NAM", "siNAPRT+NA")),
      y = y_max + span * (0.16 + 0.14 * (dplyr::row_number() - 1)),
      tick = span * 0.025
    )

  upper <- max(c(y_max + span * 0.10, rescue_stats$y + span * 0.08), na.rm = TRUE)

  p <- ggplot() +
    annotate(
      "rect", xmin = 1.55, xmax = 3.45, ymin = -Inf, ymax = Inf,
      fill = "#EDF3F6", colour = NA
    ) +
    stat_summary(
      data = raw_plot,
      aes(x = substrate, y = value, group = genotype, fill = genotype),
      fun = mean, geom = "bar",
      position = position_dodge(width = 0.68),
      width = 0.58, colour = NA, alpha = 0.45
    ) +
    stat_summary(
      data = raw_plot,
      aes(x = substrate, y = value, group = genotype, colour = genotype),
      fun = mean, geom = "bar",
      position = position_dodge(width = 0.68),
      width = 0.58, fill = NA, linewidth = 0.7
    ) +
    geom_point(
      data = raw_plot,
      aes(x = substrate, y = value, colour = genotype, group = genotype),
      position = position_jitterdodge(
        jitter.width = 0.07, jitter.height = 0,
        dodge.width = 0.68, seed = 2026
      ),
      size = 1.55, alpha = 0.72
    ) +
    stat_summary(
      data = raw_plot,
      aes(x = substrate, y = value, group = genotype, colour = genotype),
      fun.data = mean_se, geom = "errorbar",
      position = position_dodge(width = 0.68),
      width = 0.10, linewidth = 0.7
    ) +
    geom_text(
      data = within_stats,
      aes(x = as.numeric(substrate), y = y_max + span * 0.055, label = label),
      size = 3.0, fontface = "bold"
    ) +
    scale_fill_manual(
      values = c(
        "siCtrl" = unname(COL["siCtrl"]),
        "siNAPRT" = unname(COL["siNAPRT"])
      ),
      labels = c(
        "siCtrl" = "siCtrl (control siRNA)",
        "siNAPRT" = "siNAPRT (NAPRT knockdown)"
      )
    ) +
    scale_colour_manual(
      values = c(
        "siCtrl" = unname(COL["siCtrl"]),
        "siNAPRT" = unname(COL["siNAPRT"])
      ),
      labels = c(
        "siCtrl" = "siCtrl (control siRNA)",
        "siNAPRT" = "siNAPRT (NAPRT knockdown)"
      )
    ) +
    scale_y_continuous(
      limits = c(0, upper + span * 0.04),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = NULL,
      y = unname(YLABEL_OVERRIDE[sheet]),
      title = unname(PANEL_TITLE[sheet])
    ) +
    theme_cell(9) +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "left",
      legend.box.just = "left",
      legend.text = element_text(size = 8),
      legend.margin = margin(t = -3, r = 0, b = 2, l = 0)
    ) +
    guides(
      fill = guide_legend(override.aes = list(alpha = 0.6)),
      colour = "none"
    )

  if (nrow(rescue_stats) > 0) {
    p <- p +
      geom_segment(
        data = rescue_stats,
        aes(x = x1 + 0.17, xend = x2 + 0.17, y = y, yend = y),
        linewidth = 0.5, colour = "#303030"
      ) +
      geom_segment(
        data = rescue_stats,
        aes(x = x1 + 0.17, xend = x1 + 0.17, y = y, yend = y - tick),
        linewidth = 0.5, colour = "#303030"
      ) +
      geom_segment(
        data = rescue_stats,
        aes(x = x2 + 0.17, xend = x2 + 0.17, y = y, yend = y - tick),
        linewidth = 0.5, colour = "#303030"
      ) +
      geom_text(
        data = rescue_stats,
        aes(x = (x1 + x2) / 2 + 0.17, y = y + tick * 0.5, label = label),
        size = 3.0, fontface = "bold", vjust = 0
      )
  }

  p
}

plot_mechanism <- function(df, sheet, stats_df) {
  bracket_df <- prepare_brackets(stats_df, df)
  mean_upper <- df |>
    dplyr::group_by(group) |>
    dplyr::summarise(top = mean(value) + sd(value) / sqrt(dplyr::n()), .groups = "drop")
  upper <- max(c(df$value, mean_upper$top, bracket_df$y + bracket_df$tick * 2), na.rm = TRUE)
  lower <- min(c(0, df$value), na.rm = TRUE)

  p <- ggplot(df, aes(x = group, y = value, colour = group)) +
    stat_summary(
      aes(fill = group),
      fun = mean, geom = "bar",
      width = 0.58, colour = NA, alpha = 0.42
    ) +
    stat_summary(
      fun = mean, geom = "bar",
      width = 0.58, fill = NA, linewidth = 0.7
    ) +
    geom_point(
      position = position_jitter(width = 0.07, height = 0, seed = 2026),
      size = 1.55, alpha = 0.72
    ) +
    stat_summary(
      fun.data = mean_se, geom = "errorbar",
      width = 0.13, linewidth = 0.75
    ) +
    scale_fill_manual(values = COL, drop = FALSE) +
    scale_colour_manual(values = COL, drop = FALSE) +
    scale_x_discrete(labels = DISPLAY) +
    scale_y_continuous(
      limits = c(0, upper * 1.03),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = NULL,
      y = unname(YLABEL_OVERRIDE[sheet]),
      title = unname(PANEL_TITLE[sheet])
    ) +
    theme_cell(9) +
    theme(
      axis.text.x = element_text(angle = 38, hjust = 1, vjust = 1, size = 7.5),
      legend.position = "none"
    )

  add_brackets(p, bracket_df)
}

all_stats <- list()
all_raw <- list()
all_summary <- list()
collect_data <- function(obj, s) {
  all_raw[[s]] <<- dplyr::mutate(obj$data, sheet = s)
  all_summary[[s]] <<- obj$data |>
    dplyr::group_by(group) |>
    dplyr::summarise(n = dplyr::n(), mean = mean(value), SD = sd(value),
                     SEM = SD / sqrt(n), .groups = "drop") |>
    dplyr::mutate(sheet = s)
}
if (!file.exists(file_path)) stop("Input workbook not found: ", file_path)
cell_blocks <- c("NAPRT-qpcr" = "Figure5_8", "NAPRT-WB" = "Figure5_16", "NAPRT-activity" = "Figure5_24",
  "NAPRT-NAD" = "Figure5_32", "rescue-NAD" = "Figure5_40", "rescue-SIRT1" = "Figure5_53",
  "sirt1-activity" = "Figure5_66", "sirt1-wb" = "Figure5_76", "sirt1-wb2" = "Figure5_86",
  "sirt1-star" = "Figure5_96", "sirt1-Cyp11a1" = "Figure5_106", "sirt1-P" = "Figure5_116", "sirt1-cck8" = "FigureS8_1")
cell_units <- c("NAPRT-qpcr" = "Relative NAPRT expression", "NAPRT-WB" = "NAPRT abundance",
  "NAPRT-activity" = "NAPRT activity (IU/mg)", "NAPRT-NAD" = "NAD+ (pmol/10^4 cells)",
  "rescue-NAD" = "NAD+ (nmol/10^4 cells)", "rescue-SIRT1" = "SIRT1 activity (U/g protein)",
  "sirt1-activity" = "SIRT1 activity (U/g protein)", "sirt1-wb" = "SIRT1 abundance", "sirt1-wb2" = "p-CREB/CREB",
  "sirt1-star" = "Relative Star expression", "sirt1-Cyp11a1" = "Relative Cyp11a1 expression",
  "sirt1-P" = "Progesterone (pmol/L)", "sirt1-cck8" = "Relative cell viability")
cell_outputs <- c("NAPRT-qpcr" = "Figure5D_NAPRT_mRNA", "NAPRT-WB" = "Figure5D_NAPRT_protein",
  "NAPRT-activity" = "Figure5D_NAPRT_activity", "NAPRT-NAD" = "Figure5E_NAD",
  "rescue-NAD" = "Figure5F_precursor_NAD", "rescue-SIRT1" = "Figure5G_precursor_SIRT1",
  "sirt1-activity" = "Figure5I_SIRT1_activity", "sirt1-wb" = "Figure5J_SIRT1_protein",
  "sirt1-wb2" = "Figure5K_pCREB_CREB", "sirt1-star" = "Figure5M_Star", "sirt1-Cyp11a1" = "Figure5N_Cyp11a1",
  "sirt1-P" = "Figure5O_progesterone", "sirt1-cck8" = "FigureS8A_CCK8")
part1_sheets <- grep("^NAPRT", names(cell_blocks), value = TRUE)
part2_sheets <- grep("^rescue", names(cell_blocks), value = TRUE)
part3_sheets <- grep("^sirt1", names(cell_blocks), value = TRUE)
for (s in part1_sheets) {
  obj <- read_sheet_long(s)
  collect_data(obj, s)
  st <- get_p_table(obj$data, cmp_part1, s)
  all_stats[[s]] <- st

  p <- plot_validation(obj$data, s, st)
  save_pdf(p, cell_outputs[[s]], width = 3.35, height = 3.25)
}

for (s in part2_sheets) {
  obj <- read_sheet_long(s)
  collect_data(obj, s)
  st <- get_p_table(obj$data, cmp_part2, s)
  all_stats[[s]] <- st

  p <- plot_bypass(obj$data, s, st)
  save_pdf(p, cell_outputs[[s]], width = 6.55, height = 3.15)
}

for (s in part3_sheets) {
  obj <- read_sheet_long(s)
  collect_data(obj, s)
  st <- get_p_table(obj$data, cmp_part3, s)
  all_stats[[s]] <- st

  p <- plot_mechanism(obj$data, s, st)
  save_pdf(p, cell_outputs[[s]], width = 3.8, height = 3.35)
}

final_stats <- dplyr::bind_rows(all_stats)

})
