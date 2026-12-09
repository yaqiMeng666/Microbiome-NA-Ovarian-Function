# Figure 4A–D; Figure S7A–E
local({
source("Source_data_reader.R", local = TRUE)
set.seed(20260930)
required_packages <- c("readxl", "tidyverse", "ggplot2", "ggpubr", "ggrepel",
 "multcompView", "scales", "cowplot")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(ggplot2)
  library(ggpubr)
  library(ggrepel)
  library(multcompView)
  library(scales)
  library(grid)
})

file_path <- prepare_ovarian()
output_dir <- output_folder("Figure4_S7")
if (!file.exists(file_path)) stop("Input workbook not found: ", file_path)
transcriptome_dir <- Sys.getenv("RESULT5_TRANSCRIPT", file.path(output_dir, "transcript", "upload"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write_table <- function(x, name) invisible(NULL)
stat_tables <- list()

group_order <- c("Control", "Bt", "Niacin", "Bt+NA", "B420", "Bt+B420")

group_labels <- c(
  "Control" = "Control",
  "Bt" = "Bt",
  "Niacin" = "NA",
  "Bt+NA" = "Bt+NA",
  "B420" = "B420",
  "Bt+B420" = "Bt+B420"
)

group_colors <- c(
  "Control" = "#A4A8AC",
  "Bt" = "#CB5748",
  "Niacin" = "#91B7D8",
  "Bt+NA" = "#2F6597",
  "B420" = "#B8A9D0",
  "Bt+B420" = "#73528A"
)

pathway_colors <- c(
  "GO-BP" = "#B74E48",
  "GO-CC" = "#527FA5",
  "GO-MF" = "#5D8C72",
  "GO" = "#96739E"
)

theme_cell <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.65, colour = "#222222"),
      axis.ticks = element_line(linewidth = 0.55, colour = "#222222"),
      plot.title = element_text(face = "bold", size = rel(1.05), hjust = 0),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = rel(0.92)),
      legend.title = element_blank(),
      legend.key.height = unit(0.35, "cm"),
      legend.key.width = unit(0.45, "cm")
    )
}

save_pdf <- function(plot, filename, width, height) {
  full_path <- file.path(output_dir, paste0(filename, ".pdf"))
  ggsave(
    filename = full_path,
    plot = plot,
    device = cairo_pdf,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
  message("Saved: ", full_path)
}

add_figure_heading <- function(plot, title, subtitle = NULL,
                               title_size = 12, subtitle_size = 8.5) {
  heading <- if (is.null(subtitle)) {
    text_grob(
      title,
      face = "bold", size = title_size,
      hjust = 0, x = 0.01
    )
  } else {
    ggarrange(
      text_grob(
        title,
        face = "bold", size = title_size,
        hjust = 0, x = 0.01
      ),
      text_grob(
        subtitle,
        color = "#666666", size = subtitle_size,
        hjust = 0, x = 0.01
      ),
      ncol = 1,
      heights = c(1, 0.72)
    )
  }

  ggarrange(
    heading, plot,
    ncol = 1,
    heights = if (is.null(subtitle)) c(0.10, 1) else c(0.16, 1),
    align = "v"
  )
}

read_sheet_data <- function(sheet) {
  if (!sheet %in% readxl::excel_sheets(file_path)) stop("Missing worksheet: ", sheet)
  raw <- read_excel(file_path, sheet = sheet, col_names = FALSE)
  if (nrow(raw) < 3) stop("Worksheet requires unit row, group row, and data: ", sheet)

  unit <- as.character(raw[[1]][1])
  dat <- raw[-c(1, 2), , drop = FALSE]
  colnames(dat) <- as.character(unlist(raw[2, ]))
  colnames(dat)[colnames(dat) == "NA"] <- "Niacin"
  if (anyDuplicated(colnames(dat)) || !all(colnames(dat) %in% group_order)) stop("Expected unique recognized group columns in: ", sheet)

  for (column in names(dat)) {
    values <- as.character(dat[[column]])
    parsed <- suppressWarnings(as.numeric(values))
    bad <- !is.na(values) & nzchar(trimws(values)) & is.na(parsed)
    if (any(bad)) stop("Nonnumeric nonblank measurement in ", sheet, ": ", column)
  }
  dat_long <- dat %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric)) %>%
    dplyr::mutate(Sample = dplyr::row_number()) %>%
    pivot_longer(
      cols = -Sample,
      names_to = "Group",
      values_to = "Value"
    ) %>%
    dplyr::filter(!is.na(Value), Group %in% group_order) %>%
    dplyr::mutate(Group = factor(Group, levels = group_order))

  if (any(table(droplevels(dat_long$Group)) < 2)) stop("At least two valid replicates per group required: ", sheet)
  if (any(!is.finite(dat_long$Value))) stop("Nonfinite data in: ", sheet)
  dat_long <- droplevels(dat_long)
  fit <- aov(Value ~ Group, data = dat_long)
  tuk <- as.data.frame(TukeyHSD(fit)$Group) %>% rownames_to_column("Contrast")
  stat_tables[[sheet]] <<- list(
    raw = dat_long %>% dplyr::mutate(Endpoint = sheet, Unit = unit),
    summary = dat_long %>% dplyr::group_by(Group) %>% dplyr::summarise(n = dplyr::n(), sd = stats::sd(Value), mean = base::mean(Value), sem = sd/sqrt(n), .groups = "drop") %>% dplyr::mutate(Endpoint = sheet, Unit = unit),
    anova = as.data.frame(summary(fit)[[1]]) %>% rownames_to_column("Term") %>% dplyr::mutate(Endpoint = sheet),
    tukey = tuk %>% dplyr::mutate(Endpoint = sheet, Method = "One-way ANOVA; Tukey HSD, all pairwise comparisons"))

  for (kind in names(stat_tables[[sheet]])) invisible(NULL)
  list(data = dat_long, unit = unit)
}

get_letters <- function(dat) {
  dat <- dat %>% droplevels()
  fit <- aov(Value ~ Group, data = dat)
  tuk <- TukeyHSD(fit)
  letters <- multcompView::multcompLetters4(fit, tuk)

  letter_df <- tibble(
    Group = names(letters$Group$Letters),
    Letter = unname(letters$Group$Letters)
  ) %>%
    dplyr::mutate(Group = factor(Group, levels = group_order))

  data_range <- diff(range(dat$Value, na.rm = TRUE))
  if (!is.finite(data_range) || data_range == 0) data_range <- 1

  common_label_y <- max(dat$Value, na.rm = TRUE) + 0.12 * data_range

  letter_df %>%
    dplyr::mutate(label_y = common_label_y)
}

mean_sem <- function(x) {
  tibble(
    mean = mean(x, na.rm = TRUE),
    sem = sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
  )
}

metabolite_key <- tribble(
  ~Tissue, ~Analyte, ~Sheet,
  "Colon", "NA",  "Colonic Niacin",
  "Colon", "NAM", "Colonic NAM",
  "Blood", "NA",  "Blood Niacin",
  "Blood", "NAM", "Blood NAM",
  "Ovary", "NA",  "Ovarian Niacin",
  "Ovary", "NAM", "Ovarian NAM"
)

metabolite_data <- pmap_dfr(
  metabolite_key,
  function(Tissue, Analyte, Sheet) {
    dat <- read_sheet_data(Sheet)$data
    control_mean <- dat %>%
      dplyr::filter(Group == "Control") %>%
      dplyr::summarise(x = mean(Value, na.rm = TRUE)) %>%
      dplyr::pull(x)

    if (!is.finite(control_mean) || control_mean <= 0) stop("Positive Control mean required: ", Sheet)
    dat %>%
      dplyr::mutate(
        Tissue = factor(
          Tissue,
          levels = c("Colon", "Blood", "Ovary")
        ),
        Analyte = factor(Analyte, levels = c("NA", "NAM")),
        Relative = Value / control_mean
      )
  }
)

metabolite_summary <- metabolite_data %>%
  dplyr::group_by(Tissue, Analyte, Group) %>%
  dplyr::summarise(
    mean = mean(Relative, na.rm = TRUE),
    sem = sd(Relative, na.rm = TRUE) / sqrt(sum(!is.na(Relative))),
    .groups = "drop"
  )

metabolite_letters <- metabolite_data %>%
  dplyr::group_by(Tissue, Analyte) %>%
  dplyr::group_modify(
    ~get_letters(.x %>% dplyr::select(Group, Value)) %>%
      dplyr::select(Group, Letter)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(
    metabolite_summary,
    by = c("Tissue", "Analyte", "Group")
  ) %>%
  dplyr::group_by(Tissue, Analyte) %>%
  dplyr::mutate(
    panel_range = diff(range(c(mean - sem, mean + sem), na.rm = TRUE)),
    panel_range = dplyr::if_else(
      is.finite(panel_range) & panel_range > 0,
      panel_range,
      0.1
    ),
    label_x = mean + sem + 0.055 * panel_range
  ) %>%
  dplyr::ungroup()

panel_background <- expand_grid(
  Tissue = factor(
    c("Colon", "Blood", "Ovary"),
    levels = c("Colon", "Blood", "Ovary")
  ),
  Analyte = factor(c("NA", "NAM"), levels = c("NA", "NAM"))
) %>%
  dplyr::mutate(
    xmin = -Inf, xmax = Inf,
    ymin = -Inf, ymax = Inf,
    panel_fill = dplyr::if_else(Analyte == "NA", "#EEF5FA", "#F8F1F6")
  )

panel_B <- ggplot(
  metabolite_summary,
  aes(x = mean, y = Group)
) +
  geom_rect(
    data = panel_background,
    aes(
      xmin = xmin, xmax = xmax,
      ymin = ymin, ymax = ymax,
      fill = panel_fill
    ),
    inherit.aes = FALSE,
    colour = NA,
    show.legend = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(
    xintercept = 1,
    linetype = "22", linewidth = 0.6,
    colour = "#A8A8A8"
  ) +

  geom_point(
    data = metabolite_data,
    aes(x = Relative, y = Group),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0,
      height = 0.075,
      seed = 2026
    ),
    shape = 16,
    size = 0.9,
    alpha = 0.22,
    colour = "#708995"
  ) +
  geom_errorbar(
    aes(xmin = mean - sem, xmax = mean + sem),
    orientation = "y",
    width = 0.28,
    linewidth = 0.72,
    colour = "#123344"
  ) +
  geom_point(
    shape = 21,
    size = 3.6,
    stroke = 0.9,
    fill = "white",
    colour = "#123344"
  ) +
  geom_text(
    data = metabolite_letters,
    aes(x = label_x, y = Group, label = Letter),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.1,
    fontface = "bold",
    colour = "#222222"
  ) +
  facet_grid(
    rows = vars(Tissue),
    cols = vars(Analyte),
    scales = "free_x",
    labeller = labeller(
      Tissue = c(
        "Colon" = "Colon contents",
        "Blood" = "Circulation",
        "Ovary" = "Ovary"
      )
    )
  ) +
  scale_y_discrete(
    limits = rev(group_order),
    labels = group_labels,
    drop = FALSE
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.07, 0.22))
  ) +
  labs(
    x = "Relative concentration (Control mean = 1)",
    y = NULL
  ) +
  theme_cell(9) +
  theme(
    axis.text.y = element_text(face = "bold", size = 7.8),
    axis.title.x = element_text(size = 8.5),
    panel.spacing.x = unit(0.42, "cm"),
    panel.spacing.y = unit(0.35, "cm"),
    strip.text.x = element_text(size = 10, face = "bold"),
    strip.text.y = element_text(
      size = 9,
      face = "bold",
      angle = 0,
      margin = margin(l = 5, r = 5)
    ),
    strip.background = element_rect(
      fill = "#F2F2F2",
      colour = NA
    ),
    plot.margin = margin(5, 8, 5, 5)
  )

save_pdf(
  panel_B,
  "Figure4A_relative_NA_NAM",
  width = 7.4,
  height = 8.2
)

nad_key <- tribble(
  ~Endpoint, ~Sheet,
  "NAD+", "Ovarian NAD+",
  "NADH", "Ovarian NADH",
  "NAD+/NADH", "Ratio of NAD+-NADH"
)

nad_pool_data <- dplyr::bind_rows(
  read_sheet_data("Ovarian NAD+")$data %>% dplyr::mutate(Metabolite = "NAD+"),
  read_sheet_data("Ovarian NADH")$data %>% dplyr::mutate(Metabolite = "NADH")
) %>%
  dplyr::mutate(
    Metabolite = factor(Metabolite, levels = c("NADH", "NAD+")),
    Group = factor(Group, levels = group_order)
  )

nad_pool_summary <- nad_pool_data %>%
  dplyr::group_by(Group, Metabolite) %>%
  dplyr::summarise(mean = mean(Value, na.rm = TRUE), .groups = "drop")

nad_pool_plot <- ggplot(
  nad_pool_summary,
  aes(x = mean, y = Group, fill = Metabolite)
) +
  geom_col(width = 0.64, colour = "white", linewidth = 0.6) +
  scale_fill_manual(
    values = c("NADH" = "#D7E2E9", "NAD+" = "#4D7FA3"),
    breaks = c("NAD+", "NADH")
  ) +
  scale_y_discrete(
    limits = rev(group_order),
    labels = group_labels,
    drop = FALSE
  ) +
  labs(
    title = "Ovarian NAD pool",
    x = "Mean concentration (nmol/g tissue)",
    y = NULL
  ) +
  theme_cell(9) +
  theme(
    axis.text.y = element_text(face = "bold", colour = "black"),
    legend.position = "top",
    legend.text = element_text(size = 8),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ratio_res <- read_sheet_data("Ratio of NAD+-NADH")
ratio_data <- ratio_res$data
ratio_stats <- ratio_data %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    mean = mean(Value, na.rm = TRUE),
    sem = sd(Value, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  )
ratio_letters <- get_letters(ratio_data) %>%
  dplyr::left_join(ratio_stats, by = "Group") %>%
  dplyr::mutate(
    data_range = diff(range(c(mean - sem, mean + sem), na.rm = TRUE)),
    data_range = dplyr::if_else(
      is.finite(data_range) & data_range > 0,
      data_range,
      0.1
    ),
    label_x = mean + sem + 0.06 * data_range
  )

ratio_plot <- ggplot(ratio_stats, aes(x = mean, y = Group)) +

  geom_point(
    data = ratio_data,
    aes(x = Value, y = Group),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0,
      height = 0.075,
      seed = 2026
    ),
    shape = 16,
    size = 0.9,
    alpha = 0.22,
    colour = "#708995"
  ) +

  geom_errorbar(
    aes(xmin = mean - sem, xmax = mean + sem),
    orientation = "y",
    width = 0.28,
    linewidth = 0.72,
    colour = "#123344"
  ) +

  geom_point(
    shape = 21,
    size = 3.6,
    stroke = 0.9,
    fill = "white",
    colour = "#123344"
  ) +
  geom_text(
    data = ratio_letters,
    aes(x = label_x, y = Group, label = Letter),
    inherit.aes = FALSE,
    hjust = 0, size = 3.2, fontface = "bold", colour = "#222222"
  ) +
  scale_y_discrete(limits = rev(group_order), labels = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.20))) +
  labs(
    title = "Redox balance",
    x = "NAD+/NADH ratio",
    y = NULL
  ) +
  theme_cell(9) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.title = element_text(face = "bold")
  )

panel_C <- ggarrange(
  nad_pool_plot,
  ratio_plot,
  ncol = 2,
  widths = c(1.12, 0.88),
  align = "h"
)

save_pdf(
  panel_C,
  "Figure4B_ovarian_NAD_pool_and_ratio",
  8.4,
  4.2
)

qpcr_key <- tribble(
  ~Gene, ~Sheet, ~Arm,
  "NAPRT", "Ovarian NAPRT", "Synthesis",
  "NAMPT", "Ovarian NAMPT", "Synthesis",
  "CD38", "Ovarian CD38", "Consumption",
  "PARP1", "Ovarian Parp1", "Consumption"
)

qpcr_data <- pmap_dfr(
  qpcr_key,
  function(Gene, Sheet, Arm) {
    read_sheet_data(Sheet)$data %>%
      dplyr::mutate(Gene = Gene, Arm = Arm)
  }
)

qpcr_boxplots <- list()
qpcr_axis_range <- c(0.6, 1.4)
qpcr_axis_breaks <- seq(0.6, 1.4, by = 0.2)
for (i in seq_len(nrow(qpcr_key))) {
  gene <- qpcr_key$Gene[[i]]
  res <- read_sheet_data(qpcr_key$Sheet[[i]])
  dat <- res$data
  marks <- get_letters(dat) %>% dplyr::mutate(label_value = 1.435)

  if (any(dat$Value < 0.6 | dat$Value > 1.4)) {
    warning(gene, ": some measurements lie outside the requested display range 0.6-1.4; statistics still use all values.")
  }
  p <- ggplot(dat, aes(Group, Value)) +
    stat_boxplot(geom = "errorbar", width = 0.22, linewidth = 0.5, colour = "black") +

    geom_boxplot(width = 0.52, fill = "white", colour = "black",
                 outlier.shape = NA, linewidth = 0.65) +
    geom_point(position = position_jitter(width = 0.10, height = 0, seed = 20261109),
               colour = "black", size = 1.8, alpha = 0.65) +
    geom_text(data = marks, aes(Group, label_value, label = Letter),
              inherit.aes = FALSE, colour = "black", size = 3.5) +
    scale_x_discrete(limits = rev(group_order), labels = group_labels, drop = FALSE) +
    scale_y_continuous(breaks = qpcr_axis_breaks,
                       labels = scales::label_number(accuracy = 0.1),
                       expand = expansion(mult = 0)) +
    coord_flip(ylim = qpcr_axis_range, clip = "off") +
    labs(title = gene, x = NULL, y = res$unit) + theme_cell(10) +
    theme(legend.position = "none", plot.margin = margin(6, 30, 6, 6),
          axis.line = element_line(colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text = element_text(colour = "black"),
          axis.title = element_text(colour = "black"),
          plot.title = element_text(colour = "black"))
  qpcr_boxplots[[gene]] <- p
  save_pdf(p, paste0("Figure4C_", gene, "_boxplot_points"), 4.0, 3.3)
}
qpcr_aligned <- cowplot::align_plots(
  plotlist = qpcr_boxplots[c("NAPRT", "NAMPT", "CD38", "PARP1")],
  align = "hv", axis = "tblr")
qpcr_combined <- cowplot::plot_grid(plotlist = qpcr_aligned, ncol = 2,
                                   rel_widths = c(1, 1), rel_heights = c(1, 1))
save_pdf(qpcr_combined, "Figure4C_qPCR_boxplots_2x2", 8.0, 6.6)

new_assays <- c("结肠GPR109A匀浆", "卵巢GPR109A匀浆", "卵巢SIRT1")
new_titles <- c("Colonic GPR109A", "Ovarian GPR109A", "Ovarian SIRT1")
new_names <- c("FigureS7A_colonic_GPR109A", "FigureS7B_ovarian_GPR109A", "FigureS7C_ovarian_SIRT1")
new_plots <- lapply(seq_along(new_assays), function(i) {
  z <- read_sheet_data(new_assays[i]); dat <- z$data; letters <- get_letters(dat)

  bar_stats <- dat %>% dplyr::group_by(Group) %>%
    dplyr::summarise(n = dplyr::n(), Mean = mean(Value), SD = sd(Value),
      SEM = SD/sqrt(n), .groups = "drop")

  p <- ggplot(dat, aes(Group, Value, fill = Group)) +
    geom_col(data = bar_stats, aes(y = Mean), width = 0.62, colour = "#333333", linewidth = 0.45) +
    geom_errorbar(data = bar_stats, aes(y = Mean, ymin = Mean-SEM, ymax = Mean+SEM),
      width = 0.16, linewidth = 0.55) +
    geom_point(position = position_jitter(width = 0.08, height = 0, seed = 2026),
      shape = 21, size = 1.6, fill = "white", alpha = 0.7) +
    geom_text(data = letters, aes(y = label_y, label = Letter),
      size = 3.5, fontface = "bold", inherit.aes = TRUE) +
    scale_fill_manual(values = group_colors, guide = "none") +
    scale_x_discrete(labels = group_labels, drop = TRUE) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
    labs(title = new_titles[i], x = NULL, y = z$unit) + theme_cell(10) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_pdf(p, new_names[i], 4.2, 4.0)
  p
})
save_pdf(ggarrange(plotlist = new_plots, ncol = 3),
  "FigureS7_GPR109A_SIRT1_barplots", 12.6, 4.0)

go_source <- sd_block("Figure4_139")
all_enrichment <- go_source %>% transmute(ID=.data[["GO ID"]],Description=.data[["GO term"]],Count=.data[["Total DEG count"]],p.adjust=.data[["Overall adjusted P"]],geneID=.data[["Overall Entrez IDs"]],Genes=.data[["Overall gene symbols"]],Category=factor(Ontology,levels=c("BP","CC","MF")))
top_terms <- all_enrichment %>%
  dplyr::group_by(Category) %>%
  dplyr::slice_min(p.adjust, n = 5, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    logP = -log10(pmax(p.adjust, 1e-300)),
    Description_display = str_wrap(Description, width = 40),
    Genes_display = str_trunc(Genes, width = 72, side = "right")
  ) %>%
  dplyr::arrange(Category, p.adjust) %>%
  dplyr::mutate(
    display_row = row_number(),
    term_y = (n() - display_row) * 1.75 + 1,
    gene_y = term_y - 0.52
  )

go_category_colors <- c(
  "BP" = "#4C98A0",
  "CC" = "#9BAF63",
  "MF" = "#B44E4A"
)

category_blocks <- top_terms %>%
  dplyr::group_by(Category) %>%
  dplyr::summarise(
    ymin = min(gene_y) - 0.32,
    ymax = max(term_y) + 0.52,
    ymid = (ymin + ymax) / 2,
    .groups = "drop"
  )

go_xmax <- max(top_terms$logP, na.rm = TRUE)
if (!is.finite(go_xmax) || go_xmax <= 0) go_xmax <- 1

category_blocks <- category_blocks %>%
  dplyr::mutate(
    xmin = -0.19 * go_xmax,
    xmax = -0.145 * go_xmax
  )

top_terms <- top_terms %>%
  dplyr::mutate(
    count_x = -0.085 * go_xmax,
    text_x = 0.025 * go_xmax
  )

panel_G <- ggplot() +

  geom_rect(
    data = category_blocks,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Category),
    colour = NA,
    alpha = 1
  ) +
  geom_text(
    data = category_blocks,
    aes(x = (xmin + xmax) / 2, y = ymid, label = Category),
    fontface = "bold",
    size = 3.5,
    colour = "#1D2528"
  ) +

  geom_point(
    data = top_terms,
    aes(x = count_x, y = term_y, size = Count, fill = Category),
    shape = 21,
    stroke = 0.65,
    colour = "#263238",
    alpha = 0.95
  ) +
  geom_text(
    data = top_terms,
    aes(x = count_x, y = term_y, label = Count),
    size = 2.75,
    colour = "#172023"
  ) +

  geom_rect(
    data = top_terms,
    aes(
      xmin = 0,
      xmax = logP,
      ymin = term_y - 0.34,
      ymax = term_y + 0.34,
      fill = Category
    ),
    alpha = 0.78,
    colour = NA
  ) +

  geom_text(
    data = top_terms,
    aes(x = text_x, y = term_y, label = Description_display),
    hjust = 0,
    size = 2.75,
    lineheight = 0.88,
    fontface = "plain",
    colour = "#182024"
  ) +

  geom_text(
    data = top_terms,
    aes(x = text_x, y = gene_y, label = Genes_display, colour = Category),
    hjust = 0,
    size = 1.85,
    fontface = "italic",
    alpha = 0.72
  ) +
  scale_fill_manual(
    values = go_category_colors,
    breaks = c("BP", "CC", "MF"),
    drop = FALSE
  ) +
  scale_colour_manual(
    values = go_category_colors,
    breaks = c("BP", "CC", "MF"),
    drop = FALSE
  ) +
  scale_size_area(
    max_size = 10,
    breaks = pretty_breaks(n = 4),
    name = "Count"
  ) +
  scale_x_continuous(
    limits = c(-0.21 * go_xmax, 1.24 * go_xmax),
    breaks = pretty(c(0, go_xmax), n = 5),
    labels = function(x) if_else(x < 0, "", number(x, accuracy = 0.1)),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    limits = c(0, max(top_terms$term_y) + 0.85),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Gene Ontology enrichment of Bt-exposed ovaries",
    x = expression(-log[10] * "(adjusted P)"),
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "center",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8),
    axis.text.x = element_text(size = 8.5, colour = "#222222"),
    axis.title.x = element_text(size = 10, margin = margin(t = 7)),
    axis.text.y = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    plot.margin = margin(8, 12, 8, 8)
  ) +
  guides(
    colour = "none",
    size = guide_legend(title = "Count", order = 1, nrow = 1),
    fill = guide_legend(title = "Category", order = 2, nrow = 1)
  )

save_pdf(
  panel_G,
  "Figure4D_GO_left_panel",
  width = 6.0,
  height = 12.0
)

integrated <- bind_rows(
 go_source %>% transmute(ID=.data[["GO ID"]],Direction="Down",Count=.data[["Down DEG count"]],BH_adjusted_P=.data[["Down FDR"]]),
 go_source %>% transmute(ID=.data[["GO ID"]],Direction="Up",Count=.data[["Up DEG count"]],BH_adjusted_P=.data[["Up FDR"]])) %>% left_join(top_terms %>% select(ID,term_y),by="ID")
go_left_body <- panel_G + theme(legend.position="none")
go_left_legend <- cowplot::get_legend(panel_G + theme(legend.position="right"))

make_lollipop_direction <- function(data, row_y, title = "Down                 Up") {
  data <- data %>% dplyr::mutate(
    SignedCount = ifelse(as.character(Direction) == "Down", -Count, Count),
    PointScore = -log10(pmax(BH_adjusted_P, 1e-300)))
  count_max <- max(c(data$Count, 1), na.rm = TRUE)
  valid_counts <- dplyr::filter(data, is.finite(SignedCount))
  valid_points <- dplyr::filter(data, Count > 0, is.finite(PointScore))
  no_test <- dplyr::filter(data, !is.finite(BH_adjusted_P))
  p <- ggplot() +
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.45) +
    geom_segment(data = valid_counts,
      aes(x = 0, xend = SignedCount, y = term_y, yend = term_y),
      colour = "black", linewidth = 0.65) +
    geom_point(data = valid_points, aes(SignedCount, term_y, size = PointScore),
      shape = 21, fill = "white", colour = "black", stroke = 0.7) +
    geom_text(data = no_test,
      aes(x = ifelse(as.character(Direction) == "Down", -0.1*count_max, 0.1*count_max),
          y = term_y), label = "NT", size = 2.3, colour = "black") +
    scale_size_area(max_size = 7, name = expression(-log[10]*"(BH-adjusted P)"),
      guide = guide_legend(override.aes = list(shape = 21, fill = "white", colour = "black"))) +
    scale_x_continuous(limits = c(-1.22*count_max, 1.22*count_max),
      breaks = scales::breaks_pretty(n = 5), labels = function(x) abs(x),
      expand = expansion(mult = 0)) +
    scale_y_continuous(limits = c(0, max(row_y)+0.85), expand = expansion(mult = 0)) +
    labs(x = "Directional gene count", y = NULL, title = title) + theme_cell(10) +
    theme(axis.text.y = element_blank(), axis.line.y = element_blank(),
      axis.ticks.y = element_blank(), legend.position = "right",
      legend.title = element_text(size = 9), legend.text = element_text(size = 8),
      plot.title = element_text(size = 10, hjust = 0.5),
      plot.margin = margin(8, 8, 8, 8))
  key <- cowplot::get_legend(p)
  note <- cowplot::ggdraw() + cowplot::draw_label(
    "Left: downregulated genes\nRight: upregulated genes\nLine length = gene count\nCircle area = -log10(adjusted P)\nSmaller P = larger circle\nP = 1: circle area is zero\nCount = 0: line length is zero\nNT: test unavailable",
    x = 0, y = 1, hjust = 0, vjust = 1, size = 8.5)
  list(plot = p + theme(legend.position = "none"),
       legend = cowplot::plot_grid(key, note, ncol = 1, rel_heights = c(0.6, 0.4)),
       data = data)
}

split_go <- make_lollipop_direction(integrated, top_terms$term_y)
split_aligned <- cowplot::align_plots(go_left_body, split_go$plot, align = "h", axis = "tb")
split_go_body <- cowplot::plot_grid(plotlist = split_aligned, nrow = 1, rel_widths = c(6, 2.2))
split_go_keys <- cowplot::plot_grid(split_go$legend, go_left_legend, ncol = 1,
                                   rel_heights = c(0.7, 0.3))
save_pdf(cowplot::plot_grid(split_go_body, split_go_keys, nrow = 1, rel_widths = c(10, 3.5)),
         "Figure4D_GO_enrichment", 13.5, 12)
save_pdf(split_go$plot, "Figure4D_direction_lollipop", 3.2, 12)

kegg_display <- sd_block("FigureS7_28")
convert_entrez_string <- function(x, id_map = NULL) ""
if (nrow(kegg_display)) {
  kegg_gene_ids <- unique(unlist(strsplit(kegg_display$geneID, "/")))
  kegg_symbol_map <- NULL
  kegg_terms <- kegg_display %>% dplyr::mutate(
    Category = "KEGG", Description = sub(" - Mus musculus.*$", "", Description),
    Genes = vapply(geneID, convert_entrez_string, character(1), id_map = kegg_symbol_map),
    logP = -log10(pmax(p.adjust, 1e-300)),
    Description_display = stringr::str_wrap(Description, 40),
    Genes_display = stringr::str_trunc(Genes, 72),
    term_y = (dplyr::n() - dplyr::row_number()) * 1.75 + 1,
    gene_y = term_y - 0.52)
  kx <- max(kegg_terms$logP, 1)
  kegg_terms <- kegg_terms %>% dplyr::mutate(count_x = -0.085*kx, text_x = 0.025*kx)
  kegg_blocks <- tibble::tibble(Category = "KEGG", xmin = -0.19*kx, xmax = -0.145*kx,
    ymin = min(kegg_terms$gene_y)-0.32, ymax = max(kegg_terms$term_y)+0.52) %>%
    dplyr::mutate(ymid = (ymin+ymax)/2)

  kp <- panel_G
  kp$layers[[1]]$data <- kegg_blocks
  kp$layers[[2]]$data <- kegg_blocks
  for (j in 3:7) kp$layers[[j]]$data <- kegg_terms
  kp <- suppressMessages(kp +
    scale_fill_manual(values = c(KEGG = "#DF8932")) +
    scale_colour_manual(values = c(KEGG = "#DF8932")) +
    scale_x_continuous(limits = c(-0.21*kx, 1.24*kx), breaks = pretty(c(0,kx), n = 5),
      labels = function(x) ifelse(x < 0, "", scales::number(x, accuracy = 0.1)),
      expand = expansion(mult = 0)) +
    scale_y_continuous(limits = c(0,max(kegg_terms$term_y)+0.85), expand = expansion(mult = 0)) +
    labs(title = "KEGG enrichment of Bt-exposed ovaries") +
    guides(fill = guide_legend(title = "Category")))

}
save_pdf(kp,"FigureS7D_KEGG",6,6)

DEG <- sd_block("FigureS7_37") %>% mutate(across(c(baseMean,log2FoldChange,lfcSE,stat,pvalue,padj),~suppressWarnings(as.numeric(.x))))
steroid_gene_set <- unique(c(
  "Star", "Cyp11a1", "Cyp17a1", "Cyp19a1",
  "Hsd3b1", "Hsd3b2", "Hsd17b1", "Hsd17b7",
  "Scarb1", "Ldlr", "Nr5a1", "Srebf1", "Srebf2",
  "Hmgcr", "Hmgcs1", "Mvk", "Pmvk", "Mvd", "Idi1",
  "Fdft1", "Sqle", "Lss", "Cyp51", "Msmo1", "Nsdhl",
  "Dhcr7", "Dhcr24", "Tm7sf2", "Insig1",
  "Acat1", "Acat2", "Soat1", "Apoe"
))

volcano_padj_cutoff <- 0.05
volcano_log2fc_cutoff <- 1

volcano_data <- DEG %>%
  dplyr::filter(
    is.finite(log2FoldChange),
    is.finite(padj),
    padj >= 0,
    padj < volcano_padj_cutoff,
    abs(log2FoldChange) > volcano_log2fc_cutoff
  ) %>%
  dplyr::mutate(
    plot_padj = pmax(padj, 1e-300),
    steroid_related = GeneID %in% steroid_gene_set,
    highlight_direction = dplyr::case_when(
      steroid_related & log2FoldChange < 0 ~ "Steroid-related down",
      steroid_related & log2FoldChange >= 0 ~ "Steroid-related up",
      TRUE ~ "Other genes"
    )
  )

volcano_labels <- volcano_data %>%
  dplyr::filter(
    steroid_related,
    is.finite(log2FoldChange),
    is.finite(plot_padj)
  ) %>%
  dplyr::mutate(label_y = -log10(plot_padj))
volcano_capped <- volcano_data %>% dplyr::mutate(
  Original_neglog10_padj = -log10(plot_padj),
  Display_neglog10_padj = pmin(Original_neglog10_padj, 20),
  PointShape = ifelse(Original_neglog10_padj >= 20, 4L, 16L))
volcano_labels_capped <- volcano_labels %>%
  dplyr::mutate(label_y = pmin(-log10(plot_padj), 20))
panel_F_capped <- ggplot(
  volcano_capped,
  aes(log2FoldChange, Display_neglog10_padj, shape = PointShape)
) +
  geom_point(
    colour = "#D8D8D8",
    size = 0.85, alpha = 0.25,
    na.rm = TRUE
  ) +
  geom_point(
    data = dplyr::filter(volcano_capped, steroid_related),
    aes(colour = highlight_direction),
    size = 2.1, alpha = 0.90,
    na.rm = TRUE
  ) +
  geom_vline(xintercept = c(-volcano_log2fc_cutoff, volcano_log2fc_cutoff), linetype = "22",
             colour = "#A9A9A9", linewidth = 0.55) +
  geom_hline(yintercept = -log10(volcano_padj_cutoff), linetype = "22",
             colour = "#A9A9A9", linewidth = 0.55) +
  ggrepel::geom_text_repel(
    data = volcano_labels_capped,
    aes(x = log2FoldChange, y = label_y, label = GeneID),
    inherit.aes = FALSE,
    size = 2.6, colour = "#222222",
    box.padding = 0.32,
    point.padding = 0.22,
    min.segment.length = 0,
    segment.colour = "#777777",
    segment.linewidth = 0.35,
    max.overlaps = Inf,
    force = 1.4,
    force_pull = 0.12,
    max.time = 8,
    seed = 2026
  ) +
  scale_shape_identity(guide = "none") +
  scale_colour_manual(
    values = c(
      "Steroid-related down" = "#245E88",
      "Steroid-related up" = "#A9433E"
    )
  ) +
  labs(
    title = NULL,
    x = expression(log[2] * " fold change (Bt vs Control)"),
    y = expression(-log[10] * " adjusted P"),
    colour = NULL
  ) +
  theme_cell(10) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 8)
  )

panel_F_capped <- panel_F_capped +
  scale_y_continuous(breaks = c(0, 5, 10, 15, 20),
                     labels = c("0", "5", "10", "15", "\u226520"),
                     expand = expansion(mult = c(0.02, 0.04))) +
  coord_cartesian(ylim = c(0, 20.8), clip = "off")
save_pdf(panel_F_capped, "FigureS7E_steroid_gene_volcano", 8.4, 4.6)

})
