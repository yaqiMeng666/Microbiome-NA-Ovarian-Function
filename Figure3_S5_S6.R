# Figure 3B, D–F; Figure S5A–B; Figure S6A–B
local({
source("Source_data_reader.R", local = TRUE)
required_packages <- c("openxlsx", "dplyr", "tidyr", "ggplot2", "multcompView", "purrr", "stringr", "scales", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages({
  library(openxlsx); library(dplyr); library(tidyr); library(ggplot2)
  library(multcompView); library(tibble)
})
set.seed(20260930)
file_path <- prepare_intervention()
out_dir <- output_folder("Figure3_S5_S6")
if (!file.exists(file_path)) stop("Input workbook not found: ", file_path)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
main_dir <- supp_dir <- stats_dir <- out_dir

SHEETS <- list(estrous = "发情", follicles = "卵泡计数",
               nam_consumption = "NAM", na_production = "NA", ko = "KO")
required_sheets <- c(unlist(SHEETS), "FSH", "E2", "LH", "AMH", "Prog", "Niacin", "Btqpcr", "B420qpcr")
missing_sheets <- setdiff(required_sheets, openxlsx::getSheetNames(file_path))
if (length(missing_sheets)) stop("Missing required worksheets: ", paste(missing_sheets, collapse = ", "))
group_colors <- c(
  "Control" = "#8F9498",
  "Bt"      = "#C84D49",
  "Niacin"  = "#8CB2D1",
  "Bt+NA"   = "#356F9F",
  "B420"    = "#B0A0C7",
  "Bt+B420" = "#75558D",
  "BL"      = "#B0A0C7",
  "Bt+BL"   = "#75558D"
)

group_order <- c("Control", "Bt", "Niacin", "Bt+NA", "B420", "Bt+B420")

standardize_group <- function(x) {
  x <- trimws(as.character(x))
  dplyr::recode(
    x,
    "NA" = "Niacin",
    "BL" = "B420",
    "Bt+BL" = "Bt+B420",
    .default = x
  )
}

theme_cell <- function(base_size = 8) {

  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.45, colour = "#222222"),
      axis.ticks = element_line(linewidth = 0.40, colour = "#222222"),
      axis.ticks.length = grid::unit(1.5, "mm"),
      axis.text = element_text(colour = "#222222"),
      axis.title = element_text(colour = "#222222"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", colour = "#222222"),
      legend.key = element_blank(),
      legend.title = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0),
      plot.margin = margin(4, 6, 4, 4)
    )
}

save_pdf <- function(plot, filename, width, height) {
  ggsave(
    filename = filename, plot = plot, device = cairo_pdf,
    width = width, height = height, units = "in",
    bg = "white", limitsize = FALSE
  )
}

ko_df_early <- openxlsx::read.xlsx(file_path, sheet = SHEETS$ko)
genome_col <- if ("Genome" %in% names(ko_df_early)) {
  "Genome"
} else {
  names(ko_df_early)[1]
}

genome_names <- as.character(ko_df_early[[genome_col]])
genome_names_normalized <- genome_names %>%
  stringr::str_to_lower() %>%
  stringr::str_replace_all("[^[:alnum:]]+", " ") %>%
  stringr::str_squish()

all_genome_labels <- make.unique(genome_names)
ko_mat_all <- ko_df_early %>%
  dplyr::select(-dplyr::all_of(genome_col)) %>%
  dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric)) %>%
  as.matrix()
rownames(ko_mat_all) <- all_genome_labels
ko_mat_all <- t(ko_mat_all)
if (any(!is.finite(ko_mat_all)) || any(ko_mat_all < 0)) stop("KO matrix must contain finite nonnegative copy numbers.")
ko_scale_max <- max(1, max(ko_mat_all))

if (ncol(ko_mat_all) > 1) {
  all_genome_order <- colnames(ko_mat_all)[
    hclust(dist(t(ko_mat_all)))$order
  ]
} else {
  all_genome_order <- colnames(ko_mat_all)
}

ko_long_all <- as.data.frame(as.table(ko_mat_all)) %>%
  setNames(c("KO", "Genome", "CopyNumber")) %>%
  dplyr::mutate(
    Genome = factor(Genome, levels = all_genome_order),
    KO = factor(KO, levels = rev(rownames(ko_mat_all)))
  )

inner_radius <- 4.4
ring_width <- 0.58
label_gap <- 0.12
species_font_size <- 2.2
pdf_size <- 10

m <- ko_mat_all
if (ncol(m) > 1) {
  genome_order <- colnames(m)[hclust(dist(t(m)))$order]
} else {
  genome_order <- colnames(m)
}
ko_scale_max <- max(1, max(m))

ko_outer_to_inner <- rownames(m)
ko_inner_to_outer <- rev(ko_outer_to_inner)
n_genomes <- length(genome_order)
n_ko <- length(ko_inner_to_outer)
outer_radius <- inner_radius + n_ko * ring_width

polygons <- list()
source_data <- list()
k <- 0L
for (i in seq_len(n_genomes)) {

  theta_hi <- pi / 2 * (1 - (i - 1) / n_genomes)
  theta_lo <- pi / 2 * (1 - i / n_genomes)
  for (j in seq_len(n_ko)) {
    k <- k + 1L
    r0 <- inner_radius + (j - 1) * ring_width
    r1 <- r0 + ring_width
    tt <- seq(theta_lo, theta_hi, length.out = 16)
    value <- unname(m[ko_inner_to_outer[j], genome_order[i]])
    polygons[[k]] <- data.frame(
      x = c(r1 * cos(tt), r0 * cos(rev(tt))),
      y = c(r1 * sin(tt), r0 * sin(rev(tt))),
      Cell = k, CopyNumber = value
    )
    source_data[[k]] <- data.frame(
      Genome = genome_order[i], KO = ko_inner_to_outer[j],
      CopyNumber = value, GenomeOrder = i, RingFromInside = j
    )
  }
}
poly_df <- do.call(rbind, polygons)
source_df <- do.call(rbind, source_data)
theta <- pi / 2 * (1 - (seq_len(n_genomes) - 0.5) / n_genomes)
label_df <- data.frame(
  x = (outer_radius + label_gap) * cos(theta),
  y = (outer_radius + label_gap) * sin(theta),
  angle = theta * 180 / pi,
  Label = gsub("_", " ", genome_order)
)

ko_labels <- data.frame(
  x = inner_radius + (seq_len(n_ko) - 0.5) * ring_width,
  y = -0.15, Label = ko_inner_to_outer
)

label_room <- 4.8
plot_limit <- outer_radius + label_room

p_ko_all <- ggplot() +
  geom_polygon(
    data = poly_df,
    aes(x, y, group = Cell, fill = CopyNumber),
    colour = "white", linewidth = 0.18
  ) +
  geom_text(
    data = label_df, aes(x, y, label = Label, angle = angle),
    hjust = 0, vjust = 0.5, size = species_font_size,
    fontface = "italic", family = "sans"
  ) +
  geom_text(
    data = ko_labels, aes(x, y, label = Label),
    angle = 90, hjust = 1, size = 2.5, family = "sans"
  ) +
  scale_fill_gradientn(
    colours = c("#FBF8F6", "#F5DDD7", "#E8B4A9", "#D47D70", "#B64B4B"),
    limits = c(0, ko_scale_max),
    breaks = pretty(c(0, ko_scale_max), n = 3),
    name = "KO copy number",
    guide = guide_colourbar(
      direction = "horizontal",
      barwidth = grid::unit(30, "mm"),
      barheight = grid::unit(3, "mm"),
      title.position = "top"
    )
  ) +
  coord_fixed(
    xlim = c(-0.7, plot_limit), ylim = c(-0.7, plot_limit),
    expand = FALSE, clip = "off"
  ) +
  theme_void(base_size = 8, base_family = "sans") +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    plot.margin = margin(10, 12, 10, 12)
  )

pdf_path <- file.path(out_dir, "FigureS6B_KO_copy_number_quarter_annular.pdf")
ggsave(pdf_path, p_ko_all, device = grDevices::cairo_pdf,
       width = pdf_size, height = pdf_size, units = "in",
       bg = "white", limitsize = FALSE)

message("Saved quarter-annular KO heatmap: ", pdf_path)

df <- openxlsx::read.xlsx(file_path, sheet = SHEETS$estrous) %>%
  dplyr::filter(!is.na(Group), nzchar(trimws(as.character(Group))))

group_order <- c("Control", "Bt", "Niacin", "Bt+NA", "B420", "Bt+B420")
if (!all(c("Group", "Proestrus", "Estrus", "Metestrus/Diestrus") %in% names(df))) stop("Estrous worksheet columns do not match the required schema.")
df$Group <- factor(standardize_group(df$Group), levels = group_order)

df_long <- df %>%
  tidyr::pivot_longer(
    cols = c("Proestrus", "Estrus", "Metestrus/Diestrus"),
    names_to = "Stage",
    values_to = "Days"
  )

df_long$Stage <- factor(df_long$Stage,
                        levels = c("Proestrus", "Estrus", "Metestrus/Diestrus"))

summary_df <- df_long %>%
  dplyr::group_by(Group, Stage) %>%
  dplyr::summarise(
    mean_val = mean(Days, na.rm = TRUE),
    se_val   = sd(Days, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  )

letters_all <- df_long %>%
  dplyr::group_by(Stage) %>%
  do({
    aov_res <- aov(Days ~ Group, data = .)
    tuk <- TukeyHSD(aov_res)
    letters <- multcompView::multcompLetters(tuk$Group[, "p adj"])$Letters
    data.frame(Group = names(letters), Letters = letters)
  }) %>%
  dplyr::ungroup()

letters_plot <- df_long %>%
  dplyr::group_by(Stage) %>%
  dplyr::summarise(
    stage_range = diff(range(Days, na.rm = TRUE)),
    stage_max = max(Days, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::right_join(letters_all, by = "Stage") %>%
  dplyr::mutate(label_y = stage_max + 0.09 * stage_range)

id_candidates <- intersect(
  c("MouseID", "Mouse_ID", "Mouse", "AnimalID", "Animal_ID", "ID"),
  names(df)
)

day_number <- suppressWarnings(as.integer(
  sub("^(Day|day|DAY|X)", "", names(df))
))
day_cols <- names(df)[!is.na(day_number) & day_number >= 1 & day_number <= 14]
day_numbers <- day_number[!is.na(day_number) & day_number >= 1 & day_number <= 14]
day_cols <- day_cols[order(day_numbers)]

if (length(day_cols) != 14) {
  stop(
    "Figure 3B requires exactly 14 daily stage columns named 1-14, ",
    "Day1-Day14, or X1-X14. Detected: ",
    ifelse(length(day_cols) == 0, "none", paste(day_cols, collapse = ", "))
  )
}

df_cycle_wide <- df %>%
  dplyr::mutate(
    Group = factor(standardize_group(Group), levels = group_order),
    Mouse = if (length(id_candidates) > 0) {
      as.character(.data[[id_candidates[1]]])
    } else {
      ave(seq_len(dplyr::n()), Group, FUN = seq_along)
    },
    Mouse = paste0("M", Mouse),

    Mouse = factor(Mouse, levels = rev(unique(Mouse)))
  ) %>%

  dplyr::filter(!is.na(Group)) %>%
  droplevels()

df_cycle <- df_cycle_wide %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(day_cols),
    names_to = "Day_column", values_to = "Stage_code"
  ) %>%
  dplyr::mutate(
    Day = suppressWarnings(as.integer(sub("^(Day|day|DAY|X)", "", Day_column))),

    Day_position = Day - 0.5,
    Stage_code = toupper(gsub("\\s+", "", as.character(Stage_code))),
    Stage = dplyr::case_when(
      Stage_code %in% c("P", "PROESTRUS") ~ "Proestrus",
      Stage_code %in% c("E", "ESTRUS") ~ "Estrus",
      Stage_code %in% c("M/D", "MD", "M-D", "METESTRUS/DIESTRUS",
                        "METESTRUS-DIESTRUS") ~ "Metestrus/Diestrus",
      TRUE ~ NA_character_
    ),
    Stage = factor(
      Stage,
      levels = c("Proestrus", "Estrus", "Metestrus/Diestrus")
    )
  )

unknown_stage <- df_cycle %>% dplyr::filter(is.na(Stage))
if (nrow(unknown_stage) > 0) {
  warning(
    "Figure 3B contains ", nrow(unknown_stage),
    " missing or unrecognized daily stage values. Accepted codes are P, E, ",
    "and M/D; affected tiles will be near-white."
  )
}

estrous_colors <- c(

  "Proestrus" = "#E3F1E7",
  "Estrus" = "#A8CEB5",
  "Metestrus/Diestrus" = "#D5D7D8"
)

p_cycle <- ggplot(df_cycle, aes(x = Day, y = Mouse, fill = Stage)) +
  geom_tile(
    width = 0.96, height = 0.90,
    color = "white", linewidth = 0.24
  ) +
  facet_grid(
    rows = vars(Group),
    scales = "free_y",
    space = "free_y",
    labeller = labeller(Group = function(x) ifelse(x == "Niacin", "NA", x)),
    switch = "y"
  ) +
  scale_fill_manual(
    values = estrous_colors,
    breaks = c("Proestrus", "Estrus", "Metestrus/Diestrus"),
    na.value = "#F3F3F3",
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = 1:14,
    limits = c(0.5, 14.5),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = "Day", y = NULL, fill = NULL) +
  theme_cell(8) +
  theme(
    axis.text.x = element_text(size = 6.5),
    axis.text.y = element_text(size = 5.8),
    axis.ticks = element_blank(),
    panel.spacing.y = grid::unit(0.38, "lines"),
    panel.border = element_rect(color = "#D7D7D7", fill = NA, linewidth = 0.35),
    panel.grid = element_blank(),
    axis.line = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0, face = "bold", size = 7.6, hjust = 1
    ),
    legend.position = "bottom",
    legend.box.spacing = grid::unit(0.15, "lines"),
    legend.key.width = grid::unit(4.0, "mm"),
    legend.key.height = grid::unit(3.5, "mm")
  )

save_pdf(
  p_cycle,
  file.path(main_dir, "Fig3B_estrous_stages.pdf"),
  width = 5.4, height = 10.0
)

df <- openxlsx::read.xlsx(file_path, sheet = SHEETS$follicles)

if (!all(c("Group", "Primordial", "Primary", "Secondary", "Antral", "Atretic") %in% names(df))) stop("Follicle worksheet columns do not match the required schema.")
if (anyNA(df[c("Primordial", "Primary", "Secondary", "Antral", "Atretic")]) || any(rowSums(df[c("Primordial", "Primary", "Secondary", "Antral", "Atretic")]) <= 0)) stop("Follicle counts must be complete with a positive total per animal.")
df_long <- df %>%
  dplyr::mutate(Group = standardize_group(Group)) %>%
  tidyr::pivot_longer(cols = c("Primordial", "Primary", "Secondary", "Antral", "Atretic"),
               names_to = "Stage",
               values_to = "PercentageInput") %>%
  dplyr::mutate(
    Stage = factor(Stage, levels = c("Primordial", "Primary", "Secondary", "Antral", "Atretic")),
    Group = factor(Group, levels = c("Control", "Bt", "Niacin", "Bt+NA", "B420", "Bt+B420"))
  )

summary_data <- df_long %>%
  dplyr::group_by(Group, Stage) %>%
  dplyr::summarise(
    mean_counts = mean(PercentageInput, na.rm = TRUE),
    se_counts = sd(PercentageInput, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  )

letter_list <- list()

for(st in levels(df_long$Stage)) {
  sub_data <- df_long %>% dplyr::filter(Stage == st)
  fit <- aov(PercentageInput ~ Group, data = sub_data)
  tuk <- TukeyHSD(fit)
  letters <- multcompView::multcompLetters4(fit, tuk)

  letter_df <- data.frame(
    Group = names(letters$Group$Letters),
    Letters = letters$Group$Letters,
    Stage = st
  )

  letter_list[[st]] <- letter_df
}

letters_data <- dplyr::bind_rows(letter_list)

plot_data <- summary_data %>%
  dplyr::left_join(letters_data, by = c("Group", "Stage"))

label_data <- df_long %>%
  dplyr::group_by(Stage) %>%
  dplyr::mutate(stage_range = diff(range(PercentageInput, na.rm = TRUE))) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(Stage, Group) %>%
  dplyr::summarise(
    label_y = max(PercentageInput, na.rm = TRUE) +
      0.08 * dplyr::first(stage_range),
    .groups = "drop"
  ) %>%
  dplyr::left_join(letters_data, by = c("Stage", "Group"))

df_follicle_wide <- df %>%
  dplyr::mutate(
    Group = factor(standardize_group(Group), levels = group_order),
    Mouse = if (length(intersect(
      c("MouseID", "Mouse_ID", "Mouse", "AnimalID", "Animal_ID", "ID"),
      names(df)
    )) > 0) {
      as.character(.data[[intersect(
        c("MouseID", "Mouse_ID", "Mouse", "AnimalID", "Animal_ID", "ID"),
        names(df)
      )[1]]])
    } else {
      ave(seq_len(dplyr::n()), Group, FUN = seq_along)
    },
    Mouse = paste0("M", Mouse)
  )

df_follicle_comp <- df_follicle_wide %>%
  tidyr::pivot_longer(
    cols = c("Primordial", "Primary", "Secondary", "Antral", "Atretic"),
    names_to = "Stage", values_to = "PercentageInput"
  ) %>%
  dplyr::group_by(Group, Mouse) %>%
  dplyr::mutate(Percentage = 100 * PercentageInput / sum(PercentageInput, na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    Stage = factor(
      Stage,
      levels = c("Atretic", "Antral", "Secondary", "Primary", "Primordial")
    )
  )

follicle_colors <- c(

  "Primordial" = "#D9E2EA",
  "Primary" = "#AFC4D5",
  "Secondary" = "#789FBE",
  "Antral" = "#3C5488",
  "Atretic" = "#E64B35"
)

p <- ggplot(df_follicle_comp, aes(x = Mouse, y = Percentage, fill = Stage)) +
  geom_col(width = 0.86, color = "white", linewidth = 0.20) +
  facet_grid(cols = vars(Group), scales = "free_x", space = "free_x",
             labeller = labeller(Group = function(x) ifelse(x == "Niacin", "NA", x))) +
  scale_fill_manual(
    values = follicle_colors,
    breaks = rev(levels(df_follicle_comp$Stage))
  ) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0))
  ) +

  coord_cartesian(ylim = c(0, 100), expand = FALSE) +
  labs(x = NULL, y = "Follicle composition (%)", fill = NULL) +
  theme_cell(8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.spacing.x = grid::unit(0.55, "lines"),
    panel.border = element_rect(color = "#D7D7D7", fill = NA, linewidth = 0.35),
    axis.line.x = element_blank(),
    strip.text = element_text(size = 8.2),
    legend.position = "right"
  )

pdf(file.path(main_dir, "Fig3D1_follicle_composition.pdf"),
    width = 12.0, height = 3.0, useDingbats = FALSE)
print(p)
dev.off()

for (st in unique(as.character(df_long$Stage))) {

}
atretic_data <- df_long %>% dplyr::filter(Stage == "Atretic")
atretic_range <- max(diff(range(atretic_data$PercentageInput)), 1)
atretic_labels <- letters_data %>% dplyr::filter(Stage == "Atretic") %>%
  dplyr::mutate(Group = factor(Group, levels = group_order), y = max(atretic_data$PercentageInput) + 0.10 * atretic_range)
p_atretic <- ggplot(atretic_data, aes(Group, PercentageInput, color = Group)) +
  geom_boxplot(width = 0.56, fill = "white", outlier.shape = NA, linewidth = 0.6) +
  geom_text(data = atretic_labels, aes(Group, y, label = Letters), inherit.aes = FALSE, size = 3) +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_x_discrete(labels = function(x) ifelse(x == "Niacin", "NA", x)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = NULL, y = "Atretic follicles (%)") + theme_cell(8) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_pdf(p_atretic, file.path(out_dir, "Fig3D2_atretic_follicles.pdf"), 3.5, 3)

supp_follicle_stages <- c("Primordial", "Primary", "Secondary", "Antral")
for (stage_index in seq_along(supp_follicle_stages)) {
  st <- supp_follicle_stages[[stage_index]]
  stage_data <- df_long %>% dplyr::filter(Stage == st)
  stage_range <- max(diff(range(stage_data$PercentageInput)), 1)
  stage_labels <- letters_data %>% dplyr::filter(Stage == st) %>%
    dplyr::mutate(
      Group = factor(Group, levels = group_order),
      y = max(stage_data$PercentageInput) + 0.10 * stage_range
    )
  p_stage <- ggplot(stage_data, aes(Group, PercentageInput, color = Group)) +
    geom_boxplot(width = 0.56, fill = "white", outlier.shape = NA,
                 linewidth = 0.6) +
    geom_text(data = stage_labels, aes(Group, y, label = Letters),
              inherit.aes = FALSE, size = 3) +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(labels = function(x) ifelse(x == "Niacin", "NA", x)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
    labs(x = NULL, y = paste0(st, " follicles (%)")) +
    theme_cell(8) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  save_pdf(
    p_stage,
    file.path(supp_dir, paste0("FigureS5A", stage_index, "_",
                              tolower(st), "_follicles.pdf")),
    3.5, 3
  )

}

plot_hormone <- function(sheet_name, y_label, bar_black = FALSE) {

  df <- openxlsx::read.xlsx(file_path, sheet = sheet_name, startRow = 2)

  df_long <- df %>%
    tidyr::pivot_longer(cols = dplyr::everything(),
                 names_to = "Group",
                 values_to = "Value") %>%
    dplyr::mutate(
      Value = as.numeric(Value),
      Group = factor(standardize_group(Group), levels = group_order)
    ) %>%
    dplyr::filter(is.finite(Value), !is.na(Group))

  global_max <- max(df_long$Value, na.rm = TRUE)
  global_range <- diff(range(df_long$Value, na.rm = TRUE))

  fit <- aov(Value ~ Group, data = df_long)
  tuk <- TukeyHSD(fit)

  letters <- multcompView::multcompLetters4(fit, tuk)

  letter_df <- data.frame(
    Group = names(letters$Group$Letters),
    Letter = letters$Group$Letters
  )

  stat_df <- letter_df %>%
    dplyr::mutate(y_pos = global_max + 0.09 * global_range)

  tukey_table <- as.data.frame(tuk$Group)
  tukey_table$Contrast <- rownames(tukey_table)

  if (bar_black) {
    summary_df <- df_long %>%
      dplyr::group_by(Group) %>%
      dplyr::summarise(
        Mean = mean(Value),
        SEM = stats::sd(Value) / sqrt(dplyr::n()),
        .groups = "drop"
      )
    p <- ggplot(summary_df, aes(x = Group, y = Mean)) +
      geom_col(width = 0.56, fill = "white", color = "black",
               linewidth = 0.60) +
      geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM),
                    width = 0.18, color = "black", linewidth = 0.60) +
      geom_point(data = df_long, aes(x = Group, y = Value),
                 inherit.aes = FALSE,
                 position = position_jitter(width = 0.10, height = 0,
                                            seed = 20261112),
                 shape = 16, size = 1.35, alpha = 0.65,
                 color = "black", show.legend = FALSE)
  } else {
    p <- ggplot(df_long, aes(x = Group, y = Value, color = Group)) +
      geom_boxplot(width = 0.56, outlier.shape = NA, fill = NA,
                   linewidth = 0.60) +
      geom_jitter(width = 0.10, size = 1.45, alpha = 0.72,
                  show.legend = FALSE)
  }
  p <- p +
    geom_text(data = stat_df,
              aes(x = Group, y = y_pos, label = Letter),
              inherit.aes = FALSE,
              size = 3.1) +

    coord_cartesian(ylim = c(
      if (bar_black) floor(min(df_long$Value) - 0.08 * max(global_range, 0.1)) else NA,
      if (bar_black) ceiling(global_max + 0.22 * max(global_range, 0.1)) else
        global_max + 0.15 * global_range),
                    expand = TRUE,
                    clip = "on") +
    scale_y_continuous(expand = if (bar_black)
      expansion(mult = c(0, 0)) else expansion(mult = c(0.05, 0.05))) +

    scale_color_manual(values = if (bar_black)
      setNames(rep("black", length(group_order)), group_order) else group_colors) +
    scale_x_discrete(labels = function(x) ifelse(x == "Niacin", "NA", x)) +

    labs(x = NULL, y = y_label) +

    theme_cell(8) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "none"
    )

  return(p)
}

p_Btqpcr   <- plot_hormone("Btqpcr", "Bt target copies [log10(copies/µL DNA)]", bar_black = TRUE)
p_B420qpcr <- plot_hormone("B420qpcr", "B420 target copies [log10(copies/µL DNA)]", bar_black = TRUE)

hormone_specs <- tibble::tibble(
  Sheet = c("FSH", "AMH", "LH", "E2", "Prog", "Niacin"),
  Analyte = c("FSH (U/L)", "AMH (pg/mL)", "LH (pg/mL)",
              "E2 (pmol/L)", "Prog (pmol/L)", "NA (µg/L)")
)

analyte_levels <- c(
  "FSH (U/L)", "AMH (pg/mL)", "LH (pg/mL)",
  "E2 (pmol/L)", "Prog (pmol/L)", "NA (µg/L)"
)

group_levels_display <- rev(group_order)
group_labels_display <- c("Bt+B420", "B420", "Bt+NA", "NA", "Bt", "Control")
names(group_labels_display) <- group_levels_display

hormone_long <- purrr::map2_dfr(
  hormone_specs$Sheet, hormone_specs$Analyte,
  function(sheet_name, analyte_name) {
    openxlsx::read.xlsx(file_path, sheet = sheet_name, startRow = 2) %>%
      tidyr::pivot_longer(dplyr::everything(), names_to = "Group", values_to = "Value") %>%
      dplyr::transmute(
        Analyte = analyte_name,
        Group = factor(standardize_group(Group), levels = group_order),
        Value = as.numeric(Value)
      ) %>%
      dplyr::filter(is.finite(Value), !is.na(Group))
  }
) %>%
  dplyr::mutate(
    Group = factor(Group, levels = group_order),
    Analyte = factor(Analyte, levels = analyte_levels)
  )

hormone_letters <- hormone_long %>%
  dplyr::group_by(Analyte) %>%
  dplyr::group_modify(~{
    fit <- aov(Value ~ Group, data = .x)
    tuk <- TukeyHSD(fit)
    lets <- multcompView::multcompLetters4(fit, tuk)$Group$Letters
    tibble::tibble(Group = names(lets), Letters = unname(lets))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(Group = factor(Group, levels = group_order))

fig3e_boxplots <- list()
for (analyte_index in seq_len(nrow(hormone_specs))) {
  analyte_name <- hormone_specs$Analyte[[analyte_index]]
  sheet_name <- hormone_specs$Sheet[[analyte_index]]
  box_data <- hormone_long %>%
    dplyr::filter(as.character(Analyte) == analyte_name) %>%
    dplyr::mutate(Group = factor(Group, levels = group_order))
  value_range <- range(box_data$Value)
  value_span <- diff(value_range)
  if (!is.finite(value_span) || value_span <= 0) {
    value_span <- max(abs(value_range), 1)
  }
  box_letters <- hormone_letters %>%
    dplyr::filter(as.character(Analyte) == analyte_name) %>%
    dplyr::mutate(
      Group = factor(Group, levels = group_order),
      label_value = max(box_data$Value) + 0.10 * value_span
    )
  p_box <- ggplot(box_data, aes(x = Group, y = Value, color = Group)) +
    stat_boxplot(geom = "errorbar", width = 0.22, linewidth = 0.55,
                 show.legend = FALSE) +
    geom_boxplot(width = 0.52, fill = NA, outlier.shape = NA,
                 linewidth = 0.65, show.legend = FALSE) +
    geom_point(position = position_jitter(width = 0.10, height = 0,
                                         seed = 20261109),
               size = 1.7, alpha = 0.70, show.legend = FALSE) +
    geom_text(data = box_letters,
              aes(x = Group, y = label_value, label = Letters),
              inherit.aes = FALSE, color = "#222222", size = 3.1) +
    scale_color_manual(values = group_colors, guide = "none") +
    scale_x_discrete(limits = rev(group_order),
                     labels = function(x) ifelse(x == "Niacin", "NA", x),
                     drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.07, 0.18))) +
    coord_flip(clip = "off") +
    labs(x = NULL, y = analyte_name) +
    theme_cell(9) +
    theme(legend.position = "none",
          axis.text.y = element_text(size = 9),
          plot.margin = margin(5, 12, 5, 5))
  fig3e_boxplots[[sheet_name]] <- p_box
  save_pdf(p_box,
           file.path(main_dir, paste0("Fig3E", analyte_index, "_",
                                      sheet_name, "_boxplot_points.pdf")),
           width = 3.6, height = 3.0)
}

save_pdf(
  p_Btqpcr,
  file.path(main_dir, "FigureS5B_Bt_qPCR.pdf"),
  3.15, 2.8
)
save_pdf(
  p_B420qpcr,
  file.path(main_dir, "FigureS5B_B420_qPCR.pdf"),
  3.15, 2.8
)

nam_df <- openxlsx::read.xlsx(file_path, sheet = SHEETS$nam_consumption) %>%
  dplyr::transmute(
    Sample, Group,
    Bacteria = toupper(sub("[0-9]+$", "", Sample)),
    NAM_consumption = as.numeric(`NAM消耗0h-24h`)
  )

na_df <- openxlsx::read.xlsx(file_path, sheet = SHEETS$na_production) %>%
  dplyr::transmute(
    Sample, Group,
    NA_production = as.numeric(`NA生成24h-0h`) / 1000
  )

if (anyDuplicated(nam_df[c("Sample", "Group")]) || anyDuplicated(na_df[c("Sample", "Group")])) stop("Conversion data contain duplicate Sample/Group keys.")
if (nrow(dplyr::anti_join(nam_df, na_df, by = c("Sample", "Group"))) || nrow(dplyr::anti_join(na_df, nam_df, by = c("Sample", "Group")))) stop("NAM and NA worksheets have unmatched culture samples.")
conversion_df <- dplyr::inner_join(nam_df, na_df, by = c("Sample", "Group")) %>%
  dplyr::filter(is.finite(NAM_consumption), is.finite(NA_production)) %>%
  dplyr::mutate(
    Group = dplyr::recode(Group, "AddNAM" = "+NAM", "Control" = "Control"),
    Group = factor(Group, levels = c("Control", "+NAM"))
  )

strain_summary <- conversion_df %>%
  dplyr::group_by(Bacteria, Group) %>%
  dplyr::summarise(
    NAM_mean = mean(NAM_consumption, na.rm = TRUE),
    NAM_sem = sd(NAM_consumption, na.rm = TRUE) / sqrt(dplyr::n()),
    NA_mean = mean(NA_production, na.rm = TRUE),
    NA_sem = sd(NA_production, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  ) %>%
  dplyr::rename(
    NAM_consumption = NAM_mean,
    NA_production = NA_mean
  )

cor_df <- strain_summary %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    rho = cor(NAM_consumption, NA_production, method = "spearman"),
    p = cor.test(
      NAM_consumption, NA_production,
      method = "spearman", exact = FALSE
    )$p.value,
    .groups = "drop"
  )

strain_labels <- c(BL = "B. animalis", B420 = "B. animalis", BT = "B. thetaiotaomicron", Bt = "B. thetaiotaomicron",
  EC = "E. coli", EF = "E. faecalis", FP = "F. prausnitzii", MG = "M. gnavus",
  PD = "P. dorei", PM = "P. merdae", PI = "P. intermedia", PV = "P. vulgatus")
plot_conversion_condition <- function(condition_name) {
  plot_df <- strain_summary %>%
    dplyr::filter(Group == condition_name) %>%
    dplyr::mutate(
      Highlight = dplyr::if_else(
        grepl("^(BL|B420)$", Bacteria, ignore.case = TRUE),
        "BL", "Other"
      )
    )
  stat_df <- cor_df %>% dplyr::filter(Group == condition_name)
  stat_label <- paste0(
    "Spearman \u03c1 = ", sprintf("%.2f", stat_df$rho),
    ", P = ", format.pval(stat_df$p, digits = 2, eps = 0.001)
  )

  ggplot(
    plot_df,
    aes(NAM_consumption, NA_production, color = Highlight)
  ) +
    geom_errorbar(
      aes(ymin = NA_production - NA_sem,
          ymax = NA_production + NA_sem),
      width = 0, linewidth = 0.50, alpha = 0.62
    ) +
    geom_errorbar(
      aes(xmin = NAM_consumption - NAM_sem,
          xmax = NAM_consumption + NAM_sem),
      orientation = "y", width = 0,
      linewidth = 0.50, alpha = 0.62
    ) +
    geom_point(
      size = 3.0, alpha = 0.88
    ) +
    geom_text(
      aes(label = dplyr::recode(Bacteria, !!!strain_labels, .default = Bacteria)), size = 2.5, fontface = "italic",
      vjust = -0.95, check_overlap = TRUE,
      show.legend = FALSE
    ) +
    annotate(
      "text", x = -Inf, y = Inf, label = stat_label,
      hjust = -0.03, vjust = 1.3, size = 2.55, color = "#4A4F53"
    ) +
    labs(
      title = condition_name,
      x = expression("NAM consumption ("*mu*"g/L)"),
      y = "NA production (mg/L)"
    ) +
    scale_color_manual(
      values = c("BL" = "#A33F3D", "Other" = "#9AA3AA"),
      guide = "none"
    ) +
    theme_cell(8.2) +
    theme(plot.title = element_text(hjust = 0.5))
}

p_conversion_nam <- plot_conversion_condition("+NAM")
save_pdf(p_conversion_nam, file.path(main_dir, "Fig3F_NAM_consumption_vs_NA_production.pdf"), 4.4, 3.5)

if (!any(strain_summary$Group == "Control", na.rm = TRUE)) {
  stop("No finite paired NAM/NA observations found for Control cultures.")
}
p_conversion_control <- plot_conversion_condition("Control")
save_pdf(
  p_conversion_control,
  file.path(supp_dir, "FigureS6A_Control_NAM_consumption_vs_NA_production.pdf"),
  4.4, 3.5
)


})
