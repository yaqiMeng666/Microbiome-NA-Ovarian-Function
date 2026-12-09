# Figure 2B, D–H; Figure S3A, C–E
local({
source("Source_data_reader.R", local = TRUE)
required_pkgs <- c(
  "openxlsx", "dplyr", "tidyr", "ggplot2", "stringr", "tibble", "scales",
  "vegan"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0) {
  stop(
    "Install required packages first: ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(openxlsx)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(tibble)
  library(scales)
})

output_dir <- output_folder("Figure2_S3_S4")
input_xlsx <- prepare_mouse()
if (!file.exists(input_xlsx)) stop("Input workbook not found: ", input_xlsx)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sheet_names <- openxlsx::getSheetNames(input_xlsx)
if (length(sheet_names) < 3) stop("Expected body weight, estrous cycle, and follicle worksheets.")
required_sheets <- c("AMH", "FSH", "LH", "E2", "Prog")
missing_sheets <- setdiff(required_sheets, sheet_names)
if (length(missing_sheets)) stop("Missing hormone worksheets: ", paste(missing_sheets, collapse = ", "))

save_pdf <- function(plot, filename, width, height) {
  ggplot2::ggsave(
    filename = file.path(output_dir, filename),
    plot = plot,
    device = grDevices::cairo_pdf,
    width = width,
    height = height,
    units = "in",
    bg = "transparent",
    limitsize = FALSE
  )
}

COL <- c(
  "2m-HK" = "#83B5CE",
  "2m-Bt" = "#225F8C",
  "6m-HK" = "#E9ADA0",
  "6m-Bt" = "#A93B43",
  "HBT"   = "#E9ADA0",
  "BT"    = "#A93B43",
  "neutral" = "#A7A7A7",
  "text" = "#2B2B2B"
)

AGE_COL <- c("2 months" = "#3F79A7", "6 months" = "#A93B43")

normalize_mouse_group <- function(x) {
  x <- as.character(x)
  dplyr::recode(
    x,
    "T_H_2" = "2m-HK",
    "H_T_2" = "2m-HK",
    "T_2"   = "2m-Bt",
    "T_H_6" = "6m-HK",
    "H_T_6" = "6m-HK",
    "T_6"   = "6m-Bt",
    .default = x
  )
}

add_design_columns <- function(df, group_col = "Group") {
  group_value <- normalize_mouse_group(df[[group_col]])
  df[[group_col]] <- factor(
    group_value,
    levels = c("2m-HK", "2m-Bt", "6m-HK", "6m-Bt")
  )
  df$Age <- factor(
    ifelse(grepl("^2m", group_value), "2 months", "6 months"),
    levels = c("2 months", "6 months")
  )
  df$Treatment <- factor(
    ifelse(grepl("-HK$", group_value), "HK-Bt", "Viable Bt"),
    levels = c("HK-Bt", "Viable Bt")
  )
  df
}

theme_cm <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(color = COL[["text"]]),
      axis.text = element_text(color = COL[["text"]]),
      axis.title = element_text(color = COL[["text"]]),
      axis.line = element_line(linewidth = 0.45, color = COL[["text"]]),
      axis.ticks = element_line(linewidth = 0.45, color = COL[["text"]]),
      legend.title = element_blank(),
      legend.key = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", margin = margin(b = 4)),
      plot.margin = margin(6, 8, 6, 6)
    )
}

mean_ci <- function(x, conf = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  m <- mean(x)
  if (n < 2) return(c(mean = m, lower = NA_real_, upper = NA_real_, n = n))
  se <- stats::sd(x) / sqrt(n)
  crit <- stats::qt((1 + conf) / 2, df = n - 1)
  c(mean = m, lower = m - crit * se, upper = m + crit * se, n = n)
}

p_label <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", formatC(p, digits = 3, format = "f"))
  )
}

weight_wide <- read.xlsx(input_xlsx, sheet = 1)

weight_long <- weight_wide %>%
  pivot_longer(
    cols = matches("^d\\d+$"),
    names_to = "Day",
    values_to = "Weight"
  ) %>%
  mutate(
    Day = as.numeric(str_remove(Day, "^d")),
    Weight = as.numeric(Weight)
  ) %>%
  add_design_columns("Group") %>%
  filter(is.finite(Weight))

weight_summary <- weight_long %>%
  group_by(Age, Group, Treatment, Day) %>%
  summarise(
    stat = list(mean_ci(Weight)),
    .groups = "drop"
  ) %>%
  unnest_wider(stat)

p_weight <- ggplot(
  weight_summary,
  aes(
    Day, mean,
    color = Group,
    linetype = Treatment,
    group = Group
  )
) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.35,
    linewidth = 0.38,
    alpha = 0.72,
    show.legend = FALSE
  ) +
  geom_line(linewidth = 0.82) +
  geom_point(size = 1.65, show.legend = FALSE) +
  facet_wrap(~Age, nrow = 1, scales = "free_y") +
  scale_color_manual(values = COL) +
  scale_linetype_manual(
    values = c("HK-Bt" = "22", "Viable Bt" = "solid")
  ) +
  labs(x = "Day", y = "Body weight (g)") +
  theme_cm() +
  theme(
    legend.position = "top",
    legend.key.width = grid::unit(1.2, "cm"),
    panel.spacing = grid::unit(0.65, "cm")
  ) +
  guides(
    color = guide_legend(order = 1, override.aes = list(linewidth = 1)),
    linetype = guide_legend(order = 2)
  )

save_pdf(p_weight, "FigureS3A_body_weight.pdf", 6.7, 2.7)

cycle_wide <- read.xlsx(input_xlsx, sheet = 2)

cycle_long <- cycle_wide %>%
  pivot_longer(
    cols = any_of(c("Proestrus", "Estrus", "Metestrus/Diestrus")),
    names_to = "Stage",
    values_to = "Days"
  ) %>%
  mutate(
    Days = as.numeric(Days),
    Stage = factor(
      Stage,
      levels = c("Proestrus", "Estrus", "Metestrus/Diestrus"),
      labels = c("Proestrus", "Estrus", "Metestrus/\nDiestrus")
    )
  ) %>%
  add_design_columns("Group") %>%
  filter(is.finite(Days))

cycle_summary <- cycle_long %>%
  group_by(Age, Group, Treatment, Stage) %>%
  summarise(
    stat = list(mean_ci(Days)),
    .groups = "drop"
  ) %>%
  unnest_wider(stat)

cycle_tests <- cycle_long %>%
  group_by(Age, Stage) %>%
  summarise(
    p = tryCatch(
      t.test(Days ~ Treatment)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  group_by(Age) %>%
  mutate(
    p_holm = p.adjust(p, method = "holm"),
    label = case_when(
      p < 0.001 ~ "***",
      p < 0.01 ~ "**",
      p < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  ungroup()

cycle_summary_bar <- cycle_long %>%
  group_by(Age, Group, Treatment, Stage) %>%
  summarise(
    mean = mean(Days, na.rm = TRUE),
    sem = sd(Days, na.rm = TRUE) / sqrt(sum(is.finite(Days))),
    .groups = "drop"
  )

cycle_brackets <- cycle_long %>%
  group_by(Age, Stage) %>%
  summarise(
    ymax = max(Days, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(cycle_tests, by = c("Age", "Stage")) %>%
  mutate(
    stage_num = as.numeric(Stage),
    xmin = stage_num - 0.19,
    xmax = stage_num + 0.19,

    y = max(cycle_long$Days, na.rm = TRUE) +
      max(0.65, 0.08 * diff(range(cycle_long$Days, na.rm = TRUE))),
    label_y = y +
      max(0.20, 0.025 * diff(range(cycle_long$Days, na.rm = TRUE)))
  )

p_cycle <- ggplot(
  cycle_summary_bar,
  aes(Stage, mean, fill = Group)
) +

  annotate(
    "rect",
    xmin = 2.52,
    xmax = 3.48,
    ymin = -Inf,
    ymax = Inf,
    fill = "#F7ECEA",
    alpha = 0.70
  ) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = NA
  ) +
  geom_errorbar(
    aes(ymin = mean - sem, ymax = mean + sem),
    position = position_dodge(width = 0.72),
    width = 0.14,
    linewidth = 0.55
  ) +
  geom_point(
    data = cycle_long,
    aes(Stage, Days, color = Group),
    position = position_jitterdodge(
      jitter.width = 0.055,
      dodge.width = 0.72
    ),
    inherit.aes = FALSE,
    size = 1.25,
    alpha = 0.50
  ) +
  geom_segment(
    data = cycle_brackets,
    aes(x = xmin, xend = xmax, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.48,
    color = COL[["text"]]
  ) +
  geom_segment(
    data = cycle_brackets,
    aes(x = xmin, xend = xmin, y = y, yend = y - 0.16),
    inherit.aes = FALSE,
    linewidth = 0.48,
    color = COL[["text"]]
  ) +
  geom_segment(
    data = cycle_brackets,
    aes(x = xmax, xend = xmax, y = y, yend = y - 0.16),
    inherit.aes = FALSE,
    linewidth = 0.48,
    color = COL[["text"]]
  ) +
  geom_text(
    data = cycle_brackets,
    aes(x = stage_num, y = label_y, label = label),
    inherit.aes = FALSE,
    family = "sans",
    fontface = "bold",
    size = 2.8,
    color = COL[["text"]]
  ) +
  facet_wrap(~Age, nrow = 1) +
  scale_fill_manual(values = COL) +
  scale_color_manual(values = COL) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.18))
  ) +
  labs(x = NULL, y = "Days in each stage") +
  theme_cm() +
  theme(
    legend.position = "top",
    panel.spacing = grid::unit(0.65, "cm"),
    legend.key.width = grid::unit(0.7, "cm"),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

save_pdf(p_cycle, "Figure2B_estrous_stage_statistics.pdf", 6.8, 3.45)

cycle_trace_wide <- read.xlsx(input_xlsx, sheet = 2)

cycle_day_cols <- grep(
  "^(Day|day|DAY|d)[._ -]*[0-9]+$",
  names(cycle_trace_wide),
  value = TRUE
)
cycle_day_cols <- cycle_day_cols[
  order(as.numeric(str_extract(cycle_day_cols, "[0-9]+")))
]

if (length(cycle_day_cols) == 0) {
  stop("Sheet 2 must contain daily columns such as Day1, Day2, ... Day11.")
}

sample_col <- intersect(
  c("Sample", "MouseID", "Mouse_ID", "Mouse", "AnimalID", "ID"),
  names(cycle_trace_wide)
)[1]

if (is.na(sample_col)) {
  cycle_trace_wide <- cycle_trace_wide %>%
    group_by(Group) %>%
    mutate(Sample = paste0("M", row_number())) %>%
    ungroup()
  sample_col <- "Sample"
}

if (sample_col != "Sample") {
  cycle_trace_wide <- cycle_trace_wide %>%
    rename(Sample = all_of(sample_col))
}

cycle_trace_long <- cycle_trace_wide %>%
  add_design_columns("Group") %>%
  filter(!is.na(Group), !is.na(Sample)) %>%
  pivot_longer(
    cols = all_of(cycle_day_cols),
    names_to = "Day_label",
    values_to = "Stage"
  ) %>%
  mutate(
    Day = as.numeric(str_extract(Day_label, "[0-9]+")),
    Stage_clean = str_to_upper(str_remove_all(as.character(Stage), "\\s+")),
    Stage_num = case_when(
      Stage_clean %in% c("M/D", "MD", "M-D", "METESTRUS/DIESTRUS") ~ 1,
      Stage_clean %in% c("E", "ESTRUS") ~ 2,
      Stage_clean %in% c("P", "PROESTRUS") ~ 3,
      TRUE ~ NA_real_
    ),
    Sample = factor(Sample, levels = unique(Sample))
  ) %>%
  filter(is.finite(Day), is.finite(Stage_num))

cycle_trace_mode_line <- cycle_trace_long %>%
  group_by(Age, Treatment, Group, Day, Stage_num) %>%
  summarise(
    n_mice = n_distinct(Sample),
    first_record = min(as.integer(Sample)),
    .groups = "drop"
  ) %>%
  group_by(Age, Treatment, Group, Day) %>%
  mutate(
    max_n = max(n_mice),
    tied_mode = sum(n_mice == max_n) > 1
  ) %>%
  filter(n_mice == max_n) %>%
  arrange(first_record, .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup()

age_line_colors <- c(
  "2 months" = "#3C5488",
  "6 months" = "#B23A3F"
)

p_cycle_individual <- ggplot(
  cycle_trace_long,
  aes(x = Day, y = Stage_num, color = Age)
) +
  geom_line(
    aes(group = interaction(Group, Sample)),
    linewidth = 0.42,
    alpha = 0.20
  ) +
  geom_point(
    aes(group = interaction(Group, Sample)),
    size = 0.70,
    alpha = 0.22
  ) +
  geom_line(
    data = cycle_trace_mode_line,
    aes(x = Day, y = Stage_num, group = Group, color = Age),
    inherit.aes = FALSE,
    linewidth = 1.15,
    alpha = 1
  ) +
  facet_grid(
    rows = vars(Age),
    cols = vars(Treatment),
    labeller = labeller(
      Treatment = c("HK-Bt" = "Control", "Viable Bt" = "Bt")
    )
  ) +
  scale_color_manual(values = age_line_colors) +
  scale_y_continuous(
    breaks = c(1, 2, 3),
    labels = c("M/D", "E", "P"),
    limits = c(0.85, 3.15),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    breaks = sort(unique(cycle_trace_long$Day)),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(x = "Day", y = "Estrous stage") +
  theme_cm(8.5) +
  theme(
    legend.position = "none",
    panel.spacing = grid::unit(0.55, "cm"),
    panel.grid.major.y = element_line(color = "#E7E7E7", linewidth = 0.32),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

save_pdf(
  p_cycle_individual,
  "Fig2B_estrous_trajectories.pdf",
  7.2,
  4.8
)

follicle_wide <- read.xlsx(input_xlsx, sheet = "卵泡计数") %>%
  add_design_columns("Group")

follicle_classes <- intersect(
  c("Primordial", "Primary", "Secondary", "Antral", "Atretic"),
  names(follicle_wide)
)

follicle_long <- follicle_wide %>%
  pivot_longer(
    cols = all_of(follicle_classes),
    names_to = "Follicle_class",
    values_to = "Value"
  ) %>%
  mutate(
    Value = as.numeric(Value),
    Follicle_class = factor(
      Follicle_class,
      levels = rev(c(
        "Primordial", "Primary", "Secondary", "Antral", "Atretic"
      ))
    )
  ) %>%
  filter(is.finite(Value))

follicle_order <- c(
  "Primordial", "Primary", "Secondary", "Antral", "Atretic"
)

follicle_plot_long <- follicle_long %>%
  mutate(
    Follicle_class = factor(
      as.character(Follicle_class),
      levels = follicle_order
    )
  )

follicle_plot_summary <- follicle_plot_long %>%
  group_by(Age, Group, Treatment, Follicle_class) %>%
  summarise(
    mean = mean(Value, na.rm = TRUE),
    sem = sd(Value, na.rm = TRUE) / sqrt(sum(is.finite(Value))),
    .groups = "drop"
  )

follicle_pairwise <- follicle_plot_long %>%
  group_by(Age, Follicle_class) %>%
  summarise(
    p_raw = tryCatch(
      t.test(Value ~ Treatment)$p.value,
      error = function(e) NA_real_
    ),
    ymax = max(Value, na.rm = TRUE),
    yrange = diff(range(Value, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  group_by(Age) %>%
  mutate(
    p_holm = p.adjust(p_raw, method = "holm")
  ) %>%
  ungroup() %>%
  mutate(
    class_num = as.numeric(Follicle_class),
    xmin = class_num - 0.13,
    xmax = class_num + 0.13,

    bracket_y = ymax + pmax(0.65, 0.10 * yrange),
    label_y = bracket_y + pmax(0.22, 0.035 * yrange),
    label = case_when(
      p_raw < 0.001 ~ "***",
      p_raw < 0.01 ~ "**",
      p_raw < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

follicle_plot_summary <- follicle_plot_summary %>%
  mutate(
    Follicle_class = factor(
      as.character(Follicle_class),
      levels = follicle_order
    )
  )

follicle_sig_display <- follicle_pairwise %>%
  filter(Follicle_class == "Atretic", label != "") %>%
  mutate(
    x_label = ymax + pmax(0.8, 0.08 * yrange)
  )

follicle_id_col <- intersect(
  c("Sample", "MouseID", "Mouse_ID", "Mouse", "AnimalID", "ID"),
  names(follicle_wide)
)[1]

if (is.na(follicle_id_col)) {
  follicle_wide <- follicle_wide %>%
    group_by(Group) %>%
    mutate(Sample = paste0("M", row_number())) %>%
    ungroup()
  follicle_id_col <- "Sample"
}

if (follicle_id_col != "Sample") {
  follicle_wide <- follicle_wide %>%
    rename(Sample = all_of(follicle_id_col))
}

follicle_composition <- follicle_wide %>%
  filter(!is.na(Group), !is.na(Sample)) %>%
  pivot_longer(
    cols = all_of(follicle_classes),
    names_to = "Follicle_class",
    values_to = "Value"
  ) %>%
  mutate(Value = as.numeric(Value)) %>%
  group_by(Age, Treatment, Group, Sample) %>%
  mutate(
    Mouse_total = sum(Value, na.rm = TRUE),
    Percentage = 100 * Value / Mouse_total
  ) %>%
  ungroup() %>%
  filter(is.finite(Percentage), Mouse_total > 0) %>%
  mutate(
    Sample = factor(Sample, levels = unique(Sample)),
    Follicle_class = factor(
      Follicle_class,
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

p_follicle_count <- ggplot(
  follicle_composition,
  aes(x = Sample, y = Percentage, fill = Follicle_class)
) +
  geom_col(width = 0.88, color = "white", linewidth = 0.22) +
  facet_grid(
    cols = vars(Age, Treatment),
    scales = "free_x",
    space = "free_x",
    labeller = labeller(
      Treatment = c("HK-Bt" = "Control", "Viable Bt" = "Bt")
    )
  ) +
  scale_fill_manual(
    values = follicle_colors,
    breaks = c("Primordial", "Primary", "Secondary", "Antral", "Atretic"),
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(0, 100), expand = FALSE) +
  labs(x = NULL, y = "Follicle composition (%)", fill = NULL) +
  theme_cm(8.5) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    panel.border = element_rect(
      color = "#D3D3D3", fill = NA, linewidth = 0.38
    ),
    panel.spacing.x = grid::unit(0.42, "cm"),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.key.width = grid::unit(0.34, "cm"),
    legend.key.height = grid::unit(0.34, "cm")
  )

save_pdf(
  p_follicle_count,
  "Fig2D_follicle_composition.pdf",
  8.0,
  4.0
)

hormone_sheets <- c("AMH", "FSH", "LH", "E2", "Prog")

read_hormone_sheet <- function(sheet_name) {
  dat <- read.xlsx(input_xlsx, sheet = sheet_name, startRow = 2)
  dat %>%
    pivot_longer(
      cols = everything(),
      names_to = "Group",
      values_to = "Value"
    ) %>%
    mutate(
      Value = as.numeric(Value),
      Hormone = sheet_name
    ) %>%
    add_design_columns("Group") %>%
    filter(is.finite(Value))
}

hormone_long <- bind_rows(lapply(hormone_sheets, read_hormone_sheet)) %>%
  mutate(
    Hormone = factor(
      Hormone,
      levels = rev(c("AMH", "FSH", "LH", "E2", "Prog"))
    )
  )

hormone_limits <- hormone_long %>%
  group_by(Hormone) %>%
  summarise(
    panel_min = min(Value, na.rm = TRUE),
    panel_max = max(Value, na.rm = TRUE),
    panel_range = panel_max - panel_min,
    .groups = "drop"
  )

hormone_pairwise <- hormone_long %>%
  group_by(Hormone, Age) %>%
  summarise(
    p_raw = tryCatch(
      t.test(Value ~ Treatment)$p.value,
      error = function(e) NA_real_
    ),
    ymax = max(Value, na.rm = TRUE),
    yrange = diff(range(Value, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  group_by(Age) %>%
  mutate(
    p_holm = p.adjust(p_raw, method = "holm")
  ) %>%
  ungroup() %>%
  left_join(hormone_limits, by = "Hormone") %>%
  mutate(
    xmin = ifelse(Age == "2 months", 1, 3),
    xmax = ifelse(Age == "2 months", 2, 4),

    bracket_y = panel_max + pmax(
      0.08 * panel_range,
      0.04 * abs(panel_max)
    ),
    label_y = bracket_y + pmax(
      0.025 * panel_range,
      0.012 * abs(panel_max)
    ),
    label = case_when(
      is.na(p_raw) ~ "NA",
      p_raw < 0.001 ~ "P < 0.001",
      p_raw < 0.05 ~ paste0(
        "P = ",
        formatC(p_raw, digits = 3, format = "f")
      ),
      TRUE ~ "ns"
    )
  )

hormone_summary <- hormone_long %>%
  group_by(Hormone, Group, Age, Treatment) %>%
  summarise(
    mean = mean(Value, na.rm = TRUE),
    sem = sd(Value, na.rm = TRUE) / sqrt(sum(is.finite(Value))),
    .groups = "drop"
  )

add_pairwise_brackets <- function(plot, bracket_data, text_size = 2.7) {
  plot +
    geom_segment(
      data = bracket_data,
      aes(x = xmin, xend = xmax, y = bracket_y, yend = bracket_y),
      inherit.aes = FALSE,
      linewidth = 0.48,
      color = COL[["text"]]
    ) +
    geom_segment(
      data = bracket_data,
      aes(
        x = xmin, xend = xmin,
        y = bracket_y,
        yend = bracket_y - 0.025 * pmax(yrange, abs(ymax) * 0.05)
      ),
      inherit.aes = FALSE,
      linewidth = 0.48,
      color = COL[["text"]]
    ) +
    geom_segment(
      data = bracket_data,
      aes(
        x = xmax, xend = xmax,
        y = bracket_y,
        yend = bracket_y - 0.025 * pmax(yrange, abs(ymax) * 0.05)
      ),
      inherit.aes = FALSE,
      linewidth = 0.48,
      color = COL[["text"]]
    ) +
    geom_text(
      data = bracket_data,
      aes(x = (xmin + xmax) / 2, y = label_y, label = label),
      inherit.aes = FALSE,
      family = "sans",
      fontface = "bold",
      size = text_size,
      color = COL[["text"]]
    )
}

main_hormone_order <- c("FSH", "AMH", "LH", "E2", "Prog")
hormone_facet_labels <- c(
  "FSH" = "FSH (U/L)\nprimary phenotype",
  "AMH" = "AMH (pg/mL)",
  "LH" = "LH (pg/mL)",
  "E2" = "E2 (pmol/L)",
  "Prog" = "Prog (pmol/L)"
)

hormone_main_data <- hormone_long %>%
  mutate(
    Hormone = factor(as.character(Hormone), levels = main_hormone_order)
  )

hormone_main_summary <- hormone_summary %>%
  mutate(
    Hormone = factor(as.character(Hormone), levels = main_hormone_order)
  )

hormone_main_brackets <- hormone_pairwise %>%
  mutate(
    Hormone = factor(as.character(Hormone), levels = main_hormone_order)
  )

fsh_background <- tibble(
  Hormone = factor("FSH", levels = main_hormone_order),
  xmin = -Inf,
  xmax = Inf,
  ymin = -Inf,
  ymax = Inf
)

p_all_hormones <- ggplot(
  hormone_main_data,
  aes(Group, Value, color = Group, fill = Group)
) +
  geom_rect(
    data = fsh_background,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#F8ECEA",
    alpha = 0.80
  ) +
  geom_boxplot(
    width = 0.46,
    alpha = 0.15,
    outlier.shape = NA,
    linewidth = 0.52
  ) +
  geom_point(
    position = position_jitter(width = 0.070),
    size = 1.18,
    alpha = 0.48
  ) +
  geom_errorbar(
    data = hormone_main_summary,
    aes(y = mean, ymin = mean - sem, ymax = mean + sem),
    width = 0.10,
    linewidth = 0.58,
    show.legend = FALSE
  ) +
  geom_point(
    data = hormone_main_summary,
    aes(y = mean),
    shape = 18,
    size = 2.15,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~Hormone,
    nrow = 1,
    scales = "free_y",
    labeller = labeller(
      Hormone = as_labeller(hormone_facet_labels)
    )
  ) +
  scale_color_manual(values = COL) +
  scale_fill_manual(values = COL) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.25))) +
  labs(x = NULL, y = "Measured concentration") +
  theme_cm(8.2) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.text = element_text(face = "bold"),
    panel.spacing = grid::unit(0.48, "cm")
  )

p_all_hormones <- add_pairwise_brackets(
  p_all_hormones,
  hormone_main_brackets,
  text_size = 2.45
)

save_pdf(
  p_all_hormones,
  "Fig2E_serum_hormones.pdf",
  10.4,
  3.45
)

extra_specs <- list(
  list(sheet = "卵巢系数", file = "FigureS3C_Ovarian_index", axis = "Ovarian index"),
  list(sheet = "卵巢周围脂肪", file = "FigureS3C_Periovarian_fat_index", axis = "Periovarian fat index"),
  list(sheet = "脾脏系数", file = "FigureS3C_Spleen_index", axis = "Spleen index"),
  list(sheet = "血液NAD", file = "FigureS3E_Blood_NAD", axis = "Blood NAD+ (nmol/mL)")
)
for (spec in extra_specs) {
  if (!spec$sheet %in% sheet_names) stop("Missing worksheet: ", spec$sheet)
  raw <- read.xlsx(input_xlsx, sheet = spec$sheet, startRow = 2)
  recognized <- c("2m-HK", "2m-Bt", "6m-HK", "6m-Bt")
  normalized <- normalize_mouse_group(names(raw))
  if (any(!normalized %in% recognized)) stop("Unknown group in ", spec$sheet)
  dat <- raw %>% mutate(Sample_row = row_number()) %>%
    pivot_longer(-Sample_row, names_to = "Group", values_to = "Value") %>%
    mutate(Value = as.numeric(Value)) %>% add_design_columns() %>%
    filter(is.finite(Value)) %>% mutate(Group = droplevels(Group))
  groups <- levels(dat$Group)
  summary <- dat %>% group_by(Group, Age, Treatment) %>%
    summarise(n = n(), mean = mean(Value), sd = sd(Value),
              sem = sd(Value)/sqrt(n()), .groups = "drop")
  span <- max(diff(range(dat$Value)), 0.05 * abs(max(dat$Value)), 1e-8)
  stats <- dat %>% group_by(Age) %>% summarise(
    p_raw = tryCatch(t.test(Value ~ Treatment, var.equal = FALSE)$p.value,
                     error = function(e) NA_real_),
    ymax = max(Value), yrange = diff(range(Value)), .groups = "drop") %>%
    mutate(xmin = match(ifelse(Age == "2 months", "2m-HK", "6m-HK"), groups),
           xmax = match(ifelse(Age == "2 months", "2m-Bt", "6m-Bt"), groups),
           bracket_y = max(dat$Value) + 0.08 * span,
           label_y = bracket_y + 0.045 * span,
           label = case_when(is.na(p_raw) ~ "NA", p_raw < 0.001 ~ "P < 0.001",
             p_raw < 0.05 ~ paste0("P = ", formatC(p_raw, digits = 3, format = "f")),
             TRUE ~ "ns"))
  p <- ggplot(dat, aes(Group, Value, color = Group, fill = Group)) +
    geom_boxplot(width = 0.46, alpha = 0.15, outlier.shape = NA, linewidth = 0.52) +
    geom_point(position = position_jitter(width = 0.070, seed = 20261010),
               size = 1.18, alpha = 0.48) +
    geom_errorbar(data = summary, aes(y = mean, ymin = mean-sem, ymax = mean+sem),
                  width = 0.10, linewidth = 0.58, show.legend = FALSE) +
    geom_point(data = summary, aes(y = mean), shape = 18, size = 2.15,
               show.legend = FALSE) +
    scale_color_manual(values = COL) + scale_fill_manual(values = COL) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.25))) +
    labs(x = NULL, y = spec$axis) + theme_cm(8.2) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
  p <- add_pairwise_brackets(p, stats, text_size = 2.45)
  save_pdf(p, paste0(spec$file, ".pdf"), ifelse(length(groups)==4, 3.7, 2.7), 3.45)

}

pca_input <- sd_block("FigureS3_73")
pca_df <- pca_input %>% transmute(Sample,Group=ifelse(Treatment=="HK","HBT","BT"),PC1=.data[["PC1 score"]],PC2=.data[["PC2 score"]])
pca_var <- c(60.2,10.5)
permanova_text <- NULL
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = Group, fill = Group)) +
  stat_ellipse(
    geom = "polygon",
    level = 0.80,
    alpha = 0.10,
    color = NA,
    show.legend = FALSE
  ) +
  stat_ellipse(level = 0.80, linewidth = 0.65, show.legend = FALSE) +
  geom_point(size = 2.4, alpha = 0.90, stroke = 0) +
  scale_color_manual(values = COL) +
  scale_fill_manual(values = COL) +
  labs(
    x = paste0("PC1 (", round(pca_var[1], 1), "%)"),
    y = paste0("PC2 (", round(pca_var[2], 1), "%)"),
    subtitle = permanova_text
  ) +
  theme_cm() +
  theme(
    legend.position = "top",
    plot.subtitle = element_text(size = 8)
  )

save_pdf(p_pca, "FigS2C_fecal_metabolome_PCA.pdf", 3.75, 3.25)

na_input <- sd_block("Figure2_108")
na_long <- na_input %>% transmute(Sample,Group=ifelse(Treatment=="HK","HBT","BT"),Abundance=.data[["NA log2(abundance + 1)"]])
na_summary <- na_long %>%
  group_by(Group) %>%
  summarise(stat = list(mean_ci(Abundance)), .groups = "drop") %>%
  unnest_wider(stat)

na_test <- t.test(Abundance ~ Group, data = na_long)
na_effect_value <- mean(
  na_long$Abundance[na_long$Group == "BT"]
) - mean(
  na_long$Abundance[na_long$Group == "HBT"]
)
na_annotation <- paste0(
  "Δlog2 = ",
  formatC(na_effect_value, digits = 2, format = "f"),
  "; ",
  p_label(na_test$p.value)
)

p_na_main <- ggplot(na_long, aes(Group, Abundance, color = Group)) +
  geom_point(
    position = position_jitter(width = 0.075),
    size = 1.85,
    alpha = 0.58
  ) +
  geom_errorbar(
    data = na_summary,
    aes(y = mean, ymin = lower, ymax = upper),
    width = 0.10,
    linewidth = 0.72
  ) +
  geom_point(
    data = na_summary,
    aes(y = mean),
    shape = 18,
    size = 2.3
  ) +
  scale_color_manual(values = COL) +
  labs(
    x = NULL,
    y = expression("Nicotinic acid (log"[2]*" abundance)"),
    subtitle = na_annotation
  ) +
  theme_cm() +
  theme(
    legend.position = "none",
    plot.subtitle = element_text(size = 8, hjust = 0.5)
  )

save_pdf(p_na_main, "Fig2F_fecal_nicotinic_acid.pdf", 3.15, 3.2)

tca_input <- sd_block("Figure2_144")
for (key in unique(tca_input$Metabolite)) {
 dat <- tca_input %>% filter(Metabolite == key) %>%
   transmute(Sample,Group=ifelse(Treatment=="HK","HBT","BT"),Relative=.data[["Relative abundance"]])
 sums <- dat %>% group_by(Group) %>% summarise(Mean=mean(Relative),SEM=sd(Relative)/sqrt(n()),.groups="drop")
 q_label <- NULL
  mini <- ggplot(sums, aes(Group, Mean, fill = Group)) +
    geom_col(width = 0.56, color = NA) +
    geom_errorbar(aes(ymin = pmax(0, Mean - SEM), ymax = Mean + SEM),
                  width = 0.15, linewidth = 0.35) +
    geom_point(data = dat, aes(Group, Relative), inherit.aes = FALSE,
               position = position_jitter(width = 0.055, seed = 41),
               size = 0.85, alpha = 0.65, color = "#454545") +
    scale_fill_manual(values = c(HBT = "#E9ADA0", BT = "#A93B43")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = NULL, y = "Relative abundance", title = gsub("_", " ", key),
         subtitle = q_label) +
    theme_classic(base_size = 7, base_family = "sans") +
    theme(legend.position = "none", plot.title = element_text(size = 8),
          plot.subtitle = element_text(size = 6),
          plot.margin = margin(3, 3, 3, 3))
  save_pdf(mini, paste0("Fig2H_inset_", key, ".pdf"), 1.6, 1.65)

}

kegg_input <- sd_block("Figure2_130")
enrichment_result_BT <- kegg_input %>% transmute(ID=.data[["Pathway ID"]],Name=Pathway,GeneRatio=.data[["Compound ratio"]],p.adjust=.data[["BH FDR"]],`-log10(p.adj)`=.data[["Minus log10 FDR"]])
top10_results <- enrichment_result_BT %>%
  dplyr::arrange(p.adjust) %>%
  head(10)

top10_results$GeneRatio_numeric <- vapply(
  top10_results$GeneRatio,
  function(x) {
    ratio <- strsplit(as.character(x), "/")[[1]]
    as.numeric(ratio[1]) / as.numeric(ratio[2])
  },
  numeric(1)
)

old_pathway_order <- c(
  "Alanine, aspartate and glutamate metabolism",
  "Tyrosine metabolism",
  "Valine, leucine and isoleucine biosynthesis",
  "Central carbon metabolism in cancer",
  "Arginine and proline metabolism",
  "Citrate cycle (TCA cycle)",
  "Glucagon signaling pathway",
  "Phenylalanine metabolism",
  "Regulation of lipolysis in adipocytes",
  "Nicotinate and nicotinamide metabolism"
)

missing_from_top10 <- setdiff(old_pathway_order, as.character(top10_results$Name))
unexpected_in_top10 <- setdiff(as.character(top10_results$Name), old_pathway_order)
if (length(missing_from_top10) > 0 || length(unexpected_in_top10) > 0) {
  stop(
    paste0(
      "Current KEGG top-10 set differs from the historical Figure 2G set. ",
      "Missing: ", paste(missing_from_top10, collapse = ", "),
      "; unexpected: ", paste(unexpected_in_top10, collapse = ", "),
      ". Inspect enrichment_result_BT before plotting."
    )
  )
}

top10_results <- top10_results %>%
  dplyr::mutate(
    Name = factor(as.character(Name), levels = rev(old_pathway_order))
  )

p_kegg <- ggplot(
  top10_results,
  aes(
    x = `-log10(p.adj)`,
    y = Name,
    size = GeneRatio_numeric
  )
) +
  geom_point(color = "#a50f15", alpha = 0.8) +
  labs(
    x = expression(-log[10] * " FDR"),
    y = NULL,
    size = "Compound ratio"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    axis.line = element_line(linewidth = 1),
    legend.position = "right"
  )

save_pdf(
  p_kegg,
  "Fig2G_pathway_enrichment.pdf",
  8,
  5.5
)

})
# Figure S4A–B, D–E
local({
source("Source_data_reader.R", local = TRUE)
required_pkgs <- c(
  "openxlsx", "dplyr", "tidyr", "ggplot2", "stringr", "tibble", "scales"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0) {
  stop(
    "Install required packages first: ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(openxlsx)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(tibble)
  library(scales)
})

output_dir <- output_folder("Figure2_S3_S4")
input_xlsx <- prepare_mouse(pd=TRUE)
if (!file.exists(input_xlsx)) stop("Input workbook not found: ", input_xlsx)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sheet_names <- openxlsx::getSheetNames(input_xlsx)
if (length(sheet_names) < 3) stop("Expected body weight, estrous cycle, and follicle worksheets.")
required_sheets <- c("AMH", "FSH", "LH", "E2", "Prog")
missing_sheets <- setdiff(required_sheets, sheet_names)
if (length(missing_sheets)) stop("Missing hormone worksheets: ", paste(missing_sheets, collapse = ", "))

save_pdf <- function(plot, filename, width, height) {
  ggplot2::ggsave(
    filename = file.path(output_dir, filename),
    plot = plot,
    device = grDevices::cairo_pdf,
    width = width,
    height = height,
    units = "in",
    bg = "transparent",
    limitsize = FALSE
  )
}

COL <- c(
  "2m-HK" = "#7EA4C2",
  "2m-Pd" = "#004E85",
  "6m-HK" = "#E6C08C",
  "6m-Pd" = "#DF8932",
  "HBT"   = "#E6C08C",
  "BT"    = "#DF8932",
  "neutral" = "#A7A7A7",
  "text" = "#2B2B2B"
)

AGE_COL <- c("2 months" = "#3F79A7", "6 months" = "#DF8932")

normalize_mouse_group <- function(x) {
  x <- as.character(x)
  dplyr::recode(
    x,
    "T_H_2" = "2m-HK",
    "H_T_2" = "2m-HK",
    "T_2"   = "2m-Pd",
    "T_H_6" = "6m-HK",
    "H_T_6" = "6m-HK",
    "T_6"   = "6m-Pd",
    .default = x
  )
}

add_design_columns <- function(df, group_col = "Group") {
  group_value <- normalize_mouse_group(df[[group_col]])
  if (any(!group_value %in% c("2m-HK", "2m-Pd", "6m-HK", "6m-Pd"))) stop("Unknown mouse group: ", paste(unique(group_value), collapse = ", "))
  df[[group_col]] <- factor(
    group_value,
    levels = c("2m-HK", "2m-Pd", "6m-HK", "6m-Pd")
  )
  df$Age <- factor(
    ifelse(grepl("^2m", group_value), "2 months", "6 months"),
    levels = c("2 months", "6 months")
  )
  df$Treatment <- factor(
    ifelse(grepl("-HK$", group_value), "HK-Pd", "Viable Pd"),
    levels = c("HK-Pd", "Viable Pd")
  )
  df
}

theme_cm <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(color = COL[["text"]]),
      axis.text = element_text(color = COL[["text"]]),
      axis.title = element_text(color = COL[["text"]]),
      axis.line = element_line(linewidth = 0.45, color = COL[["text"]]),
      axis.ticks = element_line(linewidth = 0.45, color = COL[["text"]]),
      legend.title = element_blank(),
      legend.key = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", margin = margin(b = 4)),
      plot.margin = margin(6, 8, 6, 6)
    )
}

mean_ci <- function(x, conf = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  m <- mean(x)
  if (n < 2) return(c(mean = m, lower = NA_real_, upper = NA_real_, n = n))
  se <- stats::sd(x) / sqrt(n)
  crit <- stats::qt((1 + conf) / 2, df = n - 1)
  c(mean = m, lower = m - crit * se, upper = m + crit * se, n = n)
}

p_label <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", formatC(p, digits = 3, format = "f"))
  )
}

set.seed(20261013)
cycle_wide <- read.xlsx(input_xlsx, sheet = "发情")

cycle_long <- cycle_wide %>%
  pivot_longer(
    cols = any_of(c("Proestrus", "Estrus", "Metestrus/Diestrus")),
    names_to = "Stage",
    values_to = "Days"
  ) %>%
  mutate(
    Days = as.numeric(Days),
    Stage = factor(
      Stage,
      levels = c("Proestrus", "Estrus", "Metestrus/Diestrus"),
      labels = c("Proestrus", "Estrus", "Metestrus/\nDiestrus")
    )
  ) %>%
  add_design_columns("Group") %>%
  filter(is.finite(Days))

cycle_summary <- cycle_long %>%
  group_by(Age, Group, Treatment, Stage) %>%
  summarise(
    stat = list(mean_ci(Days)),
    .groups = "drop"
  ) %>%
  unnest_wider(stat)

cycle_tests <- cycle_long %>%
  group_by(Age, Stage) %>%
  summarise(
    p = tryCatch(
      t.test(Days ~ Treatment)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  group_by(Age) %>%
  mutate(
    p_holm = p.adjust(p, method = "holm"),
    label = case_when(
      p < 0.001 ~ "***",
      p < 0.01 ~ "**",
      p < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  ungroup()

cycle_summary_bar <- cycle_long %>%
  group_by(Age, Group, Treatment, Stage) %>%
  summarise(
    mean = mean(Days, na.rm = TRUE),
    sem = sd(Days, na.rm = TRUE) / sqrt(sum(is.finite(Days))),
    .groups = "drop"
  )

cycle_brackets <- cycle_long %>%
  group_by(Age, Stage) %>%
  summarise(
    ymax = max(Days, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(cycle_tests, by = c("Age", "Stage")) %>%
  mutate(
    stage_num = as.numeric(Stage),
    xmin = stage_num - 0.19,
    xmax = stage_num + 0.19,

    y = max(cycle_long$Days, na.rm = TRUE) +
      max(0.65, 0.08 * diff(range(cycle_long$Days, na.rm = TRUE))),
    label_y = y +
      max(0.20, 0.025 * diff(range(cycle_long$Days, na.rm = TRUE)))
  )

p_cycle <- ggplot(
  cycle_summary_bar,
  aes(Stage, mean, fill = Group)
) +

  annotate(
    "rect",
    xmin = 2.52,
    xmax = 3.48,
    ymin = -Inf,
    ymax = Inf,
    fill = "#FAF1E4",
    alpha = 0.70
  ) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = NA
  ) +
  geom_errorbar(
    aes(ymin = mean - sem, ymax = mean + sem),
    position = position_dodge(width = 0.72),
    width = 0.14,
    linewidth = 0.55
  ) +
  geom_point(
    data = cycle_long,
    aes(Stage, Days, color = Group),
    position = position_jitterdodge(
      jitter.width = 0.055,
      dodge.width = 0.72
    ),
    inherit.aes = FALSE,
    size = 1.25,
    alpha = 0.50
  ) +
  geom_segment(
    data = cycle_brackets,
    aes(x = xmin, xend = xmax, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.48,
    color = COL[["text"]]
  ) +
  geom_segment(
    data = cycle_brackets,
    aes(x = xmin, xend = xmin, y = y, yend = y - 0.16),
    inherit.aes = FALSE,
    linewidth = 0.48,
    color = COL[["text"]]
  ) +
  geom_segment(
    data = cycle_brackets,
    aes(x = xmax, xend = xmax, y = y, yend = y - 0.16),
    inherit.aes = FALSE,
    linewidth = 0.48,
    color = COL[["text"]]
  ) +
  geom_text(
    data = cycle_brackets,
    aes(x = stage_num, y = label_y, label = label),
    inherit.aes = FALSE,
    family = "sans",
    fontface = "bold",
    size = 2.8,
    color = COL[["text"]]
  ) +
  facet_wrap(~Age, nrow = 1) +
  scale_fill_manual(values = COL) +
  scale_color_manual(values = COL) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.18))
  ) +
  labs(x = NULL, y = "Days in each stage") +
  theme_cm() +
  theme(
    legend.position = "top",
    panel.spacing = grid::unit(0.65, "cm"),
    legend.key.width = grid::unit(0.7, "cm"),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

save_pdf(p_cycle, "FigureS4B_estrous_stage_statistics.pdf", 6.8, 3.45)

cycle_trace_wide <- read.xlsx(input_xlsx, sheet = "发情")

cycle_day_cols <- grep(
  "^(Day|day|DAY|d)[._ -]*[0-9]+$",
  names(cycle_trace_wide),
  value = TRUE
)
cycle_day_cols <- cycle_day_cols[
  order(as.numeric(str_extract(cycle_day_cols, "[0-9]+")))
]

if (length(cycle_day_cols) == 0) {
  stop("Sheet 2 must contain daily columns such as Day1, Day2, ... Day11.")
}

sample_col <- intersect(
  c("Sample", "MouseID", "Mouse_ID", "Mouse", "AnimalID", "ID"),
  names(cycle_trace_wide)
)[1]

if (is.na(sample_col)) {
  cycle_trace_wide <- cycle_trace_wide %>%
    group_by(Group) %>%
    mutate(Sample = paste0("M", row_number())) %>%
    ungroup()
  sample_col <- "Sample"
}

if (sample_col != "Sample") {
  cycle_trace_wide <- cycle_trace_wide %>%
    rename(Sample = all_of(sample_col))
}

cycle_trace_long <- cycle_trace_wide %>%
  add_design_columns("Group") %>%
  filter(!is.na(Group), !is.na(Sample)) %>%
  pivot_longer(
    cols = all_of(cycle_day_cols),
    names_to = "Day_label",
    values_to = "Stage"
  ) %>%
  mutate(
    Day = as.numeric(str_extract(Day_label, "[0-9]+")),
    Stage_clean = str_to_upper(str_remove_all(as.character(Stage), "\\s+")),
    Stage_num = case_when(
      Stage_clean %in% c("M/D", "MD", "M-D", "METESTRUS/DIESTRUS") ~ 1,
      Stage_clean %in% c("E", "ESTRUS") ~ 2,
      Stage_clean %in% c("P", "PROESTRUS") ~ 3,
      TRUE ~ NA_real_
    ),
    Sample = factor(Sample, levels = unique(Sample))
  ) %>%
  filter(is.finite(Day), is.finite(Stage_num))

cycle_trace_mode_line <- cycle_trace_long %>%
  group_by(Age, Treatment, Group, Day, Stage_num) %>%
  summarise(
    n_mice = n_distinct(Sample),
    first_record = min(as.integer(Sample)),
    .groups = "drop"
  ) %>%
  group_by(Age, Treatment, Group, Day) %>%
  mutate(
    max_n = max(n_mice),
    tied_mode = sum(n_mice == max_n) > 1
  ) %>%
  filter(n_mice == max_n) %>%
  arrange(first_record, .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup()

age_line_colors <- c(
  "2 months" = "#3C5488",
  "6 months" = "#B23A3F"
)

p_cycle_individual <- ggplot(
  cycle_trace_long,
  aes(x = Day, y = Stage_num, color = Group)
) +
  geom_line(
    aes(group = interaction(Group, Sample)),
    linewidth = 0.42,
    alpha = 0.20
  ) +
  geom_point(
    aes(group = interaction(Group, Sample)),
    size = 0.70,
    alpha = 0.22
  ) +
  geom_line(
    data = cycle_trace_mode_line,
    aes(x = Day, y = Stage_num, group = Group, color = Group),
    inherit.aes = FALSE,
    linewidth = 1.15,
    alpha = 1
  ) +
  facet_grid(
    rows = vars(Treatment),
    cols = vars(Age),
    labeller = labeller(
      Treatment = c("HK-Pd" = "HK-Pd", "Viable Pd" = "Pd")
    )
  ) +
  scale_color_manual(values = COL) +
  scale_y_continuous(
    breaks = c(1, 2, 3),
    labels = c("M/D", "E", "P"),
    limits = c(0.85, 3.15),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    breaks = sort(unique(cycle_trace_long$Day)),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(x = "Day", y = "Estrous stage") +
  theme_cm(8.5) +
  theme(
    legend.position = "none",
    panel.spacing = grid::unit(0.55, "cm"),
    panel.grid.major.y = element_line(color = "#E7E7E7", linewidth = 0.32),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

save_pdf(
  p_cycle_individual,
  "FigureS4A_estrous_trajectories.pdf",
  7.2,
  4.8
)

follicle_wide <- read.xlsx(input_xlsx, sheet = "卵泡计数") %>%
  add_design_columns("Group")

follicle_classes <- intersect(
  c("Primordial", "Primary", "Secondary", "Antral", "Atretic"),
  names(follicle_wide)
)

follicle_long <- follicle_wide %>%
  pivot_longer(
    cols = all_of(follicle_classes),
    names_to = "Follicle_class",
    values_to = "Value"
  ) %>%
  mutate(
    Value = as.numeric(Value),
    Follicle_class = factor(
      Follicle_class,
      levels = rev(c(
        "Primordial", "Primary", "Secondary", "Antral", "Atretic"
      ))
    )
  ) %>%
  filter(is.finite(Value))

follicle_order <- c(
  "Primordial", "Primary", "Secondary", "Antral", "Atretic"
)

follicle_plot_long <- follicle_long %>%
  mutate(
    Follicle_class = factor(
      as.character(Follicle_class),
      levels = follicle_order
    )
  )

follicle_plot_summary <- follicle_plot_long %>%
  group_by(Age, Group, Treatment, Follicle_class) %>%
  summarise(
    mean = mean(Value, na.rm = TRUE),
    sem = sd(Value, na.rm = TRUE) / sqrt(sum(is.finite(Value))),
    .groups = "drop"
  )

follicle_pairwise <- follicle_plot_long %>%
  group_by(Age, Follicle_class) %>%
  summarise(
    p_raw = tryCatch(
      t.test(Value ~ Treatment)$p.value,
      error = function(e) NA_real_
    ),
    ymax = max(Value, na.rm = TRUE),
    yrange = diff(range(Value, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  group_by(Age) %>%
  mutate(
    p_holm = p.adjust(p_raw, method = "holm")
  ) %>%
  ungroup() %>%
  mutate(
    class_num = as.numeric(Follicle_class),
    xmin = class_num - 0.13,
    xmax = class_num + 0.13,

    bracket_y = ymax + pmax(0.65, 0.10 * yrange),
    label_y = bracket_y + pmax(0.22, 0.035 * yrange),
    label = case_when(
      p_raw < 0.001 ~ "***",
      p_raw < 0.01 ~ "**",
      p_raw < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

follicle_plot_summary <- follicle_plot_summary %>%
  mutate(
    Follicle_class = factor(
      as.character(Follicle_class),
      levels = follicle_order
    )
  )

follicle_sig_display <- follicle_pairwise %>%
  filter(Follicle_class == "Atretic", label != "") %>%
  mutate(
    x_label = ymax + pmax(0.8, 0.08 * yrange)
  )

follicle_id_col <- intersect(
  c("Sample", "MouseID", "Mouse_ID", "Mouse", "AnimalID", "ID"),
  names(follicle_wide)
)[1]

if (is.na(follicle_id_col)) {
  follicle_wide <- follicle_wide %>%
    group_by(Group) %>%
    mutate(Sample = paste0("M", row_number())) %>%
    ungroup()
  follicle_id_col <- "Sample"
}

if (follicle_id_col != "Sample") {
  follicle_wide <- follicle_wide %>%
    rename(Sample = all_of(follicle_id_col))
}

follicle_composition <- follicle_wide %>%
  filter(!is.na(Group), !is.na(Sample)) %>%
  pivot_longer(
    cols = all_of(follicle_classes),
    names_to = "Follicle_class",
    values_to = "Value"
  ) %>%
  mutate(Value = as.numeric(Value)) %>%
  group_by(Age, Treatment, Group, Sample) %>%
  mutate(
    Mouse_total = sum(Value, na.rm = TRUE),
    Percentage = 100 * Value / Mouse_total
  ) %>%
  ungroup() %>%
  filter(is.finite(Percentage), Mouse_total > 0) %>%
  mutate(
    Sample = factor(Sample, levels = unique(Sample)),
    Follicle_class = factor(
      Follicle_class,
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

p_follicle_count <- ggplot(
  follicle_composition,
  aes(x = Sample, y = Percentage, fill = Follicle_class)
) +
  geom_col(width = 0.88, color = "white", linewidth = 0.22) +
  facet_grid(
    cols = vars(Age, Treatment),
    scales = "free_x",
    space = "free_x",
    labeller = labeller(
      Treatment = c("HK-Pd" = "HK-Pd", "Viable Pd" = "Pd")
    )
  ) +
  scale_fill_manual(
    values = follicle_colors,
    breaks = c("Primordial", "Primary", "Secondary", "Antral", "Atretic"),
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(0, 100), expand = FALSE) +
  labs(x = NULL, y = "Follicle composition (%)", fill = NULL) +
  theme_cm(8.5) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    panel.border = element_rect(
      color = "#D3D3D3", fill = NA, linewidth = 0.38
    ),
    panel.spacing.x = grid::unit(0.42, "cm"),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.key.width = grid::unit(0.34, "cm"),
    legend.key.height = grid::unit(0.34, "cm")
  )

save_pdf(
  p_follicle_count,
  "FigureS4D_follicle_composition.pdf",
  8.0,
  4.0
)

hormone_sheets <- c("AMH", "FSH", "LH", "E2", "Prog")

read_hormone_sheet <- function(sheet_name) {
  dat <- read.xlsx(input_xlsx, sheet = sheet_name, startRow = 2)
  dat %>%
    pivot_longer(
      cols = everything(),
      names_to = "Group",
      values_to = "Value"
    ) %>%
    mutate(
      Value = as.numeric(Value),
      Hormone = sheet_name
    ) %>%
    add_design_columns("Group") %>%
    filter(is.finite(Value))
}

hormone_long <- bind_rows(lapply(hormone_sheets, read_hormone_sheet)) %>%
  mutate(
    Hormone = factor(
      Hormone,
      levels = rev(c("AMH", "FSH", "LH", "E2", "Prog"))
    )
  )

hormone_limits <- hormone_long %>%
  group_by(Hormone) %>%
  summarise(
    panel_min = min(Value, na.rm = TRUE),
    panel_max = max(Value, na.rm = TRUE),
    panel_range = panel_max - panel_min,
    .groups = "drop"
  )

hormone_pairwise <- hormone_long %>%
  group_by(Hormone, Age) %>%
  summarise(
    p_raw = tryCatch(
      t.test(Value ~ Treatment)$p.value,
      error = function(e) NA_real_
    ),
    ymax = max(Value, na.rm = TRUE),
    yrange = diff(range(Value, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  group_by(Age) %>%
  mutate(
    p_holm = p.adjust(p_raw, method = "holm")
  ) %>%
  ungroup() %>%
  left_join(hormone_limits, by = "Hormone") %>%
  mutate(
    xmin = ifelse(Age == "2 months", 1, 3),
    xmax = ifelse(Age == "2 months", 2, 4),

    bracket_y = panel_max + pmax(
      0.08 * panel_range,
      0.04 * abs(panel_max)
    ),
    label_y = bracket_y + pmax(
      0.025 * panel_range,
      0.012 * abs(panel_max)
    ),
    label = case_when(
      is.na(p_raw) ~ "NA",
      p_raw < 0.001 ~ "P < 0.001",
      p_raw < 0.05 ~ paste0(
        "P = ",
        formatC(p_raw, digits = 3, format = "f")
      ),
      TRUE ~ "ns"
    )
  )

hormone_summary <- hormone_long %>%
  group_by(Hormone, Group, Age, Treatment) %>%
  summarise(
    mean = mean(Value, na.rm = TRUE),
    sem = sd(Value, na.rm = TRUE) / sqrt(sum(is.finite(Value))),
    .groups = "drop"
  )

add_pairwise_brackets <- function(plot, bracket_data, text_size = 2.7) {
  plot +
    geom_segment(
      data = bracket_data,
      aes(x = xmin, xend = xmax, y = bracket_y, yend = bracket_y),
      inherit.aes = FALSE,
      linewidth = 0.48,
      color = COL[["text"]]
    ) +
    geom_segment(
      data = bracket_data,
      aes(
        x = xmin, xend = xmin,
        y = bracket_y,
        yend = bracket_y - 0.025 * pmax(yrange, abs(ymax) * 0.05)
      ),
      inherit.aes = FALSE,
      linewidth = 0.48,
      color = COL[["text"]]
    ) +
    geom_segment(
      data = bracket_data,
      aes(
        x = xmax, xend = xmax,
        y = bracket_y,
        yend = bracket_y - 0.025 * pmax(yrange, abs(ymax) * 0.05)
      ),
      inherit.aes = FALSE,
      linewidth = 0.48,
      color = COL[["text"]]
    ) +
    geom_text(
      data = bracket_data,
      aes(x = (xmin + xmax) / 2, y = label_y, label = label),
      inherit.aes = FALSE,
      family = "sans",
      fontface = "bold",
      size = text_size,
      color = COL[["text"]]
    )
}

main_hormone_order <- c("FSH", "AMH", "LH", "E2", "Prog")
hormone_facet_labels <- c(
  "FSH" = "FSH (U/L)",
  "AMH" = "AMH (pg/mL)",
  "LH" = "LH (pg/mL)",
  "E2" = "E2 (pmol/L)",
  "Prog" = "Prog (pmol/L)"
)

hormone_main_data <- hormone_long %>%
  mutate(
    Hormone = factor(as.character(Hormone), levels = main_hormone_order)
  )

hormone_main_summary <- hormone_summary %>%
  mutate(
    Hormone = factor(as.character(Hormone), levels = main_hormone_order)
  )

hormone_main_brackets <- hormone_pairwise %>%
  mutate(
    Hormone = factor(as.character(Hormone), levels = main_hormone_order)
  )

fsh_background <- tibble(
  Hormone = factor("FSH", levels = main_hormone_order),
  xmin = -Inf,
  xmax = Inf,
  ymin = -Inf,
  ymax = Inf
)

p_all_hormones <- ggplot(
  hormone_main_data,
  aes(Group, Value, color = Group, fill = Group)
) +
  geom_rect(
    data = fsh_background,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#FAF1E4",
    alpha = 0.80
  ) +
  geom_boxplot(
    width = 0.46,
    alpha = 0.15,
    outlier.shape = NA,
    linewidth = 0.52
  ) +
  geom_point(
    position = position_jitter(width = 0.070),
    size = 1.18,
    alpha = 0.48
  ) +
  geom_errorbar(
    data = hormone_main_summary,
    aes(y = mean, ymin = mean - sem, ymax = mean + sem),
    width = 0.10,
    linewidth = 0.58,
    show.legend = FALSE
  ) +
  geom_point(
    data = hormone_main_summary,
    aes(y = mean),
    shape = 18,
    size = 2.15,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~Hormone,
    nrow = 1,
    scales = "free_y",
    labeller = labeller(
      Hormone = as_labeller(hormone_facet_labels)
    )
  ) +
  scale_color_manual(values = COL) +
  scale_fill_manual(values = COL) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.25))) +
  labs(x = NULL, y = "Measured concentration") +
  theme_cm(8.2) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.text = element_text(face = "bold"),
    panel.spacing = grid::unit(0.48, "cm")
  )

p_all_hormones <- add_pairwise_brackets(
  p_all_hormones,
  hormone_main_brackets,
  text_size = 2.45
)

save_pdf(
  p_all_hormones,
  "FigureS4E_serum_hormones.pdf",
  10.4,
  3.45
)

for (h in main_hormone_order) {
  dat <- hormone_main_data %>% filter(as.character(Hormone) == h)
  sm <- hormone_main_summary %>% filter(as.character(Hormone) == h)
  br <- hormone_main_brackets %>% filter(as.character(Hormone) == h)
  ph <- ggplot(dat, aes(Group, Value, color = Group, fill = Group)) +
    geom_boxplot(width = 0.46, alpha = 0.15, outlier.shape = NA, linewidth = 0.52) +
    geom_point(position = position_jitter(width = 0.07), size = 1.18, alpha = 0.48) +
    geom_errorbar(data = sm, aes(y = mean, ymin = mean-sem, ymax = mean+sem),
                  width = 0.10, linewidth = 0.58) +
    geom_point(data = sm, aes(y = mean), shape = 18, size = 2.15) +
    scale_color_manual(values = COL) + scale_fill_manual(values = COL) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.25))) +
    labs(x = NULL, y = hormone_facet_labels[[h]]) + theme_cm(8.2) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
  ph <- add_pairwise_brackets(ph, br, text_size = 2.45)
  save_pdf(ph, paste0("FigureS4E_", h, ".pdf"), 3.0, 3.45)
}

})
