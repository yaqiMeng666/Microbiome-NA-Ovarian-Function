# Figure 1B–G; Figure S1
local({
source("Source_data_reader.R", local = TRUE)
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(vegan)
  library(ape)
  library(gghalves)
  library(scales)
  library(igraph)
  library(SpiecEasi)
  library(ggraph)
  library(ggrepel)
})

PROJECT_DIR <- "."
INPUT_XLSX <- source_file
OUTPUT_DIR <- output_folder("Figure1_S1_S2")
CONFIG <- list(
  project_dir = PROJECT_DIR,
  input_xlsx = INPUT_XLSX,
  sheets = list(
    original_table = 1,
    lefse = 2,
    humann_ko = 3,
    metadata = 4,
    human_na = 5,
    strainge = c(
      Bacteroides = 6,
      Phocaeicola = 7,
      Blautia = 8,
      Faecalibacterium = 9
    )
  ),
  output_dir = OUTPUT_DIR,

  discovery_control_n = 25,
  discovery_poi_n     = 24,
  validation_control_n = 11,
  validation_poi_n     = 26,

  na_acquisition_kos = c("K08281"),
  na_consumption_kos = c("K00763", "K00969", "K06211", "K01916",
                         "K00106", "K14974", "K18029", "K18030"),

  strainge_pseudocount_pct = 0.01,
  centrality_cell_labels = "raw",
  run_sparcc = TRUE,
  seed = 20260720
)

dir.create(CONFIG$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(CONFIG$seed)

COL <- list(
  Control = "#4C78A8",
  POI = "#D0645A",
  Bt = "#8E2F3F",
  neutral = "#A7ADB5",
  grid = "#E6E8EB",
  text = "#25282D",
  phyla = c(
    Bacteroidota = "#E7A977",
    Bacillota = "#D98F85",
    Pseudomonadota = "#9EC5BD",
    Actinomycetota = "#C7A7C9",
    Fusobacteriota = "#E8C989",
    Others = "#D9DEDF"
  ),
  enterotype = c(E1 = "#6A8CAF", E2 = "#B98D59", E3 = "#7D9D77", E4 = "#9A83B5")
)

group_cols <- c(Control = COL$Control, POI = COL$POI)

theme_cell <- function(base_size = 10) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1, colour = COL$text),
      axis.title = element_text(size = base_size, colour = COL$text),
      axis.text = element_text(size = base_size - 1, colour = COL$text),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1),
      plot.margin = margin(6, 8, 6, 8)
    )
}

save_plot_set <- function(plot, stem, width, height) {

  ggsave(file.path(CONFIG$output_dir, paste0(stem, ".pdf")), plot,
         width = width, height = height, device = cairo_pdf, family = "sans")
}

fmt_p <- function(p) {
  case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", formatC(p, format = "f", digits = 3))
  )
}

check_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing input file(s):\n", paste(missing, collapse = "\n"))
}

check_files(CONFIG$input_xlsx)

rawdata <- sd_block("Figure1_54")

origin <- rawdata %>%
  separate(
    Taxon,
    into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
    sep = "\\|", remove = TRUE, extra = "drop", fill = "right"
  ) %>%
  mutate(across(c(Domain, Phylum, Class, Order, Family, Genus, Species),
                ~ str_remove(.x, "^[^_]+__"))) %>%
  mutate(across(c(Domain, Phylum, Class, Order, Family, Genus, Species),
                ~ na_if(.x, "")))

sample_columns <- as.character(sd_block("Figure1_1")$SampleID)
stopifnot(all(sample_columns %in% names(origin)))
stopifnot(length(sample_columns) ==
            CONFIG$discovery_control_n + CONFIG$discovery_poi_n)

control_columns <- sample_columns[seq_len(CONFIG$discovery_control_n)]
poi_columns <- sample_columns[(CONFIG$discovery_control_n + 1):length(sample_columns)]

metadata_group <- tibble(
  SampleID = sample_columns,
  Group = factor(c(rep("Control", length(control_columns)), rep("POI", length(poi_columns))),
                 levels = c("Control", "POI"))
)

next_rank_map <- c(
  Domain  = "Phylum",
  Phylum  = "Class",
  Class   = "Order",
  Order   = "Family",
  Family  = "Genus",
  Genus   = "Species"
)

exact_rank_rows <- function(df, rank) {
  if (!rank %in% names(next_rank_map)) {
    stop("Unsupported exact rank: ", rank)
  }

  next_rank <- unname(next_rank_map[[rank]])

  df %>%
    filter(
      !is.na(.data[[rank]]),
      .data[[rank]] != "",
      is.na(.data[[next_rank]]) | .data[[next_rank]] == ""
    )
}

aggregate_exact_rank <- function(df, rank) {
  exact_rank_rows(df, rank) %>%
    filter(.data[[rank]] != "Others") %>%
    dplyr::select(all_of(rank), all_of(sample_columns)) %>%
    mutate(across(all_of(sample_columns), ~ suppressWarnings(as.numeric(.x)))) %>%
    group_by(.data[[rank]]) %>%
    summarise(
      across(all_of(sample_columns), ~ sum(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    filter(rowSums(across(all_of(sample_columns))) > 0)
}

phylum <- aggregate_exact_rank(origin, "Phylum")
genus  <- aggregate_exact_rank(origin, "Genus")

if (nrow(phylum) == 0) {
  stop("No exact phylum-level rows were found (Phylum present, Class absent).")
}
if (nrow(genus) == 0) {
  stop("No exact genus-level rows were found (Genus present, Species absent).")
}

phylum_mat <- phylum %>% column_to_rownames("Phylum") %>% as.matrix()
genus_mat  <- genus  %>% column_to_rownames("Genus")  %>% as.matrix()

storage.mode(phylum_mat) <- "numeric"
storage.mode(genus_mat) <- "numeric"

to_relative <- function(mat) {
  totals <- colSums(mat, na.rm = TRUE)
  totals[!is.finite(totals) | totals <= 0] <- 1
  sweep(mat, 2, totals, "/")
}

phylum_rel <- to_relative(phylum_mat)
genus_rel  <- to_relative(genus_mat)

phylum_taxonomy <- exact_rank_rows(origin, "Genus") %>%
  dplyr::select(Phylum, Genus) %>%
  filter(!is.na(Phylum), !is.na(Genus), Genus != "") %>%
  distinct()

phylum_exact_qc <- as.data.frame(phylum_rel) %>%
  rownames_to_column("Phylum") %>%
  pivot_longer(-Phylum, names_to = "SampleID", values_to = "Abundance") %>%
  group_by(Phylum) %>%
  summarise(
    Mean = mean(Abundance, na.rm = TRUE),
    Median = median(Abundance, na.rm = TRUE),
    Prevalence = mean(Abundance > 0, na.rm = TRUE),
    Max = max(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(Mean))

message("Exact-rank phylum abundance QC (top 10 by mean):")
print(phylum_exact_qc %>% slice_head(n = 10))

TAX_CFG <- list(
  phylum_mean_cutoff = 0.01,
  lda_cutoff = 2.5,
  spacer_leaves_per_phylum = 2,

  genus_abundance_point_max = 6.50,

  lda_triangle_range = c(0.75, 4.00),
  lda_size_limits = c(2.5, 5.5),
  lda_breaks = c(3, 4, 5),
  lda_triangle_radius = 1.24,
  genus_label_expand = 1.36,
  phylum_label_scale = 1.05,

  min_branch_separation_deg = 3.4,
  max_branch_separation_deg = 8.4,
  control_tip_radius = 0.91,
  poi_tip_radius = 1.09,

  abundance_edge_max = 3.80 * 1.20,
  abundance_edge_floor = 0.01,
  root_mask_size = 5.5
)

TAX_GROUP_COLS <- c(
  Control = "#BCBDB8",
  POI = "#A94643"
)

phylum_mean_abundance <- sort(
  rowMeans(phylum_rel, na.rm = TRUE),
  decreasing = TRUE
)

dominant_phyla <- names(
  phylum_mean_abundance[
    phylum_mean_abundance >= TAX_CFG$phylum_mean_cutoff
  ]
)

if (length(dominant_phyla) == 0) {
  stop(
    "No phylum met the Figure 1B cohort-wide mean abundance cutoff of ",
    percent(TAX_CFG$phylum_mean_cutoff, accuracy = 0.1), "."
  )
}

dominant_phyla_summary <- tibble(
  Phylum = dominant_phyla,
  MeanRelativeAbundance = unname(phylum_mean_abundance[dominant_phyla]),
  MeanPercent = 100 * MeanRelativeAbundance
)

message(
  "Figure 1B dominant phyla (cohort-wide mean >= ",
  percent(TAX_CFG$phylum_mean_cutoff, accuracy = 0.1),
  "): ",
  paste(
    paste0(dominant_phyla_summary$Phylum,
           " (", formatC(dominant_phyla_summary$MeanPercent, format = "f", digits = 2), "%)"),
    collapse = ", "
  )
)

phylum_long <- as.data.frame(phylum_rel) %>%
  rownames_to_column("Phylum") %>%
  pivot_longer(-Phylum, names_to = "SampleID", values_to = "Abundance") %>%
  mutate(Phylum = if_else(Phylum %in% dominant_phyla, Phylum, "Others")) %>%
  group_by(SampleID, Phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  left_join(metadata_group, by = "SampleID")

phylum_palette <- COL$phyla
missing_phyla <- setdiff(unique(phylum_long$Phylum), names(phylum_palette))
if (length(missing_phyla)) {
  phylum_palette <- c(
    phylum_palette,
    setNames(hue_pal(l = 70, c = 35)(length(missing_phyla)), missing_phyla)
  )
}

ratio_df <- tibble(SampleID = colnames(phylum_rel)) %>%
  mutate(
    Bacteroidota = if ("Bacteroidota" %in% rownames(phylum_rel))
      phylum_rel["Bacteroidota", SampleID] else 0,
    Bacillota = if ("Bacillota" %in% rownames(phylum_rel))
      phylum_rel["Bacillota", SampleID] else 0,
    ratio = (Bacteroidota + 1e-6) / (Bacillota + 1e-6)
  ) %>%
  left_join(metadata_group, by = "SampleID") %>%
  arrange(Group, ratio)

ordered_samples <- ratio_df$SampleID

figS1C <- phylum_long %>%
  mutate(SampleID = factor(SampleID, levels = ordered_samples)) %>%
  ggplot(aes(SampleID, Abundance * 100, fill = Phylum)) +
  geom_col(width = .92) +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = phylum_palette) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Relative abundance (%)") +
  theme_cell(9) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right"
  )

lefse_circle <- sd_block("Figure1_3339")

if (ncol(lefse_circle) < 5) {
  stop("LEfSe result must contain at least five columns.")
}
colnames(lefse_circle)[1:5] <- c("Biomarker", "Mean_log10", "Group", "LDA", "P")

lefse_circle_genus <- lefse_circle %>%
  mutate(
    LDA = suppressWarnings(as.numeric(LDA)),
    P = suppressWarnings(as.numeric(P)),
    Genus_from_prefix = str_extract(Biomarker, "g__[^|.]+") %>%
      str_remove("g__"),
    Last_taxon = str_extract(Biomarker, "[^|.]+$") %>%
      str_remove("^[a-z]__"),
    Genus = coalesce(Genus_from_prefix, Last_taxon),
    IsSpecies = str_detect(Biomarker, "s__"),
    Enrichment = case_when(
      Group %in% c("P", "POI") ~ "POI",
      Group %in% c("C", "Control") ~ "Control",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(LDA),
    !IsSpecies,
    !is.na(Enrichment),
    !is.na(Genus), Genus != ""
  ) %>%
  group_by(Genus, Enrichment) %>%
  slice_max(order_by = abs(LDA), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    SignedLDA = if_else(Enrichment == "POI", abs(LDA), -abs(LDA)),
    AbsLDA = abs(LDA)
  )

circle_rank_levels <- c("Phylum", "Class", "Order", "Family", "Genus")

origin_tax_circle <- origin %>%
  mutate(
    across(
      all_of(sample_columns),
      ~ suppressWarnings(as.numeric(.x))
    ),
    across(
      all_of(c("Phylum", "Class", "Order", "Family", "Genus", "Species")),
      ~ na_if(str_trim(as.character(.x)), "")
    )
  ) %>%
  filter(
    !is.na(Phylum),
    Phylum != "Others"
  )

major_genus_path <- exact_rank_rows(origin_tax_circle, "Genus") %>%
  mutate(
    Class = replace_na(Class, "Unclassified_Class"),
    Order = replace_na(Order, "Unclassified_Order"),
    Family = replace_na(Family, "Unclassified_Family")
  ) %>%
  count(Phylum, Class, Order, Family, Genus, name = "n_path", sort = TRUE) %>%
  group_by(Genus) %>%
  slice_max(order_by = n_path, n = 1, with_ties = FALSE) %>%
  ungroup()

selected_circle_genera <- lefse_circle_genus %>%
  group_by(Genus) %>%
  slice_max(order_by = AbsLDA, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(AbsLDA > TAX_CFG$lda_cutoff) %>%
  left_join(major_genus_path, by = "Genus") %>%
  filter(!is.na(Phylum), Phylum %in% dominant_phyla) %>%
  mutate(
    Phylum = factor(Phylum, levels = dominant_phyla),
    LEfSeDirection = factor(Enrichment, levels = c("Control", "POI"))
  ) %>%
  arrange(Phylum, desc(AbsLDA), Genus)

if (nrow(selected_circle_genera) == 0) {
  stop(
    "No genus satisfied both Figure 1B filters: |LDA| > ",
    TAX_CFG$lda_cutoff,
    " and membership in a phylum with cohort-wide mean relative abundance >= ",
    percent(TAX_CFG$phylum_mean_cutoff, accuracy = 0.1), "."
  )
}

message(
  "Figure 1B selected genera (|LDA| > ", TAX_CFG$lda_cutoff, "): ",
  paste(selected_circle_genera$Genus, collapse = ", ")
)

make_circle_path_id <- function(dat, rank_name) {
  switch(
    rank_name,
    Phylum = paste0("p::", dat$Phylum),
    Class = paste0("p::", dat$Phylum, "|c::", dat$Class),
    Order = paste0(
      "p::", dat$Phylum,
      "|c::", dat$Class,
      "|o::", dat$Order
    ),
    Family = paste0(
      "p::", dat$Phylum,
      "|c::", dat$Class,
      "|o::", dat$Order,
      "|f::", dat$Family
    ),
    Genus = paste0(
      "p::", dat$Phylum,
      "|c::", dat$Class,
      "|o::", dat$Order,
      "|f::", dat$Family,
      "|g::", dat$Genus
    ),
    stop("Unknown taxonomic rank: ", rank_name)
  )
}

selected_circle_paths <- selected_circle_genera %>%
  dplyr::select(
    Phylum, Class, Order, Family, Genus,
    SignedLDA, AbsLDA, LEfSeDirection
  )

allowed_circle_nodes <- list(
  Phylum = unique(paste0("p::", selected_circle_paths$Phylum)),
  Class = unique(paste0(
    "p::", selected_circle_paths$Phylum,
    "|c::", selected_circle_paths$Class
  )),
  Order = unique(paste0(
    "p::", selected_circle_paths$Phylum,
    "|c::", selected_circle_paths$Class,
    "|o::", selected_circle_paths$Order
  )),
  Family = unique(paste0(
    "p::", selected_circle_paths$Phylum,
    "|c::", selected_circle_paths$Class,
    "|o::", selected_circle_paths$Order,
    "|f::", selected_circle_paths$Family
  )),
  Genus = unique(paste0(
    "p::", selected_circle_paths$Phylum,
    "|c::", selected_circle_paths$Class,
    "|o::", selected_circle_paths$Order,
    "|f::", selected_circle_paths$Family,
    "|g::", selected_circle_paths$Genus
  ))
)

circle_rank_stats <- function(rank_name) {
  rank_index <- match(rank_name, circle_rank_levels)
  hierarchy_cols <- circle_rank_levels[seq_len(rank_index)]

  dat_all <- exact_rank_rows(origin_tax_circle, rank_name)

  if ("Class" %in% hierarchy_cols) {
    dat_all$Class <- replace_na(dat_all$Class, "Unclassified_Class")
  }
  if ("Order" %in% hierarchy_cols) {
    dat_all$Order <- replace_na(dat_all$Order, "Unclassified_Order")
  }
  if ("Family" %in% hierarchy_cols) {
    dat_all$Family <- replace_na(dat_all$Family, "Unclassified_Family")
  }

  dat_all <- dat_all %>%
    dplyr::select(all_of(hierarchy_cols), all_of(sample_columns)) %>%
    group_by(across(all_of(hierarchy_cols))) %>%
    summarise(
      across(all_of(sample_columns), ~ sum(.x, na.rm = TRUE)),
      .groups = "drop"
    )

  if (nrow(dat_all) == 0) return(tibble())

  node_id_all <- make_circle_path_id(dat_all, rank_name)

  m_all <- as.matrix(dat_all[, sample_columns, drop = FALSE])
  storage.mode(m_all) <- "numeric"

  rank_totals <- colSums(m_all, na.rm = TRUE)
  rank_totals[!is.finite(rank_totals) | rank_totals <= 0] <- 1
  rel_all <- sweep(m_all, 2, rank_totals, "/")

  idx_c <- match(control_columns, sample_columns)
  idx_p <- match(poi_columns, sample_columns)

  mean_c_all <- rowMeans(rel_all[, idx_c, drop = FALSE], na.rm = TRUE)
  mean_p_all <- rowMeans(rel_all[, idx_p, drop = FALSE], na.rm = TRUE)

  out_all <- tibble(
    node_id = node_id_all,
    Rank = rank_name,
    Mean_Control = mean_c_all,
    Mean_POI = mean_p_all,
    log2FC_POI_vs_Control = log2(
      (mean_p_all + 1e-8) / (mean_c_all + 1e-8)
    )
  ) %>%
    mutate(
      Direction = factor(
        if_else(log2FC_POI_vs_Control >= 0, "POI", "Control"),
        levels = c("Control", "POI")
      )
    )

  out_all %>%
    filter(node_id %in% allowed_circle_nodes[[rank_name]])
}

circle_rank_stats_df <- map_dfr(circle_rank_levels, circle_rank_stats)

circle_spacers <- map_dfr(dominant_phyla, function(p) {
  tibble(
    Phylum = p,
    Class = paste0(
      "SpacerClass_", p, "_",
      seq_len(TAX_CFG$spacer_leaves_per_phylum)
    ),
    Order = paste0(
      "SpacerOrder_", p, "_",
      seq_len(TAX_CFG$spacer_leaves_per_phylum)
    ),
    Family = paste0(
      "SpacerFamily_", p, "_",
      seq_len(TAX_CFG$spacer_leaves_per_phylum)
    ),
    Genus = paste0(
      "SpacerGenus_", p, "_",
      seq_len(TAX_CFG$spacer_leaves_per_phylum)
    ),
    SignedLDA = NA_real_,
    AbsLDA = NA_real_,
    LEfSeDirection = factor(NA_character_, levels = c("Control", "POI")),
    is_spacer = TRUE
  )
})

circle_plot_paths <- selected_circle_paths %>%
  mutate(
    Phylum = as.character(Phylum),
    is_spacer = FALSE
  ) %>%
  bind_rows(circle_spacers) %>%
  mutate(
    Phylum = factor(Phylum, levels = dominant_phyla),
    sort_lda = if_else(is_spacer, -Inf, AbsLDA)
  ) %>%
  arrange(Phylum, is_spacer, desc(sort_lda), Genus) %>%
  mutate(
    p_id = paste0("p::", Phylum),
    c_id = paste0(p_id, "|c::", Class),
    o_id = paste0(c_id, "|o::", Order),
    f_id = paste0(o_id, "|f::", Family),
    g_id = paste0(f_id, "|g::", Genus)
  )

circle_nodes <- bind_rows(
  tibble(
    name = "root", Rank = "Root", Label = "Root",
    is_spacer = FALSE
  ),
  circle_plot_paths %>%
    distinct(p_id, Phylum) %>%
    transmute(
      name = p_id, Rank = "Phylum",
      Label = as.character(Phylum), is_spacer = FALSE
    ),
  circle_plot_paths %>%
    distinct(c_id, Class, is_spacer) %>%
    transmute(name = c_id, Rank = "Class", Label = Class, is_spacer),
  circle_plot_paths %>%
    distinct(o_id, Order, is_spacer) %>%
    transmute(name = o_id, Rank = "Order", Label = Order, is_spacer),
  circle_plot_paths %>%
    distinct(f_id, Family, is_spacer) %>%
    transmute(name = f_id, Rank = "Family", Label = Family, is_spacer),
  circle_plot_paths %>%
    distinct(g_id, Genus, is_spacer) %>%
    transmute(name = g_id, Rank = "Genus", Label = Genus, is_spacer)
) %>%
  distinct(name, .keep_all = TRUE) %>%
  left_join(
    circle_rank_stats_df,
    by = c("name" = "node_id", "Rank" = "Rank")
  ) %>%
  left_join(
    circle_plot_paths %>%
      filter(!is_spacer) %>%
      transmute(
        name = g_id,
        AbsLDA,
        SignedLDA,
        LEfSeDirection
      ),
    by = "name"
  )

circle_edges <- bind_rows(
  circle_plot_paths %>%
    distinct(p_id) %>%
    transmute(from = "root", to = p_id),
  circle_plot_paths %>%
    distinct(p_id, c_id) %>%
    transmute(from = p_id, to = c_id),
  circle_plot_paths %>%
    distinct(c_id, o_id) %>%
    transmute(from = c_id, to = o_id),
  circle_plot_paths %>%
    distinct(o_id, f_id) %>%
    transmute(from = o_id, to = f_id),
  circle_plot_paths %>%
    distinct(f_id, g_id) %>%
    transmute(from = f_id, to = g_id)
) %>%
  distinct(from, to) %>%
  left_join(
    circle_nodes %>%
      dplyr::select(
        name, Rank, Mean_Control, Mean_POI,
        Direction, is_spacer
      ) %>%
      rename(TargetRank = Rank),
    by = c("to" = "name")
  ) %>%
  mutate(
    EdgeAlpha = if_else(is_spacer, 0, 1)
  )

circle_graph <- graph_from_data_frame(
  d = circle_edges,
  vertices = circle_nodes,
  directed = TRUE
)

circle_layout <- create_layout(
  circle_graph,
  layout = "dendrogram",
  circular = TRUE
)

circle_layout_df <- as_tibble(circle_layout)

circle_node_separation <- circle_layout_df %>%
  mutate(
    MaxGroupAbundance = pmax(
      replace_na(Mean_Control, 0),
      replace_na(Mean_POI, 0)
    )
  )

max_circle_node_abundance <- max(
  circle_node_separation$MaxGroupAbundance[
    !circle_node_separation$is_spacer &
      circle_node_separation$Rank != "Root"
  ],
  na.rm = TRUE
)

if (!is.finite(max_circle_node_abundance) || max_circle_node_abundance <= 0) {
  max_circle_node_abundance <- 1
}

circle_node_separation <- circle_node_separation %>%
  mutate(
    AbundanceSeparationScore = sqrt(
      pmin(MaxGroupAbundance / max_circle_node_abundance, 1)
    ),
    SeparationDeg = case_when(
      Rank == "Root" ~ 0,
      is_spacer ~ 0,
      TRUE ~ TAX_CFG$min_branch_separation_deg +
        (TAX_CFG$max_branch_separation_deg -
           TAX_CFG$min_branch_separation_deg) *
        AbundanceSeparationScore
    )
  )

circle_edge_coordinates <- circle_edges %>%
  left_join(
    circle_node_separation %>%
      dplyr::select(name, x, y, SeparationDeg),
    by = c("from" = "name")
  ) %>%
  rename(StartSeparationDeg = SeparationDeg) %>%
  left_join(
    circle_node_separation %>%
      dplyr::select(name, x, y, SeparationDeg),
    by = c("to" = "name"),
    suffix = c("", "end")
  ) %>%
  rename(EndSeparationDeg = SeparationDeg)

circle_group_offsets <- tibble(
  Group = factor(c("Control", "POI"), levels = c("Control", "POI")),
  OffsetSign = c(-0.5, 0.5),
  TipRadiusScale = c(
    TAX_CFG$control_tip_radius,
    TAX_CFG$poi_tip_radius
  )
)

circle_edges_by_group <- tidyr::crossing(
  circle_edge_coordinates,
  circle_group_offsets
) %>%
  mutate(
    MeanAbundance = if_else(
      Group == "Control",
      Mean_Control,
      Mean_POI
    ),
    MeanAbundance = replace_na(MeanAbundance, 0),
    MeanAbundance = pmax(MeanAbundance, 0),

    circular = TRUE,
    StartAngleRad = OffsetSign * StartSeparationDeg * pi / 180,
    EndAngleRad = OffsetSign * EndSeparationDeg * pi / 180,
    x_group = x * cos(StartAngleRad) - y * sin(StartAngleRad),
    y_group = x * sin(StartAngleRad) + y * cos(StartAngleRad),

    xend_group = if_else(
      TargetRank == "Genus",
      xend * TipRadiusScale,
      xend * cos(EndAngleRad) - yend * sin(EndAngleRad)
    ),
    yend_group = if_else(
      TargetRank == "Genus",
      yend * TipRadiusScale,
      xend * sin(EndAngleRad) + yend * cos(EndAngleRad)
    ),

    edge.id = dplyr::row_number()
  ) %>%
  mutate(
    x = x_group,
    y = y_group,
    xend = xend_group,
    yend = yend_group
  ) %>%
  dplyr::select(
    -x_group, -y_group, -xend_group, -yend_group,
    -StartAngleRad, -EndAngleRad
  )

circle_genus_layout <- circle_layout_df %>%
  filter(Rank == "Genus")

circle_tip_df <- circle_genus_layout %>%
  filter(!is_spacer, !is.na(AbsLDA)) %>%
  mutate(
    raw_angle = atan2(y, x) * 180 / pi,
    text_angle = if_else(
      raw_angle < -90 | raw_angle > 90,
      raw_angle + 180,
      raw_angle
    ),
    text_hjust = if_else(
      raw_angle < -90 | raw_angle > 90,
      1, 0
    ),
    label_x = x * TAX_CFG$genus_label_expand,
    label_y = y * TAX_CFG$genus_label_expand
  )

circle_tip_group_df <- tidyr::crossing(
  circle_tip_df,
  circle_group_offsets
) %>%
  mutate(
    TipAbundance = if_else(
      Group == "Control",
      Mean_Control,
      Mean_POI
    ),
    TipAbundance = pmax(replace_na(TipAbundance, 0), 0),
    x_group = x * TipRadiusScale,
    y_group = y * TipRadiusScale
  )

circle_tip_triangle_df <- circle_tip_df %>%
  mutate(
    triangle_x = x * TAX_CFG$lda_triangle_radius,
    triangle_y = y * TAX_CFG$lda_triangle_radius,

    TriangleSize = scales::rescale(
      pmin(pmax(AbsLDA, min(TAX_CFG$lda_size_limits)), max(TAX_CFG$lda_size_limits)),
      to = TAX_CFG$lda_triangle_range,
      from = TAX_CFG$lda_size_limits
    )
  )

lda_legend_labels <- as.character(TAX_CFG$lda_breaks)
lda_legend_sizes <- scales::rescale(
  TAX_CFG$lda_breaks,
  to = TAX_CFG$lda_triangle_range,
  from = TAX_CFG$lda_size_limits
)
lda_legend_df <- tibble(
  x = 0,
  y = 0,
  LDA_legend = factor(lda_legend_labels, levels = lda_legend_labels)
)

if (nrow(circle_tip_df) == 0) {
  stop("Selected LEfSe genera could not be mapped to the taxonomy circle.")
}

get_circle_descendants <- function(graph, node_name) {
  vids <- subcomponent(graph, v = node_name, mode = "out")
  names(V(graph)[vids])
}

circle_phylum_nodes <- circle_layout_df %>%
  filter(Rank == "Phylum", Label %in% dominant_phyla, !is_spacer)

circle_phylum_label_df <- circle_phylum_nodes %>%
  mutate(
    raw_angle = atan2(y, x) * 180 / pi,
    text_angle = if_else(
      raw_angle < -90 | raw_angle > 90,
      raw_angle + 180,
      raw_angle
    ),
    text_hjust = 0.5,
    label_x = x * TAX_CFG$phylum_label_scale,
    label_y = y * TAX_CFG$phylum_label_scale
  )

circle_internal_nodes <- circle_layout_df %>%
  filter(
    Rank %in% c("Phylum", "Class", "Order", "Family"),
    !is_spacer
  )

edge_abundance_max <- max(circle_edges_by_group$MeanAbundance, na.rm = TRUE)
genus_abundance_max <- max(circle_tip_group_df$TipAbundance, na.rm = TRUE)
if (!is.finite(edge_abundance_max) || edge_abundance_max <= 0) {
  edge_abundance_max <- 1
}
if (!is.finite(genus_abundance_max) || genus_abundance_max <= 0) {
  genus_abundance_max <- 1
}

fig1b_display_edge_abundance <- function(abundance) {
  pmax(abundance, TAX_CFG$abundance_edge_floor)
}
circle_edges_by_group <- circle_edges_by_group %>%
  mutate(DisplayEdgeAbundance = fig1b_display_edge_abundance(MeanAbundance))
circle_tip_group_df <- circle_tip_group_df %>%
  mutate(DisplayTipAbundance = fig1b_display_edge_abundance(TipAbundance))
fig1b_expected_edge_width <- function(abundance) {
  TAX_CFG$abundance_edge_max *
    pmax(abundance, TAX_CFG$abundance_edge_floor) / edge_abundance_max
}

fig1b_circle_path <- function(x, y, diameter, fill, alpha = 1) {
  theta <- seq(0, 2 * pi, length.out = 129)
  grid::polygonGrob(
    x = grid::unit(x, "native") + grid::unit(cos(theta) * diameter / 2, "mm"),
    y = grid::unit(y, "native") + grid::unit(sin(theta) * diameter / 2, "mm"),
    gp = grid::gpar(col = NA, fill = scales::alpha(fill, alpha))
  )
}
fig1b_draw_circle_key <- function(data, params, size) {
  fig1b_circle_path(0.5, 0.5, data$size, data$fill, data$alpha)
}
GeomFig1BCircle <- ggplot2::ggproto(
  "GeomFig1BCircle", ggplot2::GeomPoint,
  draw_panel = function(data, panel_params, coord, na.rm = FALSE) {
    coords <- coord$transform(data, panel_params)
    circles <- lapply(seq_len(nrow(coords)), function(i) {
      fig1b_circle_path(coords$x[i], coords$y[i], coords$size[i],
                       coords$fill[i], coords$alpha[i])
    })
    do.call(grid::grobTree, circles)
  },
  draw_key = fig1b_draw_circle_key
)
geom_fig1b_circle <- function(mapping = NULL, data = NULL, ...,
                              inherit.aes = FALSE, show.legend = NA) {
  ggplot2::layer(
    geom = GeomFig1BCircle, stat = "identity", position = "identity",
    mapping = mapping, data = data, inherit.aes = inherit.aes,
    show.legend = show.legend, params = list(...)
  )
}

fig1B <- ggraph(circle_layout) +

  geom_edge_diagonal(
    data = circle_edges_by_group %>% filter(Group == "Control"),
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend,
      edge_colour = Group,
      edge_width = DisplayEdgeAbundance,
      edge_alpha = EdgeAlpha
    ),
    lineend = "round",
    show.legend = c(edge_colour = TRUE, edge_width = TRUE)
  ) +
  geom_edge_diagonal(
    data = circle_edges_by_group %>% filter(Group == "POI"),
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend,
      edge_colour = Group,
      edge_width = DisplayEdgeAbundance,
      edge_alpha = EdgeAlpha
    ),
    lineend = "round",
    show.legend = c(edge_colour = TRUE, edge_width = TRUE)
  ) +

  geom_point(
    aes(x = 0, y = 0),
    inherit.aes = FALSE,
    shape = 21,
    size = TAX_CFG$root_mask_size,
    stroke = 0.35,
    fill = "white",
    colour = "#D5D8DC"
  ) +
  geom_fig1b_circle(
    data = circle_tip_group_df,
    aes(
      x = x_group,
      y = y_group,
      size = DisplayTipAbundance,
      fill = Group,
      colour = Group
    ),
    inherit.aes = FALSE,

    shape = 21,
    stroke = 0,
    alpha = 0.95,
    show.legend = c(size = TRUE, fill = FALSE, colour = FALSE)
  ) +
  scale_radius(
    range = c(0, TAX_CFG$genus_abundance_point_max),
    limits = c(0, genus_abundance_max),
    trans = "sqrt",
    breaks = c(0.01, 0.05, 0.10),
    labels = c("\u22641.0%", "5.0%", "10.0%"),
    name = "Genus relative abundance (area)",
    guide = guide_legend(
      order = 3,
      override.aes = list(
        shape = 21,
        fill = "#8F8F8F",
        colour = "#8F8F8F",
        stroke = 0,
        alpha = 0.95
      )
    )
  ) +
  geom_point(
    data = circle_tip_triangle_df,
    aes(
      x = triangle_x,
      y = triangle_y,
      fill = LEfSeDirection,
      colour = LEfSeDirection
    ),
    inherit.aes = FALSE,
    shape = 24,
    size = circle_tip_triangle_df$TriangleSize,
    stroke = 0.38,
    alpha = 0.98,
    show.legend = FALSE
  ) +

  geom_point(
    data = lda_legend_df,
    aes(x = x, y = y, alpha = LDA_legend),
    inherit.aes = FALSE,
    shape = 24,
    size = 1,
    fill = "#777777",
    colour = "#777777",
    stroke = 0.35,
    show.legend = c(alpha = TRUE, size = FALSE, fill = FALSE, colour = FALSE),
    key_glyph = "point"
  ) +
  scale_alpha_manual(
    values = stats::setNames(rep(0, length(lda_legend_labels)), lda_legend_labels),
    name = "LEfSe |LDA|",
    guide = guide_legend(
      order = 4,
      override.aes = list(
        shape = 24,
        size = lda_legend_sizes,
        fill = "#777777",
        colour = "#777777",
        stroke = 0.35,
        alpha = 1
      )
    )
  ) +
  geom_text(
    data = circle_tip_df,
    aes(
      x = label_x,
      y = label_y,
      label = Label,
      angle = text_angle,
      hjust = text_hjust
    ),
    inherit.aes = FALSE,
    family = "sans",
    fontface = "italic",
    size = 3.0,
    colour = COL$text,
    show.legend = FALSE
  ) +
  geom_text(
    data = circle_phylum_label_df,
    aes(
      x = label_x,
      y = label_y,
      label = Label,
      angle = text_angle
    ),
    inherit.aes = FALSE,
    family = "sans",
    fontface = "bold",
    size = 3.2,
    colour = COL$text,
    show.legend = FALSE
  ) +

  annotate(
    "path",
    x = cos(seq(0, 2 * pi, length.out = 500)) * 0.20,
    y = sin(seq(0, 2 * pi, length.out = 500)) * 0.20,
    colour = "#E7E9EC", linewidth = 0.30
  ) +
  annotate(
    "path",
    x = cos(seq(0, 2 * pi, length.out = 500)) * 0.40,
    y = sin(seq(0, 2 * pi, length.out = 500)) * 0.40,
    colour = "#E7E9EC", linewidth = 0.30
  ) +
  annotate(
    "path",
    x = cos(seq(0, 2 * pi, length.out = 500)) * 0.60,
    y = sin(seq(0, 2 * pi, length.out = 500)) * 0.60,
    colour = "#E7E9EC", linewidth = 0.30
  ) +
  annotate(
    "path",
    x = cos(seq(0, 2 * pi, length.out = 500)) * 0.80,
    y = sin(seq(0, 2 * pi, length.out = 500)) * 0.80,
    colour = "#E7E9EC", linewidth = 0.30
  ) +
  scale_edge_colour_manual(
    values = TAX_GROUP_COLS,
    breaks = c("Control", "POI"),
    name = "Group"
  ) +
  scale_edge_width_continuous(
    range = c(0, TAX_CFG$abundance_edge_max),
    limits = c(0, edge_abundance_max),
    trans = "identity",
    breaks = c(0.01, 0.05, 0.10, 0.30),
    labels = c("\u22641.0%", "5.0%", "10.0%", "30.0%"),
    name = "Branch relative abundance"
  ) +
  scale_edge_alpha_identity() +
  scale_fill_manual(values = TAX_GROUP_COLS, guide = "none") +
  scale_colour_manual(values = TAX_GROUP_COLS, guide = "none") +
  guides(
    edge_colour = guide_legend(
      order = 1,
      override.aes = list(edge_width = 1.6, edge_alpha = 1)
    ),
    edge_width = guide_legend(
      order = 2,
      override.aes = list(edge_colour = "#777777", edge_alpha = 1)
    )
  ) +
  coord_fixed(clip = "off") +
  theme_void(base_family = "sans") +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8.2),
    legend.box.spacing = grid::unit(4, "pt"),
    legend.box.margin = margin(0, 0, 0, 90),
    plot.margin = margin(24, 190, 24, 100)
  )

fig1b_built <- ggplot_build(fig1B)
fig1b_size_scale <- fig1b_built$plot$scales$get_scales("size")
fig1b_width_scale <- fig1b_built$plot$scales$get_scales("edge_width")
fig1b_map_edge_width <- function(abundance) {
  display_abundance <- fig1b_display_edge_abundance(abundance)
  fig1b_width_scale$map(fig1b_width_scale$transform(display_abundance))
}
fig1b_map_diameter <- function(abundance) {
  display_abundance <- fig1b_display_edge_abundance(abundance)
  fig1b_size_scale$map(fig1b_size_scale$transform(display_abundance))
}
fig1b_probe <- c(0, 0.001, 0.00999, 0.01, 0.01001, 0.05, 0.10, 0.30)
fig1b_scale_qc <- tibble(
  RelativeAbundance = fig1b_probe,
  RelativeAbundancePercent = 100 * fig1b_probe,
  PointDiameter_mm = fig1b_map_diameter(fig1b_probe),
  EdgeWidthParameter = fig1b_map_edge_width(fig1b_probe),
  ExpectedPointDiameter_mm = TAX_CFG$genus_abundance_point_max *
    sqrt(pmax(fig1b_probe, TAX_CFG$abundance_edge_floor) / genus_abundance_max),
  ExpectedEdgeWidthParameter = fig1b_expected_edge_width(fig1b_probe)
)
fig1b_check_scale <- function(observed, expected, abundance, upper) {
  keep <- abundance <= upper
  if (any(keep)) stopifnot(isTRUE(all.equal(
    unname(observed[keep]), unname(expected[keep]), tolerance = 1e-10
  )))
}
fig1b_check_scale(fig1b_scale_qc$PointDiameter_mm,
                 fig1b_scale_qc$ExpectedPointDiameter_mm,
                 fig1b_probe, genus_abundance_max)
fig1b_check_scale(fig1b_scale_qc$EdgeWidthParameter,
                 fig1b_scale_qc$ExpectedEdgeWidthParameter,
                 fig1b_probe, edge_abundance_max)
fig1b_scale_qc <- fig1b_scale_qc %>%
  mutate(PointArea_mm2 = pi * PointDiameter_mm^2 / 4)

fig1b_genus_pair_qc <- circle_tip_group_df %>%
  transmute(Node = name, Label, Group, TipAbundance,
            PointDiameter_mm = fig1b_map_diameter(TipAbundance)) %>%
  left_join(circle_edges_by_group %>%
              filter(TargetRank == "Genus", EdgeAlpha > 0) %>%
              transmute(Node = to, Group, BranchAbundance = MeanAbundance,
                        EdgeWidthParameter = fig1b_map_edge_width(MeanAbundance)),
            by = c("Node", "Group"))
stopifnot(!anyNA(fig1b_genus_pair_qc$BranchAbundance),
          isTRUE(all.equal(fig1b_genus_pair_qc$TipAbundance,
                           fig1b_genus_pair_qc$BranchAbundance,
                           tolerance = 1e-10)))
fig1b_genus_pair_qc <- fig1b_genus_pair_qc %>%
  mutate(PointArea_mm2 = pi * PointDiameter_mm^2 / 4)
fig1b_check_scale(fig1b_genus_pair_qc$EdgeWidthParameter,
                 fig1b_expected_edge_width(fig1b_genus_pair_qc$BranchAbundance),
                 fig1b_genus_pair_qc$BranchAbundance, edge_abundance_max)
fig1b_genus_pair_qc <- fig1b_genus_pair_qc %>%
  mutate(BranchWidthFloored = BranchAbundance < TAX_CFG$abundance_edge_floor,
         PointAreaFloored = TipAbundance < TAX_CFG$abundance_edge_floor)

positive <- is.finite(fig1b_genus_pair_qc$TipAbundance)
area_per_width <- with(fig1b_genus_pair_qc,
                       PointArea_mm2[positive] / EdgeWidthParameter[positive])
stopifnot(all(is.finite(area_per_width)))
if (length(area_per_width) > 1) stopifnot(
  max(abs(area_per_width / area_per_width[1] - 1)) < 1e-8
)

save_plot_set(
  fig1B,
  "Figure1B_taxonomy_circle_area",
  width = 12.4,
  height = 10.2
)



message("Figure 1B taxonomy circle saved successfully.")

shannon_df <- tibble(
  SampleID = colnames(genus_mat),
  Shannon = vegan::diversity(t(genus_mat), index = "shannon", MARGIN = 1)
) %>% left_join(metadata_group, by = "SampleID")

shannon_test <- wilcox.test(Shannon ~ Group, data = shannon_df)

figS1A <- ggplot(shannon_df, aes(Group, Shannon, fill = Group, colour = Group)) +
  geom_half_violin(side = "r", alpha = .18, colour = NA, trim = TRUE) +
  geom_boxplot(width = .28, outlier.shape = NA, alpha = .18, linewidth = .45) +
  geom_point(position = position_jitter(width = .09, seed = CONFIG$seed),
             size = 1.5, alpha = .75) +
  annotate("text", x = 1.5, y = max(shannon_df$Shannon) * 1.04,
           label = fmt_p(shannon_test$p.value), size = 3.1) +
  scale_fill_manual(values = group_cols) +
  scale_colour_manual(values = group_cols) +
  expand_limits(y = max(shannon_df$Shannon) * 1.1) +
  labs(x = NULL, y = "Shannon diversity") +
  theme_cell(9) + theme(legend.position = "none")

bray <- vegdist(t(genus_rel), method = "bray")
group_model_df <- metadata_group %>%
  slice(match(attr(bray, "Labels"), SampleID))

adonis_res <- adonis2(bray ~ Group, data = group_model_df, permutations = 9999)
dispersion <- betadisper(bray, group_model_df$Group)
dispersion_res <- permutest(dispersion, permutations = 9999)

pcoa <- ape::pcoa(bray)
pcoa_df <- as.data.frame(pcoa$vectors[, 1:2]) %>%
  rownames_to_column("SampleID") %>%
  setNames(c("SampleID", "PCoA1", "PCoA2")) %>%
  left_join(metadata_group, by = "SampleID")

variance <- round(pcoa$values$Relative_eig[1:2] * 100, 1)

beta_label <- paste0(
  "PERMANOVA: R² = ", round(adonis_res$R2[1], 3),
  ", ", fmt_p(adonis_res$`Pr(>F)`[1]),
  "\nPERMDISP: ", fmt_p(dispersion_res$tab$`Pr(>F)`[1])
)

figS1B <- ggplot(pcoa_df, aes(PCoA1, PCoA2, colour = Group, fill = Group)) +
  stat_ellipse(
    geom = "polygon", level = .90, alpha = .10,
    linewidth = .6, show.legend = FALSE
  ) +
  geom_point(size = 2.0, alpha = .85) +
  annotate(
    "text", x = -Inf, y = Inf, hjust = -.05, vjust = 1.15,
    label = beta_label, size = 2.8
  ) +
  scale_colour_manual(values = group_cols) +
  scale_fill_manual(values = group_cols) +
  labs(
    x = paste0("PCoA1 (", variance[1], "%)"),
    y = paste0("PCoA2 (", variance[2], "%)")
  ) +
  theme_cell(9) +
  theme(legend.position = "none")

strain_output_dir <- CONFIG$output_dir

strain_meta <- sd_block("Figure1_1") %>%
  as.data.frame(check.names = FALSE)
if (!"SampleID" %in% names(strain_meta) && "Sample" %in% names(strain_meta)) {
  strain_meta <- strain_meta %>% rename(SampleID = Sample)
}
if (!all(c("SampleID", "Group") %in% names(strain_meta))) {
  stop("Metadata must contain SampleID and Group.")
}
strain_meta <- strain_meta %>%
  transmute(SampleID = as.character(SampleID), Group = as.character(Group))
if (anyDuplicated(strain_meta$SampleID) || anyNA(strain_meta) ||
    !all(strain_meta$Group %in% c("Control", "POI"))) {
  stop("Invalid metadata sample identifiers or groups.")
}
if (!setequal(strain_meta$SampleID, sample_columns)) {
  stop("StrainGE metadata and taxonomic sample identifiers differ.")
}

strain_raw <- sd_block("Figure1_3428") %>%
  transmute(SampleID, Strain = strain, RelativeAbundance_pct = as.numeric(rapct),
    GenusSheet = sub("strainge-", "", SourceSheet), SourceRow = row_number())
if (nrow(strain_raw) == 0) stop("No StrainGE rapct records were parsed.")
if (anyDuplicated(strain_raw[c("SampleID", "GenusSheet", "Strain")])) {
  stop("Duplicated sample/reference records in StrainGE input. Review before summing.")
}

strain_species_all <- strain_raw %>%
  mutate(Species = str_extract(Strain, "^[A-Za-z]+_[A-Za-z.]+"),
         ResolvedSpecies = !is.na(Species) &
           !str_detect(Species, regex("_(sp|spp)\\.?$", ignore_case = TRUE)))

strain_species <- strain_species_all %>% filter(ResolvedSpecies)
if (nrow(strain_species) == 0) stop("No resolved species remain in StrainGE input.")

strain_species_long <- strain_species %>%
  group_by(SampleID, Species) %>%
  summarise(RelativeAbundance_pct = sum(RelativeAbundance_pct), .groups = "drop") %>%
  complete(SampleID = strain_meta$SampleID, Species,
           fill = list(RelativeAbundance_pct = 0)) %>%
  left_join(strain_meta, by = "SampleID")
if (any(strain_species_long$RelativeAbundance_pct > 100 + 1e-6)) {
  stop("Species-summed rapct exceeds 100 percent. Review reference assignments.")
}
strain_species_matrix <- strain_species_long %>%
  dplyr::select(Species, SampleID, RelativeAbundance_pct) %>%
  pivot_wider(names_from = SampleID, values_from = RelativeAbundance_pct,
              values_fill = 0) %>%
  dplyr::select(Species, all_of(strain_meta$SampleID))

strain_control_samples <- strain_meta$SampleID[strain_meta$Group == "Control"]
strain_poi_samples <- strain_meta$SampleID[strain_meta$Group == "POI"]
stopifnot(length(strain_control_samples) == CONFIG$discovery_control_n,
          length(strain_poi_samples) == CONFIG$discovery_poi_n)

strain_species_stats <- strain_species_long %>%
  group_by(Species) %>%
  group_modify(~ {
    controls <- .x$RelativeAbundance_pct[.x$Group == "Control"]
    poi <- .x$RelativeAbundance_pct[.x$Group == "POI"]
    test <- wilcox.test(poi, controls, alternative = "two.sided",
                        exact = FALSE, correct = TRUE)
    tibble(n_Control = length(controls), n_POI = length(poi),
           Control_mean_pct = mean(controls), POI_mean_pct = mean(poi),
           Control_median_pct = median(controls), POI_median_pct = median(poi),
           Control_prevalence = mean(controls > 0), POI_prevalence = mean(poi > 0),
           log2FC = log2((mean(poi) + CONFIG$strainge_pseudocount_pct) /
                           (mean(controls) + CONFIG$strainge_pseudocount_pct)),
           Wilcoxon_W_POI = unname(test$statistic), P = test$p.value)
  }) %>% ungroup() %>%
  mutate(FDR = p.adjust(P, method = "BH"),
         N_tests_BH = n(),
         Pseudocount_pct = CONFIG$strainge_pseudocount_pct,
         Direction = if_else(log2FC > 0, "POI enriched", "Control enriched"),
         SpeciesLabel = Species %>%
           str_replace("^Bact_", "Bacteroides_") %>%
           str_replace("^Phoc_", "Phocaeicola_") %>%
           str_replace("^Blau_", "Blautia_") %>%
           str_replace("^Faec_", "Faecalibacterium_") %>%
           str_replace_all("_", " ")) %>%
  arrange(P, Species)

strain_bt_result <- strain_species_stats %>%
  filter(str_detect(Species, "^(Bact|Bacteroides)_thetaiotaomicron$"))

strain_plot_data <- strain_species_stats %>%
  mutate(
    abs_log2FC = abs(log2FC),
    P_label = if_else(
      P < 0.0001, "P < 0.0001",
      paste0("P = ", formatC(P, format = "f", digits = 4)))
  ) %>%
  arrange(desc(abs_log2FC), Species) %>%
  slice_head(n = 10) %>%
  arrange(desc(log2FC), SpeciesLabel)
strain_plot_data <- strain_plot_data %>%
  mutate(SpeciesPlot = factor(SpeciesLabel, levels = rev(unique(SpeciesLabel))))
strain_plot_range <- range(c(0, strain_plot_data$log2FC), finite = TRUE)
strain_plot_span <- max(diff(strain_plot_range), 1)
strain_label_x <- strain_plot_range[2] + 0.12 * strain_plot_span
strain_right_limit <- strain_label_x + 0.50 * strain_plot_span

fig1D <- ggplot(strain_plot_data,
             aes(log2FC, SpeciesPlot, size = abs_log2FC, colour = Direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .5) +
  geom_point(alpha = .90) +
  geom_text(aes(x = strain_label_x, label = P_label),
            hjust = 0, size = 2.8, colour = COL$text, show.legend = FALSE) +
  scale_colour_manual(values = c("Control enriched" = COL$Control,
                                 "POI enriched" = COL$POI)) +
  scale_size_continuous(name = "|log2FC|", range = c(1.8, 5.8)) +
  scale_x_continuous(
    limits = c(strain_plot_range[1] - 0.10 * strain_plot_span, strain_right_limit),
    breaks = scales::breaks_pretty(n = 5)(strain_plot_range),
    expand = expansion(mult = c(0, 0))) +
  labs(x = "log2(POI / Control)", y = NULL, colour = NULL) +
  theme_cell(10) +
  theme(axis.text.y = element_text(face = "italic"),
        legend.position = "bottom",
        plot.caption = element_text(size = 7, hjust = 0))

message("StrainGE rapct outputs saved to: ", strain_output_dir)

ko_raw <- sd_block("Figure1_4087")
colnames(ko_raw)[1] <- "KO_full"
colnames(ko_raw) <- sub("^combined_(.*)_Abundance-RPKs$", "\\1", colnames(ko_raw))

ko_tax <- ko_raw %>%
  filter(str_detect(KO_full, "\\|")) %>%
  separate(KO_full, into = c("KO", "Taxa"), sep = "\\|", extra = "merge") %>%
  mutate(Genus = str_extract(Taxa, "g__[^\\.]+") %>% str_remove("g__"))

humann_meta <- sd_block("Figure1_1")
if (!"SampleID" %in% colnames(humann_meta) && "Sample" %in% colnames(humann_meta)) {
  humann_meta <- humann_meta %>% rename(SampleID = Sample)
}
if (!all(c("SampleID", "Group") %in% colnames(humann_meta))) {
  stop("The metadata sheet must contain SampleID (or Sample) and Group columns.")
}
humann_meta <- humann_meta %>%
  mutate(Group = factor(Group, levels = c("Control", "POI")))

sample_ko_cols <- intersect(colnames(ko_tax), humann_meta$SampleID)
if (!length(sample_ko_cols)) stop("No HUMAnN sample columns matched metadata SampleID.")

ko_long <- ko_tax %>%
  pivot_longer(all_of(sample_ko_cols), names_to = "SampleID", values_to = "Abundance") %>%
  mutate(Abundance = replace_na(as.numeric(Abundance), 0)) %>%
  left_join(humann_meta %>% dplyr::select(SampleID, Group), by = "SampleID")

fig1e_ko_defs <- tibble(
  KO = c("K00763", "K00969", "K06211", "K01916",
         "K00106", "K14974", "K18029", "K18030"),
  Gene = c("pncB", "nadD", "nadR", "nadE", "xdh", "nicC", "nicA", "nicB")
)

fig1e_meta <- humann_meta %>%
  dplyr::select(SampleID, Group)
if (anyDuplicated(fig1e_meta$SampleID)) {
  stop("Duplicate SampleID values in HUMAnN metadata.")
}
if (anyNA(fig1e_meta$Group)) {
  stop("HUMAnN metadata Group must use Control and POI.")
}
if (!all(fig1e_meta$SampleID %in% sample_ko_cols)) {
  stop("Some metadata samples are missing from the HUMAnN abundance sheet.")
}

fig1e_source <- sd_block("FigureS1_3339")
fig1e_ko_values_source <- fig1e_source %>%
  pivot_longer(-1, names_to = "SampleID", values_to = "Abundance") %>%
  rename(KO_full = 1) %>% mutate(KO = sub("\\|.*$", "", KO_full))
fig1e_sample_totals <- fig1e_ko_values_source %>% filter(grepl("|", KO_full, fixed = TRUE)) %>%
  group_by(KO, SampleID) %>% summarise(Abundance = sum(Abundance), .groups = "drop")
fig1e_ko_values <- tidyr::expand_grid(
  KO = fig1e_ko_defs$KO, SampleID = fig1e_meta$SampleID
) %>%
  left_join(fig1e_sample_totals, by = c("KO", "SampleID")) %>%
  mutate(Abundance = replace_na(Abundance, 0)) %>%
  left_join(fig1e_meta, by = "SampleID") %>%
  left_join(fig1e_ko_defs, by = "KO")

fig1e_ko_summary <- fig1e_ko_values %>%
  group_by(KO, Gene, Group) %>%
  summarise(
    N = n(), Mean = mean(Abundance),
    SD = sd(Abundance), SEM = SD / sqrt(N),
    .groups = "drop"
  ) %>%
  mutate(
    Present_in_stratified_input = KO %in% ko_long$KO,
    KO = factor(KO, levels = rev(fig1e_ko_defs$KO)),
    Group = factor(Group, levels = c("Control", "POI"))
  )
if (any(fig1e_ko_summary$N < 2)) {
  stop("At least two samples per group are required for Figure1E SEM.")
}

fig1e_ko_labels <- setNames(
  paste0(fig1e_ko_defs$KO, "~'('~italic(", fig1e_ko_defs$Gene, ")~')'"),
  fig1e_ko_defs$KO
)
fig1e_dodge <- position_dodge(width = .76)
fig1e_scale <- 1e-5

figS1E <- ggplot(fig1e_ko_summary,
                aes(x = KO, y = Mean / fig1e_scale, fill = Group)) +
  geom_col(position = fig1e_dodge, width = .68) +
  geom_errorbar(
    aes(ymin = (Mean - SEM) / fig1e_scale,
        ymax = (Mean + SEM) / fig1e_scale),
    position = fig1e_dodge, width = .16, linewidth = .55,
    colour = "black"
  ) +
  scale_x_discrete(labels = function(x) parse(text = fig1e_ko_labels[x]),
                   drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, .06)),
                     breaks = scales::breaks_pretty(n = 4)) +
  scale_fill_manual(values = c(Control = "#C5C7C3", POI = "#B6605D"),
                    breaks = c("Control", "POI"), drop = FALSE) +
  coord_flip() +
  labs(x = NULL, y = expression("Mean KO abundance (" %*% 10^{-5} * ")")) +
  theme_cell(11) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#E6E8EB", linewidth = .45)
  )

pathway_defs <- list(
  `NA generation potential` = CONFIG$na_acquisition_kos,
  `NA consumption potential` = CONFIG$na_consumption_kos
)

pathway_scores <- imap_dfr(pathway_defs, function(kos, pathway) {
  ko_long %>% filter(KO %in% kos) %>%
    group_by(SampleID, Group) %>%
    summarise(Score = sum(Abundance), .groups = "drop") %>%
    mutate(Pathway = pathway)
})

pathway_stats <- pathway_scores %>%
  group_by(Pathway) %>%
  summarise(P = wilcox.test(Score ~ Group, exact = FALSE)$p.value, .groups = "drop") %>%
  mutate(FDR = p.adjust(P, method = "BH"), Label = paste0("FDR ", fmt_p(FDR)))

y_labels <- pathway_scores %>% group_by(Pathway) %>%
  summarise(y = max(Score) * 1.08, .groups = "drop") %>%
  left_join(pathway_stats, by = "Pathway")

fig1E <- ggplot(pathway_scores, aes(Group, Score, fill = Group, colour = Group)) +
  geom_half_violin(side = "r", alpha = .18, colour = NA, trim = TRUE) +
  geom_boxplot(width = .30, outlier.shape = NA, alpha = .16, linewidth = .45) +
  geom_point(position = position_jitter(width = .08, seed = CONFIG$seed),
             size = 1.35, alpha = .72) +
  geom_text(data = y_labels, aes(x = 1.5, y = y, label = Label),
            inherit.aes = FALSE, size = 2.8) +
  facet_wrap(~ Pathway, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = group_cols) +
  scale_colour_manual(values = group_cols) +
  labs(x = NULL, y = "Pathway abundance") +
  theme_cell(8.5) + theme(legend.position = "none")

tax_contrib <- imap_dfr(pathway_defs, function(kos, pathway) {
  ko_long %>%
    filter(KO %in% kos,
           !is.na(Genus), Genus != "",
           !str_detect(str_to_lower(Genus), "unclassified|unknown")) %>%
    group_by(SampleID, Group, Genus) %>%
    summarise(Contribution = sum(Abundance), .groups = "drop") %>%
    complete(SampleID = humann_meta$SampleID, Genus, fill = list(Contribution = 0)) %>%
    dplyr::select(-Group) %>%
    left_join(humann_meta %>% dplyr::select(SampleID, Group), by = "SampleID") %>%
    group_by(Group, Genus) %>%
    summarise(Contribution = mean(Contribution), .groups = "drop") %>%
    mutate(Pathway = pathway)
})

top_contributors <- tax_contrib %>%
  group_by(Genus) %>% summarise(Total = sum(Contribution), .groups = "drop") %>%
  slice_max(Total, n = 8, with_ties = FALSE) %>% pull(Genus)

tax_bubble <- tax_contrib %>%
  mutate(Genus = if_else(Genus %in% top_contributors, Genus, "Others")) %>%
  group_by(Pathway, Group, Genus) %>%
  summarise(Contribution = sum(Contribution), .groups = "drop") %>%
  group_by(Pathway, Group) %>%
  mutate(RelativeContribution = Contribution / sum(Contribution)) %>%
  ungroup() %>%
  mutate(
    Column = case_when(
      Pathway == "NA generation potential" & Group == "Control" ~ "Acquisition\nControl",
      Pathway == "NA consumption potential" & Group == "Control" ~ "Consumption\nControl",
      Pathway == "NA generation potential" & Group == "POI" ~ "Acquisition\nPOI",
      TRUE ~ "Consumption\nPOI"
    ),
    Column = factor(Column, levels = c("Acquisition\nControl", "Consumption\nControl",
                                      "Acquisition\nPOI", "Consumption\nPOI"))
  )

genus_order <- tax_bubble %>%
  filter(Column == "Consumption\nPOI") %>%
  arrange(desc(RelativeContribution)) %>%
  pull(Genus) %>% unique()
genus_order <- c(genus_order, setdiff(unique(tax_bubble$Genus), genus_order))
tax_bubble <- tax_bubble %>%
  mutate(Genus = factor(Genus, levels = rev(genus_order)))

fig1F <- ggplot(tax_bubble, aes(Column, Genus, size = RelativeContribution, fill = Group)) +
  geom_point(shape = 21, colour = "white", stroke = .55, alpha = .88) +
  scale_fill_manual(values = group_cols) +
  scale_size_continuous(range = c(1.5, 12),
                        limits = c(0, max(.40, tax_bubble$RelativeContribution,
                                          na.rm = TRUE)),
                        breaks = c(.10, .20, .30, .40),
                        labels = percent_format(accuracy = 1),
                        name = "Relative contribution") +
  guides(
    size = guide_legend(
      order = 1,
      override.aes = list(shape = 21, fill = "#555555",
                          colour = "#555555", alpha = 1, stroke = .3)
    ),
    fill = guide_legend(order = 2, override.aes = list(size = 3.2))
  ) +
  labs(x = NULL, y = NULL) +
  theme_cell(9) +
  theme(axis.text.y = element_text(face = "italic"),
        legend.position = "right",
        panel.grid.major.y = element_line(colour = "#EEF0F2", linewidth = .45),
        panel.grid.major.x = element_blank(),
        axis.line = element_blank(), axis.ticks = element_blank())

aggregate_rank_for_sparcc <- function(df, rank) {
  df %>%
    filter(!is.na(.data[[rank]]), .data[[rank]] != "Others") %>%
    dplyr::select(all_of(rank), all_of(sample_columns)) %>%
    mutate(across(all_of(sample_columns), as.numeric)) %>%
    group_by(.data[[rank]]) %>%
    summarise(
      across(all_of(sample_columns), ~ sum(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    filter(rowSums(across(all_of(sample_columns))) > 0)
}

sparcc_genus_mat <- aggregate_rank_for_sparcc(origin, "Genus") %>%
  column_to_rownames("Genus") %>%
  as.matrix()

sparcc_phylum_taxonomy <- origin %>%
  dplyr::select(Phylum, Genus) %>%
  distinct() %>%
  filter(!is.na(Genus))

with_rng_state <- function(state, expr) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  assign(".Random.seed", state, envir = .GlobalEnv)
  force(expr)
}

sparcc_rng_control <- 
c(10403L, 451L, -1345754127L, 1379163989L, 258728950L, 1656202366L, 
-1557176152L, -845038464L, -1096490225L, -1764805106L, 209175737L, 
-49962442L, 268125411L, 2062494318L, -892055415L, 1234697607L, 
423820600L, 1321105704L, -80680648L, 1965520720L, -1603549894L, 
-2097685529L, -1465046584L, -1927916404L, -62456954L, -783181602L, 
-332938273L, -1075923911L, 1793844958L, -1624124205L, 847064290L, 
245901753L, 373962312L, 1720004984L, -931142333L, 1317864107L, 
645892814L, 416690760L, 898899589L, 1194914799L, 73086558L, 192955114L, 
1977694109L, 320705755L, 536113409L, -254148508L, -483336521L, 
-1666477444L, -256752334L, -1987369361L, 775417106L, 552989081L, 
420988988L, 1012259621L, 1368135210L, -637467072L, 770546144L, 
-1768855577L, 979494034L, 1392716721L, -1801019685L, 173609598L, 
94167505L, 1479210727L, 1955180083L, -2049888716L, -2142081381L, 
449974107L, 1086787549L, 2075874335L, 1065957324L, 1030181644L, 
951278074L, -923449503L, -895285434L, 1049518496L, -854738280L, 
1594109222L, -373021360L, -662909135L, 70640878L, -2016697088L, 
1975271673L, 1566787547L, -1244197267L, 33761952L, -1100591087L, 
-451508221L, 1485569042L, -319381870L, 1212684224L, 2079512181L, 
-1550181428L, -1460388194L, -1561186135L, -38417934L, -1628379245L, 
-260533819L, -1365749957L, 1440957221L, 565133262L, -1108220396L, 
-133823974L, 1547859411L, 433490945L, -1775624796L, -1447224164L, 
728379130L, -654870768L, -1048054945L, -1579717025L, 411502580L, 
1017480919L, -1875349585L, 382897556L, 2052118382L, -1379894500L, 
-1751673983L, -1826612805L, 1385126236L, 1138745287L, 239052598L, 
1306418143L, -876617981L, 679881291L, -1600473274L, 1740194833L, 
948089102L, 693180371L, 1141858935L, 1821932958L, 731413546L, 
1233421921L, 1320704852L, -1529199427L, 684942642L, -2029273367L, 
861595131L, -186384446L, -324611248L, -1903121600L, -74555915L, 
1584656595L, 696803684L, -126486701L, 622771941L, 677522960L, 
-1413007628L, 1106636959L, -1032001311L, 1415167650L, 1120803131L, 
1488548519L, -1367399062L, 891963551L, -135350641L, -426385638L, 
-895713233L, 1852850618L, 907102476L, -719886978L, -116504477L, 
-1637275195L, -810445472L, 1147721222L, -1249979889L, -1875159058L, 
-1313596635L, -259028359L, -880951302L, 1747679968L, 846633597L, 
-1585126346L, 1846075500L, 2025280999L, 1752301257L, -424821538L, 
577422200L, 512018083L, -1150539018L, -861167855L, 417584199L, 
173092333L, -1060697517L, 2073372756L, 1863457234L, 1034849855L, 
645878758L, 1038159415L, 1867844588L, 1774960829L, -1457794631L, 
1448566761L, 2063035935L, -1319731576L, -2109006397L, 829984846L, 
-1652180558L, -1337435533L, 735020720L, -1185669066L, -1764018417L, 
-1419478397L, 71400432L, 1968973018L, -963343928L, -204316358L, 
-1592633604L, -473096482L, 342114613L, -1144660355L, 215896778L, 
-1841171493L, -1959888496L, -531038316L, -1705779057L, 1388300463L, 
-2009871022L, 571396350L, 1577547090L, -689744017L, 1718905571L, 
361926013L, -564971700L, -788732187L, 1766782184L, -19387247L, 
-2102395457L, 1561716163L, 118672711L, -577817800L, -1166529385L, 
1960580807L, -1410459004L, 1862165885L, -265830385L, -1303148161L, 
523063771L, 522830170L, -2086684430L, -1165976526L, 509339732L, 
-995470643L, 447465145L, 1225437976L, -160998074L, 1861933561L, 
1555307027L, -775385276L, 794595069L, -709711877L, -1510716894L, 
-2041752352L, 1744098159L, 1626040438L, -1224989272L, -1499928547L, 
2068470360L, -386690848L, 1117991347L, -1198106350L, -1153254902L, 
230149295L, 1255954600L, 328599342L, 1604824966L, 890321267L, 
186714993L, -196133576L, -802570450L, -451178600L, 142448103L, 
1439003643L, 1946149026L, -301027736L, -1927180065L, 1653550758L, 
-1627808179L, -1955188047L, -1920595580L, -1063987722L, -348683646L, 
-1638674147L, 462961209L, -1872944537L, -1370942135L, 1595268208L, 
2022219863L, -1016631442L, 1577272211L, -1912052383L, -764511697L, 
1825882070L, 40567626L, -3989987L, -1501797517L, 852825551L, 
-1978719773L, 1555503210L, 936476311L, 1699354700L, -1359985567L, 
400465472L, 962206445L, 1952951172L, -1722584531L, 1982052766L, 
-1245167953L, 1819351468L, -1276826359L, 1672674458L, -743176842L, 
14467054L, 443171252L, -1373874744L, 240885214L, 1809120093L, 
78327684L, -251562613L, -859442159L, -1781685714L, 904250890L, 
-2043068957L, 138873013L, -174890854L, -927712971L, -702217699L, 
1571317757L, -1865191672L, -1041511476L, 1551373835L, -195270376L, 
-312370726L, 233790574L, -1379978411L, -136705741L, -936927033L, 
-843485960L, -730941481L, 432019440L, -605442065L, -934050453L, 
-240028261L, 1748121781L, 1368770825L, 1469705897L, 568051360L, 
-122776376L, -1626935830L, -469046155L, -559160166L, 592894378L, 
504003044L, -863914464L, 1242310334L, 1521214106L, -1774588110L, 
-1347374391L, -1249270911L, -1276423606L, -1026410048L, -1042071557L, 
1161689886L, -274908141L, 847240080L, -59411209L, 1672581997L, 
-1094677329L, 1585227860L, 1061611223L, 1202441306L, -1882109220L, 
1485271026L, -536244018L, 843705968L, 1173740171L, -271470064L, 
-1436813846L, -2055156432L, -1367839361L, 1256792708L, 70922154L, 
-2125313921L, 267034161L, 698467106L, 151239646L, 623863559L, 
685691486L, -393973203L, -1687569815L, -971141607L, 1696368168L, 
-1317655239L, -929128903L, 1493112430L, -1706229940L, 370388903L, 
1955302525L, 213381943L, -1129676749L, -1509493030L, -2100113534L, 
1015458242L, 712083480L, 1120616457L, 366318004L, 1530585846L, 
-1042795141L, -584709490L, 1244916660L, -1056786559L, 1011573942L, 
1521609491L, -606035226L, -254530170L, 424681381L, 768864165L, 
709592711L, 943806447L, -2129867371L, -2006222740L, -980172621L, 
735361070L, 229210818L, -1821862323L, -1365915743L, 1843562984L, 
-1624615778L, -469209191L, 856667138L, -257305767L, -425662227L, 
830279839L, -35691736L, -32955483L, 518711829L, -203025556L, 
2114517159L, 332416741L, -1054338253L, 392404319L, -1992950913L, 
-1609408973L, -1120997499L, -1863758463L, 1185033377L, -860185512L, 
-1434810168L, -1406062770L, -1696659968L, 621838480L, 511829347L, 
-1050772399L, -1053025090L, -169162163L, -1736610044L, -347608494L, 
-2111900246L, -1795481193L, -274914958L, 441850429L, 979945980L, 
-1539467472L, -354588989L, 414716376L, -645443245L, -1076296445L, 
1698718633L, 78846417L, 597234680L, 218000080L, 106892895L, -1293619307L, 
-896317514L, -1643617047L, -5417539L, -2070916327L, -161423764L, 
1785423478L, -1727344842L, -558494045L, -1326220229L, 2117645840L, 
-1074243540L, -1743363501L, -1242328725L, -1649573856L, -1148277888L, 
-729619940L, -2085716608L, -1380844668L, -878342657L, -1638963611L, 
-295775149L, -841632123L, 569444212L, -801911290L, 1432410092L, 
1362546479L, 1478695966L, 165872144L, -1045915866L, 1439312676L, 
-366551874L, -156757023L, -295511316L, -160398333L, -2026862735L, 
-1320013314L, -1412308237L, -1019888634L, 639763181L, -230710L, 
1645850284L, 1815734396L, -1350589068L, -1222550602L, -1451510111L, 
-1515263436L, 132112312L, -445891101L, -1524336589L, -163318077L, 
730168226L, -152851927L, -1474024894L, 1336185019L, 899283709L, 
217016254L, 122291572L, -714698836L, -1785460585L, 1092260122L, 
-1813619472L, 1675808008L, -1648614035L, -626997201L, 756558146L, 
429486261L, 1085255467L, 1791165271L, 106636143L, 5492911L, -1866839448L, 
-1283697620L, 959680131L, -1617244457L, -2066168226L, -248235934L, 
1642850221L, 996011555L, 749268589L, 631383089L, -1270700633L, 
37872250L, -1530680217L, -1345205678L, 901936804L, 645704995L, 
-1321973877L, -1236665906L, 833678254L, -1558020151L, -1538913202L, 
-136212509L, -436328641L, -1579300348L, -104751955L, -488266936L, 
1285204000L, 832191775L, -1738529473L, -858516920L, -746826465L, 
1634729284L, -792560476L, -504166931L, -768782378L, 1800431161L, 
369864051L, -480930041L, 914048625L, -504038319L, -1023880963L, 
-327204886L, -770738065L, -1012809473L, 855508111L, 1291549960L, 
1384922475L, -721594524L, -863459991L, -2121501504L, -903300032L, 
726663732L, -785208206L, -1123521288L, -1708652381L, -1298573173L, 
1497147130L, 1937240976L, -2030137957L, -79082050L, 1091844789L, 
900171282L, 546824712L, 2068929529L, -131410611L, -1743224190L, 
20492938L, -1737671906L, -142676312L, -1203840625L, -927696770L, 
1259162324L, 1274364622L, 189456655L, -946814533L, 1459392933L, 
811490415L, 1948204352L, -1162220803L, 1536737688L, 1469536434L, 
-1693182850L, -1034160624L)
sparcc_rng_poi <- 
c(10403L, 180L, 2106018690L, 774526616L, 2022772513L, 1605385752L, 
1858971296L, -1606506661L, 1994776814L, 455942215L, 544839211L, 
1624348188L, 72032877L, 1110749189L, -1863377082L, 255046584L, 
60876791L, -1549820786L, -825217994L, 252937025L, -956823615L, 
-1564427352L, -1805826251L, -1854805334L, -1343766219L, -1590065408L, 
-2094002224L, -1359492459L, 2078014746L, -368891516L, 1229416263L, 
778698632L, 508664533L, -1151079489L, 1393539321L, 1436917974L, 
1581643674L, -1586366005L, 681533461L, -1040773068L, -581858310L, 
-1928948262L, 87606495L, -1228882998L, 1135954586L, 135659953L, 
-2026441232L, -1667009674L, -418962779L, 1645551590L, -663411097L, 
-187940683L, -1862413651L, -1776518812L, -943382387L, -1494532573L, 
-1103488779L, 1734639686L, 157263217L, -2035441959L, 708666844L, 
944068061L, 1057650222L, 1288442063L, -993891133L, 671040965L, 
2122971619L, -1309140396L, 405476298L, 1573609813L, 1703651900L, 
-831150436L, -1480107184L, -1573798875L, 687427437L, 2096929096L, 
638106021L, -1247136246L, -1068309941L, -1026818774L, 1373179360L, 
-418663792L, 683922400L, 1152510200L, -1596228671L, 519039969L, 
-632156171L, 181035104L, -318681747L, -1811707258L, 851833937L, 
-351988270L, 51303618L, 1993236226L, 405456092L, 1143433499L, 
176359336L, -1648766648L, -1669951927L, -45844380L, -1907065503L, 
2060961319L, 987559803L, -1563420859L, 1761667854L, -643431712L, 
-1554881474L, -807849680L, 542359274L, -120046490L, -1912250592L, 
1607816237L, 1225382126L, 496076354L, -179473498L, 1714746555L, 
-1146341336L, -1485926042L, 164684956L, -97472561L, -1095863005L, 
-61395444L, 662326256L, 681839405L, -570365473L, 1346817975L, 
-1366728816L, 384301271L, 1502339867L, -450841054L, 2092270001L, 
491505680L, 560785350L, -96277126L, -1870076558L, -118645845L, 
1355454640L, -545655129L, -445031843L, 1860266421L, -102578517L, 
1402601495L, -1095647840L, -1619331502L, -108889933L, 1601846340L, 
-345530411L, 853042486L, 1519194148L, 509186568L, 625093469L, 
-825345100L, 2085489641L, -64112694L, -857936148L, -1433159384L, 
-580993027L, 1429688834L, 1936079516L, -997973266L, -1834749905L, 
1183928696L, -792925268L, 1989544568L, 203306675L, -1009675319L, 
2119489719L, -391847903L, 1815404946L, -1846489909L, 1375195869L, 
139488865L, -490615362L, 356101531L, 1179193460L, -1979627441L, 
-957745934L, -410448855L, -670443398L, -316017653L, -1754909117L, 
-772754994L, -216030161L, 1889969061L, 644655047L, 1723018948L, 
-25863006L, 1335341784L, 61617620L, -913108181L, 1572662272L, 
-193111178L, 2037547355L, -804361973L, 361180940L, -774650283L, 
1421237561L, -413508322L, -443565854L, -1167787608L, 516492255L, 
1403161150L, 506326767L, -428941022L, -178960113L, -1392093940L, 
-2146495636L, 641531698L, 1262510414L, -672725960L, 1050945998L, 
2104044717L, 1143028606L, 478173925L, -1879592087L, -648190706L, 
-1434210165L, -1306627997L, -667082715L, 30461598L, 1652431426L, 
370989388L, 459831521L, -1209714890L, 1935384044L, 1448147180L, 
1166461744L, 1160746830L, -742376248L, -2052339076L, 1212175405L, 
337434104L, -309670669L, -315291339L, -1110052042L, -505925592L, 
1084966300L, 1086333945L, -1410736484L, 358508758L, 1938306837L, 
-1019608976L, -363190363L, -1623176555L, 1077449835L, 816188096L, 
766786336L, -1728780384L, -1108061929L, 1420172582L, -1444462605L, 
-1120233216L, -106701923L, -788071831L, -2016495685L, -1092615188L, 
924318324L, 1047921149L, -1864945471L, 1515382622L, -1828190159L, 
571945961L, 1719651683L, -1616352177L, -1316872641L, -551425835L, 
1789111959L, 1746401613L, -1769485375L, 1295265397L, 282505544L, 
468264205L, -2112797785L, -1675702189L, 1324454269L, -1282844039L, 
-1291200642L, 1611031423L, 2026423845L, -985433687L, 794781526L, 
-1924258389L, 12070049L, 1292878746L, -190241966L, -188614592L, 
399851198L, -279989779L, -2009340L, 912918732L, 1509342917L, 
2124116416L, 1658281791L, -309860659L, -1421883562L, -1756121323L, 
-2113900261L, 2123216688L, -1830394492L, 1365155134L, 54042571L, 
-855785255L, 1211949077L, 705742583L, 923648786L, 530653919L, 
495059259L, -594573835L, 39152839L, -1260500650L, -897854880L, 
2068657826L, -1506091720L, 1929371229L, 477352856L, -112640716L, 
-600028254L, 949519630L, 907656795L, -522638785L, -1897114540L, 
1749061134L, -758286618L, -526362007L, -398337310L, 851287556L, 
85279388L, -1942770608L, -137500237L, -262796175L, 1321776432L, 
-940214532L, -752868895L, -868862278L, -2035873565L, 1184451099L, 
-243632271L, -11417962L, 1936854485L, 1702322603L, -10632053L, 
68475986L, 1350874666L, 362048714L, -1615295815L, 776704832L, 
-950555236L, 2107261770L, -113103250L, 1429869553L, -1840208545L, 
-31306556L, 2094081503L, 1394741646L, 1071266791L, 1869224203L, 
-174574103L, -426876165L, -396230924L, 1641418427L, 1319524862L, 
85671067L, 1810464931L, 583611070L, 1230730341L, 1712992939L, 
15447036L, -1325448404L, 669134239L, 2010440343L, 258249292L, 
-1460080764L, 1097401576L, -519123481L, 1348538639L, -17149210L, 
-1198544727L, -1780211643L, -712705580L, -1730357155L, 1098068246L, 
-595917375L, 1934956556L, 1725784652L, 207153346L, 405690459L, 
-1257237056L, -50011370L, 2089117053L, 662621953L, 544490488L, 
1867449483L, -1102458804L, 565068561L, 1241565425L, 702261430L, 
1437962973L, 1231038388L, 1184546098L, 471327699L, 897968753L, 
2092949468L, -2140780154L, 393248430L, -952749426L, -1697106458L, 
-345785186L, -799152777L, -1825927230L, 1664730581L, 311825111L, 
1456960266L, 1132667927L, -1050929124L, -1706308472L, 1918117616L, 
1598248051L, 265952523L, 1009570904L, 608736159L, -1050712306L, 
-1999819833L, -1902363968L, -531352222L, 1854128892L, -439364442L, 
-798445846L, 891612219L, 1036145295L, -932827529L, -1389181369L, 
628722924L, -1116635871L, -1815248570L, -1499081418L, 392201662L, 
2015540779L, -130069012L, 1947326484L, -1649356219L, -1789825278L, 
1980145487L, -1263019983L, 588807799L, 2082536156L, -1812642025L, 
264592659L, -1592751021L, -1060713029L, 708571924L, -1358563527L, 
-2045997345L, -1173478833L, 1870805296L, 452824240L, 393569708L, 
-2137374351L, 1765672725L, -827867395L, 1801671765L, -1757584776L, 
1011562233L, 109392577L, -1419578943L, 200119989L, 190372718L, 
-1219085729L, 1039083817L, 310850835L, 1685885659L, 2123478837L, 
-1856875408L, 1746811312L, -1913846224L, 695336769L, -1145447716L, 
-11419170L, -1113178896L, 1307293047L, -988175828L, -1309392205L, 
1097576818L, -570551127L, 892417345L, 159348155L, 642825256L, 
-1381218260L, -1798825611L, -2134598235L, 684618354L, 1481651160L, 
-2135430787L, 459804839L, 2114644442L, 999735801L, 539009519L, 
2038301151L, 663045040L, 892337665L, 1898639527L, 1669241545L, 
-433715426L, 2104680687L, -632852989L, -1970441585L, 433378068L, 
876991004L, -1250734626L, 676290337L, -241128465L, -920579892L, 
1048680401L, -1808811335L, 1158316509L, 845813871L, -1748921841L, 
1920153016L, -1613833650L, 1539801851L, -253321215L, 959357356L, 
-1043933265L, 1231176607L, -67441390L, 970118022L, 91194452L, 
-1534735700L, -1715262367L, 839327748L, -1881393815L, 289719743L, 
1812008112L, -1634272229L, -1229334521L, 565509254L, 1873638754L, 
1958548038L, 1184071831L, -1763620225L, -1990519800L, -685154201L, 
-1034259788L, -977559182L, 1263124605L, -1260462760L, 1433493017L, 
1734584366L, -295492495L, -424404949L, -1821755402L, -1913415779L, 
185516755L, 1849573949L, -1794483620L, -591371370L, 256716736L, 
1819625192L, -950228556L, -924505935L, 1735402166L, 823700735L, 
-439296248L, 506895746L, 1365362716L, -1434695537L, 620608061L, 
-778694608L, 1514515165L, 1374254603L, 919773752L, -1782010790L, 
-752374151L, 170751361L, -503722469L, -1956760621L, 123365558L, 
-1208677841L, 76579000L, -2101980271L, 1508951935L, 2016613660L, 
-997434241L, 335772149L, -1097224953L, 1486354420L, 608055052L, 
242831735L, -1573076453L, -1218926153L, 994004404L, 491858118L, 
145772265L, -623102905L, -1526187025L, -639558902L, 1664770139L, 
1055743588L, -854339122L, 962744663L, -256431273L, -1017317834L, 
-1651123655L, 1289391330L, -18272228L, 368748441L, 1903969465L, 
-848975530L, -1955193024L, -2092988625L, -116254798L, -322524612L, 
1584853622L, -294971703L, -2048879319L, 967643921L, 1433254837L, 
-1245680220L, -1188597457L, 1176245602L, -155490307L, -976780528L, 
-2123080628L, -172509796L, 620037706L, -1061097959L, 945363187L
)
layout_rng_control <- 
c(10403L, 102L, 674486534L, 1314476540L, -906251794L, 64951143L, 
277836941L, 1750872274L, -605367196L, 822071307L, -1884508391L, 
666922431L, -107039072L, 36221733L, 1110796929L, 1424272110L, 
866661011L, 1629465373L, 183940882L, -1933333380L, 1913565648L, 
1484421603L, -1425467239L, -555756037L, 2077367635L, -2120028750L, 
-1630077159L, -922701498L, 1170103685L, -608672791L, -1026443658L, 
2143535865L, -387209065L, 1177314427L, -1769361005L, 1443938433L, 
-1040216107L, 506084437L, -1834922688L, -1702218324L, 1478447754L, 
-1665327340L, 564646088L, 788390937L, 1384743592L, -662780888L, 
-179374352L, 2097568253L, 995184874L, 29548054L, 1836741493L, 
950402100L, 2083505703L, 184689449L, 644094802L, -265298669L, 
571656643L, -78896982L, 660916858L, 1124362485L, -131582223L, 
-1872691539L, -309925838L, -1872697567L, -1881385596L, -67997314L, 
269824373L, -245674074L, 1092887584L, -1473539517L, -859891153L, 
430554033L, -98567391L, 1113978835L, 152966361L, -1796359631L, 
489941912L, -1924047624L, -135575853L, -1987575599L, -269236214L, 
-1868291642L, -2059560273L, 781033434L, -1229155448L, -1678594674L, 
1766349621L, 651989488L, 1133845895L, 701936476L, -804301432L, 
-1785897409L, -1253828858L, -1345933895L, 1180832321L, 2052044151L, 
-198813094L, 2020191776L, 1573972064L, -1379240876L, -1933252418L, 
756951347L, -29744046L, 1115500854L, -277573490L, 582047474L, 
-163282605L, -1844645973L, 671792988L, -1336003241L, -1668717932L, 
36243017L, 1771998049L, 2118112463L, -1911895361L, -1362608275L, 
450902476L, -1365001602L, 1214787400L, -192277804L, 1752422877L, 
1856840297L, 1584313197L, -39558822L, -1862893913L, -2080883051L, 
-279377941L, -141639792L, -1749141044L, -975705712L, 1086678906L, 
649918736L, 1861822972L, -1812818375L, -721617570L, 1776203236L, 
241265057L, 413009691L, -1173611599L, -2108768613L, -2074503234L, 
-1183836711L, -1403337229L, 1765004160L, 1598781562L, -281571107L, 
1785847134L, 819728847L, -1022252744L, -109760740L, -98165591L, 
1948919652L, 1516401545L, -670724802L, 709476513L, 929009385L, 
1356472764L, -1093728081L, 70155045L, 1778651668L, 483972556L, 
1224340286L, -1038022801L, 52947329L, 289058898L, 1309762279L, 
837185821L, -1417754215L, -1365800473L, 1545894902L, 1379122608L, 
-1668536440L, -706348631L, 1413265671L, -1793609510L, -1697716535L, 
957991446L, -1548936238L, 1572756790L, -1347964625L, 547863901L, 
-410829713L, -428720383L, -1454182781L, 153806116L, -1809872626L, 
-482301087L, -1146521043L, 2071313768L, 53892403L, -1780109001L, 
-1229760330L, -1430083639L, 970294866L, -186449765L, -1629772659L, 
937598486L, 1420286669L, 937381161L, -1503418266L, -681247491L, 
-1935446817L, -106483657L, 366901943L, 528382854L, -588858206L, 
258589018L, -1677028647L, 529779565L, 1573399487L, -851241086L, 
-477650199L, -1902159908L, 1693852284L, 1641949583L, -807264980L, 
1819174748L, 193897986L, 723067127L, 2136264729L, 507013507L, 
1311151610L, 328701070L, 854571816L, -655957430L, 1626195115L, 
-1390145735L, -2077212295L, 865146691L, -789065160L, -998004937L, 
-1566281169L, 55666697L, -1661582708L, 1691867919L, 12794319L, 
171057817L, -1429612484L, -1191158152L, 345824457L, 617215742L, 
419670163L, -1546496708L, 773476243L, 1824114154L, -89415434L, 
-1523668888L, 954780564L, 1244315505L, 84438059L, -941732725L, 
2077670688L, -2011552571L, -1507204638L, 2063985838L, -1016767588L, 
1227570L, 924438074L, 1605637667L, -374497541L, -1217730783L, 
-1648636668L, -165808517L, 1466611089L, 563317256L, 1439547664L, 
1601071273L, -898160758L, 902400022L, -796649086L, -1433956529L, 
-1360032123L, -2114731404L, 1446168585L, -504160589L, 462892905L, 
-1083706245L, 963586280L, 1028957667L, -1464493649L, 392388203L, 
572324441L, 1823095189L, 984352241L, -351073190L, -204636520L, 
-1959335580L, -225744613L, 469238745L, -425150703L, -543121114L, 
1988011277L, -1350948920L, -61050266L, -380024403L, 1998549391L, 
939854823L, -1256615868L, 1898352543L, 878738371L, -1120365981L, 
-1653359910L, -1113245100L, -1667829167L, -1000021994L, -760915190L, 
852788671L, 197105222L, 527371573L, 276947563L, 799534503L, 970153012L, 
-293767108L, -876068667L, -288199780L, 116907795L, 1509664025L, 
-1049318498L, 1199232300L, -1553197987L, 896324785L, 1557805957L, 
-1019562255L, -803242283L, 1930195364L, 1288403439L, 241172603L, 
1665932554L, -1518979092L, -120113585L, -713658790L, -839795532L, 
-1236398721L, 1091476932L, -1466096599L, -711511551L, -1075076211L, 
267710413L, -1117756801L, -200352988L, 1073686303L, -1681506401L, 
-1542157246L, -1228393991L, 1563191239L, -787093946L, -574276001L, 
368872021L, 529703909L, -1969576964L, 510578967L, 501434556L, 
911060157L, 1803484732L, 1848707334L, 219209594L, 845890491L, 
-2121082690L, 149624275L, -1062863411L, 86737297L, -1254936868L, 
-1733500346L, 1046440465L, -1806029179L, -1713930076L, 1274316615L, 
-1715372602L, -1033826722L, 1284779692L, 332037000L, -1408271357L, 
-2049502202L, 2142657257L, 635871180L, -350657283L, 949930503L, 
695556255L, -1176071623L, -1942884741L, 2131790787L, 1770603581L, 
196105749L, -1962692126L, 188710421L, -1786048399L, -1404699853L, 
2044641516L, 1646092674L, 1546627479L, -1012668337L, -1639649411L, 
-1615002996L, 1042904769L, -2057783114L, -1034214480L, 656225153L, 
-2142181732L, 161256232L, -444801582L, 782932702L, -2133185243L, 
1180975794L, 1442886745L, 188058054L, 540742700L, 548299423L, 
-1290523971L, -214145286L, 869850867L, -442529798L, -312704119L, 
-1792698523L, -1089556594L, 2049167440L, -956479860L, 2069550850L, 
1770453316L, 512902440L, -1943740379L, 737648725L, -1194380703L, 
-589322395L, 1973083219L, -657527855L, 663669175L, -220117244L, 
1106168080L, 1391233481L, -1482649882L, -807340613L, -2103298284L, 
632610787L, -1047622640L, -703349269L, -516333796L, -1371670023L, 
-1892245296L, 121594675L, -200001790L, -582290068L, 901587874L, 
-414207674L, -1334688773L, -337466905L, 666408382L, 336082709L, 
1552479515L, 191129253L, -159801470L, -2408511L, 1446615830L, 
-1688355553L, -1470564553L, 1028359067L, -1325609082L, 1680115568L, 
1136914611L, -2083404934L, -518636733L, 988346139L, 12449494L, 
773981363L, 1904538280L, 16724591L, -734336417L, 89779049L, -764528405L, 
-1925204518L, -853065023L, 2108600510L, 1276558333L, -1572228008L, 
1553046602L, -1762425074L, -1406290233L, -116828858L, 609604116L, 
-150238109L, 1744481127L, 1306440287L, 48549582L, 625878308L, 
-297863890L, -427031705L, 1552476196L, -1911915914L, 1594762814L, 
1497854974L, -497840803L, 452908219L, 1786038523L, 990130376L, 
-1857811207L, 314157916L, -1430348703L, 763805051L, 412853734L, 
-490932697L, -898895316L, -1250042323L, -698731542L, 1830141845L, 
738750133L, -1366860363L, 1000225780L, 247229751L, 1580510439L, 
-376845756L, -299508469L, -409484828L, -1339507568L, -1949508291L, 
346990239L, 1770797721L, 171415329L, -822886080L, 699889863L, 
1056360009L, -2085674713L, -149552885L, -2070546624L, -678469332L, 
-717968727L, -596128362L, -1046457132L, 621429971L, -1268759055L, 
619163983L, 665176000L, -231524795L, 1484891109L, -1938796429L, 
1434972430L, 1710855422L, 439158468L, 503747063L, -379883249L, 
2031793458L, 1445837261L, 1278336200L, -2040043916L, -1072628913L, 
337527955L, 967626594L, -277401157L, 391982139L, 974280846L, 
882036511L, 278377263L, 1357758682L, -1245244487L, 1345946019L, 
-528817578L, -197878042L, -1625159553L, 2130409267L, 128384539L, 
-1815382548L, -752495720L, -532511767L, 435083357L, 1939710775L, 
2070888350L, 487840236L, 567541830L, -1052705500L, -916658674L, 
202746355L, -424886535L, 694412132L, 994819297L, -1546274897L, 
-439784160L, 1219966056L, -1017224203L, -2108713184L, -1984280945L, 
-980708858L, -1622025561L, 1091120068L, 608582450L, -84244678L, 
162507196L, 1446036443L, 1126623200L, -1143245188L, 2027695445L, 
-1396063200L, 4406953L, 278534301L, 1887243814L, 993481234L, 
-1258036636L, 1826479022L, 1037817983L, 1821381359L, 2026928210L, 
2016086342L, 2133995628L, -691278614L, -623885751L, 1674991125L, 
-496247478L, 1222970712L, 835863159L, 976122726L, 620072331L, 
-2121490688L, 607306595L, -1861172509L, 1267553247L, 338427614L, 
-1216069928L, -469430274L, 1898015966L, -1651987870L, 244030203L, 
864242993L, 1888167645L, -87746653L, 1471235877L, 1553930258L, 
1790896280L, -448155393L, 495288235L)
layout_rng_poi <- 
c(10403L, 42L, 102244454L, 1803658589L, 1733736049L, 233703375L, 
-1811956996L, -1680399949L, 1919592034L, -1723063561L, -840142238L, 
1929766202L, 1563550772L, 1951821405L, 15498855L, 1726213339L, 
-1013814900L, 888353083L, -1273063981L, 1916742251L, 1393593118L, 
1585886900L, -325640621L, 1006169709L, 222424145L, -401924159L, 
255030704L, -275920727L, 680641880L, -1944485953L, -993104485L, 
-1252308579L, 1831447679L, 1956199973L, -1102676348L, -1169769232L, 
-547427082L, 1288716563L, -860231130L, 886534329L, 1543909218L, 
-946659992L, -204124723L, -592345475L, -203213138L, 661959877L, 
2046994654L, 1806863960L, 2132523104L, -1726464426L, -2124397664L, 
-1340778065L, -713110930L, 1222710629L, -1873501969L, 834549456L, 
-1994930444L, -896375601L, -1555020331L, 1107769977L, 1318540920L, 
1190042643L, 111778872L, 801256156L, 825937466L, -75010403L, 
-1034294642L, -633653304L, 102093685L, -292040667L, 1985401346L, 
1730975089L, -1771647232L, 733512755L, -1189982648L, -1714887010L, 
-86717487L, -870299918L, -1149108977L, -451035017L, 462954712L, 
259753050L, -7360707L, -2126168607L, 1086083346L, -1521237712L, 
-84308695L, -706535342L, 450733794L, -415594970L, -1680028661L, 
-304974783L, 116314652L, 353702326L, -578129157L, 987872864L, 
-126578870L, -2047714423L, -294884051L, -2059605940L, -564064800L, 
2056166503L, 2116959338L, 96236751L, -244215411L, 1601062947L, 
-1944360359L, 1715090948L, -64031209L, -576175584L, 712290060L, 
1601850249L, -2097997866L, 980721823L, -1983584894L, 1144168268L, 
663383817L, 1515900162L, 280362517L, -1597893553L, -2097370750L, 
2025393026L, 1373616522L, 329468542L, -2060525887L, 1951272361L, 
1465810863L, -550277933L, 915062261L, -1546255126L, -1506329475L, 
-1592190629L, -409791980L, 1147499013L, -142279038L, 2064731106L, 
-355468030L, 1173811078L, -667985227L, 678815708L, -364053728L, 
345051634L, 1371774348L, -307417448L, -1422978721L, -1335078576L, 
-1633223028L, -1925404675L, -868284441L, 2007042069L, -263148496L, 
554173953L, -8667020L, 573195901L, -218410737L, -1950526051L, 
1402173203L, 209338081L, 1808798064L, 355150239L, 694922026L, 
-1190531845L, -56305044L, -1882715997L, -885521142L, -929701692L, 
687395674L, 384932031L, 620825308L, 1452805449L, -1533458024L, 
1530201747L, 207433999L, -1570501945L, 1709858029L, 1012755959L, 
1849070519L, -1283801977L, -1156624671L, -2072852566L, -2052542729L, 
762233496L, 1259103050L, 211250338L, -1617684588L, -238624798L, 
-798090605L, 1741748274L, 2002168462L, 720836289L, -1452774353L, 
816970298L, 173252530L, 113779353L, -709755799L, -1082421294L, 
556029840L, 1590404959L, -936962164L, 1263406959L, 265113522L, 
444118978L, -860011956L, 1937719621L, -910732127L, 672370179L, 
2076752681L, -1992171205L, -1878673552L, 833899454L, 1389114993L, 
-609298800L, 260939716L, -1993770821L, -1527483709L, -512801668L, 
1145911721L, 149180098L, 1293637979L, -706889322L, 1412516646L, 
655566046L, -2112411332L, 1670449197L, 1378449886L, -1112595312L, 
1971367874L, -1322192136L, -1643091087L, 1793581678L, 1905676771L, 
1798034067L, 144384978L, -1910393188L, -1504690805L, -1925856389L, 
736374104L, -649868330L, 1162295166L, 1702874898L, -1624453919L, 
-1957230466L, -436443936L, 2103002218L, 1958414530L, 1123618384L, 
1105041142L, 76987911L, -284390917L, 2131549840L, 50904900L, 
1637560337L, 412631340L, -504144071L, -1483527682L, -413678149L, 
314371264L, -187594913L, 977413463L, -852529351L, -595295047L, 
1294523336L, 343759565L, 1629052396L, -582949549L, 1848332658L, 
798709917L, -1957226813L, -320965036L, -1312632715L, -450306207L, 
250534463L, -88433857L, -290095296L, -114731306L, 479826089L, 
1318693928L, 1270181576L, 782612005L, -1426875539L, -87265685L, 
663931898L, 1627288718L, 1861314508L, 1943707206L, -145527065L, 
910588773L, 134479127L, -1178332073L, -116469465L, -1608667324L, 
398706927L, 391014099L, 1358775909L, -88527749L, -62222010L, 
264133323L, 174178024L, -755258751L, 970008090L, 1601026696L, 
205011579L, -638267844L, -709524079L, -2094483313L, -789604119L, 
-33184786L, 753059836L, -716573161L, 2095368168L, 1706688441L, 
-1979869873L, 1465671920L, 1638633074L, 1063826393L, 1586427125L, 
1206553766L, 1572682645L, 486220053L, -1370479962L, -1042193053L, 
-1537261366L, 1879171182L, 1182623809L, 1711975751L, -465014232L, 
86678127L, 333233282L, -761558126L, 1067489016L, 1872272183L, 
672389398L, 1744126609L, 2021186401L, -965312368L, 813897911L, 
-1838404958L, 446466230L, -1103218808L, 1831883532L, -2137388121L, 
-164940843L, -478641279L, -436786905L, -369218976L, -178874688L, 
-914405214L, 1244603389L, 1798906980L, -1996225185L, -733367900L, 
1521026543L, 245418472L, -696252018L, -573136059L, 1961058584L, 
703067153L, 1571803555L, 84716289L, 2049867950L, -1003094520L, 
-745761290L, -533831159L, -367952345L, -1599104396L, -311799309L, 
-1649698309L, 720319753L, 1188966742L, 978671677L, -1895718540L, 
-1960418130L, 2010567269L, -280555908L, 371941156L, -1436353435L, 
504892395L, -489948349L, 1126301838L, 832810841L, 1776215400L, 
1360407735L, -1177340986L, -567088649L, -530778291L, -800180704L, 
-1190288750L, -356611872L, 68755963L, -945263513L, -827196917L, 
1304904572L, -1372563877L, -175967782L, -266183585L, 1015013277L, 
2096895564L, 1007950254L, 1243790366L, 737127523L, 255658475L, 
-1274348713L, 1072931486L, -2014991669L, -50327697L, -1394705708L, 
20461445L, -559768200L, 1067843579L, 646716403L, 1719212233L, 
-1633139773L, 2007629590L, -328621997L, 523282517L, 1328683907L, 
-78455740L, 636010978L, 1378682143L, -2032811182L, 1104816096L, 
932609202L, 829047025L, 1320864453L, 1102632876L, -1752006465L, 
682199551L, 1804425602L, 971507707L, 1082512464L, -923474677L, 
-2019895183L, 177629010L, -522614568L, -1638374911L, -168032732L, 
584586385L, 91148441L, 194087918L, -897724451L, 1128829684L, 
507215430L, 1353543239L, -45976999L, -2059864324L, 248073533L, 
1959269657L, 1918431026L, -277579291L, -70463350L, 475321137L, 
491352970L, 1391113571L, -24591812L, -1137952724L, -287462565L, 
40058131L, -893994761L, 1546972850L, 846419818L, -1624998472L, 
-1937601408L, -1200582996L, -611194530L, -184247587L, -1954180122L, 
1089794286L, 969753812L, 2014981148L, -434563127L, -1908045665L, 
-1370844260L, -659589795L, -1171075963L, 1907681138L, 905856111L, 
-293070424L, 578451578L, -871085491L, 1527498268L, -754834076L, 
-150289536L, -262646743L, 914953804L, 677856674L, 1489025087L, 
-416903553L, -372514380L, -668503190L, 1543460349L, -381177331L, 
1967121661L, 1830632642L, -512773682L, -1109173031L, 1786504441L, 
1040672595L, -1161675223L, -450509179L, -1800753514L, -784474626L, 
1006948297L, -116904337L, -655632382L, 325644288L, -1412286267L, 
-87748200L, 80751669L, -2017910809L, 359472376L, -344452649L, 
2046134429L, 298430577L, -259603181L, 288750317L, 1708550214L, 
206347408L, 1844337492L, 363799294L, -1879817858L, -1222600673L, 
-1469376445L, -791256477L, -1344447388L, -1332112626L, 1245060848L, 
-1437669430L, -1402199175L, 765494777L, 1684382955L, -281050652L, 
-568217987L, 947522515L, -221887871L, -824068499L, -275107462L, 
1317644226L, -58803114L, 1177657821L, -1858603175L, -185805878L, 
-865133069L, -1162684947L, -657403049L, 2088534694L, 342698117L, 
923177306L, 154511812L, 1550103354L, -1375909359L, -1882955787L, 
-1120391050L, 1598920753L, 278316035L, 1648938614L, -1857958942L, 
-898907457L, -1375781377L, 1999156566L, 1177468540L, -159041985L, 
-122986463L, -148370302L, -91167552L, 1879523987L, 1949111869L, 
-253108594L, 571908940L, -246277449L, -246930255L, -1460246142L, 
109079794L, -1314416843L, 1453873985L, 2088459036L, -737378535L, 
-217682362L, 2036828033L, 2052311766L, -180753930L, -1398955076L, 
1749977801L, 766675222L, 1797854886L, -1448259550L, -634958570L, 
416607374L, -1805863149L, 826419095L, 403081325L, -899043621L, 
856970120L, -1452896300L, -1967208744L, -1539011432L, -1589566587L, 
1039830205L, -188185380L, 1836023571L, 1643490762L, -864447725L, 
1969921600L, 592428210L, -636544658L, -225196422L, 1774188342L, 
795673926L, 992632986L, 1072289292L, -450843668L, 33725921L, 
-1884203479L, 1954390405L, 931624499L, -816624270L, 85113417L, 
1040041072L, 374292518L, -1895804369L, 861731115L, -295961707L, 
-1461689404L, -953711020L, -2094367449L, -1922942434L, 154053677L
)

run_sparcc_original <- function(mat, threshold = .30, min_total = 0.00001) {
  mat <- as.data.frame(mat)
  mat <- mat[rowSums(mat) > min_total * sum(mat), , drop = FALSE]
  mat <- mat[rowSums(mat == 0) <= 0.70 * ncol(mat), , drop = FALSE]
  x <- t(mat)
  fit <- SpiecEasi::sparcc(x, iter = 20, inner_iter = 10, th = .1)
  cor_mat <- (fit$Cor + t(fit$Cor)) / 2
  rownames(cor_mat) <- colnames(x)
  colnames(cor_mat) <- colnames(x)
  cor_mat[!is.finite(cor_mat)] <- 0
  diag(cor_mat) <- 0
  cor_mat[abs(cor_mat) < threshold] <- 0
  g <- igraph::graph_from_adjacency_matrix(
    cor_mat, mode = "undirected", weighted = TRUE, diag = FALSE
  )
  isolated <- which(igraph::degree(g) == 0)
  if (length(isolated)) g <- igraph::delete_vertices(g, isolated)
  if (igraph::vcount(g) == 0) {
    stop("No nodes remained under the original SparCC filter (|r| >= 0.30).")
  }
  g
}

plot_network_original_style <- function(g, group_name, abundance_mat,
                                        node_max, edge_max,
                                        network_phylum_palette) {
    node_names <- igraph::V(g)$name
    node_abundance <- rowMeans(abundance_mat[node_names, , drop = FALSE])
    edge_weight <- igraph::edge_attr(g, "weight")
    g <- igraph::set_vertex_attr(
      g, "Abundance", value = unname(node_abundance[node_names])
    )
    g <- igraph::set_edge_attr(
      g, "Sign", value = ifelse(edge_weight > 0, "Positive", "Negative")
    )
    g <- igraph::set_edge_attr(g, "Strength", value = abs(edge_weight))

    g <- igraph::set_edge_attr(g, "weight", value = abs(edge_weight))

    node_tax <- tibble(name = node_names) %>%
      left_join(sparcc_phylum_taxonomy %>% distinct(Genus, .keep_all = TRUE),
                by = c("name" = "Genus"))
    g <- igraph::set_vertex_attr(
      g, "NodeColour",
      value = unname(network_phylum_palette[replace_na(node_tax$Phylum, "Unknown")])
    )

    layout_state <- if (identical(group_name, "Control")) layout_rng_control else layout_rng_poi
    network_layout <- with_rng_state(layout_state, ggraph::create_layout(g, layout = "fr"))
    ggraph(network_layout) +
      geom_edge_link(aes(width = Strength, colour = Sign), alpha = .55,
                     show.legend = TRUE) +
      geom_node_point(aes(size = Abundance, colour = NodeColour), alpha = .92) +
      geom_node_text(aes(label = name), repel = TRUE, seed = CONFIG$seed, size = 2.5,
                     colour = "#34383E", family = "sans") +
      scale_edge_colour_manual(
        values = c(Positive = "#D7786C", Negative = "#78A6CE"),
        name = "Correlation"
      ) +
      scale_colour_identity() +
      scale_edge_width(
        range = c(.25, 1.4),
        limits = c(.30, edge_max),
        breaks = scales::breaks_pretty(n = 3),
        labels = scales::label_number(accuracy = .01),
        name = "|SparCC r|"
      ) +
      scale_size_continuous(
        range = c(3.0, 9.0),
        limits = c(0, node_max),
        breaks = scales::breaks_pretty(n = 3),
        labels = scales::label_scientific(digits = 2),
        name = "Mean abundance"
      ) +
      guides(
        size = guide_legend(
          order = 1,
          override.aes = list(colour = "#6F7882", alpha = 1)
        ),
        edge_width = guide_legend(
          order = 2,
          override.aes = list(colour = "#6F7882", alpha = 1)
        ),
        edge_colour = guide_legend(
          order = 3,
          override.aes = list(width = 1.1, alpha = 1)
        )
      ) +
      labs(title = group_name, subtitle = "|SparCC r| ≥ 0.30") +
      theme_void(base_family = "sans") +
      theme(plot.title = element_text(hjust = .5, face = "bold"),
            plot.subtitle = element_text(hjust = .5, size = 8, colour = "#59606A"),
            legend.position = "right",
            legend.title = element_text(face = "bold", size = 8.5),
            legend.text = element_text(size = 7.5),
            legend.key.width = grid::unit(1.15, "lines"),
            legend.spacing.y = grid::unit(.15, "lines"))
}

if (isTRUE(CONFIG$run_sparcc)) {

  g_control <- with_rng_state(sparcc_rng_control, run_sparcc_original(
    sparcc_genus_mat[, control_columns, drop = FALSE]
  ))
  g_poi <- with_rng_state(sparcc_rng_poi, run_sparcc_original(
    sparcc_genus_mat[, poi_columns, drop = FALSE]
  ))

  network_phyla <- sort(unique(c(sparcc_phylum_taxonomy$Phylum, "Unknown")))
  fixed_network_cols <- c(
    Bacteroidota = "#D98F85", Bacillota = "#E5B36A",
    Pseudomonadota = "#8AAFC8", Actinomycetota = "#AA93B8",
    Fusobacteriota = "#86A98F", Unknown = "#B7BDC4"
  )
  missing_network_phyla <- setdiff(network_phyla, names(fixed_network_cols))
  network_phylum_palette <- c(
    fixed_network_cols,
    setNames(hue_pal(l = 70, c = 40)(length(missing_network_phyla)),
             missing_network_phyla)
  )

  control_node_abundance <- rowMeans(
    sparcc_genus_mat[igraph::V(g_control)$name, control_columns, drop = FALSE]
  )
  poi_node_abundance <- rowMeans(
    sparcc_genus_mat[igraph::V(g_poi)$name, poi_columns, drop = FALSE]
  )
  node_max <- max(c(control_node_abundance, poi_node_abundance), na.rm = TRUE)
  edge_max <- max(c(abs(igraph::edge_attr(g_control, "weight")),
                    abs(igraph::edge_attr(g_poi, "weight"))), na.rm = TRUE)
  node_max <- max(node_max, .Machine$double.eps)
  edge_max <- max(edge_max, .301)

  fig1C_control <- plot_network_original_style(
    g_control, "Control", sparcc_genus_mat[, control_columns, drop = FALSE],
    node_max, edge_max, network_phylum_palette
  )
  fig1C_POI <- plot_network_original_style(
    g_poi, "POI", sparcc_genus_mat[, poi_columns, drop = FALSE],
    node_max, edge_max, network_phylum_palette
  )
} else {
  fig1C_control <- ggplot() + annotate("text", x = 0, y = 0,
                                      label = "SparCC disabled in CONFIG") + theme_void()
  fig1C_POI <- fig1C_control
}

network_assessment_height <- 6
if (isTRUE(CONFIG$run_sparcc)) {
  assessment_metrics <- c("Degree", "Strength", "Betweenness",
                          "Eigenvector", "Closeness")
  calculate_network_scores <- function(g, group_name) {
    n_nodes <- igraph::vcount(g)
    w <- abs(igraph::E(g)$weight)
    distance_weights <- 1 / (w + 1e-6)
    distance_matrix <- igraph::distances(g, mode = "all", weights = distance_weights)
    closeness_wf <- apply(distance_matrix, 1, function(d) {
      reachable <- is.finite(d) & d > 0
      n_reachable <- sum(reachable)
      if (n_nodes <= 1 || n_reachable == 0) return(0)
      (n_reachable / (n_nodes - 1)) * n_reachable / sum(d[reachable])
    })
    tibble(
      Genus = igraph::V(g)$name,
      Group = group_name,
      Degree = igraph::degree(g),
      Strength = igraph::strength(g, weights = w),
      Betweenness = igraph::betweenness(
        g, directed = FALSE, weights = distance_weights, normalized = TRUE
      ),
      Eigenvector = igraph::eigen_centrality(
        g, directed = FALSE, weights = w
      )$vector,
      Closeness = unname(closeness_wf)
    )
  }
  sparcc_centrality <- bind_rows(
    calculate_network_scores(g_control, "Control"),
    calculate_network_scores(g_poi, "POI")
  )
  if (any(!is.finite(as.matrix(sparcc_centrality[, assessment_metrics])))) {
    stop("Non-finite network metric values were found. Inspect the networks before plotting.")
  }

  shared_network_genera <- sort(intersect(igraph::V(g_control)$name,
                                         igraph::V(g_poi)$name))
  if (!length(shared_network_genera)) stop("No genera are shared by both networks.")
  shared_centrality <- sparcc_centrality %>%
    filter(Genus %in% shared_network_genera)

  assessment_scaling <- shared_centrality %>%
    pivot_longer(cols = all_of(assessment_metrics),
                 names_to = "Metric", values_to = "Value") %>%
    group_by(Metric) %>%
    summarise(N_observed = n(), Column_mean = mean(Value),
              Column_sd = sd(Value), .groups = "drop")

  if (any(assessment_scaling$Column_sd == 0)) {
    warning("A constant metric column was assigned Z-score 0; see scaling parameters.")
  }
  all_network_genera <- shared_network_genera
  assessment_long <- shared_centrality %>%
    pivot_longer(cols = all_of(assessment_metrics),
                 names_to = "Metric", values_to = "Value") %>%
    left_join(assessment_scaling, by = "Metric") %>%
    mutate(Zscore = if_else(is.finite(Column_sd) & Column_sd > 0,
                            (Value - Column_mean) / Column_sd, 0))
  centrality_plot_df <- tidyr::expand_grid(
    Genus = all_network_genera,
    Group = c("Control", "POI"),
    Metric = assessment_metrics
  ) %>%
    left_join(assessment_long, by = c("Genus", "Group", "Metric")) %>%
    mutate(
      Present_in_network = !is.na(Value),
      Group = factor(Group, levels = c("Control", "POI")),
      Genus = factor(Genus, levels = rev(all_network_genera)),
      Metric = factor(Metric, levels = assessment_metrics),
      Cell_value = if (CONFIG$centrality_cell_labels == "raw") Value else Zscore,
      Cell_label = if_else(is.na(Cell_value), "NA",
                           sprintf("%.2f", if_else(abs(Cell_value) < .005, 0, Cell_value)))
    )

  stopifnot(!anyNA(centrality_plot_df$Value), !anyNA(centrality_plot_df$Zscore))
  z_limit <- max(abs(centrality_plot_df$Zscore), na.rm = TRUE)
  if (!is.finite(z_limit) || z_limit == 0) z_limit <- 1
  centrality_plot_df <- centrality_plot_df %>%
    mutate(Text_colour = if_else(!is.na(Zscore) & abs(Zscore) > .65 * z_limit,
                                 "white", "#222222"))
  figS1D <- ggplot(centrality_plot_df,
                            aes(x = Metric, y = Genus, fill = Zscore)) +
    geom_tile(colour = "white", linewidth = .35) +
    geom_text(aes(label = Cell_label, colour = Text_colour),
              size = 2.7, family = "sans") +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#78A6CE", mid = "white", high = "#D7786C",
                         midpoint = 0, limits = c(-z_limit, z_limit),
                         na.value = "#E5E5E5", name = "Column\nZ-score") +
    scale_x_discrete(labels = c(Degree = "Degree", Strength = "Strength", Betweenness = "Betweenness",
                               Eigenvector = "Eigenvector", Closeness = "Closeness"), drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    facet_wrap(~Group, nrow = 1, drop = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_cell(9) +
    theme(axis.text.y = element_text(face = "italic"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.ticks = element_blank(), axis.line = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          panel.spacing.x = grid::unit(.8, "lines"),
          legend.position = "right")
  network_assessment_height <- max(5, 1.8 + .25 * length(all_network_genera))

} else {
  figS1D <- ggplot() +
    annotate("text", x = 0, y = 0, label = "SparCC disabled") + theme_void()
}

validation_na_wide <- sd_block("Figure1_4388") %>%
  transmute(Group, Value = .data[["Serum NA (μg/L)"]]) %>%
  group_by(Group) %>% mutate(Replicate = row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Group, values_from = Value) %>% select(Control, POI)
validation_na <- validation_na_wide %>%
  dplyr::select(Control, POI) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Group",
    values_to = "NA_value"
  ) %>%
  mutate(NA_value = suppressWarnings(as.numeric(NA_value))) %>%
  filter(is.finite(NA_value), NA_value > 0) %>%
  mutate(Group = factor(Group, levels = c("Control", "POI")))

validation_na_n <- validation_na %>%
  count(Group, name = "n")

validation_na_summary <- validation_na %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    mean = mean(NA_value),
    SD = sd(NA_value),
    median = median(NA_value),
    Q1 = quantile(NA_value, .25),
    Q3 = quantile(NA_value, .75),
    .groups = "drop"
  )

validation_na_test <- wilcox.test(
  NA_value ~ Group,
  data = validation_na,
  alternative = "two.sided",
  exact = FALSE
)

validation_na_p <- validation_na_test$p.value
validation_na_max <- max(validation_na$NA_value, na.rm = TRUE)
bracket_y <- validation_na_max * 1.16
label_y <- validation_na_max * 1.34

validation_x_labels <- validation_na_n %>%
  transmute(Group, label = paste0(Group, "\n(n=", n, ")")) %>%
  deframe()

fig1G <- ggplot(validation_na, aes(Group, NA_value, fill = Group, colour = Group)) +
  gghalves::geom_half_violin(
    side = "r", trim = TRUE, alpha = .18, colour = NA, width = .72
  ) +
  geom_boxplot(
    width = .28, outlier.shape = NA, alpha = .16, linewidth = .55
  ) +
  geom_point(
    position = position_jitter(width = .075, seed = CONFIG$seed),
    size = 1.65, alpha = .78
  ) +
  annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y,
           linewidth = .45, colour = COL$text) +
  annotate("segment", x = 1, xend = 1, y = bracket_y / 1.08, yend = bracket_y,
           linewidth = .45, colour = COL$text) +
  annotate("segment", x = 2, xend = 2, y = bracket_y / 1.08, yend = bracket_y,
           linewidth = .45, colour = COL$text) +
  annotate("text", x = 1.5, y = label_y,
           label = fmt_p(validation_na_p), size = 3.1, colour = COL$text) +
  scale_fill_manual(values = group_cols) +
  scale_colour_manual(values = group_cols) +
  scale_x_discrete(labels = validation_x_labels) +
  scale_y_log10(
    breaks = c(4, 5, 10, 20, 40, 80),
    labels = label_number(accuracy = 1),
    expand = expansion(mult = c(.04, .15))
  ) +
  labs(x = NULL, y = expression(paste("Circulating NA (", mu, "g/L)"))) +
  theme_cell(10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 9),
    plot.margin = margin(8, 12, 8, 8)
  ) +
  coord_cartesian(clip = "off")

panel_exports <- tribble(
  ~plot_name, ~stem,                                      ~width, ~height,
  "fig1B", "Figure1B_taxonomy_circle_area",             12.4,    10.2,
  "fig1D",       "Figure1D_StrainGE_top10_species_rapct_rawP",          10.2, max(7.0, 2.8 + 0.30 * nrow(strain_plot_data)),
  "fig1C_control", "Figure1C1_SparCC_Control",              5.2,    5.0,
  "fig1C_POI",     "Figure1C2_SparCC_POI",                  5.2,    5.0,
  "figS1D", "FigureS1D_SparCC_shared_genera_five_metrics_Zscore", 10.0, network_assessment_height,
  "figS1E",    "FigureS1E_KO_abundance",                   6.6,    6.8,
  "fig1E",       "Figure1E_NA_pathway_scores",                       7.0,    4.2,
  "fig1F",       "Figure1F_taxonomic_contributors",          7.2,    4.8,
  "fig1G",       "Figure1G_validation_cohort_circulating_NA", 4.4,   4.4,
  "figS1C",     "FigureS1C_individual_phylum_composition",  11.5,   4.2,
  "figS1A",     "FigureS1A_Shannon_diversity",              4.2,    4.2,
  "figS1B",     "FigureS1B_beta_diversity",                 5.4,    4.4
)

pwalk(panel_exports, function(plot_name, stem, width, height) {
  panel_plot <- get(plot_name, envir = environment(), inherits = TRUE)
  save_plot_set(panel_plot, stem, width = width, height = height)
})

})
# Figure 1H–I; Figure S2
local({
source("Source_data_reader.R", local = TRUE)
input_file <- prepare_culture()
output_dir <- output_folder("Figure1_S1_S2")
OUT <- function(filename) file.path(output_dir,filename)
CONFIG <- list(n_replicates_per_condition=6,
  growth_condition_labels=c("With NA"="+NA","Without NA"="Control"),
  alias_NA=c(BT="BT",FP="FP",RG="RG",PD="PD",BL="BL",PI="PI",EF="EF",EC="EC",PM="PM",PV="PV"),
  alias_NAPRT=c(BT="BT",FP="FP",RG="RG",PD="PD",BL="BL",PI="PI",EF="EF",EC="EC",PM="PM",PV="PV"),
  alias_NAD=c(BT="BT",FP="FP",RG="RG",PD="PD",BL="BL",PI="PI",EF="EF",EC="EC",PM="PM",PV="PV"))
suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(pracma)
  library(scales)
  library(pheatmap)
  library(multcompView)
  library(ggrepel)
  library(grid)
})
COL <- list(
  Control = "#527EAE",
  WithNA = "#C9675A",
  NAM = "#7C9B75",
  Bt = "#A43E48",
  Other = "#8D969F",
  LightControl = "#DCE5EF",
  LightNA = "#F1D9D5",
  LightNAM = "#DEE8DC",
  Grid = "#E4E7EA",
  Text = "#222222"
)

theme_cm <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.45, colour = COL$Text),
      axis.ticks = element_line(linewidth = 0.4, colour = COL$Text),
      axis.text = element_text(colour = COL$Text),
      axis.title = element_text(colour = COL$Text),
      strip.background = element_blank(),
      strip.text = element_text(face = "italic", colour = COL$Text),
      legend.key = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0, colour = COL$Text),
      plot.margin = margin(5, 7, 5, 5)
    )
}

save_pdf <- function(plot, filename, width, height) {
  grDevices::cairo_pdf(
    filename = OUT(filename), width = width, height = height,
    family = "sans", onefile = TRUE
  )
  print(plot)
  invisible(dev.off())
}

sem <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  sd(x) / sqrt(length(x))
}

mean_ci <- function(x, conf = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2) return(c(mean = mean(x), low = NA_real_, high = NA_real_))
  m <- mean(x)
  half <- qt((1 + conf) / 2, df = n - 1) * sd(x) / sqrt(n)
  c(mean = m, low = m - half, high = m + half)
}

clean_code <- function(x) toupper(str_trim(as.character(x)))

apply_alias <- function(x, alias, source_name) {
  raw <- clean_code(x)
  out <- unname(alias[raw])
  missing <- sort(unique(raw[is.na(out)]))
  if (length(missing) > 0) {
    stop(
      source_name, " contains unmapped strain code(s): ",
      paste(missing, collapse = ", "),
      ". Add them to the corresponding CONFIG alias vector."
    )
  }
  out
}

strain_meta <- tibble::tribble(
  ~Code, ~Label, ~Species_pattern,
  "BT", "B. thetaiotaomicron", "Bacteroides[ _]thetaiotaomicron",
  "FP", "F. prausnitzii", "Faecalibacterium[ _]prausnitzii",
  "RG", "M. gnavus", "(Mediterraneibacter|Ruminococcus)[ _]gnavus",
  "PD", "P. dorei", "(Phocaeicola|Bacteroides)[ _]dorei",
  "BL", "B. animalis subsp. lactis B420", "Bifidobacterium[ _]animalis|Bifidobacterium[ _]lactis",
  "PI", "P. intermedia", "Prevotella[ _]intermedia",
  "EF", "E. faecalis", "Enterococcus[ _]faecalis",
  "EC", "E. coli", "Escherichia[ _]coli",
  "PM", "P. merdae", "Parabacteroides[ _]merdae",
  "PV", "P. vulgatus", "(Phocaeicola|Bacteroides)[ _]vulgatus"
)

STRAIN_ORDER <- strain_meta$Code
STRAIN_LABELS <- setNames(strain_meta$Label, strain_meta$Code)

growth_raw <- read_excel(input_file, sheet = 1) %>%
  mutate(
    Bacteria_raw = substr(Group, 1, 2),
    Bacteria = apply_alias(Bacteria_raw, CONFIG$alias_NA, "Growth sheet"),
    Replicate_raw = as.numeric(str_extract(Group, "\\d+$")),
    Condition = if_else(
      Replicate_raw <= CONFIG$n_replicates_per_condition,
      "With NA", "Without NA"
    ),
    ReplicateIndex = if_else(
      Condition == "With NA",
      Replicate_raw,
      Replicate_raw - CONFIG$n_replicates_per_condition
    )
  ) %>%
  group_by(Group) %>%
  arrange(Time, .by_group = TRUE) %>%
  mutate(
    Baseline = OD600[which.min(abs(Time - 0))][1],
    Adjusted_OD600 = OD600 - Baseline
  ) %>%
  ungroup() %>%
  mutate(
    Bacteria = factor(Bacteria, levels = STRAIN_ORDER),
    Condition = factor(Condition, levels = c("Without NA", "With NA"))
  )

growth_summary <- growth_raw %>%
  group_by(Bacteria, Condition, Time) %>%
  summarise(
    Mean = mean(Adjusted_OD600, na.rm = TRUE),
    SEM = sem(Adjusted_OD600),
    .groups = "drop"
  )

calculate_auc <- function(time, response) {
  ok <- is.finite(time) & is.finite(response)
  time <- time[ok]
  response <- response[ok]
  ord <- order(time)
  pracma::trapz(time[ord], response[ord])
}

auc_replicate <- growth_raw %>%
  group_by(Bacteria, Condition, ReplicateIndex, Group) %>%
  summarise(AUC = calculate_auc(Time, Adjusted_OD600), .groups = "drop")

auc_stats <- auc_replicate %>%
  group_by(Bacteria) %>%
  group_modify(~{
    x <- .x$AUC[.x$Condition == "With NA"]
    y <- .x$AUC[.x$Condition == "Without NA"]
    stopifnot(length(x) == 6L, length(y) == 6L)
    tt <- t.test(x, y, paired = FALSE, var.equal = FALSE, alternative = "two.sided")
    tibble(n_NA = length(x), n_Control = length(y),
           Mean_AUC_NA = mean(x), Mean_AUC_Control = mean(y),
           MeanDifference = mean(x) - mean(y),
           SE_difference = sqrt(var(x)/length(x) + var(y)/length(y)),
           CI_low = unname(tt$conf.int[1]), CI_high = unname(tt$conf.int[2]),
           Welch_df = unname(tt$parameter), P = tt$p.value)
  }) %>% ungroup() %>%
  mutate(
    P_label = if_else(P < 0.0001, "P < 0.0001", sprintf("P = %.4f", P)),
    Highlight = if_else(as.character(Bacteria) == "BT", "Bt", "Other")
  )

facet_labs <- function(x) unname(STRAIN_LABELS[as.character(x)])

p2B_growth <- ggplot(
  growth_summary,
  aes(Time, Mean, colour = Condition, fill = Condition)
) +
  geom_ribbon(aes(ymin = Mean - SEM, ymax = Mean + SEM),
              alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.05) +
  facet_wrap(~Bacteria, nrow = 2, scales = "free_y",
             labeller = labeller(Bacteria = facet_labs)) +
  scale_colour_manual(
    values = c("Without NA" = COL$Control, "With NA" = COL$WithNA),
    labels = CONFIG$growth_condition_labels
  ) +
  scale_fill_manual(
    values = c("Without NA" = COL$Control, "With NA" = COL$WithNA),
    labels = CONFIG$growth_condition_labels
  ) +
  scale_x_continuous(breaks = c(0, 8, 16, 24), limits = c(0, 24),
                     expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Time (h)", y = "Adjusted OD600", colour = NULL, fill = NULL) +
  theme_cm(8.5) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    panel.spacing = unit(0.8, "lines"),
    strip.text = element_text(size = 8.3),
    axis.text = element_text(size = 7.3)
  )

save_pdf(p2B_growth, "FigureS2A_growth_curves.pdf", width = 12.2, height = 5.1)
auc_stats <- auc_stats %>%
  mutate(Bacteria_plot = factor(Bacteria, levels = rev(STRAIN_ORDER)))

p2B_auc <- ggplot(
  auc_stats,
  aes(MeanDifference, Bacteria_plot, colour = Highlight)
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5,
             colour = "#9AA1A8") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), orientation = "y",
                width = 0, linewidth = 0.8) +
  geom_point(size = 3.2) +
  geom_text(aes(x = pmax(CI_high, MeanDifference) +
                  0.06 * diff(range(c(CI_low, CI_high), na.rm = TRUE)),
                label = P_label),
            hjust = 0, size = 2.7, colour = COL$Text, family = "sans") +
  scale_colour_manual(values = c(Bt = COL$Bt, Other = COL$Other), guide = "none") +
  scale_y_discrete(labels = function(x) STRAIN_LABELS[as.character(x)]) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.40))) +
  labs(
    x = expression(Delta*"AUC (+NA - Control), mean difference (95% CI)"),
    y = NULL,
    subtitle = "Within-strain +NA versus Control, unadjusted Welch P"
  ) +
  theme_cm(9.2) +
  theme(axis.text.y = element_text(face = "italic"))

na_raw_all <- read_excel(input_file, sheet = 2) %>%
  mutate(
    Bacteria_raw = substr(Sample, 1, 2),
    Bacteria = apply_alias(Bacteria_raw, CONFIG$alias_NA, "NA consumption sheet")
  )

na_value_col <- "烟酸消耗0h-24h"
if (!na_value_col %in% names(na_raw_all)) {
  stop("NA consumption column '", na_value_col, "' was not found in sheet 2.")
}

na_raw <- na_raw_all %>%
  filter(Group == "AddNA") %>%
  transmute(Bacteria, Value = as.numeric(.data[[na_value_col]])) %>%
  filter(is.finite(Value))

naprt_all <- read_excel(input_file, sheet = 3) %>%
  pivot_longer(cols = -Group, names_to = "Bacteria_raw", values_to = "Value") %>%
  mutate(Bacteria = apply_alias(Bacteria_raw, CONFIG$alias_NAPRT, "NAPRT activity sheet"),
         Value = as.numeric(Value)) %>%
  filter(is.finite(Value))

naprt_raw <- naprt_all %>% filter(Group == "NA") %>% select(Bacteria, Value)

nad_all <- read_excel(input_file, sheet = 4) %>%
  mutate(
    Bacteria_raw = str_remove(Group, "\\d+$"),
    Bacteria = apply_alias(Bacteria_raw, CONFIG$alias_NAD, "24-h NAD content sheet"),
    Replicate_raw = as.numeric(str_extract(Group, "\\d+$")),
    Condition = if_else(
      Replicate_raw <= CONFIG$n_replicates_per_condition,
      "With NA", "Without NA"
    ),
    ReplicateIndex = if_else(
      Condition == "With NA",
      Replicate_raw,
      Replicate_raw - CONFIG$n_replicates_per_condition
    )
  )

nad_raw <- nad_all %>%
  filter(Condition == "With NA") %>%
  transmute(Bacteria, Value = as.numeric(`NAD+`)) %>%
  filter(is.finite(Value))

expected_codes <- sort(STRAIN_ORDER)
observed_codes <- list(
  NA_consumption = sort(unique(na_raw$Bacteria)),
  NAPRT = sort(unique(naprt_raw$Bacteria)),
  NAD = sort(unique(nad_raw$Bacteria))
)

if (!all(vapply(observed_codes, identical, logical(1), expected_codes))) {
  message("Expected canonical codes: ", paste(expected_codes, collapse = ", "))
  for (nm in names(observed_codes)) {
    message(nm, " codes: ", paste(observed_codes[[nm]], collapse = ", "))
  }
  stop("The three phenotype sheets do not resolve to the same ten strains. Check CONFIG aliases.")
}

summarise_metric <- function(df, prefix) {
  z <- df %>%
    group_by(Bacteria) %>%
    summarise(
      Mean = mean(Value, na.rm = TRUE),
      SEM = sem(Value),
      n = sum(is.finite(Value)),
      .groups = "drop"
    )
  names(z)[-1] <- paste0(prefix, c("_mean", "_sem", "_n"))
  z
}

phenotype_summary <- summarise_metric(na_raw, "NA") %>%
  inner_join(summarise_metric(naprt_raw, "NAPRT"), by = "Bacteria") %>%
  inner_join(summarise_metric(nad_raw, "NAD"), by = "Bacteria") %>%
  mutate(
    Highlight = if_else(Bacteria == "BT", "Bt", "Other"),
    Label = STRAIN_LABELS[Bacteria]
  )

tukey_letters <- function(df) {
  df <- df %>% filter(is.finite(Value), !is.na(Bacteria))
  fit <- aov(Value ~ Bacteria, data = df)
  tuk <- TukeyHSD(fit)$Bacteria[, "p adj"]
  letters <- multcompView::multcompLetters(tuk)$Letters
  tibble(Bacteria = names(letters), Letters = unname(letters))
}

ko_df <- read_excel(input_file, sheet = 5)
if (!"Genome" %in% names(ko_df)) stop("Sheet 5 must contain a 'Genome' column.")

ko_cols <- setdiff(names(ko_df), "Genome")
ko_df <- ko_df %>% mutate(across(all_of(ko_cols), ~as.numeric(.x)))

ko_mat <- ko_df %>%
  tibble::column_to_rownames("Genome") %>%
  as.matrix()
storage.mode(ko_mat) <- "numeric"
ko_mat <- t(ko_mat)

ko_long <- as.data.frame(ko_mat) %>%
  tibble::rownames_to_column("KO") %>%
  pivot_longer(cols = -KO, names_to = "Genome", values_to = "CopyNumber") %>%
  mutate(
    KO = factor(KO, levels = rev(rownames(ko_mat))),
    Genome = factor(Genome, levels = colnames(ko_mat))
  )

pS2B_KO <- ggplot(ko_long, aes(Genome, KO, fill = CopyNumber)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradientn(

    colours = c("#ECEAE6", "#F2DDD5", "#D98B73", "#A8443F"),
    values = rescale(c(0, 0.5, 1, max(ko_long$CopyNumber, na.rm = TRUE))),
    name = "KO copy\nnumber"
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1,
                               size = 5.5, colour = COL$Text),
    axis.text.y = element_text(size = 8.5, colour = COL$Text),
    legend.position = "right",
    plot.margin = margin(5, 10, 62, 5)
  )

ko_width <- max(14, 0.30 * ncol(ko_mat))
save_pdf(pS2B_KO, "FigureS2B_KO_copy_number.pdf",
         width = ko_width, height = 7.2)

strain_axis_df <- tibble(
  Bacteria = STRAIN_ORDER,
  y = rev(seq_along(STRAIN_ORDER)),
  Label = unname(STRAIN_LABELS[STRAIN_ORDER])
)

metric_layout <- tibble::tribble(
  ~Metric,  ~Title,               ~UnitLabel,                         ~x_left, ~x_right, ~axis_min, ~axis_max,
  "NA",     "NA consumption",     "ng/10^8 CFU",                      0.7,     1.9,      500,       3800,
  "NAPRT",  "NAPRT activity",     "IU/10^8 CFU",                      2.3,     3.5,      0.04,      0.30,
  "NAD",    "NAD+ content",    "pmol/10^4 CFU",                    3.9,     5.1,      0.08,      0.30
)

axis_ticks_df <- bind_rows(
  tibble(Metric = "NA", Tick = c(1000, 2000, 3000), TickLabel = c("1000", "2000", "3000")),
  tibble(Metric = "NAPRT", Tick = c(0.1, 0.2, 0.3), TickLabel = c("0.1", "0.2", "0.3")),
  tibble(Metric = "NAD", Tick = c(0.10, 0.20, 0.30), TickLabel = c("0.10", "0.20", "0.30"))
) %>%
  left_join(metric_layout, by = "Metric") %>%
  mutate(
    x_tick = x_left + (Tick - axis_min) / (axis_max - axis_min) * (x_right - x_left)
  )
title_df <- metric_layout %>%
  mutate(
    x_mid = (x_left + x_right) / 2,
    y_title = max(strain_axis_df$y) + 1.05,
    y_unit = min(strain_axis_df$y) - 1.35,
    y_axis = min(strain_axis_df$y) - 0.60
  )

separator_df <- metric_layout %>%
  mutate(x_sep = x_right + 0.20)

separator_df <- separator_df[seq_len(nrow(separator_df)-1), ]

row_band_df <- strain_axis_df %>%
  mutate(
    ymin = y - 0.45,
    ymax = y + 0.45,
    fill_id = seq_len(n())
  )

tukey_letters_group <- function(df, group_var){

  df <- df %>%
    filter(is.finite(Value), !is.na(.data[[group_var]]))

  if(length(unique(df[[group_var]])) < 2){
    return(tibble(
      !!group_var := unique(df[[group_var]]),
      Letters = "a"
    ))
  }

  fit <- aov(
    as.formula(paste("Value ~", group_var)),
    data = df
  )

  tuk <- TukeyHSD(fit)[[group_var]][,"p adj"]

  letters <- multcompView::multcompLetters(tuk)$Letters

  tibble(
    !!group_var := names(letters),
    Letters = unname(letters)
  )
}

make_metric_sig <- function(df){

  tmp <- df %>%
    select(Bacteria, Value)

  sig <- tukey_letters_group(
    tmp %>% mutate(Group=Bacteria),
    "Group"
  )

  sig %>%
    rename(Bacteria=Group)
}

na_sig <- make_metric_sig(
  na_raw
)

naprt_sig <- make_metric_sig(
  naprt_raw
)

nad_sig <- make_metric_sig(
  nad_raw
)

integrated_continuous_sig <- bind_rows(
  phenotype_summary %>%
    transmute(Bacteria,
              Metric="NA",
              Value=NA_mean,
              SEM=NA_sem,
              Highlight,
              Sig=na_sig$Letters[match(Bacteria,na_sig$Bacteria)]),

  phenotype_summary %>%
    transmute(Bacteria,
              Metric="NAPRT",
              Value=NAPRT_mean,
              SEM=NAPRT_sem,
              Highlight,
              Sig=naprt_sig$Letters[match(Bacteria,naprt_sig$Bacteria)]),

  phenotype_summary %>%
    transmute(Bacteria,
              Metric="NAD",
              Value=NAD_mean,
              SEM=NAD_sem,
              Highlight,
              Sig=nad_sig$Letters[match(Bacteria,nad_sig$Bacteria)])
)

integrated_continuous_sig <- integrated_continuous_sig %>%
  left_join(strain_axis_df,by="Bacteria") %>%
  left_join(metric_layout,by="Metric") %>%
  mutate(
    x=x_left+(Value-axis_min)/(axis_max-axis_min)*(x_right-x_left),
    x_min=x_left+(pmax(Value-SEM,axis_min)-axis_min)/(axis_max-axis_min)*(x_right-x_left),
    x_max=x_left+(pmin(Value+SEM,axis_max)-axis_min)/(axis_max-axis_min)*(x_right-x_left),
    x_sig=x+0.12
  )
p_integrated_final <- ggplot() +

  geom_rect(
    data=row_band_df %>% filter(fill_id %% 2 == 0),
    aes(xmin=0.55,xmax=5.35,ymin=ymin,ymax=ymax),
    fill="#FAFBFC",
    colour=NA
  ) +

  geom_segment(
    data=separator_df,
    aes(x=x_sep,xend=x_sep,
        y=min(strain_axis_df$y)-0.35,
        yend=max(strain_axis_df$y)+0.55),
    linewidth=0.35,
    colour="#D8DDE3"
  ) +

  geom_segment(
    data=integrated_continuous_sig,
    aes(x=x_min,xend=x_max,y=y,yend=y),
    linewidth=0.6, colour="#B8C0C7"
  ) +

  geom_point(
    data=integrated_continuous_sig,
    aes(x=x,y=y,colour=Highlight),
    size=2.8
  ) +

  geom_text(
    data=integrated_continuous_sig,
    aes(x=x_sig,y=y,label=Sig),
    size=2.8,
    colour=COL$Text,
    family="sans"
  ) +

  scale_colour_manual(
    values=c(Bt=COL$Bt,Other=COL$Other),
    guide="none"
  ) +

  scale_y_continuous(
    breaks=strain_axis_df$y,
    labels=strain_axis_df$Label
  ) +

  coord_cartesian(
    xlim=c(0.52,5.35),
    ylim=c(min(strain_axis_df$y)-1,max(strain_axis_df$y)+1),
    clip="off"
  ) +

  labs(x=NULL,y=NULL) +

  theme_cm(8.7)+
  theme(
    axis.line=element_blank(),
    axis.text.x=element_blank(),
    axis.ticks=element_blank(),
    axis.text.y=element_text(face="italic"),
    panel.grid=element_blank()
  )

save_pdf(
  p_integrated_final,
  "Figure1H_NA_NAPRT_NAD.pdf",
  width=12,
  height=4.8
)

save_pdf(p2B_auc, "Figure1H_AUC.pdf", width = 7, height = 3.7)
pncB_sheets <- c(
  Control = "Control",
  AddNA   = "AddNA",
  AddNAM  = "AddNAM"
)

pncB_raw <- bind_rows(

  lapply(names(pncB_sheets), function(cond){

    df <- read.xlsx(
      input_file,
      sheet = pncB_sheets[[cond]],
      colNames = TRUE
    )

    expected <- c("BT", "RG", "FP", "BL")
    observed <- toupper(trimws(names(df)))
    if (anyDuplicated(observed) || !setequal(observed, expected)) {
      stop("Unexpected pncB columns in sheet ", pncB_sheets[[cond]],
           ": ", paste(names(df), collapse = ", "))
    }
    names(df) <- observed
    df <- df[, expected, drop = FALSE]

    df %>%
      pivot_longer(
        cols = everything(),
        names_to = "Bacteria",
        values_to = "Value"
      ) %>%
      mutate(
        Condition = cond,
        Value = as.numeric(Value)
      ) %>%
      filter(
        is.finite(Value)
      )

  })
)

pncB_raw <- pncB_raw %>%
  mutate(
    Bacteria = factor(
      Bacteria,
      levels = c(
        "BT",
        "RG",
        "FP",
        "BL"
      )
    )
  )

print(table(
  pncB_raw$Condition,
  pncB_raw$Bacteria
))

get_pncB_letters <- function(df){

  if(length(unique(df$Bacteria)) < 2){

    return(
      data.frame(
        Bacteria = unique(df$Bacteria),
        Letters = "a"
      )
    )
  }

  fit <- aov(
    Value ~ Bacteria,
    data = df
  )

  tuk <- TukeyHSD(
    fit
  )

  letters <- multcompView::multcompLetters4(
    fit,
    tuk
  )

  data.frame(
    Bacteria =
      names(letters$Bacteria$Letters),

    Letters =
      letters$Bacteria$Letters
  )

}

pncB_letters <- pncB_raw %>%
  group_by(Condition) %>%
  group_modify(~get_pncB_letters(.x)) %>%
  ungroup()

plot_pncB <- function(cond){
  dat <- pncB_raw %>%
    filter(Condition == cond) %>%
    mutate(Bacteria = factor(Bacteria, levels = rev(levels(pncB_raw$Bacteria))))

  bar_dat <- dat %>%
    group_by(Bacteria) %>%
    summarise(
      Mean = mean(Value),
      SEM = sem(Value),
      MaxValue = max(Value),
      .groups = "drop"
    ) %>%
    left_join(
      pncB_letters %>% filter(Condition == cond),
      by = "Bacteria"
    ) %>%
    mutate(
      SEM = coalesce(SEM, 0),
      Label_x = pmax(Mean + SEM, MaxValue) + 0.20
    )

  p <- ggplot(bar_dat, aes(x = Mean, y = Bacteria)) +
    geom_col(aes(fill = Bacteria == "BT"), width = 0.60) +
    geom_errorbarh(
      aes(xmin = Mean - SEM, xmax = Mean + SEM),
      height = 0.17, linewidth = 0.45, colour = COL$Text
    ) +
    geom_point(
      data = dat,
      aes(x = Value, y = Bacteria),
      inherit.aes = FALSE,
      position = position_jitter(width = 0, height = 0.08, seed = 20260929),
      size = 1.7, shape = 21, fill = "white", colour = COL$Text,
      stroke = 0.35, alpha = 0.85
    ) +
    geom_text(
      aes(x = Label_x, label = Letters),
      hjust = 0, size = 4, family = "sans"
    ) +
    scale_fill_manual(
      values = c("TRUE" = "#D98B8B", "FALSE" = "#B8BEC5"),
      guide = "none"
    ) +
    scale_y_discrete(
      labels = c(
        BT = expression(italic("B. thetaiotaomicron")),
        RG = expression(italic("M. gnavus")),
        FP = expression(italic("F. prausnitzii")),
        BL = expression(italic("B. animalis")~"subsp. lactis B420")
      )
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.17))) +
    labs(
      x = expression(log[10]*"("*italic(pncB)~"transcripts / CFU)" ),
      y = NULL,
      title = cond
    ) +
    theme_cm(10) +
    theme(
      axis.text.y = element_text(size = 9),
      plot.title = element_text(face = "bold", size = 11)
    )

  return(p)
}

for(cond in names(pncB_sheets)){

  p <- plot_pncB(cond)

  save_pdf(
    p,
    paste0(
      "Figure1I_pncB_",
      cond,
      "_horizontal_bar.pdf"
    ),
    width=6.5,
    height=3.5
  )

}

})
