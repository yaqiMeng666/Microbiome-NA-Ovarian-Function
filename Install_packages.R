packages <- c("tidyverse", "readxl", "openxlsx", "vegan", "ape", "scales", "igraph", "ggraph", "ggrepel", "pracma", "pheatmap", "multcompView", "ggpubr", "cowplot", "emmeans", "remotes")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
if (!requireNamespace("gghalves", quietly = TRUE)) {
 install.packages("https://cran.r-project.org/src/contrib/Archive/gghalves/gghalves_0.1.4.tar.gz", repos = NULL, type = "source")
}
if (!requireNamespace("SpiecEasi", quietly = TRUE)) {
 remotes::install_github("zdk123/SpiecEasi@v1.1.1", upgrade = "never", dependencies = NA)
}
