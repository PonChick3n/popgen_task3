# 00_install_packages.R - установка всех пакетов, нужных для анализа
# Запуск: Rscript scripts/00_install_packages.R
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8)

cran_pkgs <- c(
  "data.table",
  "readxl",
  "ggplot2",
  "patchwork",
  "ggrepel",
  "igraph",
  "geosphere",
  "maps",
  "vegan",
  "ape",
  "phangorn",
  "vcfR",
  "BiocManager"
)
new_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(new_cran)) install.packages(new_cran)

bioc_pkgs <- c(
  "gdsfmt",
  "SNPRelate",
  "LEA",
  "Biostrings"
)
new_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

all_pkgs <- c(cran_pkgs, bioc_pkgs)
ok <- vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)
print(data.frame(package = all_pkgs, installed = ok, row.names = NULL))
