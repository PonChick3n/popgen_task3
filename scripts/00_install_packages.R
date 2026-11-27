# =============================================================================
# 00_install_packages.R — установка всех пакетов, нужных для анализа
# Запуск: Rscript scripts/00_install_packages.R
# =============================================================================
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8)

# Пакеты из CRAN
cran_pkgs <- c(
  "data.table",   # быстрые таблицы
  "readxl",       # чтение метаданных .xlsx
  "ggplot2",      # графики
  "patchwork",    # компоновка нескольких графиков
  "ggrepel",      # неперекрывающиеся подписи
  "igraph",       # граф сети родства
  "geosphere",    # географические расстояния (гаверсинус)
  "maps",         # контуры стран для карты
  "vegan",        # тест Мантеля
  "ape",          # филогенетика: расстояния, деревья
  "phangorn",     # дерево максимального правдоподобия (K80)
  "vcfR",         # чтение VCF (контроль качества)
  "BiocManager"   # установщик Bioconductor
)
new_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(new_cran)) install.packages(new_cran)

# Пакеты из Bioconductor
bioc_pkgs <- c(
  "gdsfmt",       # формат GDS
  "SNPRelate",    # PCA, родство, LD
  "LEA",          # sNMF — аналог ADMIXTURE
  "Biostrings"    # работа с последовательностями (кодоны для MK-теста)
)
new_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

# Итоговая проверка
all_pkgs <- c(cran_pkgs, bioc_pkgs)
ok <- vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)
print(data.frame(package = all_pkgs, installed = ok, row.names = NULL))
