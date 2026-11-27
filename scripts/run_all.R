# =============================================================================
# run_all.R — запуск всего анализа от исходного VCF до таблиц и рисунков
#
# Запуск из корня проекта:  Rscript scripts/run_all.R
# Перед первым запуском:    Rscript scripts/00_install_packages.R
#
# Входные данные (папка data/):
#   chickpea_142.recode.vcf.gz — матрица вариантов (GBS, 142 образца нута)
#   chickpea_data.xlsx         — метаданные образцов
#   reference/*.gff.gz, *.fna.gz — аннотация и геном нута ASM33114v1 (NCBI)
# Результаты: results/figures (рисунки), results/tables (таблицы CSV)
# =============================================================================

steps <- c(
  "scripts/01_qc_filter.R",            # Этап 0. Контроль качества и фильтрация SNP
  "scripts/02_structure_kinship.R",    # Этап 1. PCA, ADMIXTURE, родство
  "scripts/03_ld_drift.R",             # Этап 2. Затухание LD и дрейф
  "scripts/04_diversity_selection.R",  # Этап 3. pi, тета, D, H, F_ST, ROD
  "scripts/05_mk_test.R",              # Этап 4. MK-тест, HKA, гены-кандидаты
  "scripts/06_migration_phylogeny.R"   # Этап 5. f3, f4, ABBA-BABA, Мантель, ML-дерево
)

for (step in steps) {
  message("\n=== ", step, " ===")
  started <- Sys.time()
  # каждый этап выполняется в отдельном окружении, чтобы переменные не пересекались
  source(step, local = new.env(), encoding = "UTF-8")
  message(sprintf("Время: %.1f мин", as.numeric(difftime(Sys.time(), started, units = "mins"))))
}

# Версии R и пакетов — для воспроизводимости
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
