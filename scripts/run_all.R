# run_all.R - запуск всего анализа от исходного VCF до таблиц и рисунков
# Входные данные (data/): VCF, метаданные .xlsx, аннотация и геном в reference/
# Результаты: results/figures (рисунки), results/tables (таблицы CSV)
# Перед первым запуском: Rscript scripts/00_install_packages.R
# Запуск: Rscript scripts/run_all.R (из корня проекта)

steps <- c(
  "scripts/01_qc_filter.R",
  "scripts/02_structure_kinship.R",
  "scripts/03_ld_drift.R",
  "scripts/04_diversity_selection.R",
  "scripts/05_mk_test.R",
  "scripts/06_migration_phylogeny.R"
)

for (step in steps) {
  message("\n=== ", step, " ===")
  started <- Sys.time()
  source(step, local = new.env(), encoding = "UTF-8")
  message(sprintf("Время: %.1f мин", as.numeric(difftime(Sys.time(), started, units = "mins"))))
}

writeLines(capture.output(sessionInfo()), "results/session_info.txt")
