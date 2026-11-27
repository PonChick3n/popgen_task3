# =============================================================================
# 99_validate_functions.R - проверка формул из functions_popgen.R на симуляциях
#
# Не входит в основной расчёт. Скрипт моделирует нейтральный коалесцент
# (популяция постоянного размера, без рекомбинации внутри локуса) и проверяет:
#   1) оценки тета несмещены:  E[theta_W] = E[pi] = E[theta_H] = theta;
#   2) D Таджимы и нормированный H Фэя и Ву при нейтральности имеют среднее
#      около 0 и стандартное отклонение около 0.9;
#   3) проекция спектра частот на меньшую выборку не смещает оценки.
#
# Необходимые пакеты: data.table
# Запуск: Rscript scripts/99_validate_functions.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))
source("scripts/functions_popgen.R")
set.seed(1)

# Один нейтральный локус: возвращает спектр частот xi[i] - число мутаций,
# встретившихся у i из n хромосом
simulate_sfs <- function(n, theta) {
  size <- rep(1L, n)                 # число потомков каждой текущей линии родословной
  xi <- numeric(n - 1)
  for (k in n:2) {
    waiting <- rexp(1, k * (k - 1) / 2)               # время до следующего слияния линий
    mutations <- rpois(k, theta / 2 * waiting)        # мутации на каждой из k линий
    for (j in seq_len(k)) xi[size[j]] <- xi[size[j]] + mutations[j]
    pair <- sample.int(k, 2)                          # две случайные линии сливаются
    size[pair[1]] <- size[pair[1]] + size[pair[2]]
    size <- size[-pair[2]]
  }
  xi
}

for (n in c(12, 24)) for (theta in c(5, 30)) {
  res <- t(replicate(20000, neutrality_stats(simulate_sfs(n, theta))))
  cat(sprintf(paste0("n = %d, theta = %g: theta_W = %.2f, pi = %.2f, theta_H = %.2f | ",
                     "D: среднее %.2f, ст. откл. %.2f | H нормир.: среднее %.2f, ст. откл. %.2f\n"),
              n, theta, mean(res[, "theta_w"]), mean(res[, "pi"]), mean(res[, "theta_h"]),
              mean(res[, "tajima_d"], na.rm = TRUE), sd(res[, "tajima_d"], na.rm = TRUE),
              mean(res[, "h_norm"], na.rm = TRUE), sd(res[, "h_norm"], na.rm = TRUE)))
}

# Проекция: выборку из 30 хромосом приводим к 12
res <- t(replicate(3000, {
  xi <- simulate_sfs(30, 20)
  k <- rep(1:29, xi)                                   # число копий аллеля на каждом сайте
  P <- project_sites(k, rep(30, length(k)), 12)
  neutrality_stats(colSums(P)[2:12])
}))
cat(sprintf("Проекция 30 -> 12 (theta = 20): theta_W = %.2f, pi = %.2f, theta_H = %.2f\n",
            mean(res[, "theta_w"]), mean(res[, "pi"]), mean(res[, "theta_h"])))
