# =============================================================================
# 03_ld_drift.R - Этап 2. Затухание LD и генетический дрейф
#
# Что делает скрипт:
#   1. Считает неравновесие по сцеплению r^2 между всеми парами SNP внутри
#      хромосом отдельно для каждой региональной популяции (SNPRelate).
#   2. Строит кривые затухания r^2 с расстоянием, подгоняет экспоненциальную
#      модель и оценивает расстояние полузатухания LD - по всем SNP и без двух
#      участков с длинными блоками гаплотипов (Ca4 и Ca1).
#   3. Оценивает фоновое LD между несцепленными локусами (разные хромосомы)
#      и по нему - эффективную численность Ne.
#   4. Количественно описывает дрейф в регионах: разнообразие, доля
#      полиморфных локусов, приватные аллели, популяционно-специфичный F_ST.
#   5. Считает матрицу попарных F_ST между регионами.
#
# Необходимые пакеты: data.table, ggplot2, gdsfmt, SNPRelate
# Запуск: Rscript scripts/03_ld_drift.R   (после 01_qc_filter.R)
# =============================================================================

source("scripts/00_config.R")
source("scripts/functions_popgen.R")
suppressPackageStartupMessages({
  library(gdsfmt)
  library(SNPRelate)   # матрицы LD
})

dat  <- readRDS(PATH$rds)
hap  <- dat$hap
snp  <- dat$snp
meta <- dat$meta
set.seed(SEED)

# ---- Параметры --------------------------------------------------------------
LD_MIN_MAF   <- 0.10    # минимальная частота минорного аллеля внутри популяции
LD_MIN_LINES <- 12      # минимум линий с генотипом на SNP и на пару SNP
SELFING_RATE <- 0.98    # доля самоопыления у нута
RARE_N       <- 12      # общий размер выборки для сравнения регионов
N_BOOT       <- 1000    # число бутстреп-повторов для доверительных интервалов F_i
BLOCK_BP     <- 5e6     # размер блока генома для бутстрепа и складного ножа, п.н.
# Границы интервалов расстояния между SNP, п.н.
DIST_BREAKS <- c(0, 1e3, 1e5, 5e5, 1e6, 2e6, 5e6, 1e7, 2e7, 6e7)
DIST_LABELS <- c("<1 т.п.н.", "1-100 т.п.н.", "0.1-0.5", "0.5-1", "1-2", "2-5", "5-10", "10-20", ">20")

# =============================================================================
# 1. Попарное LD внутри популяций
# =============================================================================
# r^2 - квадрат корреляции между аллелями двух SNP. Так как каждый образец -
# гомозиготная линия, гаплотипы известны точно и r^2 не требует фазирования.
# Оценка r^2 завышена из-за конечной выборки: даже для независимых SNP среднее
# выборочное r^2 равно 1/(n - 1), где n - число линий. Поэтому используем
# исправленное значение  r^2_adj = r^2 - 1/(n - 1).
gds <- snpgdsOpen(PATH$gds)

ld_for_group <- function(samples, label, keep = rep(TRUE, ncol(hap))) {
  h <- hap[samples, , drop = FALSE]
  n_called <- colSums(!is.na(h))
  maf <- pmin(colMeans(h, na.rm = TRUE), 1 - colMeans(h, na.rm = TRUE))
  use <- which(keep & n_called >= LD_MIN_LINES & maf >= LD_MIN_MAF)   # SNP, информативные в группе

  # Число линий, генотипированных одновременно по обоим SNP пары
  present <- !is.na(h[, use])
  n_pair  <- crossprod(present)

  # Матрица корреляций между всеми информативными SNP группы
  r <- snpgdsLDMat(gds, sample.id = samples, snp.id = snp$id[use], slide = -1,
                   method = "corr", num.thread = 2, verbose = FALSE)$LD
  idx <- which(upper.tri(r), arr.ind = TRUE)
  out <- data.table(
    group = label,
    chr1 = snp$chr[use][idx[, 1]], chr2 = snp$chr[use][idx[, 2]],
    dist = abs(snp$pos[use][idx[, 2]] - snp$pos[use][idx[, 1]]),
    r2 = r[idx]^2, n = n_pair[idx]
  )
  out <- out[is.finite(r2) & n >= LD_MIN_LINES]
  out[, r2_adj := r2 - 1 / (n - 1)]
  out[, linked := chr1 == chr2]
  attr(out, "n_snp") <- length(use)
  out
}

groups <- c(setNames(lapply(REGIONS, function(r) meta[region == r, sample]), REGIONS),
            list(`Все` = meta$sample))
ld_list <- lapply(names(groups), function(g) ld_for_group(groups[[g]], g))
names(ld_list) <- names(groups)
ld <- rbindlist(ld_list)
# Тот же расчёт без двух участков с длинными блоками гаплотипов (Ca4 и Ca1)
outside_blocks <- !in_blocks(snp$chr, snp$pos)
message(sprintf("SNP в двух участках с блоками гаплотипов: %d из %d", sum(!outside_blocks), nrow(snp)))
ld_outside <- rbindlist(lapply(REGIONS, function(g) ld_for_group(groups[[g]], g, keep = outside_blocks)))
ld_outside[, group := factor(group, levels = c(REGIONS, "Все"))]
snpgdsClose(gds)
ld[, group := factor(group, levels = c(REGIONS, "Все"))]

# =============================================================================
# 2. Кривые затухания LD
# =============================================================================
linked <- ld[linked == TRUE]
linked[, bin := cut(dist, DIST_BREAKS, labels = DIST_LABELS, include.lowest = TRUE)]

decay <- linked[, .(dist_mean = mean(dist), r2 = mean(r2), r2_adj = mean(r2_adj), n_pairs = .N),
                keyby = .(group, bin)]
background <- ld[linked == FALSE, .(r2_unlinked = mean(r2), r2_unlinked_adj = mean(r2_adj),
                                    n_pairs_unlinked = .N), keyby = group]

# Модель затухания: r^2 экспоненциально убывает с расстоянием d от значения r0
# (тесно сцепленные SNP) до фонового уровня bg, который задаётся независимо -
# как среднее r^2 между SNP разных хромосом:
#   r^2(d) = bg + (r0 - bg) * exp(-d / lambda)
# Расстояние полузатухания (на нём избыток LD над фоном падает вдвое):
#   d_1/2 = lambda * ln 2
# (Классическая модель Хилла-Вейра здесь неприменима: её максимум r^2 < 0.5,
#  а наблюдаемое r^2 на коротких расстояниях достигает 0.8.)
fit_decay <- function(d, r2, bg, lambda_start = 5e6) {
  fit <- nls(r2 ~ bg + (r0 - bg) * exp(-d / lambda),
             start = list(r0 = 0.8, lambda = lambda_start),
             lower = c(r0 = 0, lambda = 1e3), upper = c(r0 = 1, lambda = 1e9), algorithm = "port")
  as.list(coef(fit))
}

decay_fit <- merge(linked, background, by = "group")[, {
  fit <- fit_decay(dist, r2, r2_unlinked[1])
  .(n_lines = round(mean(n), 1), n_pairs = .N, r0 = fit$r0, lambda = fit$lambda,
    half_decay_mb = fit$lambda * log(2) / 1e6,
    r2_short = mean(r2[dist < 1e3]), r2_long = mean(r2[dist > 2e7]))
}, keyby = group]
decay_fit <- merge(decay_fit, background, by = "group")
decay_fit[, n_snp := sapply(as.character(group), function(g) attr(ld_list[[g]], "n_snp"))]

# --- Без двух участков с блоками гаплотипов ---
linked_outside <- ld_outside[linked == TRUE]
linked_outside[, bin := cut(dist, DIST_BREAKS, labels = DIST_LABELS, include.lowest = TRUE)]
decay_outside <- linked_outside[, .(dist_mean = mean(dist), r2 = mean(r2), n_pairs = .N), keyby = .(group, bin)]
background_outside <- ld_outside[linked == FALSE, .(r2_unlinked = mean(r2)), keyby = group]
fit_outside <- merge(linked_outside, background_outside, by = "group")[, {
  fit <- fit_decay(dist, r2, r2_unlinked[1], lambda_start = 5e5)
  .(r0_outside = fit$r0, lambda_outside = fit$lambda, half_decay_outside_mb = fit$lambda * log(2) / 1e6,
    r2_mid_outside = mean(r2[dist > 2e6 & dist <= 5e6]), r2_unlinked_outside = r2_unlinked[1])
}, keyby = group]
decay_fit <- merge(decay_fit, fit_outside, by = "group", all.x = TRUE)
decay_fit <- merge(decay_fit, linked[, .(r2_mid = mean(r2[dist > 2e6 & dist <= 5e6])), keyby = group], by = "group")

ld_table <- decay_fit[, .(Группа = group, `SNP (MAF>=0.1)` = n_snp, `Пар SNP на одной хромосоме` = n_pairs,
                          `r^2 (<1 т.п.н.)` = round(r2_short, 2),
                          `r^2 (>20 млн п.н.)` = round(r2_long, 3),
                          `r^2 между хромосомами` = round(r2_unlinked, 3),
                          `r0 (модель)` = round(r0, 2),
                          `Полузатухание, млн п.н.` = round(half_decay_mb, 1),
                          `r^2 (2-5 млн п.н.)` = round(r2_mid, 2),
                          `r^2 (2-5 млн п.н.) без блоков` = round(r2_mid_outside, 2),
                          `Полузатухание без блоков, млн п.н.` = round(half_decay_outside_mb, 2))]
print(ld_table)
save_table(ld_table, "tab2_ld_decay")

# Модельные кривые для графика
curve <- decay_fit[, .(dist = 10^seq(2, 7.7, length.out = 200)), by = .(group, r0, lambda, r2_unlinked)]
curve[, r2 := r2_unlinked + (r0 - r2_unlinked) * exp(-dist / lambda)]
curve_outside <- decay_fit[group != "Все", .(dist = 10^seq(2, 7.7, length.out = 200)),
                           by = .(group, r0_outside, lambda_outside, r2_unlinked_outside)]
curve_outside[, r2 := r2_unlinked_outside + (r0_outside - r2_unlinked_outside) * exp(-dist / lambda_outside)]

p_decay <- ggplot(decay[group != "Все"], aes(dist_mean, r2, colour = group)) +
  geom_line(data = curve[group != "Все"], aes(dist, r2), linewidth = 0.5) +
  geom_point(aes(size = n_pairs), alpha = 0.9) +
  # серым - те же оценки без двух участков с блоками гаплотипов
  geom_line(data = curve_outside, aes(dist, r2), colour = "grey35", linetype = "dashed", linewidth = 0.5) +
  geom_point(data = decay_outside, aes(dist_mean, r2), colour = "grey35", shape = 1, size = 1.8) +
  geom_hline(data = background[group != "Все"], aes(yintercept = r2_unlinked, colour = group),
             linetype = "dotted") +
  facet_wrap(~group, nrow = 2) +
  scale_x_log10(breaks = c(1e2, 1e4, 1e6), labels = c("100 п.н.", "10 т.п.н.", "1 млн п.н.")) +
  scale_colour_manual(values = REGION_COL, guide = "none") +
  scale_size_area(max_size = 3.5, name = "Число пар SNP", breaks = c(100, 1000, 5000)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Расстояние между SNP (логарифмическая шкала)", y = expression("Среднее " * r^2)) +
  theme(legend.position = "bottom", panel.spacing.x = unit(1.1, "lines"))
save_plot(p_decay, "fig2_ld_decay", width = 9, height = 5.5)

# =============================================================================
# 3. Эффективная численность по LD между несцепленными локусами
# =============================================================================
# Дрейф создаёт LD даже между локусами на разных хромосомах, и тем сильнее,
# чем меньше популяция. По Сведу (Sved, 1971):  E[r^2] = 1 / (1 + 4*Ne*c),
# для несцепленных локусов c = 0.5. У самоопылителя рекомбинация эффективна
# только в редких гетерозиготах: c* = c*(1 - F), F = S / (2 - S).
f_self <- SELFING_RATE / (2 - SELFING_RATE)
# Если исправленное r^2 не превышает нуля, LD от нуля не отличается и Ne не оценивается
ne_from_ld <- function(r2_adj, c_eff) ifelse(r2_adj > 0, (1 / r2_adj - 1) / (4 * c_eff), NA_real_)

# Стандартная ошибка - складным ножом по хромосомам: по очереди исключаем все
# пары с участием одной хромосомы и смотрим, как меняется среднее r^2.
chroms <- CHROM$chr
ne_table <- ld[linked == FALSE, {
  est <- mean(r2_adj)
  loo <- sapply(chroms, function(ch) mean(r2_adj[chr1 != ch & chr2 != ch]))
  se  <- sqrt((length(loo) - 1) / length(loo) * sum((loo - mean(loo))^2))
  .(r2_adj = est, r2_se = se)
}, keyby = group]
ne_table[, `:=`(ne_panmixia = ne_from_ld(r2_adj, 0.5),
                ne_selfing  = ne_from_ld(r2_adj, 0.5 * (1 - f_self)))]
print(ne_table)

# =============================================================================
# 4. Показатели дрейфа в региональных популяциях
# =============================================================================
cnt <- pop_counts(hap, meta$region)          # матрицы n и k: регионы x SNP

# Все показатели считаем для одинаковой выборки из RARE_N линий, иначе регионы
# с большим числом образцов казались бы разнообразнее просто из-за объёма.
drift_stats <- function(site_index) {
  rbindlist(lapply(REGIONS, function(r) {
    k <- cnt$k[r, site_index]; n <- cnt$n[r, site_index]
    ok <- n >= RARE_N
    # вероятность того, что сайт полиморфен в подвыборке из RARE_N линий
    p_seg <- 1 - dhyper(0, k[ok], n[ok] - k[ok], RARE_N) - dhyper(RARE_N, k[ok], n[ok] - k[ok], RARE_N)
    data.table(region = r,
               he = mean(site_diversity(k[ok], n[ok])),         # генное разнообразие
               polymorphic = mean(p_seg))                       # доля полиморфных SNP
  }))
}
drift <- drift_stats(seq_len(ncol(hap)))

# Популяционно-специфичный F_ST (Weir & Goudet, 2017):
#   F_i = 1 - H_i / H_B,
# где H_i - разнообразие внутри региона i, H_B - среднее различие между линиями
# из разных регионов. F_i показывает, какую долю исходного разнообразия регион
# потерял из-за дрейфа. При чистом дрейфе H_t = H_0*(1 - 1/(2N))^t, поэтому
# "возраст дрейфа" в единицах 2Ne поколений:  t / (2Ne) = -ln(1 - F_i).
pop_specific_fst <- function(site_index) {
  h_within <- sapply(REGIONS, function(r)
    mean(site_diversity(cnt$k[r, site_index], cnt$n[r, site_index]), na.rm = TRUE))
  pair <- combn(REGIONS, 2)
  h_between <- mean(apply(pair, 2, function(pp)
    mean(site_dxy(cnt$p[pp[1], site_index], cnt$p[pp[2], site_index]), na.rm = TRUE)))
  1 - h_within / h_between
}
fst_i <- pop_specific_fst(seq_len(ncol(hap)))
# Доверительный интервал: блочный бутстреп. Соседние SNP сцеплены и не являются
# независимыми наблюдениями, поэтому случайно (с возвращением) выбираем не
# отдельные SNP, а целые блоки генома по 5 млн п.н.
block <- make_blocks(snp$chr, snp$pos, BLOCK_BP)
block_sites <- split(seq_len(ncol(hap)), block)
boot_fst <- replicate(N_BOOT, pop_specific_fst(
  unlist(block_sites[sample(length(block_sites), replace = TRUE)], use.names = FALSE)))
drift[, `:=`(fst_i = fst_i[region],
             fst_lo = apply(boot_fst, 1, quantile, 0.025)[region],
             fst_hi = apply(boot_fst, 1, quantile, 0.975)[region])]
drift[, drift_time := -log(1 - fst_i)]

# Приватные аллели: встречаются только в одном регионе. Чем больше выборка, тем
# больше в ней редких аллелей, поэтому считаем ОЖИДАЕМОЕ число приватных аллелей
# при выборке из RARE_N линий в каждом регионе (рарефакция, Kalinowski, 2004):
# аллель приватен для региона i, если он попал в подвыборку региона i и не
# попал в подвыборки остальных регионов.
complete <- colSums(cnt$n >= RARE_N) == length(REGIONS)        # сайты с данными во всех регионах
absent_prob <- function(count) {                               # вероятность, что аллеля нет в подвыборке
  n <- cnt$n[, complete]
  matrix(dhyper(0, count[, complete], n - count[, complete], RARE_N), nrow = nrow(n),
         dimnames = dimnames(n))
}
expected_private <- function(absent) {
  sapply(REGIONS, function(r) {
    others <- setdiff(REGIONS, r)
    sum((1 - absent[r, ]) * apply(absent[others, , drop = FALSE], 2, prod))
  })
}
private <- expected_private(absent_prob(cnt$k)) +              # альтернативный аллель
           expected_private(absent_prob(cnt$n - cnt$k))        # референсный аллель
drift[, private := private[region]]

drift <- merge(drift, ne_table[, .(region = as.character(group), r2_adj, r2_se, ne_panmixia, ne_selfing)],
               by = "region")
drift <- merge(meta[, .(n = .N), by = .(region = as.character(region))], drift, by = "region")
drift <- drift[match(REGIONS, region)]

drift_table <- drift[, .(Регион = region, `Число линий` = n,
                         `Разнообразие He` = round(he, 3),
                         `Доля полиморфных SNP (n = 12)` = round(polymorphic, 2),
                         `Приватные аллели (n = 12)` = round(private, 1),
                         `F_i (95 % ДИ)` = sprintf("%.2f (%.2f-%.2f)", fst_i, fst_lo, fst_hi),
                         `t/(2Ne)` = round(drift_time, 2),
                         `r^2 несцепл. (испр.) ± SE` = sprintf("%.3f ± %.3f", r2_adj, r2_se),
                         `Ne (панмиксия)` = round(ne_panmixia),
                         `Ne (самоопыление)` = round(ne_selfing))]
print(drift_table)
save_table(drift_table, "tab2_drift")

# =============================================================================
# 5. Попарные F_ST между регионами
# =============================================================================
pair <- t(combn(REGIONS, 2))
fst_pairs <- rbindlist(lapply(seq_len(nrow(pair)), function(i) {
  a <- pair[i, 1]; b <- pair[i, 2]
  tt <- fst_terms(cnt$k[a, ], cnt$n[a, ], cnt$k[b, ], cnt$n[b, ])
  jk <- block_jackknife(tt$num, tt$den, block)
  data.table(pop1 = a, pop2 = b, fst = jk["estimate"], se = jk["se"], z = jk["z"])
}))
print(fst_pairs)
save_table(fst_pairs[, .(`Регион 1` = pop1, `Регион 2` = pop2, `F_ST` = round(fst, 3),
                         `Ст. ошибка` = round(se, 3), Z = round(z, 1))], "tab2_fst_pairwise")
saveRDS(fst_pairs, "results/data/fst_pairs.rds")

fst_sym <- rbind(fst_pairs[, .(pop1, pop2, fst)], fst_pairs[, .(pop1 = pop2, pop2 = pop1, fst)])
fst_sym[, `:=`(pop1 = factor(pop1, levels = REGIONS), pop2 = factor(pop2, levels = rev(REGIONS)))]
p_fst <- ggplot(fst_sym, aes(pop1, pop2, fill = fst)) +
  geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", fst)), size = 3.2) +
  scale_fill_gradient(low = "#FFF5EB", high = "#D94801", name = expression(F[ST])) +
  coord_fixed() + labs(x = NULL, y = NULL) + theme(panel.grid = element_blank())
save_plot(p_fst, "fig2_fst_matrix", width = 5, height = 3.8)

message("Этап 2 завершён")
