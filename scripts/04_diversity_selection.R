# =============================================================================
# 04_diversity_selection.R - Этап 3. Сканирование нейтральности и отбора
#
# Что делает скрипт:
#   1. Считает в скользящих окнах нуклеотидное разнообразие pi, тета Уоттерсона
#      и D Таджимы для каждой региональной популяции.
#   2. Выполняет H-тест Фэя и Ву; предковым считается аллель, преобладающий
#      в популяции Плодородного полумесяца (TUR).
#   3. Сканирует геном по F_ST (каждый регион против TUR) и по снижению
#      разнообразия ROD = 1 - pi_регион / pi_TUR.
#   4. Выделяет окна-кандидаты на действие регионального отбора.
#
# Необходимые пакеты: data.table, ggplot2, patchwork
# Запуск: Rscript scripts/04_diversity_selection.R   (после 01_qc_filter.R)
# =============================================================================

source("scripts/00_config.R")
source("scripts/functions_popgen.R")
suppressPackageStartupMessages(library(patchwork))

dat  <- readRDS(PATH$rds)
hap  <- dat$hap
snp  <- dat$snp
meta <- dat$meta

# ---- Параметры --------------------------------------------------------------
M_PROJ      <- 12      # общий размер выборки (линий), к которому приводятся все регионы
WIN_WIDTH   <- 5e6     # ширина окна, п.н.
WIN_STEP    <- 2.5e6   # шаг окна, п.н.
MIN_SEG     <- 5       # минимум полиморфных сайтов в окне для D и H
MIN_SNP_FST <- 5       # минимум SNP в окне для F_ST и ROD
REF_POP     <- "TUR"   # популяция центра происхождения (прокси предкового состояния)
FST_TOP     <- 0.95    # квантиль F_ST для окон-кандидатов
ROD_TOP     <- 0.75    # квантиль ROD для окон-кандидатов
GENOME_MB   <- sum(CHROM$length) / 1e6

cnt   <- pop_counts(hap, meta$region)
block <- make_blocks(snp$chr, snp$pos)        # блоки по 5 млн п.н. для складного ножа
message("Блоков для складного ножа: ", length(unique(block)))

# Окна и списки SNP, попадающих в каждое окно
windows <- make_windows(CHROM, WIN_WIDTH, WIN_STEP)
win_snps <- lapply(seq_len(nrow(windows)), function(w)
  which(snp$chr == windows$chr[w] & snp$pos > windows$start[w] & snp$pos <= windows$end[w]))
windows[, n_snp := lengths(win_snps)]
windows[, chr := factor(chr, levels = CHROM$chr)]

# =============================================================================
# 1. pi, тета Уоттерсона и D Таджимы
# =============================================================================
# Каждый сайт приводится к выборке из M_PROJ линий (гипергеометрическая
# проекция), поэтому оценки регионов с разным числом образцов сопоставимы.
proj <- lapply(setNames(REGIONS, REGIONS), function(r) project_sites(cnt$k[r, ], cnt$n[r, ], M_PROJ))
a1 <- sum(1 / (1:(M_PROJ - 1)))

# --- По всему геному ---
# Второй вариант - без двух участков с длинными блоками гаплотипов (Ca4 и Ca1):
# он показывает, на чём держится знак D.
outside_blocks <- !in_blocks(snp$chr, snp$pos)
genome_stats <- rbindlist(lapply(REGIONS, function(r) {
  P <- proj[[r]]
  ok <- !is.na(P[, 1])
  st <- neutrality_stats(colSums(P[ok, 2:M_PROJ]))
  # Значимость отличия pi от theta_W: складной нож по блокам генома.
  # (Стандартная дисперсия D выведена для одного нерекомбинирующего локуса и для
  #  набора SNP со всего генома не подходит.)
  terms <- site_theta_terms(P)
  jk <- block_jackknife(terms$pi - terms$seg / a1, block = block)
  st_out <- neutrality_stats(colSums(P[ok & outside_blocks, 2:M_PROJ]))
  jk_out <- block_jackknife((terms$pi - terms$seg / a1)[outside_blocks], block = block[outside_blocks])
  data.table(region = r, n_sites = sum(ok), S = st["S"], theta_w = st["theta_w"], pi = st["pi"],
             tajima_d = st["tajima_d"], diff = jk["estimate"], z = jk["z"],
             p = 2 * pnorm(-abs(jk["z"])),
             tajima_d_out = st_out["tajima_d"], p_out = 2 * pnorm(-abs(jk_out["z"])))
}))
genome_table <- genome_stats[, .(Регион = region, `Сайтов` = n_sites,
                                 `S (полиморфных, n = 12)` = round(S, 1),
                                 `тета_W на 1 млн п.н.` = round(theta_w / GENOME_MB, 3),
                                 `pi на 1 млн п.н.` = round(pi / GENOME_MB, 3),
                                 `D Таджимы` = round(tajima_d, 2),
                                 `Z (pi - тета_W)` = round(z, 1),
                                 `p` = signif(p, 2),
                                 `D без блоков` = round(tajima_d_out, 2),
                                 `p без блоков` = signif(p_out, 2))]
print(genome_table)
save_table(genome_table, "tab3_diversity_genome")

# --- В окнах ---
window_stats <- function(P) {
  rbindlist(lapply(win_snps, function(idx) {
    idx <- idx[!is.na(P[idx, 1])]
    if (!length(idx)) return(data.table(n_used = 0L, S = 0, theta_w = 0, pi = 0, theta_h = 0,
                                        tajima_d = NA_real_, fay_wu_h = NA_real_, h_norm = NA_real_))
    st <- neutrality_stats(colSums(P[idx, 2:M_PROJ, drop = FALSE]))
    if (st["S"] < MIN_SEG) st[c("tajima_d", "h_norm")] <- NA
    data.table(n_used = length(idx), t(st))
  }))
}
win_div <- rbindlist(lapply(REGIONS, function(r)
  cbind(windows, region = r, window_stats(proj[[r]]))))
win_div[, region := factor(region, levels = REGIONS)]
# Плотность на 1 млн п.н. окна
win_div[, `:=`(pi_mb = pi / ((end - start) / 1e6), theta_w_mb = theta_w / ((end - start) / 1e6))]

# =============================================================================
# 2. H-тест Фэя и Ву
# =============================================================================
# Для теста нужно знать, какой аллель предковый. Внешней группы (дикого вида)
# в данных нет, поэтому, согласно заданию, предковым считаем аллель,
# преобладающий в TUR; производным - второй аллель. Сайты, где в TUR меньше
# M_PROJ линий или частота ровно 0.5, исключаются. Сама TUR не тестируется.
p_ref <- cnt$p[REF_POP, ]
polarised <- cnt$n[REF_POP, ] >= M_PROJ & p_ref != 0.5
ancestral_is_alt <- p_ref > 0.5
message(sprintf("H-тест: предковое состояние определено для %d из %d SNP", sum(polarised), ncol(hap)))

h_regions <- setdiff(REGIONS, REF_POP)
proj_derived <- lapply(setNames(h_regions, h_regions), function(r) {
  k_derived <- ifelse(ancestral_is_alt, cnt$n[r, ] - cnt$k[r, ], cnt$k[r, ])   # число производных аллелей
  P <- project_sites(k_derived, cnt$n[r, ], M_PROJ)
  P[!polarised, ] <- NA
  P
})

h_genome <- rbindlist(lapply(h_regions, function(r) {
  P <- proj_derived[[r]]
  ok <- !is.na(P[, 1])
  st <- neutrality_stats(colSums(P[ok, 2:M_PROJ]))
  terms <- site_theta_terms(P)
  jk <- block_jackknife(terms$pi - terms$theta_h, block = block)
  data.table(region = r, S = st["S"], pi = st["pi"], theta_h = st["theta_h"],
             h = st["fay_wu_h"], h_norm = st["h_norm"], z = jk["z"], p = 2 * pnorm(-abs(jk["z"])),
             # доля полиморфных сайтов, где производный аллель стал преобладающим
             high_derived = sum(P[ok, (M_PROJ %/% 2 + 2):M_PROJ]) / st["S"])
}))
h_table <- h_genome[, .(Регион = region, `S` = round(S, 1), `pi` = round(pi, 1), `тета_H` = round(theta_h, 1),
                        `H = pi - тета_H` = round(h, 1), `H нормир.` = round(h_norm, 2),
                        `Z (складной нож)` = round(z, 1), p = signif(p, 2),
                        `Доля сайтов с частым производным аллелем` = round(high_derived, 2))]
print(h_table)
save_table(h_table, "tab3_fay_wu_h")

win_h <- rbindlist(lapply(h_regions, function(r)
  cbind(windows, region = r, window_stats(proj_derived[[r]]))))
win_h[, region := factor(region, levels = REGIONS)]

# =============================================================================
# 3. Сканирование F_ST и ROD (каждый регион против TUR)
# =============================================================================
scan <- rbindlist(lapply(h_regions, function(r) {
  tt <- fst_terms(cnt$k[r, ], cnt$n[r, ], cnt$k[REF_POP, ], cnt$n[REF_POP, ])
  pi_site_r   <- site_theta_terms(proj[[r]])$pi
  pi_site_ref <- site_theta_terms(proj[[REF_POP]])$pi
  out <- rbindlist(lapply(win_snps, function(idx) {
    both <- idx[is.finite(tt$num[idx]) & !is.na(pi_site_r[idx]) & !is.na(pi_site_ref[idx])]
    if (length(both) < MIN_SNP_FST) return(data.table(n_both = length(both), fst = NA_real_,
                                                      pi_pop = NA_real_, pi_ref = NA_real_))
    data.table(n_both = length(both),
               fst    = sum(tt$num[both]) / sum(tt$den[both]),
               pi_pop = sum(pi_site_r[both]), pi_ref = sum(pi_site_ref[both]))
  }))
  cbind(windows, region = r, out)
}))
scan[, rod := 1 - pi_pop / pi_ref]                 # снижение разнообразия относительно TUR
scan[, region := factor(region, levels = REGIONS)]

# F_ST по отдельным SNP (для точечного графика)
snp_fst <- rbindlist(lapply(h_regions, function(r) {
  tt <- fst_terms(cnt$k[r, ], cnt$n[r, ], cnt$k[REF_POP, ], cnt$n[REF_POP, ])
  data.table(id = snp$id, chr = snp$chr, pos = snp$pos, region = r, fst = tt$num / tt$den,
             p_pop = cnt$p[r, ], p_ref = cnt$p[REF_POP, ])
}))[is.finite(fst)]
snp_fst[, `:=`(chr = factor(chr, levels = CHROM$chr), region = factor(region, levels = REGIONS))]

# Средние по геному: F_ST и ROD
scan_genome <- rbindlist(lapply(h_regions, function(r) {
  tt <- fst_terms(cnt$k[r, ], cnt$n[r, ], cnt$k[REF_POP, ], cnt$n[REF_POP, ])
  pi_r <- site_theta_terms(proj[[r]])$pi; pi_ref <- site_theta_terms(proj[[REF_POP]])$pi
  both <- !is.na(pi_r) & !is.na(pi_ref)
  data.table(region = r, fst = sum(tt$num, na.rm = TRUE) / sum(tt$den, na.rm = TRUE),
             rod = 1 - sum(pi_r[both]) / sum(pi_ref[both]))
}))

# =============================================================================
# 4. Окна-кандидаты на действие отбора
# =============================================================================
# Локальный отбор в регионе одновременно (а) повышает дифференциацию от
# исходной популяции и (б) «выметает» разнообразие вокруг отобранного аллеля.
# Кандидат - окно, где F_ST входит в верхние 5 % окон своего региона, а ROD -
# в верхние 25 %. Пороги эмпирические: распределение по геному служит
# нейтральным фоном, общим для всех локусов (демография действует на весь
# геном, отбор - локально).
scan[!is.na(fst), `:=`(fst_cut = quantile(fst, FST_TOP), rod_cut = quantile(rod, ROD_TOP, na.rm = TRUE)),
     by = region]
scan[, candidate := !is.na(fst) & fst >= fst_cut & !is.na(rod) & rod >= rod_cut]

# Добавляем D Таджимы и H для тех же окон
scan <- merge(scan, win_div[, .(chr, start, region, tajima_d)], by = c("chr", "start", "region"), all.x = TRUE)
scan <- merge(scan, win_h[, .(chr, start, region, h_norm)], by = c("chr", "start", "region"), all.x = TRUE)
setorder(scan, region, chr, start)

# Соседние (перекрывающиеся) окна-кандидаты объединяем в один участок
cand <- scan[candidate == TRUE]
cand[, run := cumsum(c(TRUE, diff(start) > WIN_STEP)), by = .(region, chr)]
candidates <- cand[, .(start = min(start), end = max(end), n_windows = .N,
                       fst_max = max(fst), rod_max = max(rod),
                       tajima_d_min = suppressWarnings(min(tajima_d, na.rm = TRUE)),
                       h_min = suppressWarnings(min(h_norm, na.rm = TRUE))),
                   by = .(region, chr, run)]
candidates[!is.finite(tajima_d_min), tajima_d_min := NA]
candidates[!is.finite(h_min), h_min := NA]
# Число SNP участка, по которым реально рассчитаны F_ST и ROD (есть данные в регионе и в TUR)
pi_ref_site <- site_theta_terms(proj[[REF_POP]])$pi
candidates[, n_snp := mapply(function(r, ch, s, e) {
  tt <- fst_terms(cnt$k[r, ], cnt$n[r, ], cnt$k[REF_POP, ], cnt$n[REF_POP, ])
  usable <- is.finite(tt$num) & !is.na(site_theta_terms(proj[[r]])$pi) & !is.na(pi_ref_site)
  sum(usable & snp$chr == ch & snp$pos > s & snp$pos <= e)
}, as.character(region), as.character(chr), start, end)]
candidates[, run := NULL]
print(candidates)
saveRDS(candidates, "results/data/candidate_regions.rds")
save_table(candidates[, .(Регион = region, Хромосома = chr,
                          `Начало, млн п.н.` = start / 1e6, `Конец, млн п.н.` = end / 1e6,
                          `Число SNP` = n_snp, `F_ST макс.` = round(fst_max, 2),
                          `ROD макс.` = round(rod_max, 2), `D Таджимы мин.` = round(tajima_d_min, 2),
                          `H нормир. мин.` = round(h_min, 2))], "tab3_candidate_regions")

scan_summary <- merge(scan_genome,
                      scan[!is.na(fst), .(windows = .N, fst_cut = fst_cut[1], rod_cut = rod_cut[1],
                                          n_candidates = sum(candidate)), by = region], by = "region")
scan_summary <- scan_summary[match(h_regions, region)]
scan_table <- scan_summary[, .(Регион = region, `F_ST к TUR (геном)` = round(fst, 3),
                               `ROD к TUR (геном)` = round(rod, 2), `Окон с данными` = windows,
                               `Порог F_ST (95 %)` = round(fst_cut, 2),
                               `Порог ROD (75 %)` = round(rod_cut, 2),
                               `Окон-кандидатов` = n_candidates)]
print(scan_table)
save_table(scan_table, "tab3_scan_summary")

# Сохраняем оконные статистики целиком
save_table(win_div[, .(chr, start, end, region, n_used, S = round(S, 2), theta_w = round(theta_w, 3),
                       pi = round(pi, 3), tajima_d = round(tajima_d, 3))], "tab3_windows_diversity")
save_table(scan[, .(chr, start, end, region, n_both, fst = round(fst, 3), rod = round(rod, 3),
                    tajima_d = round(tajima_d, 3), h_norm = round(h_norm, 3), candidate)],
           "tab3_windows_fst_rod")

# =============================================================================
# 5. Рисунки
# =============================================================================
chr_facets <- facet_grid(. ~ chr, scales = "free_x", space = "free_x", switch = "x")
x_mb <- scale_x_continuous(breaks = c(10, 30, 50), expand = expansion(mult = 0.03))
# Невидимые точки в начале и конце каждой хромосомы: панели получают ширину,
# пропорциональную длине хромосомы, даже если часть окон без данных
chr_ends <- CHROM[, .(chr = factor(chr, levels = chr), x = length / 1e6)]
chr_extent <- list(geom_blank(data = chr_ends, aes(x = x, y = 0), inherit.aes = FALSE),
                   geom_blank(data = chr_ends, aes(x = 0, y = 0), inherit.aes = FALSE))
# Номер непрерывного отрезка окон: линия на графике рвётся там, где окна пропущены
add_runs <- function(d) {
  d <- copy(d)[order(region, chr, start)]
  d[, run := paste(region, chr, cumsum(c(TRUE, diff(start) > WIN_STEP))), by = .(region, chr)]
  d
}
region_colours <- scale_colour_manual(values = REGION_COL, name = "Регион")
track_theme <- theme(panel.spacing.x = unit(0.2, "lines"), strip.placement = "outside",
                     axis.title.x = element_blank())

# --- pi и тета_W по хромосомам ---
div_long <- melt(win_div, id.vars = c("chr", "mid", "region"), measure.vars = c("pi_mb", "theta_w_mb"))
div_long[, variable := factor(variable, levels = c("pi_mb", "theta_w_mb"),
                              labels = c("pi на 1 млн п.н.", "тета_W на 1 млн п.н."))]
p_div <- ggplot(div_long, aes(mid / 1e6, value, colour = region)) +
  chr_extent + geom_line(linewidth = 0.45) +
  facet_grid(variable ~ chr, scales = "free_x", space = "free_x", switch = "x") +
  x_mb + region_colours + track_theme +
  labs(y = "Оценка тета (сумма по SNP окна / длина окна)", caption = "Позиция на хромосоме, млн п.н.") +
  theme(plot.caption = element_text(hjust = 0.5, size = 10))
save_plot(p_div, "fig3_pi_theta", width = 11, height = 5)

# --- D Таджимы по хромосомам ---
p_d <- ggplot(add_runs(win_div[!is.na(tajima_d)]), aes(mid / 1e6, tajima_d, colour = region, group = run)) +
  chr_extent + geom_hline(yintercept = 0, colour = "grey40") +
  geom_hline(yintercept = c(-2, 2), colour = "grey60", linetype = "dashed") +
  geom_line(linewidth = 0.45) + geom_point(size = 0.6) +
  chr_facets + x_mb + region_colours + track_theme + labs(y = "D Таджимы")
# --- H Фэя и Ву по хромосомам ---
p_h <- ggplot(add_runs(win_h[!is.na(h_norm)]), aes(mid / 1e6, h_norm, colour = region, group = run)) +
  chr_extent + geom_hline(yintercept = 0, colour = "grey40") +
  geom_hline(yintercept = -2, colour = "grey60", linetype = "dashed") +
  geom_line(linewidth = 0.45) + geom_point(size = 0.6) +
  chr_facets + x_mb + scale_colour_manual(values = REGION_COL, guide = "none") +
  track_theme + labs(y = "H Фэя и Ву (нормир.)", caption = "Позиция на хромосоме, млн п.н.") +
  theme(plot.caption = element_text(hjust = 0.5, size = 10))
save_plot(p_d / p_h + plot_layout(guides = "collect") + plot_annotation(tag_levels = list(c("А", "Б"))),
          "fig3_tajima_fay_wu", width = 11, height = 6)

# --- F_ST: точки - отдельные SNP, линия - окна, красным - окна-кандидаты ---
p_fst <- ggplot() + chr_extent +
  geom_point(data = snp_fst, aes(pos / 1e6, pmax(fst, 0)), colour = "grey70", size = 0.3) +
  geom_line(data = add_runs(scan[!is.na(fst)]), aes(mid / 1e6, fst, colour = region, group = run), linewidth = 0.5) +
  geom_point(data = scan[candidate == TRUE], aes(mid / 1e6, fst), colour = "red", size = 1.6) +
  geom_hline(data = scan_summary, aes(yintercept = fst_cut), linetype = "dashed", colour = "grey30") +
  facet_grid(region ~ chr, scales = "free_x", space = "free_x", switch = "x") +
  x_mb + scale_colour_manual(values = REGION_COL, guide = "none") + track_theme +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(y = expression(F[ST] * " относительно TUR"), caption = "Позиция на хромосоме, млн п.н.") +
  theme(plot.caption = element_text(hjust = 0.5, size = 10))
save_plot(p_fst, "fig3_fst_scan", width = 11, height = 6.5)

# --- ROD ---
p_rod <- ggplot(add_runs(scan[!is.na(rod)]), aes(mid / 1e6, pmax(rod, -1), colour = region)) +
  chr_extent + geom_hline(yintercept = 0, colour = "grey40") +
  geom_line(aes(group = run), linewidth = 0.5) +
  geom_point(data = scan[candidate == TRUE], colour = "red", size = 1.6) +
  facet_grid(region ~ chr, scales = "free_x", space = "free_x", switch = "x") +
  x_mb + scale_colour_manual(values = REGION_COL, guide = "none") + track_theme +
  scale_y_continuous(breaks = c(-1, 0, 1)) +
  labs(y = "ROD = 1 − pi(регион) / pi(TUR)", caption = "Позиция на хромосоме, млн п.н.") +
  theme(plot.caption = element_text(hjust = 0.5, size = 10))
save_plot(p_rod, "fig3_rod_scan", width = 11, height = 6.5)

message("Этап 3 завершён")
