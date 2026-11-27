# =============================================================================
# 02_structure_kinship.R — Этап 1. Структура популяции и родство
#
# Что делает скрипт:
#   1. Прореживает SNP по неравновесию по сцеплению (LD pruning).
#   2. Анализ главных компонент (PCA, пакет SNPRelate).
#   3. Анализ примеси предковых популяций по модели ADMIXTURE
#      (алгоритм sNMF, пакет LEA), выбор числа кластеров K.
#   4. Матрица родства (IBS и коэффициент родства бета Вейра–Гуде),
#      тепловая карта и граф сети родства.
#   5. Спектр частот аллелей как проверка на «бутылочное горлышко».
#
# Необходимые пакеты: data.table, ggplot2, patchwork, ggrepel, maps, igraph,
#                     gdsfmt, SNPRelate, LEA
# Запуск: Rscript scripts/02_structure_kinship.R   (после 01_qc_filter.R)
# =============================================================================

source("scripts/00_config.R")
suppressPackageStartupMessages({
  library(gdsfmt)
  library(SNPRelate)   # LD-прореживание, PCA, IBS
  library(LEA)         # sNMF — оценка коэффициентов примеси (аналог ADMIXTURE)
  library(igraph)      # граф родства
  library(patchwork)
  library(maps)        # контуры стран для карты
})

dat  <- readRDS(PATH$rds)
hap  <- dat$hap      # образцы x SNP: 0 — референсный аллель, 1 — альтернативный, NA — пропуск
snp  <- dat$snp
meta <- dat$meta
set.seed(SEED)

# ---- Параметры --------------------------------------------------------------
LD_THRESHOLD <- 0.5     # порог |r| для прореживания сцепленных SNP
LD_WINDOW_BP <- 500e3   # окно прореживания, п.н.
K_MAX        <- 8       # максимальное число предковых кластеров
SNMF_REPS    <- 20      # число запусков sNMF для каждого K
KIN_EDGE     <- 0.5     # порог коэффициента родства для ребра в графе

# =============================================================================
# 1. Карта мест происхождения образцов
# =============================================================================
world <- map_data("world")
p_map <- ggplot() +
  geom_polygon(data = world, aes(long, lat, group = group), fill = "grey93", colour = "grey70",
               linewidth = 0.15) +
  geom_point(data = meta, aes(lon, lat, colour = region, shape = subtype), size = 2, alpha = 0.85) +
  scale_colour_manual(values = REGION_COL, labels = REGION_NAME, name = "Регион") +
  scale_shape_manual(values = SUBTYPE_SHAPE, labels = c(desi = "дези", kabuli = "кабули"),
                     name = "Тип семян") +
  coord_quickmap(xlim = c(-12, 95), ylim = c(3, 55)) +
  labs(x = "Долгота", y = "Широта")
save_plot(p_map, "fig1_map", width = 9, height = 4.6)

# =============================================================================
# 2. Прореживание по LD
# =============================================================================
# Тесно сцепленные SNP несут одну и ту же информацию и «перевешивают» отдельные
# участки генома, поэтому для PCA и ADMIXTURE оставляем по одному SNP из каждой
# группы сцепления. Берём только частые SNP (структурный набор, MAF >= 0.05).
gds <- snpgdsOpen(PATH$gds)
pruned <- snpgdsLDpruning(gds,
                          snp.id        = snp[structural == TRUE, id],
                          method        = "corr",
                          ld.threshold  = LD_THRESHOLD,
                          slide.max.bp  = LD_WINDOW_BP,
                          maf           = NaN,   # фильтры по частоте и пропускам уже
                          missing.rate  = NaN,   # применены на этапе 0
                          autosome.only = FALSE,
                          verbose       = FALSE)
pruned_ids <- unlist(pruned, use.names = FALSE)
message(sprintf("LD-прореживание: из %d частых SNP осталось %d",
                sum(snp$structural), length(pruned_ids)))

# =============================================================================
# 3. Анализ главных компонент (PCA)
# =============================================================================
pca <- snpgdsPCA(gds, snp.id = pruned_ids, autosome.only = FALSE, maf = NaN, missing.rate = NaN,
                 num.thread = 2, verbose = FALSE)
var_pct <- 100 * pca$varprop                      # доля дисперсии каждой компоненты, %

pcs <- as.data.table(pca$eigenvect[, 1:6])
setnames(pcs, paste0("PC", 1:6))
pcs <- cbind(meta[match(pca$sample.id, sample)], pcs)

# Корреляция с глубиной покрытия внутри регионов: из обеих величин вычитаем
# средние по региону, чтобы различия между регионами не маскировали (и не
# имитировали) технический эффект
cor_within_region <- function(x, depth, region) {
  cor(x - ave(x, region), depth - ave(depth, region))
}

# Какую долю дисперсии каждой компоненты объясняет регион (R² дисперсионного анализа)
pca_anova <- rbindlist(lapply(paste0("PC", 1:6), function(pc) {
  fit_region  <- summary(lm(pcs[[pc]] ~ pcs$region))
  fit_subtype <- summary(lm(pcs[[pc]] ~ pcs$subtype))
  f <- fit_region$fstatistic
  data.table(Компонента = pc,
             `Доля дисперсии, %`  = round(var_pct[as.integer(sub("PC", "", pc))], 1),
             `R² (регион)`        = round(fit_region$r.squared, 2),
             `p (регион)`         = signif(pf(f[1], f[2], f[3], lower.tail = FALSE), 2),
             `R² (тип семян)`     = round(fit_subtype$r.squared, 2),
             `r с глубиной покрытия (внутри регионов)` =
               round(cor_within_region(pcs[[pc]], pcs$depth, pcs$region), 2))
}))
print(pca_anova)
save_table(pca_anova, "tab1_pca_anova")

pca_panel <- function(x, y) {
  ix <- as.integer(sub("PC", "", x)); iy <- as.integer(sub("PC", "", y))
  ggplot(pcs, aes(.data[[x]], .data[[y]], colour = region, shape = subtype)) +
    geom_point(size = 2.2, alpha = 0.85) +
    scale_colour_manual(values = REGION_COL, labels = REGION_NAME, name = "Регион") +
    scale_shape_manual(values = SUBTYPE_SHAPE, labels = c(desi = "дези", kabuli = "кабули"),
                       name = "Тип семян") +
    labs(x = sprintf("%s (%.1f %%)", x, var_pct[ix]), y = sprintf("%s (%.1f %%)", y, var_pct[iy]))
}
p_scree <- ggplot(data.table(pc = 1:10, v = var_pct[1:10]), aes(pc, v)) +
  geom_col(fill = "grey35") + scale_x_continuous(breaks = 1:10) +
  labs(x = "Главная компонента", y = "Доля дисперсии, %")
p_pca <- (pca_panel("PC1", "PC2") + pca_panel("PC3", "PC4") + p_scree) +
  plot_layout(guides = "collect", widths = c(1, 1, 0.7)) + plot_annotation(tag_levels = list(c("А", "Б", "В")))
save_plot(p_pca, "fig1_pca", width = 11, height = 3.9)

# ---- Для сравнения: PCA по исходным, нефильтрованным данным ------------------
# Показывает, что без фильтрации главные компоненты отражают в том числе
# технический фактор (глубину покрытия), а не только происхождение образцов.
gds_raw <- snpgdsOpen(PATH$gds_raw)
pca_raw <- snpgdsPCA(gds_raw, autosome.only = FALSE, maf = 0.05, missing.rate = 0.1,
                     num.thread = 2, verbose = FALSE)
snpgdsClose(gds_raw)
raw <- cbind(meta[match(pca_raw$sample.id, sample)],
             PC1 = pca_raw$eigenvect[, 1], PC2 = pca_raw$eigenvect[, 2])
raw_check <- data.table(
  Набор = c("Исходный VCF (170 тыс. сайтов)", sprintf("После фильтрации (%d SNP)", length(pruned_ids))),
  `Дисперсия PC1, %`        = round(c(100 * pca_raw$varprop[1], var_pct[1]), 1),
  `Дисперсия PC2, %`        = round(c(100 * pca_raw$varprop[2], var_pct[2]), 1),
  `|r| PC1 с глубиной (внутри регионов)` =
    round(abs(c(cor_within_region(raw$PC1, raw$depth, raw$region),
                cor_within_region(pcs$PC1, pcs$depth, pcs$region))), 2),
  `|r| PC2 с глубиной (внутри регионов)` =
    round(abs(c(cor_within_region(raw$PC2, raw$depth, raw$region),
                cor_within_region(pcs$PC2, pcs$depth, pcs$region))), 2),
  `R² PC1 ~ регион` = round(c(summary(lm(raw$PC1 ~ raw$region))$r.squared,
                              summary(lm(pcs$PC1 ~ pcs$region))$r.squared), 2)
)
print(raw_check)
save_table(raw_check, "tab1_pca_raw_vs_filtered")

# =============================================================================
# 4. ADMIXTURE-анализ (sNMF)
# =============================================================================
# Модель та же, что в ADMIXTURE/STRUCTURE: генотип каждого образца — смесь K
# предковых кластеров, Q[i, k] — доля генома образца i из кластера k.
# sNMF оценивает Q методом неотрицательной матричной факторизации и, в отличие
# от ADMIXTURE, не предполагает равновесия Харди–Вайнберга, что важно для
# самоопылителя. Выбор K — по кросс-энтропии (аналог CV error в ADMIXTURE).
snmf_dir <- "results/data/snmf"
unlink(snmf_dir, recursive = TRUE); dir.create(snmf_dir)
geno_file <- file.path(snmf_dir, "chickpea.geno")
geno_lea <- hap[, pruned_ids]
geno_lea[is.na(geno_lea)] <- 9L                    # 9 — код пропуска в формате .geno
write.geno(geno_lea, geno_file)

snmf_fit <- snmf(geno_file, K = 1:K_MAX, ploidy = 1, entropy = TRUE, repetitions = SNMF_REPS,
                 alpha = 100, project = "new", seed = SEED, CPU = 4)

# Кросс-энтропия по всем запускам
ce <- rbindlist(lapply(1:K_MAX, function(k)
  data.table(K = k, run = 1:SNMF_REPS, cross_entropy = as.numeric(cross.entropy(snmf_fit, K = k)))))
ce_summary <- ce[, .(`Средняя кросс-энтропия` = round(mean(cross_entropy), 4),
                     `Минимальная`            = round(min(cross_entropy), 4),
                     `Ст. отклонение`         = round(sd(cross_entropy), 4)), by = K]
print(ce_summary)
save_table(ce_summary, "tab1_snmf_cross_entropy")
K_BEST <- ce_summary[which.min(`Средняя кросс-энтропия`), K]
message("K с минимальной средней кросс-энтропией: ", K_BEST)

p_ce <- ggplot(ce, aes(factor(K), cross_entropy)) +
  geom_boxplot(outlier.size = 0.6, fill = "grey90") +
  labs(x = "Число предковых кластеров K", y = "Кросс-энтропия")

# Матрица Q лучшего запуска (с минимальной кросс-энтропией) для заданного K
get_q <- function(k) {
  best_run <- which.min(cross.entropy(snmf_fit, K = k))
  q <- Q(snmf_fit, K = k, run = best_run)
  colnames(q) <- paste0("Q", 1:k)
  q
}

# Порядок образцов на графике: по регионам, внутри региона — по доле первого
# кластера при K = 2 (чтобы картина была «гладкой»)
q2 <- get_q(2)
sample_order <- meta[, .(sample, region, q = q2[, 1])][order(region, q), sample]

CLUSTER_COL <- c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB", "#000000")

# Чтобы цвет кластера не «прыгал» между разными K, нумеруем кластеры при K по
# сходству с кластерами при K - 1 (жадное сопоставление по корреляции столбцов Q)
align_q <- function(q_new, q_old) {
  k_new <- ncol(q_new); k_old <- ncol(q_old)
  cc <- cor(q_old, q_new); order_new <- integer(0)
  for (i in 1:k_old) {
    cand <- setdiff(1:k_new, order_new)
    order_new <- c(order_new, cand[which.max(cc[i, cand])])
  }
  q_new[, c(order_new, setdiff(1:k_new, order_new)), drop = FALSE]
}
q_list <- list(); q_prev <- NULL
for (k in 2:5) {
  q <- get_q(k)
  if (!is.null(q_prev)) q <- align_q(q, q_prev)
  colnames(q) <- paste0("Q", 1:k)
  q_list[[as.character(k)]] <- q; q_prev <- q
}

q_long <- rbindlist(lapply(names(q_list), function(k) {
  q <- as.data.table(q_list[[k]])
  q[, `:=`(sample = meta$sample, region = meta$region)]
  out <- melt(q, id.vars = c("sample", "region"), variable.name = "cluster", value.name = "q")
  out[, K := paste0("K = ", k)]
}))
q_long[, sample := factor(sample, levels = sample_order)]

p_admix <- ggplot(q_long, aes(sample, q, fill = cluster)) +
  geom_col(width = 1) +
  facet_grid(K ~ region, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = CLUSTER_COL, guide = "none") +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
  labs(x = "Образцы (сгруппированы по регионам)", y = "Доля предкового кластера, Q") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.spacing.x = unit(0.15, "lines"), panel.spacing.y = unit(0.6, "lines"),
        panel.grid = element_blank())
save_plot(p_admix + p_ce + plot_layout(widths = c(3.2, 1)) +
            plot_annotation(tag_levels = list(c("А", "Б"))),
          "fig1_admixture", width = 11, height = 5.2)

# Средний состав регионов при K, выбранном для интерпретации
K_SHOW <- 4
q_show <- q_list[[as.character(K_SHOW)]]
region_q <- cbind(meta[, .(region)], q_show)[, lapply(.SD, function(x) round(mean(x), 2)), keyby = region]
region_q <- merge(meta[, .(n = .N), keyby = region], region_q)
print(region_q)
save_table(region_q, "tab1_admixture_region_means")

# Преобладающий кластер каждого образца и его связь с регионом и типом семян
dominant <- data.table(region = meta$region, subtype = meta$subtype,
                       cluster = paste0("Q", apply(q_show, 1, which.max)), q_max = apply(q_show, 1, max))
cluster_by_region <- dcast(dominant, region ~ cluster, fun.aggregate = length, value.var = "q_max")
cluster_by_subtype <- dcast(dominant, subtype ~ cluster, fun.aggregate = length, value.var = "q_max")
print(cluster_by_region); print(cluster_by_subtype)
save_table(cluster_by_region, "tab1_cluster_by_region")
save_table(cluster_by_subtype, "tab1_cluster_by_subtype")
# Случайно ли распределены кластеры по регионам: хи-квадрат с перестановками
cluster_test <- chisq.test(table(dominant$cluster, dominant$region), simulate.p.value = TRUE, B = 9999)
message(sprintf("Кластер ~ регион: хи-квадрат = %.1f, p = %.4f; доля образцов с Q >= 0.8: %.2f",
                cluster_test$statistic, cluster_test$p.value, mean(dominant$q_max >= 0.8)))
save_table(data.table(Показатель = c("Хи-квадрат (кластер x регион)", "p (9999 перестановок)",
                                    "Доля образцов с Q >= 0.8"),
                      Значение = c(round(cluster_test$statistic, 1), signif(cluster_test$p.value, 2),
                                   round(mean(dominant$q_max >= 0.8), 2))), "tab1_cluster_test")
# Корреляции главных компонент с долями кластеров
pc_q_cor <- round(cor(pcs[, .(PC1, PC2, PC3)], q_show), 2)
print(pc_q_cor)
save_table(as.data.table(pc_q_cor, keep.rownames = "Компонента"), "tab1_pc_q_correlation")

# ---- Согласованность PCA и ADMIXTURE -----------------------------------------
# Если оба метода видят одну и ту же структуру, координаты PCA линейно
# предсказываются коэффициентами Q. Считаем R² регрессии PC ~ Q.
agreement <- rbindlist(lapply(paste0("PC", 1:4), function(pc) {
  r2 <- sapply(2:5, function(k) summary(lm(pcs[[pc]] ~ q_list[[as.character(k)]][, -1]))$r.squared)
  data.table(Компонента = pc, t(round(r2, 2)))
}))
setnames(agreement, c("Компонента", paste0("R², K = ", 2:5)))
print(agreement)
save_table(agreement, "tab1_pca_admixture_agreement")

# PCA, раскрашенный коэффициентами примеси: наглядная проверка согласованности
pcs[, cluster := paste0("кластер ", apply(q_show, 1, which.max))]
pcs[, q_max := apply(q_show, 1, max)]
p_agree <- ggplot(pcs, aes(PC1, PC2, colour = cluster, alpha = q_max, shape = subtype)) +
  geom_point(size = 2.4) +
  scale_colour_manual(values = setNames(CLUSTER_COL[1:K_SHOW], paste0("кластер ", 1:K_SHOW)),
                      name = sprintf("Преобладающий\nкластер (K = %d)", K_SHOW)) +
  scale_alpha(range = c(0.35, 1), name = "Доля\nкластера") +
  scale_shape_manual(values = SUBTYPE_SHAPE, labels = c(desi = "дези", kabuli = "кабули"),
                     name = "Тип семян") +
  labs(x = sprintf("PC1 (%.1f %%)", var_pct[1]), y = sprintf("PC2 (%.1f %%)", var_pct[2]))
save_plot(p_agree, "fig1_pca_admixture", width = 6, height = 4)

# Сохраняем координаты и Q — пригодятся в презентации и на этапе 5
save_table(cbind(pcs[, .(sample, region, subtype, PC1, PC2, PC3, PC4)], round(q_show, 3)),
           "tab1_sample_pca_q")

# =============================================================================
# 5. Матрица родства
# =============================================================================
# IBS — доля совпадающих аллелей у пары образцов (identity by state).
ibs <- snpgdsIBS(gds, snp.id = pruned_ids, autosome.only = FALSE, maf = NaN, missing.rate = NaN,
                num.thread = 2, verbose = FALSE)$ibs
dimnames(ibs) <- list(meta$sample, meta$sample)
snpgdsClose(gds)

# Коэффициент родства бета (Weir & Goudet, 2017): насколько пара образцов более
# схожа, чем средняя пара в выборке:  beta_ij = (IBS_ij - IBS_средн) / (1 - IBS_средн).
# beta = 0 — «как в среднем», beta = 1 — генетически идентичные линии.
off_diag <- upper.tri(ibs)
ibs_mean <- mean(ibs[off_diag])
kin <- (ibs - ibs_mean) / (1 - ibs_mean)
saveRDS(list(ibs = ibs, kin = kin), "results/data/kinship.rds")

pairs <- data.table(i = row(ibs)[off_diag], j = col(ibs)[off_diag], ibs = ibs[off_diag], kin = kin[off_diag])
pairs[, `:=`(region_i = meta$region[i], region_j = meta$region[j])]
pairs[, type := ifelse(region_i == region_j, "внутри региона", "между регионами")]

kin_overall <- data.table(
  Показатель = c("Средняя доля совпадающих аллелей (IBS) по всем парам",
                 "Минимальная IBS", "Максимальная IBS",
                 "Доля пар с IBS >= 0.95 (почти идентичные линии), %",
                 sprintf("Доля пар с бета >= %.1f, %%", KIN_EDGE)),
  Значение = round(c(ibs_mean, min(pairs$ibs), max(pairs$ibs),
                     100 * mean(pairs$ibs >= 0.95), 100 * mean(pairs$kin >= KIN_EDGE)), 3)
)
print(kin_overall)
save_table(kin_overall, "tab1_kinship_overall")

# Среднее родство внутри каждого региона
kin_region <- pairs[region_i == region_j,
                    .(`Число пар` = .N, `Средняя IBS` = round(mean(ibs), 3),
                      `Среднее бета` = round(mean(kin), 3),
                      `Доля пар с бета >= 0.5, %` = round(100 * mean(kin >= KIN_EDGE), 1)),
                    keyby = .(Регион = region_i)]
kin_region <- rbind(kin_region,
                    pairs[region_i != region_j,
                          .(Регион = "между регионами", `Число пар` = .N,
                            `Средняя IBS` = round(mean(ibs), 3), `Среднее бета` = round(mean(kin), 3),
                            `Доля пар с бета >= 0.5, %` = round(100 * mean(kin >= KIN_EDGE), 1))])
print(kin_region)
save_table(kin_region, "tab1_kinship_by_region")

# ---- Тепловая карта ----------------------------------------------------------
# Образцы упорядочены по регионам, внутри региона — иерархической кластеризацией
heat_order <- unlist(lapply(REGIONS, function(r) {
  s <- meta[region == r, sample]
  s[hclust(as.dist(1 - ibs[s, s]), method = "average")$order]
}))
heat <- as.data.table(as.table(kin[heat_order, heat_order]))
setnames(heat, c("s1", "s2", "kin"))
heat[, `:=`(s1 = factor(s1, levels = heat_order), s2 = factor(s2, levels = heat_order))]
region_bounds <- cumsum(as.integer(table(meta$region)[REGIONS]))
region_mid    <- region_bounds - as.integer(table(meta$region)[REGIONS]) / 2

p_heat <- ggplot(heat, aes(as.integer(s1), as.integer(s2), fill = kin)) +
  geom_raster() +
  geom_vline(xintercept = head(region_bounds, -1) + 0.5, colour = "black", linewidth = 0.3) +
  geom_hline(yintercept = head(region_bounds, -1) + 0.5, colour = "black", linewidth = 0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       name = "Родство,\nбета") +
  scale_x_continuous(breaks = region_mid, labels = REGIONS, expand = c(0, 0)) +
  scale_y_continuous(breaks = region_mid, labels = REGIONS, expand = c(0, 0)) +
  coord_fixed() + labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank())

p_kin_hist <- ggplot(pairs, aes(kin, fill = type)) +
  geom_histogram(binwidth = 0.05, boundary = 0, position = "identity", alpha = 0.6) +
  geom_vline(xintercept = KIN_EDGE, linetype = "dashed") +
  scale_fill_manual(values = c("внутри региона" = "#B2182B", "между регионами" = "grey40"), name = NULL) +
  labs(x = "Коэффициент родства бета", y = "Число пар образцов") +
  theme(legend.position = "top")
save_plot(p_heat + p_kin_hist + plot_layout(widths = c(1.25, 1)) +
            plot_annotation(tag_levels = list(c("А", "Б"))),
          "fig1_kinship_heatmap", width = 10.5, height = 4.8)

# ---- Граф сети родства -------------------------------------------------------
# Вершины — образцы, ребро соединяет пару с бета >= KIN_EDGE (близкие родственники).
edges <- pairs[kin >= KIN_EDGE, .(from = meta$sample[i], to = meta$sample[j], weight = kin)]
net <- graph_from_data_frame(edges, directed = FALSE, vertices = meta[, .(sample, region, subtype)])
component_sizes <- sort(components(net)$csize, decreasing = TRUE)
message("Размеры крупнейших компонент графа: ", paste(head(component_sizes, 8), collapse = ", "))
net_stats <- data.table(
  Показатель = c("Число рёбер (пар с бета >= 0.5)",
                 "Доля рёбер внутри одного региона, %",
                 "Ожидаемая доля при случайном соединении, %",
                 "Коэффициент ассортативности по региону",
                 "Число образцов без близких родственников",
                 "Число компонент связности (включая одиночные вершины)"),
  Значение = round(c(ecount(net),
                     100 * mean(meta$region[match(edges$from, meta$sample)] ==
                                  meta$region[match(edges$to, meta$sample)]),
                     100 * mean(pairs$region_i == pairs$region_j),
                     assortativity_nominal(net, as.integer(V(net)$region)),
                     sum(degree(net) == 0),
                     components(net)$no), 2)
)
print(net_stats)
save_table(net_stats, "tab1_kinship_network")

set.seed(SEED)
layout_fr <- layout_with_fr(net, weights = E(net)$weight)
draw_network <- function() {
  par(mar = c(0, 0, 0, 0))
  plot(net, layout = layout_fr,
       vertex.color = REGION_COL[as.character(V(net)$region)],
       vertex.shape = ifelse(V(net)$subtype == "desi", "circle", "square"),
       vertex.size = 5, vertex.label = NA, vertex.frame.color = "grey20",
       edge.width = 0.3 + 2 * (E(net)$weight - KIN_EDGE), edge.color = adjustcolor("grey30", 0.5))
  legend("topleft", legend = REGION_NAME[REGIONS], pt.bg = REGION_COL[REGIONS], pch = 21,
         pt.cex = 1.4, bty = "n", cex = 0.8, title = "Регион", title.adj = 0)
  legend("bottomleft", legend = c("дези", "кабули"), pch = c(21, 22), pt.bg = "grey70",
         pt.cex = 1.4, bty = "n", cex = 0.8, title = "Тип семян", title.adj = 0)
}
cairo_pdf(file.path(PATH$fig, "fig1_kinship_network.pdf"), width = 8, height = 6); draw_network(); dev.off()
png(file.path(PATH$fig, "fig1_kinship_network.png"), width = 8, height = 6, units = "in", res = 200)
draw_network(); dev.off()
message("Рисунок сохранён: fig1_kinship_network")

# =============================================================================
# 6. Спектр частот аллелей и «бутылочное горлышко»
# =============================================================================
# После резкого сокращения численности редкие аллели теряются первыми, поэтому
# в спектре частот остаётся мало редких вариантов и относительно много вариантов
# средней частоты. Сравниваем наблюдаемый «свёрнутый» спектр (по частоте
# минорного аллеля) с ожиданием для популяции постоянного размера:
#   E[число сайтов с минорным аллелем у i линий]  ~  1/i + 1/(n - i).
# Чтобы у всех сайтов был одинаковый размер выборки, каждый сайт случайно
# прореживаем до N_SFS линий без пропусков.
sfs_folded <- function(h, n_proj) {
  counts <- apply(h, 2, function(x) {
    x <- x[!is.na(x)]
    if (length(x) < n_proj) return(NA_integer_)
    k <- sum(sample(x, n_proj))
    min(k, n_proj - k)
  })
  counts <- counts[!is.na(counts) & counts > 0]
  tabulate(counts, nbins = n_proj %/% 2)
}
sfs_expected <- function(n_proj, s_total) {
  i <- 1:(n_proj %/% 2)
  e <- 1 / i + 1 / (n_proj - i)
  if (n_proj %% 2 == 0) e[length(e)] <- e[length(e)] / 2
  s_total * e / sum(e)
}
sfs_table <- function(h, n_proj, label) {
  obs <- sfs_folded(h, n_proj)
  data.table(group = label, i = seq_along(obs), observed = obs, expected = sfs_expected(n_proj, sum(obs)))
}
# Общая выборка (структура завышает долю частых аллелей) и отдельно TUR —
# самый многочисленный регион из центра происхождения, без влияния структуры
sfs <- rbind(sfs_table(hap, 100, "Все образцы (прорежено до n = 100)"),
             sfs_table(hap[meta$region == "TUR", ], 24, "TUR (прорежено до n = 24)"))
sfs[, bin := cut(i / max(i), breaks = c(0, 0.1, 0.2, 0.4, 0.6, 0.8, 1),
                 labels = c("0–5", "5–10", "10–20", "20–30", "30–40", "40–50")), by = group]
sfs_binned <- sfs[, .(Наблюдается = as.numeric(sum(observed)), `Ожидается (нейтр.)` = round(sum(expected), 1)),
                  by = .(Группа = group, `MAF, %` = bin)]
print(sfs_binned)
save_table(sfs_binned, "tab1_sfs_folded")

p_sfs <- ggplot(melt(sfs_binned, id.vars = c("Группа", "MAF, %")),
                aes(`MAF, %`, value, fill = variable)) +
  geom_col(position = "dodge") + facet_wrap(~Группа, scales = "free_y") +
  scale_fill_manual(values = c("Наблюдается" = "#D55E00", "Ожидается (нейтр.)" = "grey60"), name = NULL) +
  labs(x = "Частота минорного аллеля, %", y = "Число SNP") +
  theme(legend.position = "top")
save_plot(p_sfs, "fig1_sfs", width = 8.5, height = 3.6)

message("Этап 1 завершён")
