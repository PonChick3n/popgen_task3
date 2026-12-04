# =============================================================================
# 02_structure_kinship.R - Этап 1. Структура популяции и родство
#
# Что делает скрипт:
#   1. Прореживает SNP по неравновесию по сцеплению (LD pruning).
#   2. Анализ главных компонент (PCA, пакет SNPRelate).
#   3. Анализ примеси предковых популяций по модели ADMIXTURE
#      (алгоритм sNMF, пакет LEA), выбор числа кластеров K.
#   4. Проверяет связь главных компонент и кластеров с техническими
#      показателями (глубина покрытия, доля пропусков) и с гаплотипами
#      блоков Ca4 и Ca1.
#   5. Матрица родства (IBS и коэффициент родства бета Вейра-Гуде),
#      тепловая карта и граф сети родства.
#
# Проверка на "бутылочное горлышко" (D Таджимы и затухание LD с блоками Ca4 и Ca1
# и без них) выполняется на этапах 2 и 3.
#
# Необходимые пакеты: data.table, ggplot2, patchwork, maps, igraph,
#                     SNPRelate, LEA
# Запуск: Rscript scripts/02_structure_kinship.R   (после 01_qc_filter.R)
# =============================================================================

source("scripts/00_config.R")
source("scripts/functions_popgen.R")
suppressPackageStartupMessages({
  library(SNPRelate)   # LD-прореживание, PCA, IBS
  library(LEA)         # sNMF - оценка коэффициентов примеси (аналог ADMIXTURE)
  library(igraph)      # граф родства
  library(patchwork)
  library(maps)        # контуры стран для карты
})

dat  <- readRDS(PATH$rds)
hap  <- dat$hap      # образцы x SNP: 0 - референсный аллель, 1 - альтернативный, NA - пропуск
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
# Тесно сцепленные SNP несут одну и ту же информацию и "перевешивают" отдельные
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

# Какую долю дисперсии каждой компоненты объясняет регион (R^2 дисперсионного анализа)
pca_anova <- rbindlist(lapply(paste0("PC", 1:6), function(pc) {
  fit_region  <- summary(lm(pcs[[pc]] ~ pcs$region))
  fit_subtype <- summary(lm(pcs[[pc]] ~ pcs$subtype))
  f <- fit_region$fstatistic
  data.table(Компонента = pc,
             `Доля дисперсии, %`  = round(var_pct[as.integer(sub("PC", "", pc))], 1),
             `R^2 (регион)`        = round(fit_region$r.squared, 2),
             `p (регион)`         = signif(pf(f[1], f[2], f[3], lower.tail = FALSE), 2),
             `R^2 (тип семян)`     = round(fit_subtype$r.squared, 2),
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

# =============================================================================
# 4. ADMIXTURE-анализ (sNMF)
# =============================================================================
# Модель та же, что в ADMIXTURE/STRUCTURE: генотип каждого образца - смесь K
# предковых кластеров, Q[i, k] - доля генома образца i из кластера k.
# sNMF оценивает Q методом неотрицательной матричной факторизации и, в отличие
# от ADMIXTURE, не предполагает равновесия Харди-Вайнберга, что важно для
# самоопылителя. Выбор K - по кросс-энтропии (аналог CV error в ADMIXTURE).
snmf_dir <- "results/data/snmf"
unlink(snmf_dir, recursive = TRUE); dir.create(snmf_dir)
geno_file <- file.path(snmf_dir, "chickpea.geno")
geno_lea <- hap[, pruned_ids]
geno_lea[is.na(geno_lea)] <- 9L                    # 9 - код пропуска в формате .geno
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

# Порядок образцов на графике: по регионам, внутри региона - по доле первого
# кластера при K = 2 (чтобы картина была "гладкой")
q2 <- get_q(2)
sample_order <- meta[, .(sample, region, q = q2[, 1])][order(region, q), sample]

CLUSTER_COL <- c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB", "#000000")

# Чтобы цвет кластера не "прыгал" между разными K, нумеруем кластеры при K по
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

# Преобладающий кластер каждого образца и его связь с регионом
dominant <- data.table(region = meta$region, subtype = meta$subtype,
                       cluster = paste0("Q", apply(q_show, 1, which.max)), q_max = apply(q_show, 1, max))
cluster_by_region <- dcast(dominant, region ~ cluster, fun.aggregate = length, value.var = "q_max")
print(cluster_by_region)
save_table(cluster_by_region, "tab1_cluster_by_region")
# То же по типу семян (дези и кабули)
cluster_by_subtype <- dcast(dominant, cluster ~ subtype, fun.aggregate = length, value.var = "q_max")
print(cluster_by_subtype)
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
# предсказываются коэффициентами Q. Считаем R^2 регрессии PC ~ Q.
agreement <- rbindlist(lapply(paste0("PC", 1:4), function(pc) {
  r2 <- sapply(2:5, function(k) summary(lm(pcs[[pc]] ~ q_list[[as.character(k)]][, -1]))$r.squared)
  data.table(Компонента = pc, t(round(r2, 2)))
}))
setnames(agreement, c("Компонента", paste0("R^2, K = ", 2:5)))
print(agreement)
save_table(agreement, "tab1_pca_admixture_agreement")

# Координаты PCA и доли кластеров Q для каждого образца
save_table(cbind(pcs[, .(sample, region, subtype, PC1, PC2, PC3, PC4)], round(q_show, 3)),
           "tab1_sample_pca_q")

# =============================================================================
# 5. Технические показатели и гаплотипы блоков Ca4 и Ca1
# =============================================================================
# Компонента или кластер могут отражать не происхождение образца, а качество
# его данных. Проверяем два показателя: среднюю глубину покрытия и долю
# пропусков образца среди отфильтрованных SNP (пропуски здесь - в основном
# замаскированные "гетерозиготы"). Корреляции считаем внутри регионов (после
# вычитания средних по региону); при расчёте p учитываем, что из каждой
# величины вычтено шесть средних.
cor_test_within_region <- function(x, y, region) {
  r  <- cor(x - ave(x, region), y - ave(y, region))
  df <- length(x) - nlevels(droplevels(region)) - 1
  c(r = r, p = 2 * pt(-abs(r) * sqrt(df / (1 - r^2)), df))
}
# Кластер без привязки к региону при K = 4 (зелёный на рисунке): тот, у которого
# наибольшая из средних долей по регионам самая низкая. Если он преобладает
# хотя бы в одном регионе, предположение нарушено - останавливаемся.
region_q_max <- sapply(as.data.table(q_show), function(q) max(tapply(q, meta$region, mean)))
NO_REGION <- names(which.min(region_q_max))
stopifnot(region_q_max[NO_REGION] < 0.5, !NO_REGION %in% dominant[, names(which.max(table(cluster))), by = region]$V1)
tech <- cbind(pcs[, .(sample, region, subtype, depth, miss = miss_filtered, PC1, PC2, PC3, PC4)],
              q_no_region = q_show[, NO_REGION], in_cluster = dominant$cluster == NO_REGION)
tech_cor <- rbindlist(lapply(c(paste0("PC", 1:4), "q_no_region"), function(v) {
  dp <- cor_test_within_region(tech[[v]], tech$depth, tech$region)
  ms <- cor_test_within_region(tech[[v]], tech$miss, tech$region)
  data.table(Величина = ifelse(v == "q_no_region", "Доля кластера без привязки к региону", v),
             `r с глубиной покрытия` = round(dp["r"], 2), `p (глубина)` = signif(dp["p"], 2),
             `r с долей пропусков` = round(ms["r"], 2), `p (пропуски)` = signif(ms["p"], 2))
}))
print(tech_cor)
save_table(tech_cor, "tab1_pc_technical")

# Гаплотипы блоков. В каждом блоке образцы делим на две группы иерархической
# кластеризацией по доле несовпадающих аллелей; гаплотип, более близкий к
# референсному геному (меньше альтернативных аллелей), называем "реф.",
# второй - "альт.". Различающими считаем SNP с разницей частот между группами > 0.8.
block_haplotypes <- function(chr_name) {
  x  <- hap[, in_blocks(snp$chr, snp$pos) & snp$chr == chr_name]
  x0 <- !is.na(x) & x == 0; x1 <- !is.na(x) & x == 1
  mismatch <- (x0 %*% t(x1) + x1 %*% t(x0)) / ((x0 | x1) %*% t(x0 | x1))
  grp <- cutree(hclust(as.dist(mismatch), method = "average"), 2)
  alt_freq <- sapply(1:2, function(g) colMeans(x[grp == g, ], na.rm = TRUE))
  ref_grp <- which.min(colMeans(alt_freq))
  distinct <- abs(alt_freq[, 1] - alt_freq[, 2]) > 0.8
  list(haplotype = ifelse(grp == ref_grp, "реф.", "альт."), n_snp = ncol(x), n_distinct = sum(distinct),
       miss_distinct = rowMeans(is.na(x[, distinct])))
}
hb <- lapply(setNames(HAPLO_BLOCKS$chr, HAPLO_BLOCKS$chr), block_haplotypes)
haplo_table <- rbindlist(lapply(names(hb), function(b) {
  d <- data.table(region = meta$region, haplotype = hb[[b]]$haplotype, miss = hb[[b]]$miss_distinct)
  out <- dcast(d, haplotype ~ region, fun.aggregate = length, value.var = "miss")
  cbind(Блок = b, `SNP в блоке` = hb[[b]]$n_snp, `Различающих SNP` = hb[[b]]$n_distinct,
        merge(d[, .(Образцов = .N, `Доля пропусков на различающих SNP` = round(mean(miss), 2)), keyby = haplotype],
              out, by = "haplotype"))
}))
setnames(haplo_table, "haplotype", "Гаплотип")
print(haplo_table)
save_table(haplo_table, "tab1_block_haplotypes")

# Чем отличаются образцы кластера без привязки к региону
tech[, combo := paste(hb$Ca4$haplotype, hb$Ca1$haplotype)]      # сочетание гаплотипов двух блоков
cluster_combo <- tech[in_cluster == TRUE, names(which.max(table(combo)))]

# Сводится ли кластер к блокам: те же сравнения по SNP вне блоков Ca4 и Ca1
outside_blocks <- !in_blocks(snp$chr, snp$pos)
hap_out <- hap[, outside_blocks]
tech[, `:=`(cluster = dominant$cluster, miss_out = rowMeans(is.na(hap_out)))]
# Доля референсных аллелей среди известных генотипов - по кластерам
ref_share <- sapply(split(seq_len(nrow(hap_out)), tech$cluster), function(i) mean(hap_out[i, ] == 0, na.rm = TRUE))
# F_ST (оценка Хадсона) между образцами кластера и остальными неэфиопскими
# образцами; Эфиопию не берём, чтобы её обособленность не влияла на оценку
not_eth <- meta$region != "ETH"
cnt_cl <- pop_counts(hap_out[not_eth, ], ifelse(tech$in_cluster[not_eth], "cluster", "other"))
fst_cluster <- fst_hudson(cnt_cl$k["cluster", ], cnt_cl$n["cluster", ], cnt_cl$k["other", ], cnt_cl$n["other", ])
# PCA по прореженным SNP без блоков: сохраняются ли компоненты
pruned_in_blocks <- in_blocks(snp$chr, snp$pos)[match(pruned_ids, snp$id)]
pca_out <- snpgdsPCA(gds, snp.id = pruned_ids[!pruned_in_blocks], autosome.only = FALSE, maf = NaN,
                     missing.rate = NaN, num.thread = 2, verbose = FALSE)
stopifnot(identical(pca_out$sample.id, pca$sample.id))
pc_out_cor <- abs(cor(pca$eigenvect[, 1:2], pca_out$eigenvect[, 1:2]))   # знак компоненты произволен
# SNP вне блоков, сцепленные с гаплотипами блоков (r^2 > 0.5 хотя бы с одним)
r2_to_blocks <- sapply(hb, function(b) cor(hap_out, as.integer(b$haplotype == "реф."), use = "pairwise.complete.obs")^2)
r2_haplo <- function(pc, b) summary(lm(tech[[pc]] ~ hb[[b]]$haplotype))$r.squared
cluster_tech <- data.table(
  Показатель = c("Образцов в кластере без привязки к региону",
                 "Средняя доля пропусков: кластер", "Средняя доля пропусков: остальные образцы",
                 "Средняя глубина покрытия: кластер", "Средняя глубина покрытия: остальные образцы",
                 sprintf("Образцов с сочетанием гаплотипов Ca4 %s и Ca1 %s",
                         strsplit(cluster_combo, " ")[[1]][1], strsplit(cluster_combo, " ")[[1]][2]),
                 "Из них в кластере", "Образцов кластера с другим сочетанием",
                 "R^2: PC1 ~ сочетание гаплотипов блоков", "R^2: PC2 ~ сочетание гаплотипов блоков",
                 "R^2: PC3 ~ сочетание гаплотипов блоков",
                 "R^2: PC1 ~ гаплотип блока Ca4", "R^2: PC1 ~ гаплотип блока Ca1",
                 "Прореженных SNP всего", "Из них в блоках Ca4 и Ca1",
                 "SNP вне блоков", "Из них с r^2 > 0.5 к гаплотипу одного из блоков",
                 "Доля пропусков вне блоков: кластер", "Доля пропусков вне блоков: остальные образцы",
                 paste0("Доля референсных аллелей вне блоков: ",
                        ifelse(names(ref_share) == NO_REGION, "кластер без привязки к региону",
                               paste("кластер", names(ref_share)))),
                 "F_ST вне блоков: кластер против остальных неэфиопских образцов",
                 "PCA без SNP блоков: |r| PC1 с исходной PC1", "PCA без SNP блоков: |r| PC2 с исходной PC2",
                 "PCA без SNP блоков: R^2 (регион) для PC1"),
  Значение = round(c(sum(tech$in_cluster),
                     tech[in_cluster == TRUE, mean(miss)], tech[in_cluster == FALSE, mean(miss)],
                     tech[in_cluster == TRUE, mean(depth)], tech[in_cluster == FALSE, mean(depth)],
                     sum(tech$combo == cluster_combo), tech[combo == cluster_combo, sum(in_cluster)],
                     tech[combo != cluster_combo, sum(in_cluster)],
                     sapply(c("PC1", "PC2", "PC3"), function(pc) summary(lm(tech[[pc]] ~ tech$combo))$r.squared),
                     r2_haplo("PC1", "Ca4"), r2_haplo("PC1", "Ca1"),
                     length(pruned_ids), sum(pruned_in_blocks),
                     sum(outside_blocks), sum(apply(r2_to_blocks, 1, max, na.rm = TRUE) > 0.5),
                     tech[in_cluster == TRUE, mean(miss_out)], tech[in_cluster == FALSE, mean(miss_out)],
                     ref_share, fst_cluster, pc_out_cor[1, 1], pc_out_cor[2, 2],
                     summary(lm(pca_out$eigenvect[, 1] ~ pcs$region))$r.squared), 3)
)
print(cluster_tech)
save_table(cluster_tech, "tab1_cluster_technical")

# =============================================================================
# 6. Матрица родства
# =============================================================================
# IBS - доля совпадающих аллелей у пары образцов (identity by state).
ibs <- snpgdsIBS(gds, snp.id = pruned_ids, autosome.only = FALSE, maf = NaN, missing.rate = NaN,
                num.thread = 2, verbose = FALSE)$ibs
dimnames(ibs) <- list(meta$sample, meta$sample)
snpgdsClose(gds)

# Коэффициент родства бета (Weir & Goudet, 2017): насколько пара образцов более
# схожа, чем средняя пара в выборке:  beta_ij = (IBS_ij - IBS_средн) / (1 - IBS_средн).
# beta = 0 - "как в среднем", beta = 1 - генетически идентичные линии.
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
# Образцы упорядочены по регионам, внутри региона - иерархической кластеризацией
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
# Вершины - образцы, ребро соединяет пару с бета >= KIN_EDGE (близкие родственники).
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

message("Этап 1 завершён")
