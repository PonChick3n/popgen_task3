# =============================================================================
# 06_migration_phylogeny.R — Этап 5. Миграция и филогения
#
# Что делает скрипт:
#   1. f3-статистика: тест на смешанное происхождение каждой популяции.
#   2. f4-статистика: тест древовидности для четвёрок популяций.
#   3. ABBA-BABA (статистика D Паттерсона): тест на интрогрессию; предковым
#      считается аллель, преобладающий в TUR.
#   4. Тест Мантеля на изоляцию расстоянием.
#   5. Филогенетическое дерево максимального правдоподобия с двухпараметрической
#      моделью Кимуры (K80/K2P) и бутстреп-поддержкой.
#
# Необходимые пакеты: data.table, ggplot2, patchwork, ggrepel, geosphere, vegan,
#                     ape, phangorn
# Запуск: Rscript scripts/06_migration_phylogeny.R   (после этапов 0–2)
# =============================================================================

source("scripts/00_config.R")
source("scripts/functions_popgen.R")
suppressPackageStartupMessages({
  library(geosphere)   # расстояния по поверхности Земли
  library(vegan)       # тест Мантеля
  library(ape)         # работа с деревьями
  library(phangorn)    # максимальное правдоподобие
  library(patchwork)
  library(ggrepel)
})

dat  <- readRDS(PATH$rds)
hap  <- dat$hap
snp  <- dat$snp
meta <- dat$meta
set.seed(SEED)

# ---- Параметры --------------------------------------------------------------
REF_POP    <- "TUR"    # прокси предкового состояния для ABBA-BABA
MIN_LINES  <- 8        # минимум линий с генотипом в популяции на сайте
N_PERM     <- 9999     # число перестановок в тесте Мантеля
N_BOOT     <- 200      # число бутстреп-повторов для дерева
Z_CRIT     <- 3        # порог |Z| для f- и D-статистик

cnt   <- pop_counts(hap, meta$region)
block <- make_blocks(snp$chr, snp$pos)         # блоки по 5 млн п.н. для складного ножа
p <- cnt$p; n <- cnt$n
p[n < MIN_LINES] <- NA                         # не используем сайты с малым числом линий

# =============================================================================
# 1. f3-статистика
# =============================================================================
# f3(C; A, B) = E[(c - a)(c - b)], где a, b, c — частоты аллеля в популяциях.
# Если C — потомок смешения популяций, родственных A и B, частота c лежит между
# a и b и f3 < 0. Значимо отрицательное f3 (Z < -3) — доказательство примеси.
# Положительное f3 примеси не исключает: его даёт и сильный дрейф в C.
# Поправка на конечную выборку: вычитаем c(1 - c) / (n_C - 1).
f3_test <- function(target, a, b) {
  term <- (p[target, ] - p[a, ]) * (p[target, ] - p[b, ]) -
    p[target, ] * (1 - p[target, ]) / (n[target, ] - 1)
  jk <- block_jackknife(term, block = block)
  data.table(target = target, source1 = a, source2 = b, f3 = jk["estimate"], se = jk["se"], z = jk["z"])
}
f3 <- rbindlist(lapply(REGIONS, function(target) {
  src <- combn(setdiff(REGIONS, target), 2)
  rbindlist(lapply(seq_len(ncol(src)), function(i) f3_test(target, src[1, i], src[2, i])))
}))
f3[, p_value := pnorm(z)]                      # односторонний тест: f3 < 0
setorder(f3, z)
f3_table <- f3[, .(`Популяция C` = target, `Источник A` = source1, `Источник B` = source2,
                   f3 = round(f3, 4), `Ст. ошибка` = round(se, 4), Z = round(z, 2),
                   `p (f3 < 0)` = signif(p_value, 2))]
print(head(f3_table, 12))
save_table(f3_table, "tab5_f3")

# Для каждой популяции — самое отрицательное f3
f3_min <- f3[, .SD[1], by = target][match(REGIONS, target)]
save_table(f3_min[, .(`Популяция C` = target, `Источник A` = source1, `Источник B` = source2,
                      `f3 мин.` = round(f3, 4), Z = round(z, 2), `p (f3 < 0)` = signif(p_value, 2))],
           "tab5_f3_min")

# =============================================================================
# 2. f4-статистика
# =============================================================================
# f4(A, B; C, D) = E[(a - b)(c - d)]. Если родословная четырёх популяций —
# дерево ((A, B), (C, D)) без потока генов между парами, то f4 = 0.
# Значимое отклонение (|Z| > 3) означает, что такое дерево неверно: либо
# топология другая, либо между ветвями был обмен генами.
f4_test <- function(a, b, c, d) {
  term <- (p[a, ] - p[b, ]) * (p[c, ] - p[d, ])
  jk <- block_jackknife(term, block = block)
  data.table(A = a, B = b, C = c, D = d, f4 = jk["estimate"], se = jk["se"], z = jk["z"])
}
# Для каждой четвёрки популяций есть три способа разбить её на две пары
quartets <- combn(REGIONS, 4)
f4 <- rbindlist(lapply(seq_len(ncol(quartets)), function(i) {
  q <- quartets[, i]
  out <- rbind(f4_test(q[1], q[2], q[3], q[4]), f4_test(q[1], q[3], q[2], q[4]), f4_test(q[1], q[4], q[2], q[3]))
  out[, quartet := paste(q, collapse = ",")]
  out
}))
f4[, p_value := 2 * pnorm(-abs(z))]
# Для четвёрки: наилучшее дерево — разбиение с минимальным |Z|; если даже оно
# значимо отличается от нуля, четвёрка не описывается деревом (есть примесь)
f4[, best := abs(z) == min(abs(z)), by = quartet]
f4_table <- f4[, .(Четвёрка = quartet, `f4(A,B;C,D)` = sprintf("(%s,%s;%s,%s)", A, B, C, D),
                   f4 = round(f4, 4), `Ст. ошибка` = round(se, 4), Z = round(z, 2),
                   p = signif(p_value, 2), `Лучшее дерево` = ifelse(best, "да", ""))]
save_table(f4_table, "tab5_f4_all")
f4_best <- f4[best == TRUE][order(-abs(z))]
f4_best_table <- f4_best[, .(Четвёрка = quartet, `Лучшее дерево` = sprintf("((%s,%s),(%s,%s))", A, B, C, D),
                             f4 = round(f4, 4), Z = round(z, 2), p = signif(p_value, 2),
                             Вывод = ifelse(abs(z) > Z_CRIT, "дерево отвергается", "согласуется с деревом"))]
print(f4_best_table)
save_table(f4_best_table, "tab5_f4_best")

# Целевые тесты. PCA, ADMIXTURE и F_ST показывают два генофонда: западный
# (MOR, TUR, LEB) и восточный (UZB, IND). Проверяем, (а) согласуются ли с этим
# делением четвёрки без Эфиопии и (б) к какой ветви ближе Эфиопия:
# f4(X, ETH; UZB, IND) > 0 означает, что ETH разделяет больше дрейфа с IND,
# а X — с UZB, чем ожидается, если UZB и IND — сестринские популяции.
f4_selected <- rbind(
  f4_test("MOR", "TUR", "UZB", "IND"), f4_test("MOR", "LEB", "UZB", "IND"), f4_test("TUR", "LEB", "UZB", "IND"),
  f4_test("MOR", "TUR", "ETH", "IND"),
  f4_test("TUR", "ETH", "UZB", "IND"), f4_test("MOR", "ETH", "UZB", "IND"), f4_test("LEB", "ETH", "UZB", "IND"),
  f4_test("TUR", "ETH", "LEB", "IND")
)
f4_selected[, p_value := 2 * pnorm(-abs(z))]
f4_selected_table <- f4_selected[, .(`f4(A,B;C,D)` = sprintf("(%s,%s;%s,%s)", A, B, C, D), f4 = round(f4, 4),
                                     `Ст. ошибка` = round(se, 4), Z = round(z, 2), p = signif(p_value, 2))]
print(f4_selected_table)
save_table(f4_selected_table, "tab5_f4_selected")

# =============================================================================
# 3. ABBA-BABA (статистика D)
# =============================================================================
# Для тройки популяций с деревом ((P1, P2), P3) и предковым аллелем A считаем
# сайты, где производный аллель B есть у P3 и только у одной из сестринских
# популяций: ABBA (у P2 и P3) и BABA (у P1 и P3). Без потока генов они
# возникают одинаково часто (неполная сортировка линий), поэтому
#   D = (ABBA - BABA) / (ABBA + BABA) = 0.
# D > 0 — избыток общих аллелей у P2 и P3 (поток генов между ними).
# Частотный вариант: ABBA = (1 - p1)·p2·p3,  BABA = p1·(1 - p2)·p3,
# где p — частота производного аллеля. Предковым считаем аллель, преобладающий
# в TUR (как в H-тесте), поэтому TUR в тройки не входит.
p_ref <- cnt$p[REF_POP, ]
polarised <- cnt$n[REF_POP, ] >= 12 & p_ref != 0.5
derived <- p                                                   # частоты производного аллеля
derived[, p_ref > 0.5] <- 1 - derived[, p_ref > 0.5]
derived[, !polarised] <- NA

d_test <- function(p1, p2, p3) {
  abba <- (1 - derived[p1, ]) * derived[p2, ] * derived[p3, ]
  baba <- derived[p1, ] * (1 - derived[p2, ]) * derived[p3, ]
  bbaa <- derived[p1, ] * derived[p2, ] * (1 - derived[p3, ])
  jk <- block_jackknife(abba - baba, abba + baba, block)
  data.table(P1 = p1, P2 = p2, P3 = p3, BBAA = sum(bbaa, na.rm = TRUE), ABBA = sum(abba, na.rm = TRUE),
             BABA = sum(baba, na.rm = TRUE), D = jk["estimate"], se = jk["se"], z = jk["z"])
}
# Для каждой тройки перебираем три возможных дерева и берём то, где сестринские
# P1 и P2 делят больше всего производных аллелей (максимум BBAA); P1 и P2
# упорядочиваем так, чтобы D >= 0 (как в программе Dsuite).
trios <- combn(setdiff(REGIONS, REF_POP), 3)
abba_baba <- rbindlist(lapply(seq_len(ncol(trios)), function(i) {
  t3 <- trios[, i]
  variants <- rbind(d_test(t3[1], t3[2], t3[3]), d_test(t3[1], t3[3], t3[2]), d_test(t3[2], t3[3], t3[1]))
  best <- variants[which.max(BBAA)]
  if (best$D < 0) best <- d_test(best$P2, best$P1, best$P3)
  best
}))
abba_baba[, p_value := 2 * pnorm(-abs(z))]
# Контроль без поляризации аллелей: f4(P1, P2; TUR, P3) сравнивает те же
# популяции, но TUR входит в тест как обычная популяция, а не как «предок».
abba_baba[, f4_z := mapply(function(a, b, c) f4_test(a, b, REF_POP, c)$z, P1, P2, P3)]
setorder(abba_baba, -z)
abba_table <- abba_baba[, .(P1, P2, P3, BBAA = round(BBAA, 1), ABBA = round(ABBA, 1), BABA = round(BABA, 1),
                            D = round(D, 3), `Ст. ошибка` = round(se, 3), Z = round(z, 2),
                            p = signif(p_value, 2), `Z для f4(P1,P2;TUR,P3)` = round(f4_z, 2))]
print(abba_table)
save_table(abba_table, "tab5_abba_baba")

# =============================================================================
# 4. Тест Мантеля на изоляцию расстоянием
# =============================================================================
# Изоляция расстоянием: чем дальше друг от друга собраны образцы, тем сильнее
# они различаются генетически. Тест Мантеля — корреляция между матрицами
# генетических и географических расстояний; значимость оценивается
# перестановками строк и столбцов одной из матриц.
kinship <- readRDS("results/data/kinship.rds")
gen_dist <- 1 - kinship$ibs                                   # генетическое расстояние = 1 - IBS
geo_dist <- distm(as.matrix(meta[, .(lon, lat)]), fun = distHaversine) / 1000   # км
dimnames(geo_dist) <- dimnames(gen_dist)

mantel_run <- function(keep, label) {
  m <- mantel(as.dist(geo_dist[keep, keep]), as.dist(gen_dist[keep, keep]),
              method = "pearson", permutations = N_PERM)
  data.table(`Набор образцов` = label, `Число образцов` = sum(keep),
             `r Мантеля` = round(m$statistic, 3), p = signif(m$signif, 2))
}
no_eth <- meta$region != "ETH"
mantel_table <- rbind(
  mantel_run(rep(TRUE, nrow(meta)), "Все образцы"),
  mantel_run(no_eth, "Без Эфиопии"),
  # внутри одного региона — проверка изоляции расстоянием в малом масштабе
  rbindlist(lapply(c("TUR", "MOR", "UZB"), function(r) mantel_run(meta$region == r, paste("Только", r))))
)

# Уровень популяций: по модели «ступенчатых камней» F_ST / (1 - F_ST) линейно
# растёт с расстоянием. Расстояния — между географическими центрами регионов.
fst_pairs <- readRDS("results/data/fst_pairs.rds")
centroid <- meta[, .(lon = mean(lon), lat = mean(lat)), keyby = region]
fst_pairs[, km := mapply(function(a, b) distHaversine(centroid[region == a, .(lon, lat)],
                                                      centroid[region == b, .(lon, lat)]) / 1000, pop1, pop2)]
fst_pairs[, fst_lin := fst / (1 - fst)]
to_matrix <- function(value) {
  m <- matrix(0, 6, 6, dimnames = list(REGIONS, REGIONS))
  for (i in seq_len(nrow(fst_pairs))) m[fst_pairs$pop1[i], fst_pairs$pop2[i]] <- m[fst_pairs$pop2[i], fst_pairs$pop1[i]] <- value[i]
  m
}
m_pop <- mantel(as.dist(to_matrix(fst_pairs$km)), as.dist(to_matrix(fst_pairs$fst_lin)), permutations = 719)
no_eth_pop <- setdiff(REGIONS, "ETH")
m_pop_no_eth <- mantel(as.dist(to_matrix(fst_pairs$km)[no_eth_pop, no_eth_pop]),
                       as.dist(to_matrix(fst_pairs$fst_lin)[no_eth_pop, no_eth_pop]), permutations = 119)
mantel_table <- rbind(mantel_table,
  data.table(`Набор образцов` = "Популяции: F_ST/(1-F_ST) ~ км (6 регионов)", `Число образцов` = 6,
             `r Мантеля` = round(m_pop$statistic, 3), p = signif(m_pop$signif, 2)),
  data.table(`Набор образцов` = "Популяции без Эфиопии (5 регионов)", `Число образцов` = 5,
             `r Мантеля` = round(m_pop_no_eth$statistic, 3), p = signif(m_pop_no_eth$signif, 2)))
print(mantel_table)
save_table(mantel_table, "tab5_mantel")

# Графики: пары образцов и пары популяций
upper <- upper.tri(gen_dist)
ibd <- data.table(km = geo_dist[upper], gen = gen_dist[upper],
                  eth = (meta$region[row(gen_dist)[upper]] == "ETH") != (meta$region[col(gen_dist)[upper]] == "ETH"),
                  both_eth = meta$region[row(gen_dist)[upper]] == "ETH" & meta$region[col(gen_dist)[upper]] == "ETH")
ibd[, group := ifelse(both_eth, "обе линии из Эфиопии", ifelse(eth, "Эфиопия — другой регион", "остальные пары"))]
p_ibd <- ggplot(ibd, aes(km, gen)) +
  geom_point(aes(colour = group), size = 0.4, alpha = 0.35) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
  scale_colour_manual(values = c("обе линии из Эфиопии" = "#D55E00", "Эфиопия — другой регион" = "#E69F00",
                                 "остальные пары" = "grey45"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Географическое расстояние, км", y = "Генетическое расстояние (1 − IBS)") +
  theme(legend.position = "top")
fst_pairs[, label := paste(pop1, pop2, sep = "–")]
p_ibd_pop <- ggplot(fst_pairs, aes(km, fst_lin)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
  geom_point(aes(colour = pop1 == "ETH" | pop2 == "ETH"), size = 2) +
  geom_text_repel(aes(label = label), size = 2.7) +
  scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "grey30"), guide = "none") +
  labs(x = "Расстояние между центрами регионов, км", y = expression(F[ST] / (1 - F[ST])))
save_plot(p_ibd + p_ibd_pop + plot_annotation(tag_levels = list(c("А", "Б"))), "fig5_mantel", width = 10.5, height = 4.4)

# =============================================================================
# 5. Дерево максимального правдоподобия (модель Кимуры K80)
# =============================================================================
# Модель K80 (K2P) различает два типа замен: транзиции (A<->G, C<->T) и
# трансверсии, с одним параметром каппа — их отношением; частоты нуклеотидов
# равны. Выравнивание — «склейка» всех SNP: для каждого образца берём
# референсный или альтернативный нуклеотид, пропуск кодируем как N.
bases <- ifelse(is.na(hap), "n", ifelse(hap == 0, rep(tolower(snp$ref), each = nrow(hap)),
                                        rep(tolower(snp$alt), each = nrow(hap))))
dimnames(bases) <- list(meta$sample, snp$id)
alignment <- phyDat(bases, type = "DNA")

# Доля транзиций среди SNP — простая проверка осмысленности модели
transitions <- paste(snp$ref, snp$alt) %in% c("A G", "G A", "C T", "T C")
message(sprintf("Транзиций %d, трансверсий %d (Ts/Tv = %.2f)", sum(transitions), sum(!transitions),
                sum(transitions) / sum(!transitions)))

# Стартовое дерево: метод ближайшего соседа (NJ) по расстояниям K80
k80_dist   <- dist.dna(as.DNAbin(alignment), model = "K80", pairwise.deletion = TRUE)
start_tree <- NJ(k80_dist)
fit_start  <- pml(start_tree, alignment)
# Оптимизация правдоподобия: длины ветвей, каппа и топология (перестановки NNI)
fit_k80 <- optim.pml(fit_start, model = "K80", optNni = TRUE, optEdge = TRUE, optQ = TRUE,
                     rearrangement = "NNI", control = pml.control(trace = 0))
# Для сравнения — модель Джукса–Кантора (все замены равновероятны)
fit_jc <- optim.pml(pml(start_tree, alignment), model = "JC", optNni = TRUE,
                    rearrangement = "NNI", control = pml.control(trace = 0))
kappa <- fit_k80$Q[2] / fit_k80$Q[1]          # отношение скоростей транзиций и трансверсий

# Бутстреп: повторное построение дерева по случайным выборкам сайтов.
# Генератор L'Ecuyer нужен, чтобы параллельные вычисления были воспроизводимыми.
RNGkind("L'Ecuyer-CMRG"); set.seed(SEED)
boot_trees <- bootstrap.pml(fit_k80, bs = N_BOOT, optNni = TRUE, multicore = TRUE, mc.cores = 8,
                            control = pml.control(trace = 0))
ml_tree <- midpoint(fit_k80$tree)             # корень в середине самого длинного пути
ml_tree <- plotBS(ml_tree, boot_trees, type = "none")          # подписи узлов = доля повторов с этой кладой
ml_tree$node.label <- round(100 * as.numeric(ml_tree$node.label))   # переводим в проценты
write.tree(ml_tree, "results/data/ml_tree_K80.nwk")

tip_region <- meta$region[match(ml_tree$tip.label, meta$sample)]
# Монофилия регионов и поддержка клады
monophyly <- rbindlist(lapply(REGIONS, function(r) {
  tips <- ml_tree$tip.label[tip_region == r]
  mono <- is.monophyletic(ml_tree, tips)
  # самая большая клада, состоящая только из образцов региона
  clade_sizes <- sapply(prop.part(ml_tree), function(cl) {
    reg <- tip_region[cl]
    if (all(reg == r)) length(cl) else 0L
  })
  best <- which.max(clade_sizes)
  data.table(Регион = r, `Число образцов` = length(tips), `Монофилия` = ifelse(mono, "да", "нет"),
             `Наибольшая «чистая» клада` = max(clade_sizes),
             `Её бутстреп-поддержка, %` = suppressWarnings(as.numeric(ml_tree$node.label[best])))
}))
print(monophyly)
save_table(monophyly, "tab5_tree_monophyly")

tree_stats <- data.table(
  Показатель = c("Число образцов", "Число SNP в выравнивании", "Ts/Tv среди SNP",
                 "Каппа (оценка ML)", "lnL (K80)", "lnL (JC69)", "AIC (K80)", "AIC (JC69)",
                 "Число бутстреп-повторов", "Доля узлов с поддержкой >= 70 %"),
  Значение = c(length(ml_tree$tip.label), ncol(hap), round(sum(transitions) / sum(!transitions), 2),
               round(kappa, 2), round(fit_k80$logLik, 1), round(fit_jc$logLik, 1),
               round(AIC(fit_k80), 1), round(AIC(fit_jc), 1), N_BOOT,
               round(mean(as.numeric(ml_tree$node.label) >= 70, na.rm = TRUE), 2))
)
print(tree_stats)
save_table(tree_stats, "tab5_tree_stats")

draw_tree <- function() {
  par(mar = c(0.5, 0.5, 0.5, 0.5))
  plot(ml_tree, type = "fan", show.tip.label = FALSE, edge.width = 0.7, no.margin = TRUE)
  tiplabels(pch = ifelse(meta$subtype[match(ml_tree$tip.label, meta$sample)] == "desi", 21, 24),
            bg = REGION_COL[as.character(tip_region)], cex = 0.9, lwd = 0.4)
  support <- suppressWarnings(as.numeric(ml_tree$node.label))
  strong <- which(!is.na(support) & support >= 70)
  nodelabels(node = strong + Ntip(ml_tree), pch = 16, col = "black", cex = 0.45)
  add.scale.bar(cex = 0.7)
  legend("topleft", legend = REGION_NAME[REGIONS], pt.bg = REGION_COL[REGIONS], pch = 21, pt.cex = 1.3,
         bty = "n", cex = 0.75, title = "Регион", title.adj = 0)
  legend("bottomleft", legend = c("дези", "кабули", "бутстреп ≥ 70 %"), pch = c(21, 24, 16),
         pt.bg = "grey70", pt.cex = c(1.2, 1.2, 0.7), bty = "n", cex = 0.75)
}
cairo_pdf(file.path(PATH$fig, "fig5_ml_tree.pdf"), width = 8, height = 7.5); draw_tree(); dev.off()
png(file.path(PATH$fig, "fig5_ml_tree.png"), width = 8, height = 7.5, units = "in", res = 200); draw_tree(); dev.off()
message("Рисунок сохранён: fig5_ml_tree")

message("Этап 5 завершён")
