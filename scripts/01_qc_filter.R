# =============================================================================
# 01_qc_filter.R — Этап 0. Контроль качества и фильтрация SNP
#
# Что делает скрипт:
#   1. Читает метаданные и приводит названия образцов к названиям в VCF.
#   2. Переводит VCF в формат GDS (SNPRelate) и считает статистики качества
#      по сайтам и образцам: долю пропусков, гетерозиготность, коэффициент
#      инбридинга F.
#   3. Показывает, что подавляющая часть «гетерозигот» — артефакт паралогов
#      (нут — самоопылитель, гетерозигот в нём почти не должно быть).
#   4. Фильтрует данные и сохраняет два набора SNP:
#        * «полный»      — для оценок разнообразия, LD и тестов нейтральности;
#        * «структурный» — частые SNP (MAF >= 0.05) для PCA, ADMIXTURE и родства.
#
# Необходимые пакеты: data.table, ggplot2, patchwork, readxl, vcfR,
#                     gdsfmt, SNPRelate
# Запуск: Rscript scripts/01_qc_filter.R
# =============================================================================

source("scripts/00_config.R")
source("scripts/functions_popgen.R")   # F_ST для проверки чувствительности фильтра
suppressPackageStartupMessages({
  library(readxl)      # чтение .xlsx
  library(vcfR)        # чтение VCF вместе с глубиной покрытия аллелей
  library(gdsfmt)      # формат GDS
  library(SNPRelate)   # перевод VCF -> GDS, работа с генотипами
  library(patchwork)   # компоновка графиков
})

# ---- Параметры фильтрации ---------------------------------------------------
MIN_QUAL      <- 30     # минимальное качество варианта (QUAL)
MIN_CALL_RATE <- 0.70   # минимальная доля образцов с гомозиготным генотипом
MIN_MAF       <- 0.05   # порог частоты минорного аллеля для «структурного» набора
SELFING_RATE  <- 0.98   # доля самоопыления у нута (перекрёстное опыление < 2 %)

# =============================================================================
# 1. Метаданные образцов
# =============================================================================
meta <- as.data.table(read_excel(PATH$meta))
setnames(meta, c("seq_id", "location", "region", "subtype", "lon", "lat"))

# В таблице образцы названы vir_0021, а в VCF — просто 21: убираем префикс и нули
meta[, sample := as.character(as.integer(sub("vir_", "", seq_id)))]
# В таблице Эфиопия записана как ETHI, в задании — ETH
meta[region == "ETHI", region := "ETH"]
meta[, region := factor(region, levels = REGIONS)]

# =============================================================================
# 2. VCF -> GDS и чтение генотипов
# =============================================================================
if (!file.exists(PATH$gds_raw)) {
  snpgdsVCF2GDS(PATH$vcf, PATH$gds_raw, method = "biallelic.only", verbose = FALSE)
}
gds <- snpgdsOpen(PATH$gds_raw)

# Генотипы SNPRelate: число копий референсного аллеля (2 = 0/0, 1 = 0/1, 0 = 1/1)
geno <- snpgdsGetGeno(gds, verbose = FALSE)            # строки — образцы, столбцы — сайты
rownames(geno) <- read.gdsn(index.gdsn(gds, "sample.id"))

alleles <- tstrsplit(read.gdsn(index.gdsn(gds, "snp.allele")), "/", fixed = TRUE)
snp <- data.table(
  genbank = read.gdsn(index.gdsn(gds, "snp.chromosome")),
  pos     = read.gdsn(index.gdsn(gds, "snp.position")),
  ref     = alleles[[1]],
  alt     = alleles[[2]],
  qual    = read.gdsn(index.gdsn(gds, "snp.annot/qual"))
)
snp[, chr := CHROM$chr[match(genbank, CHROM$genbank)]]
snpgdsClose(gds)

# Проверяем, что все образцы VCF есть в метаданных, и ставим их в порядке VCF
stopifnot(setequal(rownames(geno), meta$sample))
meta <- meta[match(rownames(geno), sample)]

n_samples <- nrow(geno)
message(sprintf("Исходные данные: %d образцов, %d биаллельных SNP", n_samples, ncol(geno)))

# =============================================================================
# 3. Статистики качества по сайтам
# =============================================================================
n_ref_hom <- colSums(geno == 2, na.rm = TRUE)   # гомозиготы по референсному аллелю
n_het     <- colSums(geno == 1, na.rm = TRUE)   # гетерозиготы
n_alt_hom <- colSums(geno == 0, na.rm = TRUE)   # гомозиготы по альтернативному аллелю
n_called  <- n_ref_hom + n_het + n_alt_hom

snp[, `:=`(
  n_ref_hom = n_ref_hom, n_het = n_het, n_alt_hom = n_alt_hom,
  miss      = 1 - n_called / n_samples,                 # доля пропусков
  h_obs     = n_het / n_called                          # наблюдаемая гетерозиготность
)]
snp[, p_alt := (2 * n_alt_hom + n_het) / (2 * (n_ref_hom + n_het + n_alt_hom))]
snp[, h_exp := 2 * p_alt * (1 - p_alt)]                 # ожидаемая гетерозиготность (ХВ)
snp[, f_is  := ifelse(h_exp > 0, 1 - h_obs / h_exp, NA_real_)]   # F = 1 - Ho/He

# Ожидаемый равновесный F при доле самоопыления S:  F = S / (2 - S)
f_selfing <- SELFING_RATE / (2 - SELFING_RATE)

qc_summary <- data.table(
  Показатель = c("Всего сайтов",
                 "Доля гетерозиготных генотипов",
                 "Сайты с избытком гетерозигот (F < 0)",
                 "Сайты вообще без гомозигот по альтернативному аллелю",
                 "Сайты с F >= 0.5",
                 "Ожидаемый F при самоопылении 98 %"),
  Значение = c(nrow(snp),
               round(sum(n_het) / sum(n_called), 3),
               sum(snp$f_is < 0, na.rm = TRUE),
               sum(snp$n_alt_hom == 0),
               sum(snp$f_is >= 0.5, na.rm = TRUE),
               round(f_selfing, 3))
)
print(qc_summary)
save_table(qc_summary, "tab0_qc_summary")

# =============================================================================
# 4. Баланс аллелей в гетерозиготах (по глубине покрытия AD)
# =============================================================================
# У настоящей гетерозиготы риды двух аллелей делятся примерно 50/50. Если доля
# альтернативных ридов заметно меньше 0.5, «гетерозигота» — это примесь ридов
# из похожей копии участка генома (паралога). Для диагностики достаточно
# первых 20 000 сайтов VCF.
vcf_part <- read.vcfR(PATH$vcf, nrows = 20000, verbose = FALSE)
gt_part  <- extract.gt(vcf_part, element = "GT")
ad_part  <- extract.gt(vcf_part, element = "AD")
dp_part  <- extract.gt(vcf_part, element = "DP", as.numeric = TRUE)

ad_ref <- matrix(as.numeric(sub(",.*", "", ad_part)), nrow = nrow(ad_part))
ad_alt <- matrix(as.numeric(sub(".*,", "", ad_part)), nrow = nrow(ad_part))
alt_fraction <- ad_alt / (ad_ref + ad_alt)
enough_reads <- (ad_ref + ad_alt) >= 20          # берём только хорошо покрытые генотипы

balance <- rbind(
  data.table(genotype = "0/0", alt_fraction = alt_fraction[gt_part == "0/0" & enough_reads]),
  data.table(genotype = "0/1", alt_fraction = alt_fraction[gt_part == "0/1" & enough_reads]),
  data.table(genotype = "1/1", alt_fraction = alt_fraction[gt_part == "1/1" & enough_reads])
)[!is.na(alt_fraction)]

# Сводка: типичная доля альтернативных ридов для каждого класса генотипов
balance_summary <- balance[, .(`Число генотипов` = .N,
                               `Минимум` = round(min(alt_fraction), 3),
                               `Медиана` = round(median(alt_fraction), 3),
                               `Среднее` = round(mean(alt_fraction), 3)), keyby = .(Генотип = genotype)]
print(balance_summary)
save_table(balance_summary, "tab0_allele_balance")

# Средняя глубина покрытия образца (нужна дальше для проверки технических эффектов)
meta[, depth := colMeans(dp_part, na.rm = TRUE)[sample]]
# Доля гетерозиготных генотипов у каждого образца
meta[, het_rate := rowSums(geno == 1, na.rm = TRUE) / rowSums(!is.na(geno))]
rm(vcf_part, gt_part, ad_part, dp_part, ad_ref, ad_alt, alt_fraction, enough_reads)

# =============================================================================
# 5. Рисунок: диагностика качества исходных данных
# =============================================================================
p_a <- ggplot(snp, aes(h_obs)) +
  geom_histogram(binwidth = 0.02, boundary = 0, fill = "grey35") +
  labs(title = "А. Гетерозиготность сайтов",
       x = "Доля гетерозиготных образцов на сайте", y = "Число сайтов")

p_b <- ggplot(snp[!is.na(f_is)], aes(f_is)) +
  geom_histogram(binwidth = 0.04, boundary = 0, fill = "grey35") +
  geom_vline(xintercept = f_selfing, colour = "#D55E00", linetype = "dashed") +
  annotate("text", x = f_selfing - 0.04, y = Inf, vjust = 1.5, hjust = 1, size = 3,
           colour = "#D55E00", label = "ожидание для\nсамоопылителя") +
  scale_y_continuous(trans = "log10") +
  labs(title = "Б. Коэффициент инбридинга сайтов",
       x = "F = 1 − Ho/He", y = "Число сайтов (лог. шкала)")

p_c <- ggplot(balance, aes(alt_fraction, fill = genotype)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.025, boundary = 0,
                 position = "identity", alpha = 0.6) +
  geom_vline(xintercept = 0.5, linetype = "dashed") +
  scale_fill_manual(values = c("0/0" = "#0072B2", "0/1" = "#D55E00", "1/1" = "#009E73")) +
  labs(title = "В. Баланс аллелей по ридам",
       x = "Доля ридов с альтернативным аллелем", y = "Плотность", fill = "Генотип")

p_d <- ggplot(meta, aes(region, het_rate, colour = region)) +
  geom_jitter(width = 0.2, height = 0, size = 1.3) +
  scale_colour_manual(values = REGION_COL, guide = "none") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Г. Гетерозиготность образцов",
       x = "Регион", y = "Доля гетерозиготных генотипов")

save_plot((p_a | p_b) / (p_c | p_d), "fig0_qc_raw", width = 9, height = 6.5)

# =============================================================================
# 6. Фильтрация
# =============================================================================
# Образцы — самоопыляющиеся местные сорта, то есть практически чистые линии.
# Поэтому каждый образец описываем одним гаплотипом:
#   0 — гомозигота по референсному аллелю, 1 — по альтернативному,
#   гетерозиготный генотип считаем ненадёжным и заменяем пропуском (NA).
hap <- matrix(NA_integer_, nrow = nrow(geno), ncol = ncol(geno), dimnames = dimnames(geno))
hap[geno == 2] <- 0L
hap[geno == 0] <- 1L

snp[, call_rate := colMeans(!is.na(hap))]                       # доля гомозиготных генотипов
snp[, n_minor   := pmin(colSums(hap == 0, na.rm = TRUE),        # число линий с более редким
                        colSums(hap == 1, na.rm = TRUE))]       # из двух аллелей
snp[, maf := n_minor / (call_rate * n_samples)]

# Последовательные шаги фильтра — чтобы было видно, сколько сайтов отсекает каждый
step1 <- snp$qual >= MIN_QUAL
step2 <- step1 & snp$call_rate >= MIN_CALL_RATE
step3 <- step2 & snp$n_minor >= 1          # сайт полиморфен по гомозиготам
step4 <- step3 & snp$maf >= MIN_MAF

filter_log <- data.table(
  Шаг = c("Исходный VCF (биаллельные SNP)",
          sprintf("QUAL >= %d", MIN_QUAL),
          sprintf("Гетерозиготы -> пропуск; доля генотипов >= %.0f %%", 100 * MIN_CALL_RATE),
          "Обе гомозиготы встречаются (полный набор SNP)",
          sprintf("MAF >= %.2f (структурный набор SNP)", MIN_MAF)),
  `Осталось сайтов` = c(nrow(snp), sum(step1), sum(step2), sum(step3), sum(step4))
)
print(filter_log)
save_table(filter_log, "tab0_filter_log")

# ---- Чувствительность к порогу доли генотипов --------------------------------
# Порог 70 % — компромисс между числом SNP и долей пропусков. Проверяем, что
# выводы от него не зависят: для порогов 50–90 % считаем число SNP и попарные
# F_ST между регионами и сравниваем их с основным вариантом (70 %).
pairwise_fst <- function(sites) {
  cnt <- pop_counts(hap[, sites, drop = FALSE], meta$region)
  apply(combn(REGIONS, 2), 2, function(pp)
    fst_hudson(cnt$k[pp[1], ], cnt$n[pp[1], ], cnt$k[pp[2], ], cnt$n[pp[2], ]))
}
fst_main <- pairwise_fst(which(step3))
sensitivity <- rbindlist(lapply(c(0.5, 0.6, 0.7, 0.8, 0.9), function(threshold) {
  sites <- which(step1 & snp$call_rate >= threshold & snp$n_minor >= 1)
  fst <- pairwise_fst(sites)
  data.table(`Порог доли генотипов, %` = 100 * threshold, `Число SNP` = length(sites),
             `Средний попарный F_ST` = round(mean(fst), 3),
             `Корреляция F_ST с основным вариантом` = round(cor(fst, fst_main), 3))
}))
print(sensitivity)
save_table(sensitivity, "tab0_filter_sensitivity")

keep <- which(step3)
hap  <- hap[, keep]
geno <- geno[, keep]                       # исходные генотипы тех же сайтов (для проверки ниже)
snp  <- snp[keep]
snp[, id := paste0(chr, "_", pos)]
snp[, structural := maf >= MIN_MAF]        # пометка частых SNP для этапа 1
colnames(hap) <- snp$id

# ---- Проверка фильтра на тесно сцепленных парах SNP --------------------------
# SNP из одного GBS-фрагмента (не дальше 150 п.н. друг от друга) наследуются
# вместе, поэтому генотип одного предсказывает генотип другого. Это позволяет
# проверить (1) надёжность гомозиготных генотипов и (2) чем на самом деле
# являются «гетерозиготы» и пропуски.
pairs <- data.table(i = seq_len(nrow(snp) - 1), j = seq_len(nrow(snp) - 1) + 1L)
pairs <- pairs[snp$chr[i] == snp$chr[j] & snp$pos[j] - snp$pos[i] <= 150 &
                 snp$n_minor[i] >= 5 & snp$n_minor[j] >= 5]
pairs[, r := mapply(function(i, j) cor(hap[, i], hap[, j], use = "pairwise.complete.obs"), i, j)]
pairs <- pairs[abs(r) >= 0.9]              # только пары в почти полном сцеплении

linked <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
  first  <- geno[, pairs$i[k]]                                   # исходный генотип 1-го SNP
  second <- hap[, pairs$j[k]]                                    # гаплотип 2-го SNP
  if (pairs$r[k] < 0) second <- 1L - second                      # приводим аллели к одной фазе
  data.table(
    first  = fifelse(is.na(first), "пропуск",
             fifelse(first == 2, "0/0", fifelse(first == 1, "0/1", "1/1"))),
    second = second
  )
}))
linked_check <- linked[!is.na(second),
                       .(`Число сравнений` = .N,
                         `Сосед несёт референсный аллель, %`     = round(100 * mean(second == 0), 1),
                         `Сосед несёт альтернативный аллель, %` = round(100 * mean(second == 1), 1)),
                       keyby = .(`Генотип первого SNP` = first)]
message(sprintf("Проверка на %d парах тесно сцепленных SNP:", nrow(pairs)))
print(linked_check)
save_table(linked_check, "tab0_linked_check")

# Доля пропусков у каждого образца после фильтрации
meta[, miss_filtered := rowMeans(is.na(hap))]

snp_per_chr <- snp[, .(`Полный набор` = .N, `Структурный набор` = sum(structural)), by = .(Хромосома = chr)]
snp_per_chr <- merge(CHROM[, .(Хромосома = chr, `Длина, млн п.н.` = round(length / 1e6, 1))], snp_per_chr)
print(snp_per_chr)
save_table(snp_per_chr, "tab0_snp_per_chr")

sample_table <- meta[, .(`Число образцов` = .N,
                         дези = sum(subtype == "desi"), кабули = sum(subtype == "kabuli"),
                         `Средняя доля пропусков` = round(mean(miss_filtered), 3)),
                     keyby = .(Регион = region)]
print(sample_table)
save_table(sample_table, "tab0_samples")

# =============================================================================
# 7. Сохранение отфильтрованных данных
# =============================================================================
# (а) для R: матрица гаплотипов, таблица SNP, таблица образцов
saveRDS(list(hap = hap, snp = snp, meta = meta), PATH$rds)

# (б) для SNPRelate: GDS, где линия закодирована как гомозиготный диплоид
#     (2 копии референсного аллеля или 0; пропуск = 3)
geno_gds <- 2L - 2L * hap
geno_gds[is.na(geno_gds)] <- 3L
if (file.exists(PATH$gds)) file.remove(PATH$gds)
snpgdsCreateGeno(PATH$gds,
                 genmat         = geno_gds,
                 sample.id      = meta$sample,
                 snp.id         = snp$id,
                 snp.chromosome = as.integer(sub("Ca", "", snp$chr)),
                 snp.position   = snp$pos,
                 snp.allele     = paste(snp$ref, snp$alt, sep = "/"),
                 snpfirstdim    = FALSE)

message(sprintf("Готово: %d образцов, %d SNP в полном наборе, %d — в структурном",
                nrow(hap), ncol(hap), sum(snp$structural)))
