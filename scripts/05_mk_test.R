# =============================================================================
# 05_mk_test.R - Этап 4. Поиск генов, испытавших адаптацию
#
# Что делает скрипт:
#   1. Читает аннотацию генов (GFF, NCBI) и референсный геном, определяет для
#      каждого SNP, попадает ли он в кодирующую область (CDS), и какую замену
#      вызывает: синонимичную или несинонимичную.
#   2. Выполняет тест Макдональда-Крейтмана (MK) для пар дифференцированных
#      географических групп.
#   3. Выполняет HKA-тест: согласованы ли полиморфизм внутри региона и
#      различия с TUR на разных хромосомах.
#   4. Составляет список генов-кандидатов: несинонимичные SNP с сильными
#      различиями частот между регионами; отмечает, какие из них лежат в
#      окнах-кандидатах этапа 3.
#
# Необходимые пакеты: data.table, Biostrings
# Запуск: Rscript scripts/05_mk_test.R   (после 04_diversity_selection.R)
# =============================================================================

source("scripts/00_config.R")
source("scripts/functions_popgen.R")
suppressPackageStartupMessages(library(Biostrings))   # последовательности, генетический код

dat  <- readRDS(PATH$rds)
hap  <- dat$hap
snp  <- dat$snp
meta <- dat$meta

# ---- Параметры --------------------------------------------------------------
FIXED_DELTA <- 0.80    # различие частот аллеля, начиная с которого сайт считается
                       # "фиксированным различием" между двумя группами
MIN_LINES   <- 8       # минимум линий с генотипом в каждой группе пары
M_PROJ      <- 12      # размер выборки для HKA-теста (как на этапе 3)
REF_POP     <- "TUR"

# =============================================================================
# 1. Аннотация генов
# =============================================================================
gff <- fread(cmd = paste("gzip -dc", PATH$gff, "| grep -v '^#'"), sep = "\t", header = FALSE,
             quote = "", col.names = c("seqid", "source", "type", "start", "end", "score",
                                       "strand", "phase", "attr"))
gff <- gff[seqid %in% CHROM$refseq]
gff[, chr := CHROM$chr[match(seqid, CHROM$refseq)]]

# Достаёт значение поля из 9-го столбца GFF (например, gene=LOC101...)
gff_field <- function(attr, key) {
  value <- sub(paste0(".*(^|;)", key, "=([^;]*).*"), "\\2", attr)
  value[!grepl(paste0("(^|;)", key, "="), attr)] <- NA_character_
  gsub("%2C", ",", gsub("%3B", ";", value, fixed = TRUE), fixed = TRUE)
}

# Белок-кодирующие гены
genes <- gff[type == "gene" & grepl("gene_biotype=protein_coding", attr),
             .(chr, start, end, strand, gene = gff_field(attr, "gene"))]

# Кодирующие сегменты (CDS): каждый сегмент - экзонная часть одного транскрипта
cds <- gff[type == "CDS", .(chr, start, end, strand, phase = as.integer(phase),
                            transcript = gff_field(attr, "Parent"),
                            gene = gff_field(attr, "gene"),
                            product = gff_field(attr, "product"))]
# У гена может быть несколько транскриптов; берём один - с самой длинной CDS
cds_len <- cds[, .(len = sum(end - start + 1)), by = .(gene, transcript)]
canonical <- cds_len[order(gene, -len), .SD[1], by = gene]$transcript
cds <- cds[transcript %in% canonical]
setorder(cds, transcript, start)
message(sprintf("Аннотация: %d белок-кодирующих генов, %d канонических транскриптов",
                nrow(genes), length(canonical)))

# =============================================================================
# 2. Какие SNP попадают в гены и в CDS
# =============================================================================
snp_pos <- snp[, .(id, chr, start = pos, end = pos)]
setkey(cds, chr, start, end); setkey(genes, chr, start, end)
in_cds  <- foverlaps(snp_pos, cds, nomatch = NULL)[, .SD[1], by = id]   # один транскрипт на SNP
in_gene <- unique(foverlaps(snp_pos, genes, nomatch = NULL)$id)

# Референсный геном: только 8 хромосом
genome <- readDNAStringSet(PATH$fasta)
names(genome) <- sub(" .*", "", names(genome))
genome <- genome[CHROM$refseq]
names(genome) <- CHROM$chr

# Для каждого SNP в CDS собираем кодирующую последовательность транскрипта,
# находим кодон с этим SNP и сравниваем аминокислоты до и после замены.
classify_snp <- function(snp_id) {
  s  <- snp[id == snp_id]
  tr <- cds[transcript == in_cds[id == snp_id, transcript]]             # сегменты по возрастанию
  seg_seq <- extractAt(genome[[s$chr]], IRanges(tr$start, tr$end))
  coding  <- unlist(seg_seq)                                            # CDS на "+" цепи
  # смещение SNP от начала склеенной последовательности (в координатах "+" цепи)
  seg <- which(tr$start <= s$pos & tr$end >= s$pos)
  offset <- sum(width(seg_seq)[seq_len(seg - 1)]) + (s$pos - tr$start[seg])
  ref_base <- s$ref; alt_base <- s$alt
  if (tr$strand[1] == "-") {                                            # ген на "-" цепи
    coding   <- reverseComplement(coding)
    offset   <- length(coding) - 1 - offset
    ref_base <- as.character(complement(DNAString(ref_base)))
    alt_base <- as.character(complement(DNAString(alt_base)))
    first_phase <- tr$phase[nrow(tr)]                                   # фаза первого по ходу гена сегмента
  } else first_phase <- tr$phase[1]
  # кодон: учитываем фазу (число нуклеотидов до первого полного кодона)
  codon_index  <- (offset - first_phase) %/% 3
  codon_start  <- first_phase + 3 * codon_index
  if (offset < first_phase || codon_start + 3 > length(coding))
    return(data.table(id = snp_id, effect = NA_character_))
  codon_ref <- as.character(subseq(coding, codon_start + 1, codon_start + 3))
  pos_in_codon <- offset - codon_start + 1
  codon_alt <- codon_ref; substr(codon_alt, pos_in_codon, pos_in_codon) <- alt_base
  aa_ref <- GENETIC_CODE[[codon_ref]]; aa_alt <- GENETIC_CODE[[codon_alt]]
  data.table(id = snp_id, gene = tr$gene[1], product = tr$product[1], strand = tr$strand[1],
             ref_matches_genome = substr(codon_ref, pos_in_codon, pos_in_codon) == ref_base,
             codon_ref = codon_ref, codon_alt = codon_alt, aa_ref = aa_ref, aa_alt = aa_alt,
             aa_position = codon_index + 1,
             effect = ifelse(aa_ref == aa_alt, "синонимичная", "несинонимичная"))
}
coding_snps <- rbindlist(lapply(in_cds$id, classify_snp), fill = TRUE)
stopifnot(all(coding_snps$ref_matches_genome, na.rm = TRUE))   # референс VCF совпадает с геномом
coding_snps <- coding_snps[!is.na(effect)]

snp[, category := "межгенный"]
snp[id %in% in_gene, category := "ген: интрон/UTR"]
snp[id %in% coding_snps[effect == "синонимичная", id], category := "CDS: синонимичная"]
snp[id %in% coding_snps[effect == "несинонимичная", id], category := "CDS: несинонимичная"]

annotation_table <- snp[, .(`Число SNP` = .N), by = .(Категория = category)]
annotation_table[, `Доля, %` := round(100 * `Число SNP` / sum(`Число SNP`), 1)]
annotation_table <- annotation_table[match(c("CDS: несинонимичная", "CDS: синонимичная",
                                             "ген: интрон/UTR", "межгенный"), Категория)]
print(annotation_table)
save_table(annotation_table, "tab4_snp_annotation")

# =============================================================================
# 3. Тест Макдональда-Крейтмана
# =============================================================================
# Идея теста: при нейтральной эволюции отношение несинонимичных замен к
# синонимичным одинаково для различий МЕЖДУ группами (D) и для полиморфизма
# ВНУТРИ групп (P). Избыток несинонимичных различий между группами
# (Dn/Ds > Pn/Ps) - признак адаптивных замен; избыток несинонимичного
# полиморфизма - признак слабовредных мутаций.
#
# Классический MK сравнивает два вида. Здесь группы - географические популяции
# одного вида, поэтому "дивергенцией" считаем сайты, по которым две группы почти
# фиксированы по разным аллелям (различие частот >= FIXED_DELTA), а
# "полиморфизмом" - остальные сайты, полиморфные хотя бы в одной из групп.
cnt <- pop_counts(hap, meta$region)
coding_idx <- match(coding_snps$id, snp$id)
is_nonsyn  <- coding_snps$effect == "несинонимичная"

mk_test <- function(a, b) {
  n_a <- cnt$n[a, coding_idx]; n_b <- cnt$n[b, coding_idx]
  p_a <- cnt$p[a, coding_idx]; p_b <- cnt$p[b, coding_idx]
  ok  <- n_a >= MIN_LINES & n_b >= MIN_LINES
  divergent   <- ok & abs(p_a - p_b) >= FIXED_DELTA
  polymorphic <- ok & !divergent & ((p_a > 0 & p_a < 1) | (p_b > 0 & p_b < 1))
  Dn <- sum(divergent & is_nonsyn);   Ds <- sum(divergent & !is_nonsyn)
  Pn <- sum(polymorphic & is_nonsyn); Ps <- sum(polymorphic & !is_nonsyn)
  p_value <- fisher.test(matrix(c(Dn, Ds, Pn, Ps), 2))$p.value
  data.table(pop1 = a, pop2 = b, Dn = Dn, Ds = Ds, Pn = Pn, Ps = Ps, p = p_value)
}
fst_pairs <- readRDS("results/data/fst_pairs.rds")
mk <- rbindlist(lapply(seq_len(nrow(fst_pairs)), function(i) mk_test(fst_pairs$pop1[i], fst_pairs$pop2[i])))
mk <- merge(fst_pairs[, .(pop1, pop2, fst)], mk, by = c("pop1", "pop2"))[order(-fst)]

mk_table <- mk[, .(`Группа 1` = pop1, `Группа 2` = pop2, `F_ST` = round(fst, 2), Dn, Ds, Pn, Ps,
                   `p (Фишер)` = signif(p, 2))]
print(mk_table)
save_table(mk_table, "tab4_mk_test")

# =============================================================================
# 4. HKA-тест (Hudson, Kreitman, Aguadé, 1987)
# =============================================================================
# Нейтральная теория предсказывает, что локусы с высоким полиморфизмом внутри
# популяции должны сильнее различаться и между популяциями: и то и другое
# пропорционально скорости мутаций локуса. Локусы - 8 хромосом.
#   S_i - число полиморфных сайтов хромосомы i в регионе (выборка из 12 линий),
#   D_i - среднее число различий между линией региона и линией TUR.
# Ожидания: E[S_i] = theta_i*a_n,  E[D_i] = theta_i*(T + 1), где T - время
# расхождения групп (параметр модели, оценивается из данных). Статистика X^2 сравнивается с хи-квадрат с (L - 1) ст. св.
hka_test <- function(region) {
  P <- project_sites(cnt$k[region, ], cnt$n[region, ], M_PROJ)
  seg <- 1 - P[, 1] - P[, M_PROJ + 1]                                   # вероятность полиморфности
  dxy <- site_dxy(cnt$p[region, ], cnt$p[REF_POP, ])
  ok  <- !is.na(seg) & is.finite(dxy)
  S <- tapply(seg[ok], snp$chr[ok], sum)[CHROM$chr]
  D <- tapply(dxy[ok], snp$chr[ok], sum)[CHROM$chr]
  a_n <- sum(1 / (1:(M_PROJ - 1))); b_n <- sum(1 / (1:(M_PROJ - 1))^2)
  # оценки параметров из системы уравнений HKA
  theta_sum <- sum(S) / a_n
  T_hat <- sum(D) / theta_sum - 1
  theta <- (S + D) / (a_n + T_hat + 1)
  exp_S <- theta * a_n;           var_S <- theta * a_n + theta^2 * b_n
  exp_D <- theta * (T_hat + 1);   var_D <- theta * (T_hat + 1) + theta^2
  x2 <- sum((S - exp_S)^2 / var_S) + sum((D - exp_D)^2 / var_D)
  data.table(region = region, T_hat = T_hat, x2 = x2, df = length(S) - 1,
             p = pchisq(x2, length(S) - 1, lower.tail = FALSE))
}
hka_summary <- rbindlist(lapply(setdiff(REGIONS, REF_POP), hka_test))
# Оговорка: в классическом тесте D - различия с другим видом (внешней группой).
# Здесь внешней группы нет, и "дивергенция" от TUR считается по тем же SNP, что
# и полиморфизм, поэтому тест мало что может показать.
hka_table <- hka_summary[, .(Регион = region, `T (оценка)` = round(T_hat, 2), `X^2` = round(x2, 2),
                             `ст. св.` = df, p = signif(p, 2))]
print(hka_table)
save_table(hka_table, "tab4_hka_test")

# =============================================================================
# 5. Гены-кандидаты
# =============================================================================
# (а) Несинонимичные SNP с наибольшим различием частот между регионами
pair <- combn(REGIONS, 2)
nonsyn <- coding_snps[effect == "несинонимичная"]
nonsyn_idx <- match(nonsyn$id, snp$id)
delta <- apply(pair, 2, function(pp) {
  d <- abs(cnt$p[pp[1], nonsyn_idx] - cnt$p[pp[2], nonsyn_idx])
  d[cnt$n[pp[1], nonsyn_idx] < MIN_LINES | cnt$n[pp[2], nonsyn_idx] < MIN_LINES] <- NA
  d
})
best_pair <- apply(delta, 1, function(d) if (all(is.na(d))) NA_integer_ else which.max(d))
nonsyn[, `:=`(max_delta = apply(delta, 1, max, na.rm = TRUE),
              pair = ifelse(is.na(best_pair), NA, paste(pair[1, best_pair], pair[2, best_pair], sep = "-")))]
nonsyn <- cbind(nonsyn, t(round(cnt$p[, nonsyn_idx], 2)))       # частоты альтернативного аллеля по регионам

# (б) Попадает ли SNP в окно-кандидат этапа 3
candidates <- readRDS("results/data/candidate_regions.rds")
in_candidate <- function(snp_id) {
  s <- snp[id == snp_id]
  hit <- candidates[chr == s$chr & start < s$pos & end >= s$pos]
  if (nrow(hit)) paste(unique(as.character(hit$region)), collapse = ", ") else ""
}
nonsyn[, candidate_window := sapply(id, in_candidate)]
nonsyn[, change := paste0(aa_ref, aa_position, aa_alt)]

top_genes <- nonsyn[order(-max_delta)][max_delta >= 0.5]
top_table <- top_genes[, .(SNP = id, Ген = gene, `Продукт гена` = product, Замена = change,
                           `Макс. различие частот` = round(max_delta, 2), Пара = pair,
                           `Окно-кандидат (этап 3)` = candidate_window,
                           MOR, TUR, LEB, ETH, UZB, IND)]
print(top_table[, 1:7])
save_table(top_table, "tab4_candidate_genes")
save_table(nonsyn[, .(SNP = id, Ген = gene, `Продукт гена` = product, Замена = change,
                      `Макс. различие частот` = round(max_delta, 2), Пара = pair,
                      `Окно-кандидат (этап 3)` = candidate_window, MOR, TUR, LEB, ETH, UZB, IND)],
           "tab4_nonsynonymous_snps")

message("Этап 4 завершён")
