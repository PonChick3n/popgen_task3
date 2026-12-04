# =============================================================================
# 00_config.R - общие настройки проекта (подключается в начале каждого скрипта)
#
# Здесь собрано всё, что используется сразу в нескольких этапах:
#   * пути к входным данным и папкам с результатами;
#   * названия, порядок и цвета региональных популяций;
#   * единое оформление графиков и функция их сохранения.
#
# Все скрипты запускаются из корня проекта:  Rscript scripts/01_qc_filter.R
#
# Необходимые пакеты: data.table, ggplot2
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)   # быстрые таблицы
  library(ggplot2)      # графики
})

# ---- Пути -------------------------------------------------------------------
PATH <- list(
  vcf     = "data/chickpea_142.recode.vcf.gz",          # исходная матрица вариантов
  meta    = "data/chickpea_data.xlsx",                  # метаданные образцов
  gff     = "data/reference/GCF_000331145.1_ASM33114v1_genomic.gff.gz",  # аннотация генов (NCBI)
  fasta   = "data/reference/GCF_000331145.1_ASM33114v1_genomic.fna.gz",  # референсный геном (NCBI)
  gds_raw = "results/data/chickpea_raw.gds",            # все сайты в формате GDS
  gds     = "results/data/chickpea_filtered.gds",       # отфильтрованные SNP в формате GDS
  rds     = "results/data/chickpea_filtered.rds",       # отфильтрованные данные для R
  fig     = "results/figures",
  tab     = "results/tables"
)
for (d in c("results/data", PATH$fig, PATH$tab)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- Хромосомы --------------------------------------------------------------
# В VCF хромосомы названы номерами GenBank; переводим их в привычные Ca1..Ca8.
# Для аннотации NCBI (RefSeq) те же хромосомы называются NC_021160.1..NC_021167.1.
CHROM <- data.table(
  genbank = sprintf("CM0017%02d.1", 64:71),
  refseq  = sprintf("NC_0211%02d.1", 60:67),
  chr     = paste0("Ca", 1:8),
  length  = c(48359943, 36634854, 39989001, 49191682, 48169137, 59463898, 48961560, 16477302)
)

# ---- Участки с длинными блоками гаплотипов -----------------------------------
# На Ca4 (25-40 млн п.н.) и Ca1 (30-40 млн п.н.) плотность SNP и разнообразие на
# порядок выше, чем в остальном геноме: там сегрегируют длинные альтернативные
# гаплотипы. Эти два участка (далее - блоки Ca4 и Ca1) дают более четверти всех SNP, поэтому статистики по
# геному (LD, D Таджимы, H Фэя и Ву, H_e, F_i, F_ST, f3, f4, D теста ABBA-BABA)
# считаются в двух вариантах - по всем SNP и без них.
HAPLO_BLOCKS <- data.table(chr = c("Ca4", "Ca1"), start = c(25e6, 30e6), end = c(40e6, 40e6))
# TRUE для SNP, лежащих в одном из этих блоков
in_blocks <- function(chr, pos) {
  Reduce(`|`, lapply(seq_len(nrow(HAPLO_BLOCKS)), function(i)
    chr == HAPLO_BLOCKS$chr[i] & pos > HAPLO_BLOCKS$start[i] & pos <= HAPLO_BLOCKS$end[i]))
}

# ---- Региональные популяции -------------------------------------------------
# Порядок - с запада на восток вдоль предполагаемых путей расселения нута
# из Плодородного полумесяца (TUR, LEB).
REGIONS <- c("MOR", "TUR", "LEB", "ETH", "UZB", "IND")
REGION_NAME <- c(
  MOR = "Средиземноморье (MOR)",
  TUR = "Турция и Кавказ (TUR)",
  LEB = "Левант (LEB)",
  ETH = "Эфиопия (ETH)",
  UZB = "Средняя Азия (UZB)",
  IND = "Индия (IND)"
)
# Палитра Окабе-Ито: различима при цветовой слепоте и в печати
REGION_COL <- c(
  MOR = "#0072B2", TUR = "#CC79A7", LEB = "#009E73",
  ETH = "#D55E00", UZB = "#56B4E9", IND = "#E69F00"
)
SUBTYPE_SHAPE <- c(desi = 16, kabuli = 17)   # круг - дези, треугольник - кабули

# ---- Оформление графиков ----------------------------------------------------
theme_set(
  theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey92", colour = NA),
          legend.key.height = unit(0.45, "cm"))
)

# Сохраняет график сразу в PDF (для отчёта) и PNG (для быстрого просмотра)
save_plot <- function(plot, name, width = 7, height = 4.5) {
  ggsave(file.path(PATH$fig, paste0(name, ".pdf")), plot, width = width, height = height,
         device = cairo_pdf)
  ggsave(file.path(PATH$fig, paste0(name, ".png")), plot, width = width, height = height,
         dpi = 200)
  message("Рисунок сохранён: ", name)
}

# Сохраняет таблицу в CSV
save_table <- function(x, name) {
  fwrite(x, file.path(PATH$tab, paste0(name, ".csv")))
  message("Таблица сохранена: ", name)
}

# Воспроизводимость случайных процедур (перестановки, бутстреп дерева, sNMF)
SEED <- 2026
