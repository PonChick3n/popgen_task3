# 00_config.R - общие настройки проекта (подключается в начале каждого скрипта)
# Пути к данным и результатам, названия и цвета популяций, оформление графиков.
# Необходимые пакеты: data.table, ggplot2
# Запуск: все скрипты запускаются из корня проекта, Rscript scripts/01_qc_filter.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ---- Пути -------------------------------------------------------------------
PATH <- list(
  vcf     = "data/chickpea_142.recode.vcf.gz",
  meta    = "data/chickpea_data.xlsx",
  gff     = "data/reference/GCF_000331145.1_ASM33114v1_genomic.gff.gz",
  fasta   = "data/reference/GCF_000331145.1_ASM33114v1_genomic.fna.gz",
  gds_raw = "results/data/chickpea_raw.gds",
  gds     = "results/data/chickpea_filtered.gds",
  rds     = "results/data/chickpea_filtered.rds",
  fig     = "results/figures",
  tab     = "results/tables"
)
for (d in c("results/data", PATH$fig, PATH$tab)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- Хромосомы --------------------------------------------------------------
CHROM <- data.table(
  genbank = sprintf("CM0017%02d.1", 64:71),
  refseq  = sprintf("NC_0211%02d.1", 60:67),
  chr     = paste0("Ca", 1:8),
  length  = c(48359943, 36634854, 39989001, 49191682, 48169137, 59463898, 48961560, 16477302)
)

# ---- Участки с длинными блоками гаплотипов -----------------------------------
HAPLO_BLOCKS <- data.table(chr = c("Ca4", "Ca1"), start = c(25e6, 30e6), end = c(40e6, 40e6))
in_blocks <- function(chr, pos) {
  Reduce(`|`, lapply(seq_len(nrow(HAPLO_BLOCKS)), function(i)
    chr == HAPLO_BLOCKS$chr[i] & pos > HAPLO_BLOCKS$start[i] & pos <= HAPLO_BLOCKS$end[i]))
}

# ---- Региональные популяции -------------------------------------------------
REGIONS <- c("MOR", "TUR", "LEB", "ETH", "UZB", "IND")
REGION_NAME <- c(
  MOR = "Средиземноморье (MOR)",
  TUR = "Турция и Кавказ (TUR)",
  LEB = "Левант (LEB)",
  ETH = "Эфиопия (ETH)",
  UZB = "Средняя Азия (UZB)",
  IND = "Индия (IND)"
)
REGION_COL <- c(
  MOR = "#0072B2", TUR = "#CC79A7", LEB = "#009E73",
  ETH = "#D55E00", UZB = "#56B4E9", IND = "#E69F00"
)
SUBTYPE_SHAPE <- c(desi = 16, kabuli = 17)

# ---- Оформление графиков ----------------------------------------------------
theme_set(
  theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey92", colour = NA),
          legend.key.height = unit(0.45, "cm"))
)

save_plot <- function(plot, name, width = 7, height = 4.5) {
  ggsave(file.path(PATH$fig, paste0(name, ".pdf")), plot, width = width, height = height,
         device = cairo_pdf)
  ggsave(file.path(PATH$fig, paste0(name, ".png")), plot, width = width, height = height,
         dpi = 200)
  message("Рисунок сохранён: ", name)
}

save_table <- function(x, name) {
  fwrite(x, file.path(PATH$tab, paste0(name, ".csv")))
  message("Таблица сохранена: ", name)
}

SEED <- 2026
