# =============================================================================
# functions_popgen.R - общие функции популяционно-генетических расчётов
#
# Подключается скриптами этапов 2-5. Все функции работают с матрицей
# гаплотипов `hap` (строки - образцы, столбцы - SNP; 0/1/NA), где каждый
# образец - одна инбредная линия, то есть одна "хромосома" в выборке.
#
# Содержание:
#   1. Число аллелей по популяциям
#   2. Разнообразие и F_ST (оценка Хадсона)
#   3. Спектр частот (SFS) с приведением к общему размеру выборки
#   4. Оценки тета и тесты нейтральности (D Таджимы, H Фэя и Ву)
#   5. Блочный складной нож (block jackknife) для стандартных ошибок
#   6. Скользящие окна вдоль хромосом
#
# Необходимые пакеты: data.table
# =============================================================================

# ---- 1. Число аллелей по популяциям -----------------------------------------
# Возвращает две матрицы (популяции x SNP):
#   n - число линий с известным генотипом, k - число линий с аллелем "1".
pop_counts <- function(hap, pop) {
  pops <- levels(droplevels(factor(pop)))
  n <- t(sapply(pops, function(p) colSums(!is.na(hap[pop == p, , drop = FALSE]))))
  k <- t(sapply(pops, function(p) colSums(hap[pop == p, , drop = FALSE], na.rm = TRUE)))
  list(n = n, k = k, p = k / n)
}

# ---- 2. Разнообразие и F_ST --------------------------------------------------
# Несмещённая оценка разнообразия на сайте: вероятность того, что две случайно
# выбранные линии популяции несут разные аллели.  h = 2k(n - k) / (n(n - 1))
site_diversity <- function(k, n) {
  ifelse(n >= 2, 2 * k * (n - k) / (n * (n - 1)), NA_real_)
}

# Различия между популяциями на сайте: вероятность того, что линия из первой
# популяции и линия из второй несут разные аллели.  d_xy = p1(1 - p2) + p2(1 - p1)
site_dxy <- function(p1, p2) p1 * (1 - p2) + p2 * (1 - p1)

# Слагаемые оценки F_ST по Хадсону (Bhatia et al., 2013) для каждого сайта:
#   числитель   = d_xy - (h1 + h2) / 2   (избыток различий между популяциями)
#   знаменатель = d_xy
# F_ST по набору сайтов = сумма числителей / сумма знаменателей.
fst_terms <- function(k1, n1, k2, n2) {
  dxy <- site_dxy(k1 / n1, k2 / n2)
  num <- dxy - (site_diversity(k1, n1) + site_diversity(k2, n2)) / 2
  ok  <- n1 >= 2 & n2 >= 2 & is.finite(num)
  num[!ok] <- NA; dxy[!ok] <- NA
  list(num = num, den = dxy)
}
fst_hudson <- function(k1, n1, k2, n2) {
  tt <- fst_terms(k1, n1, k2, n2)
  sum(tt$num, na.rm = TRUE) / sum(tt$den, na.rm = TRUE)
}

# ---- 3. Спектр частот с приведением к общему размеру выборки ----------------
# На разных сайтах генотипировано разное число линий. Чтобы статистики были
# сопоставимы, каждый сайт "проецируется" на выборку из m линий: по
# гипергеометрическому распределению считается вероятность того, что в
# случайной подвыборке размера m аллель "1" встретится j раз (j = 0..m).
# Сайты, где генотипировано меньше m линий, исключаются (строка из NA).
# Результат: матрица (SNP x (m + 1)).
project_sites <- function(k, n, m) {
  out <- matrix(NA_real_, nrow = length(k), ncol = m + 1, dimnames = list(NULL, 0:m))
  ok <- n >= m
  out[ok, ] <- t(mapply(function(ki, ni) dhyper(0:m, ki, ni - ki, m), k[ok], n[ok]))
  out
}

# ---- 4. Оценки тета и тесты нейтральности -----------------------------------
# Вход: xi - спектр частот, xi[i] = (ожидаемое) число сайтов, где аллель "1"
# (для H-теста - производный аллель) встречается у i из m линий, i = 1..m-1.
#
#   theta_W = S / a1                              (Уоттерсон)
#   pi      = sum( 2 i (m - i) / (m (m - 1)) * xi )   (среднее число попарных различий)
#   theta_H = sum( 2 i^2 / (m (m - 1)) * xi )         (Фэй и Ву)
#   theta_L = sum( i * xi ) / (m - 1)                 (Цзэн и др.)
#   D Таджимы = (pi - theta_W) / sqrt(e1 S + e2 S (S - 1))
#   H Фэя и Ву = pi - theta_H;  нормированный H (Zeng et al., 2006) =
#                (pi - theta_L) / sqrt(Var(pi - theta_L))
neutrality_stats <- function(xi) {
  m <- length(xi) + 1
  i <- 1:(m - 1)
  S <- sum(xi)
  a1 <- sum(1 / i); a2 <- sum(1 / i^2)

  theta_w <- S / a1
  pi_hat  <- sum(2 * i * (m - i) / (m * (m - 1)) * xi)
  theta_h <- sum(2 * i^2 / (m * (m - 1)) * xi)
  theta_l <- sum(i * xi) / (m - 1)

  # Константы дисперсии для D Таджимы (Tajima, 1989)
  b1 <- (m + 1) / (3 * (m - 1))
  b2 <- 2 * (m^2 + m + 3) / (9 * m * (m - 1))
  c1 <- b1 - 1 / a1
  c2 <- b2 - (m + 2) / (a1 * m) + a2 / a1^2
  e1 <- c1 / a1
  e2 <- c2 / (a1^2 + a2)
  tajima_d <- (pi_hat - theta_w) / sqrt(e1 * S + e2 * S * (S - 1))

  # Дисперсия (pi - theta_L) для нормированного H (Zeng et al., 2006, ф-ла 12)
  theta_sq <- S * (S - 1) / (a1^2 + a2)             # оценка theta^2
  b_next   <- sum(1 / (1:m)^2)                      # сумма 1/i^2 до m включительно
  var_h <- (m - 2) / (6 * (m - 1)) * theta_w +
    (18 * m^2 * (3 * m + 2) * b_next - (88 * m^3 + 9 * m^2 - 13 * m + 6)) /
    (9 * m * (m - 1)^2) * theta_sq
  h_norm <- (pi_hat - theta_l) / sqrt(var_h)

  if (S < 3) { tajima_d <- NA_real_; h_norm <- NA_real_ }   # слишком мало сайтов
  c(S = S, theta_w = theta_w, pi = pi_hat, theta_h = theta_h,
    tajima_d = tajima_d, fay_wu_h = pi_hat - theta_h, h_norm = h_norm)
}

# ---- 5. Блочный складной нож -------------------------------------------------
# Соседние SNP сцеплены и не являются независимыми наблюдениями, поэтому
# стандартную ошибку оцениваем, по очереди исключая целые блоки генома.
# Статистика имеет вид отношения сумм: sum(num) / sum(den) (для f3, f4 den = 1).
# Возвращает оценку, стандартную ошибку и Z = оценка / ошибка.
block_jackknife <- function(num, den = rep(1, length(num)), block) {
  ok <- is.finite(num) & is.finite(den)
  num <- num[ok]; den <- den[ok]; block <- block[ok]
  est     <- sum(num) / sum(den)
  num_b   <- tapply(num, block, sum)
  den_b   <- tapply(den, block, sum)
  loo     <- (sum(num) - num_b) / (sum(den) - den_b)        # оценки без одного блока
  g       <- length(loo)
  se      <- sqrt((g - 1) / g * sum((loo - mean(loo))^2))
  c(estimate = est, se = se, z = est / se, n_blocks = g, n_snp = length(num))
}

# Номер блока для каждого SNP: хромосома разбивается на отрезки по block_bp
make_blocks <- function(chr, pos, block_bp = 5e6) {
  paste(chr, pos %/% block_bp, sep = ":")
}

# ---- 6. Скользящие окна ------------------------------------------------------
# Таблица окон шириной `width` с шагом `step` для всех хромосом
make_windows <- function(chrom_table, width, step) {
  rbindlist(lapply(seq_len(nrow(chrom_table)), function(i) {
    start <- seq(0, max(chrom_table$length[i] - width / 2, 0), by = step)
    data.table(chr = chrom_table$chr[i], start = start,
               end = pmin(start + width, chrom_table$length[i]))
  }))[, mid := (start + end) / 2][]
}

# Вклад каждого сайта в оценки тета (нужен для окон и для складного ножа).
# Вход: матрица проекций P из project_sites(). Выход: таблица по сайтам:
#   seg     - вероятность того, что сайт полиморфен в выборке из m линий;
#   pi      - вклад в среднее число попарных различий;
#   theta_h - вклад в тета Фэя и Ву (аллель "1" считается производным).
site_theta_terms <- function(P) {
  m <- ncol(P) - 1
  j <- 1:(m - 1)
  inner <- P[, j + 1, drop = FALSE]                 # столбцы для j = 1..m-1
  data.table(
    seg     = rowSums(inner),
    pi      = as.numeric(inner %*% (2 * j * (m - j) / (m * (m - 1)))),
    theta_h = as.numeric(inner %*% (2 * j^2 / (m * (m - 1))))
  )
}
