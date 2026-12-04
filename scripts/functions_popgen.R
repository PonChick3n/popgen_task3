# functions_popgen.R - общие функции популяционно-генетических расчётов
# Подключается скриптами этапов 2-5. Функции работают с матрицей гаплотипов hap
# (строки - образцы, столбцы - SNP; 0/1/NA), один образец - одна инбредная линия.
# Необходимые пакеты: data.table

# ---- 1. Число аллелей по популяциям -----------------------------------------
pop_counts <- function(hap, pop) {
  pops <- levels(droplevels(factor(pop)))
  n <- t(sapply(pops, function(p) colSums(!is.na(hap[pop == p, , drop = FALSE]))))
  k <- t(sapply(pops, function(p) colSums(hap[pop == p, , drop = FALSE], na.rm = TRUE)))
  list(n = n, k = k, p = k / n)
}

# ---- 2. Разнообразие и F_ST --------------------------------------------------
site_diversity <- function(k, n) {
  ifelse(n >= 2, 2 * k * (n - k) / (n * (n - 1)), NA_real_)
}

site_dxy <- function(p1, p2) p1 * (1 - p2) + p2 * (1 - p1)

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
project_sites <- function(k, n, m) {
  out <- matrix(NA_real_, nrow = length(k), ncol = m + 1, dimnames = list(NULL, 0:m))
  ok <- n >= m
  out[ok, ] <- t(mapply(function(ki, ni) dhyper(0:m, ki, ni - ki, m), k[ok], n[ok]))
  out
}

# ---- 4. Оценки тета и тесты нейтральности -----------------------------------
neutrality_stats <- function(xi) {
  m <- length(xi) + 1
  i <- 1:(m - 1)
  S <- sum(xi)
  a1 <- sum(1 / i); a2 <- sum(1 / i^2)

  theta_w <- S / a1
  pi_hat  <- sum(2 * i * (m - i) / (m * (m - 1)) * xi)
  theta_h <- sum(2 * i^2 / (m * (m - 1)) * xi)

  b1 <- (m + 1) / (3 * (m - 1))
  b2 <- 2 * (m^2 + m + 3) / (9 * m * (m - 1))
  c1 <- b1 - 1 / a1
  c2 <- b2 - (m + 2) / (a1 * m) + a2 / a1^2
  e1 <- c1 / a1
  e2 <- c2 / (a1^2 + a2)
  tajima_d <- (pi_hat - theta_w) / sqrt(e1 * S + e2 * S * (S - 1))

  theta_l  <- sum(i * xi) / (m - 1)
  theta_sq <- S * (S - 1) / (a1^2 + a2)
  b_next   <- sum(1 / (1:m)^2)
  var_h <- (m - 2) / (6 * (m - 1)) * theta_w +
    (18 * m^2 * (3 * m + 2) * b_next - (88 * m^3 + 9 * m^2 - 13 * m + 6)) /
    (9 * m * (m - 1)^2) * theta_sq
  fay_wu_h <- (pi_hat - theta_l) / sqrt(var_h)

  if (S < 3) { tajima_d <- NA_real_; fay_wu_h <- NA_real_ }
  c(S = S, theta_w = theta_w, pi = pi_hat, theta_h = theta_h,
    tajima_d = tajima_d, fay_wu_h = fay_wu_h)
}

# ---- 5. Блочный складной нож -------------------------------------------------
block_jackknife <- function(num, den = rep(1, length(num)), block) {
  ok <- is.finite(num) & is.finite(den)
  num <- num[ok]; den <- den[ok]; block <- block[ok]
  est     <- sum(num) / sum(den)
  num_b   <- tapply(num, block, sum)
  den_b   <- tapply(den, block, sum)
  loo     <- (sum(num) - num_b) / (sum(den) - den_b)
  g       <- length(loo)
  se      <- sqrt((g - 1) / g * sum((loo - mean(loo))^2))
  c(estimate = est, se = se, z = est / se, n_blocks = g, n_snp = length(num))
}

make_blocks <- function(chr, pos, block_bp = 5e6) {
  paste(chr, pos %/% block_bp, sep = ":")
}

# ---- 6. Скользящие окна ------------------------------------------------------
make_windows <- function(chrom_table, width, step) {
  rbindlist(lapply(seq_len(nrow(chrom_table)), function(i) {
    start <- seq(0, max(chrom_table$length[i] - width / 2, 0), by = step)
    data.table(chr = chrom_table$chr[i], start = start,
               end = pmin(start + width, chrom_table$length[i]))
  }))[, mid := (start + end) / 2][]
}

site_pi <- function(P) {
  m <- ncol(P) - 1
  j <- 1:(m - 1)
  as.numeric(P[, j + 1, drop = FALSE] %*% (2 * j * (m - j) / (m * (m - 1))))
}
