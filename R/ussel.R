# Üstel düzleştirme yöntemleri.

# Her yöntem: (x, parametreler, başlangıç) -> list(tahmin (bir adım ileri), durumlar, son durum, ongoru(k)).
ud_basit <- function(x, p, b) {
  S <- b$S0; n <- length(x); f <- numeric(n); Sv <- numeric(n)
  for (t in seq_len(n)) { f[t] <- S; S <- p$alfa * x[t] + (1 - p$alfa) * S; Sv[t] <- S }
  list(tahmin = f, durum = data.frame(S = Sv), ongoru = function(k) rep(S, length(k)))
}

ud_brown <- function(x, p, b) {
  a <- p$alfa; S <- b$S0; D <- b$S0; n <- length(x); f <- numeric(n); Sv <- Dv <- numeric(n)
  for (t in seq_len(n)) {
    f[t] <- (2 * S - D) + a / (1 - a) * (S - D)
    S <- a * x[t] + (1 - a) * S; D <- a * S + (1 - a) * D
    Sv[t] <- S; Dv[t] <- D
  }
  at <- 2 * S - D; bt <- a / (1 - a) * (S - D)
  list(tahmin = f, durum = data.frame(S = Sv, D = Dv, a = 2 * Sv - Dv, b = a / (1 - a) * (Sv - Dv)),
       ongoru = function(k) at + bt * k)
}

ud_holt <- function(x, p, b) {
  S <- b$S0; Tr <- b$T0; n <- length(x); f <- numeric(n); Sv <- Tv <- numeric(n)
  for (t in seq_len(n)) {
    f[t] <- S + Tr
    Sy <- p$alfa * x[t] + (1 - p$alfa) * (S + Tr)
    Tr <- p$beta * (Sy - S) + (1 - p$beta) * Tr
    S <- Sy; Sv[t] <- S; Tv[t] <- Tr
  }
  list(tahmin = f, durum = data.frame(S = Sv, T = Tv), ongoru = function(k) S + Tr * k)
}

ud_winters <- function(x, p, b, s, m, carp) {
  S <- b$S0; Tr <- b$T0; M <- b$M0; n <- length(x); f <- numeric(n); Sv <- Tv <- Mv <- numeric(n)
  for (t in seq_len(n)) {
    j <- m[t]
    f[t] <- if (carp) (S + Tr) * M[j] else S + Tr + M[j]
    Sy <- p$alfa * (if (carp) x[t] / M[j] else x[t] - M[j]) + (1 - p$alfa) * (S + Tr)
    Tr <- p$beta * (Sy - S) + (1 - p$beta) * Tr
    M[j] <- p$gamma * (if (carp) x[t] / Sy else x[t] - Sy) + (1 - p$gamma) * M[j]
    S <- Sy; Sv[t] <- S; Tv[t] <- Tr; Mv[t] <- M[j]
  }
  son <- m[n]
  list(tahmin = f, durum = data.frame(S = Sv, T = Tv, M = Mv),
       ongoru = function(k) { jj <- (son + k - 1) %% s + 1; if (carp) (S + Tr * k) * M[jj] else S + Tr * k + M[jj] })
}

#' Üstel düzleştirme: basit, Brown (çifte), Holt, Winters
#'
#' - basit: $S_t = \alpha Y_t + (1-\alpha)S_{t-1}$, $\hat Y_{t+1} = S_t$; trentsiz, mevsimsiz seri.
#'   $S_0$ serinin ortalaması (varsayılan) ya da ilk değeri.
#' - brown: $D_t = \alpha S_t + (1-\alpha)D_{t-1}$, $a_t = 2S_t - D_t$, $b_t = \alpha(S_t - D_t)/(1-\alpha)$,
#'   $\hat Y_{t+k} = a_t + b_t k$, $D_0 = S_0$; doğrusal trent.
#' - holt: $S_t = \alpha Y_t + (1-\alpha)(S_{t-1} + T_{t-1})$, $T_t = \beta(S_t - S_{t-1}) + (1-\beta)T_{t-1}$,
#'   $\hat Y_{t+k} = S_t + kT_t$; $S_0, T_0$ $Y_t = a + bt$ regresyonundan.
#' - winters: Holt + $M_t = \gamma(Y_t - S_t) + (1-\gamma)M_{t-s}$ (çarpımsalda oranlar), $\hat Y_{t+1} =
#'   S_t + T_t + M_{t-s+1}$ (çarpımsalda $(S_t + T_t)M_{t-s+1}$); başlangıç $Y_t = \beta_0 + \beta_1 t +$ kukla
#'   regresyonundan, kılavuz mevsimin endeksi 0.
#'
#' Verilmeyen düzleştirme katsayıları bir adım ileri hata kareleri toplamını en küçükleyerek bulunur.
#' @param baslangic Başlangıç değerlerini elle vermek için liste: `S0`, `T0`, `M0` (s uzunlukta, mevsim no sırasıyla).
#' @param S0 basit yöntemde "ortalama" ya da "ilk".
#' @param h Öngörü ufku.
#' @export
ussel_duzlestirme <- function(y, yontem = c("basit", "brown", "holt", "winters"), alfa = NULL, beta = NULL, gamma = NULL,
                              s = NULL, mevsim_turu = c("toplamsal", "carpimsal"), baslangic = NULL, S0 = c("ortalama", "ilk"),
                              ilk_mevsim = NULL, h = 0, guven = 0.95, eksik = "hata") {
  yontem <- match.arg(yontem); mevsim_turu <- match.arg(mevsim_turu); S0 <- match.arg(S0); guven_denetle(guven)
  y <- seri_al(y, eksik, en_az = 4)
  x <- as.numeric(y); n <- length(x); t <- seq_len(n)
  carp <- mevsim_turu == "carpimsal"
  m <- NULL
  if (yontem == "winters") {
    if (is.null(s)) s <- attr(y, "frekans")
    s <- tam_sayi_denetle(s, "s", 2)
    if (n < 2 * s) stop("Winters için en az iki tam periyot gerekli.", call. = FALSE)
    if (is.null(ilk_mevsim)) ilk_mevsim <- if (attr(y, "frekans") == s) attr(y, "baslangic")[2] else 1
    m <- mevsim_no(n, s, ilk_mevsim)
    if (carp && any(x <= 0)) stop("Çarpımsal Winters pozitif seri ister.", call. = FALSE)
  }
  # Başlangıç değerleri.
  b <- list()
  if (yontem == "basit") b$S0 <- if (S0 == "ortalama") mean(x) else x[1]
  if (yontem == "brown") b$S0 <- x[1]
  if (yontem == "holt") { k <- stats::lm.fit(cbind(1, t), x)$coefficients; b$S0 <- k[[1]]; b$T0 <- k[[2]] }
  if (yontem == "winters") {
    if (!carp) {
      ms <- mevsim_kuklasi(x, s = s, ilk_mevsim = ilk_mevsim, kilavuz = s, trent = TRUE)
      kk <- stats::setNames(ms$ek$katsayilar$tahmin, ms$ek$katsayilar$terim)
      b$S0 <- kk[["sabit"]]; b$T0 <- kk[["t"]]; b$M0 <- unname(ms$ek$mevsim_etkileri)
    } else {
      k <- stats::lm.fit(cbind(1, t), x)$coefficients
      oran <- x / (k[1] + k[2] * t)
      M0 <- vapply(seq_len(s), function(j) mean(oran[m == j]), numeric(1))
      b$S0 <- k[[1]]; b$T0 <- k[[2]]; b$M0 <- M0 / mean(M0)
    }
  }
  if (!is.null(baslangic)) b[names(baslangic)] <- baslangic
  calistir <- function(p) switch(yontem, basit = ud_basit(x, p, b), brown = ud_brown(x, p, b), holt = ud_holt(x, p, b),
                                 winters = ud_winters(x, p, b, s, m, carp))
  adlar <- switch(yontem, basit = "alfa", brown = "alfa", holt = c("alfa", "beta"), winters = c("alfa", "beta", "gamma"))
  verilen <- list(alfa = alfa, beta = beta, gamma = gamma)[adlar]
  for (a in adlar) if (!is.null(verilen[[a]]) && (verilen[[a]] <= 0 || verilen[[a]] >= 1))
    stop(sprintf("%s (0, 1) aralığında olmalı.", a), call. = FALSE)
  serbest <- adlar[vapply(verilen, is.null, logical(1))]
  parametre <- function(v) { p <- verilen; p[serbest] <- as.list(v); p }
  sse <- function(v) { r <- calistir(parametre(v)); sum((x - r$tahmin)^2) }
  if (length(serbest) == 1) {
    o <- stats::optimize(sse, c(1e-4, 1 - 1e-4)); deger <- o$minimum
  } else if (length(serbest) > 1) {
    o <- stats::optim(rep(0.3, length(serbest)), sse, method = "L-BFGS-B", lower = 1e-4, upper = 1 - 1e-4); deger <- o$par
  }
  p <- if (length(serbest)) parametre(deger) else verilen
  r <- calistir(p)
  e <- x - r$tahmin
  sigma2 <- sum(e^2) / n
  ol <- uyum_olcutleri(x, r$tahmin)
  lb <- portmanteau(e, gecikme = max(1, min(if (is.null(s)) 10 else 2 * s, n %/% 4)), amac = "artik")
  tablo <- cbind(data.frame(donem = donem_etiketi(n, attr(y, "frekans"), attr(y, "baslangic")), y = x, tahmin = r$tahmin, hata = e), r$durum)
  ongoru <- NULL
  if (h > 0) {
    k <- seq_len(h)
    f <- r$ongoru(k)
    ongoru <- data.frame(adim = k, ongoru = f)
    # Öngörü aralığı yalnız ETS karşılığı kapalı biçimde bilinen iki yöntemde (ek yöntem).
    z <- stats::qnorm(1 - (1 - guven) / 2)
    v <- switch(yontem, basit = sigma2 * (1 + (k - 1) * p$alfa^2),
                holt = sigma2 * (1 + (k - 1) * (p$alfa^2 + p$alfa * p$beta * k + p$beta^2 * k * (2 * k - 1) / 6)), NULL)
    if (!is.null(v)) { ongoru$alt <- f - z * sqrt(v); ongoru$ust <- f + z * sqrt(v) }
  }
  ad <- c(basit = "Basit üstel düzleştirme", brown = "Brown çifte üstel düzleştirme", holt = "Holt üstel düzleştirme",
          winters = sprintf("Winters üstel düzleştirme (%s)", mevsim_turu))[[yontem]]
  pv <- unlist(p)
  yorum <- sprintf("%s: %s%s. Bir adım ileri RMSE %s, MAPE %s. %s", ad,
                   paste(sprintf("%s = %s", names(pv), sayi(pv, 3)), collapse = ", "),
                   if (length(serbest)) sprintf(" (%s hata kareleri en küçüklenerek seçildi)", paste(serbest, collapse = ", ")) else "",
                   sayi(ol$ek$olcutler["RMSE"]), if (is.na(ol$ek$olcutler["MAPE"])) "tanımsız" else paste0("%", sayi(ol$ek$olcutler["MAPE"], 3)),
                   if (lb$p < 0.05) "Hatalarda otokorelasyon kalmış: yöntem serinin yapısını (trent / mevsim) karşılamıyor olabilir."
                   else "Hatalar akgürültü ile uyumlu.")
  if (yontem == "basit" && pv[["alfa"]] > 0.9) yorum <- paste(yorum, "alfa 1'e yakın: seri rastgele yürüyüşe benziyor, son değer en iyi öngörü; trent varsa Holt kullanın.")
  sonuc(ad, deger = pv, istatistik_adi = "düzleştirme katsayıları", yorum = paste0(yorum, eksik_notu(y)),
        varsayimlar = list(varsayim("Hatalar akgürültü", lb$p >= 0.05, sprintf("Ljung-Box p = %s.", sayi(lb$p, 3)),
                                    switch(yontem, basit = "Trent varsa Holt, mevsim varsa Winters.", brown = "Mevsim varsa Winters.",
                                           holt = "Mevsim varsa Winters.", winters = "Mevsimsel ARIMA deneyin."))),
        ek = list(yontem = yontem, baslangic = b, tablo = tablo, sse = sum(e^2), sigma2 = sigma2,
                  olcutler = ol$ek$olcutler, ongoru = ongoru))
}
