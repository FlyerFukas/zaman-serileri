# Deterministik trent, mevsim kuklaları ve uyum ölçütleri.

#' Uyum ölçütleri
#'
#' MAE, MSE, RMSE, MAPE (yüzde, $|e_t / y_t|$) ve Theil U:
#' $U_1 = \sqrt{\tfrac1T\sum e_t^2} / (\sqrt{\tfrac1T\sum y_t^2} + \sqrt{\tfrac1T\sum\hat y_t^2})$, [0, 1] aralığında,
#' 0 tam uyum. $U_2$ öngörüyü naif öngörüyle ($\hat y_{t+1} = y_t$) kıyaslar: $U_2 < 1$ naiften iyi.
#' @param theil_esik kaynak "0.55'ten küçükse çok iyi uyum" kuralı; verilirse yorumda kullanılır (klasik yolu).
#' @return sonuc; `deger` = RMSE, `ek$olcutler` adlı vektör.
#' @export
uyum_olcutleri <- function(gercek, tahmin, theil_esik = NULL) {
  y <- as.numeric(gercek); f <- as.numeric(tahmin)
  if (length(y) != length(f)) stop("gercek ve tahmin aynı uzunlukta olmalı.", call. = FALSE)
  tamam <- !is.na(y) & !is.na(f)
  if (sum(tamam) < 2) stop("En az iki eşleşen (NA olmayan) gözlem gerekli.", call. = FALSE)
  dusen <- sum(!tamam)
  y <- y[tamam]; f <- f[tamam]
  e <- y - f
  T <- length(y)
  mape <- if (any(y == 0)) NA_real_ else 100 * mean(abs(e / y))
  u1 <- sqrt(mean(e^2)) / (sqrt(mean(y^2)) + sqrt(mean(f^2)))
  u2 <- if (T > 2 && all(y[-T] != 0)) sqrt(sum(((f[-1] - y[-1]) / y[-T])^2) / sum(((y[-1] - y[-T]) / y[-T])^2)) else NA_real_
  ol <- c(MAE = mean(abs(e)), MSE = mean(e^2), RMSE = sqrt(mean(e^2)), MAPE = mape, Theil_U1 = u1, Theil_U2 = u2)
  yorum <- sprintf("Ortalama mutlak hata %s, RMSE %s%s; Theil U1 = %s (0 tam uyum).", sayi(ol["MAE"]), sayi(ol["RMSE"]),
                   if (is.na(mape)) " (MAPE: seride 0 var, tanımsız)" else sprintf(", ortalama yüzde hata %s", paste0("%", sayi(mape, 3))), sayi(u1, 3))
  if (!is.na(u2)) yorum <- paste(yorum, if (u2 < 1) sprintf("U2 = %s < 1: model naif öngörüden (son değeri tekrar etmek) daha iyi.", sayi(u2, 3))
                                  else sprintf("U2 = %s >= 1: model naif öngörüden daha iyi değil.", sayi(u2, 3)))
  if (!is.null(theil_esik)) yorum <- paste(yorum, sprintf("Klasik kuralı (U1 < %s): %s.", theil_esik, if (u1 < theil_esik) "sağlanıyor" else "sağlanmıyor"))
  if (dusen > 0) yorum <- paste(yorum, sprintf("%d eşleşmeyen (NA) dönem hesaba girmedi.", dusen))
  sonuc("Uyum ölçütleri", deger = unname(ol["RMSE"]), istatistik_adi = "RMSE", yorum = yorum,
        ek = list(olcutler = ol, T = T, dusen = dusen))
}

trent_tasarimi <- function(t, tur) {
  switch(tur, dogrusal = cbind(sabit = 1, t = t), karesel = cbind(sabit = 1, t = t, t2 = t^2),
         kubik = cbind(sabit = 1, t = t, t2 = t^2, t3 = t^3), ustel = cbind(sabit = 1, t = t), lojistik = cbind(sabit = 1, t = t))
}

#' Deterministik trent modeli
#'
#' Doğrusal $\beta_0 + \beta_1 t$, karesel, kübik, üstel ($\ln y_t = \ln\beta_0 + \beta_1 t$) ve lojistik
#' ($\ln(L/y_t - 1) = \beta_0 + \beta_1 t$, $L$ serinin en büyük değerinden büyük) trentler EKK ile
#' ($\hat\beta = (X'X)^{-1}X'y$) kestirilir. Sınanan $H_0$ modelin en yüksek dereceli
#' katsayısının sıfır olmasıdır (doğrusal / üstel / lojistik: $\beta_1$, karesel: $\beta_2$, kübik: $\beta_3$).
#' Artıklarda otokorelasyon varsa EKK standart hataları küçük çıkar ve $t$ testi yanıltır (Montgomery ve
#' diğ. 2012, 14.1): bu durumda `cochrane_orcutt()` önerilir.
#' @param tur "dogrusal", "karesel", "kubik", "ustel", "lojistik".
#' @param L Lojistik tavan; verilmezse en büyük değerin 1.05 katı (uyarıyla).
#' @param h Öngörü ufku (dönem).
#' @export
deterministik_trent <- function(y, tur = c("dogrusal", "karesel", "kubik", "ustel", "lojistik"), L = NULL, h = 0,
                                alfa = 0.05, eksik = "hata") {
  tur <- match.arg(tur); alfa_denetle(alfa)
  y <- seri_al(y, eksik, en_az = 5)
  x <- as.numeric(y); T <- length(x); t <- seq_len(T)
  uyarilar_ek <- character(0)
  z <- x
  if (tur == "ustel") {
    if (any(x <= 0)) stop("Üstel trent için tüm değerler pozitif olmalı (logaritma).", call. = FALSE)
    z <- log(x)
  } else if (tur == "lojistik") {
    if (any(x <= 0)) stop("Lojistik trent için tüm değerler pozitif olmalı.", call. = FALSE)
    if (is.null(L)) { L <- 1.05 * max(x); uyarilar_ek <- sprintf("L verilmedi, en büyük değerin 1.05 katı (%s) alındı; sonuç L'ye duyarlıdır.", sayi(L)) }
    if (L <= max(x)) stop("L serinin en büyük değerinden büyük olmalı.", call. = FALSE)
    z <- log(L / x - 1)
  }
  X <- trent_tasarimi(t, tur)
  fit <- stats::lm.fit(X, z)
  k <- ncol(X); sd <- T - k
  s2 <- sum(fit$residuals^2) / sd
  V <- s2 * chol2inv(qr.R(fit$qr))
  b <- fit$coefficients; se <- sqrt(diag(V)); tst <- b / se; p <- 2 * stats::pt(-abs(tst), sd)
  katsayilar <- data.frame(terim = colnames(X), tahmin = b, se = se, t = tst, p = p, row.names = NULL)
  donus <- function(zz) switch(tur, ustel = exp(zz), lojistik = L / (1 + exp(zz)), zz)
  uyum <- donus(as.numeric(X %*% b))
  e <- x - uyum
  if (tur == "ustel") katsayilar$tahmin_orijinal <- c(exp(b[1]), b[2])
  test_j <- k
  ol <- uyum_olcutleri(x, uyum)
  lb <- portmanteau(e, gecikme = max(1, min(10, T %/% 4)), amac = "artik")
  dw <- sum(diff(e)^2) / sum(e^2)
  ongoru <- NULL
  if (h > 0) {
    th <- T + seq_len(h)
    Xh <- trent_tasarimi(th, tur)
    zh <- as.numeric(Xh %*% b)
    seh <- sqrt(s2 + rowSums((Xh %*% V) * Xh))
    q <- stats::qt(1 - alfa / 2, sd)
    ongoru <- data.frame(t = th, ongoru = donus(zh), alt = donus(zh - q * seh), ust = donus(zh + q * seh))
    if (tur == "lojistik") ongoru[, c("alt", "ust")] <- ongoru[, c("ust", "alt")]
  }
  ad <- c(dogrusal = "Doğrusal", karesel = "Karesel", kubik = "Kübik", ustel = "Üstel", lojistik = "Lojistik")[[tur]]
  anlamli <- p[test_j] < alfa
  yorum <- sprintf("%s deterministik trent: %s = %s (se %s), %s; %s. RMSE = %s.",
                   ad, colnames(X)[test_j], sayi(b[test_j]), sayi(se[test_j]), karar_metni(p[test_j], alfa),
                   if (anlamli) sprintf("%s trent varlığından söz edilebilir", tolower(ad)) else sprintf("%s trent gösterilemedi", tolower(ad)),
                   sayi(ol$ek$olcutler["RMSE"]))
  if (tur == "dogrusal") yorum <- paste(yorum, sprintf("Seri dönem başına ortalama %s birim değişiyor.", sayi(b[2])))
  if (tur == "ustel") yorum <- paste(yorum, sprintf("Dönem başına büyüme oranı %s.", yuzde(exp(b[2]) - 1, 2)))
  if (lb$p < alfa) yorum <- paste(yorum, "Artıklar ilişkili: t testi ve aralıklar fazla iyimser olabilir; trent stokastik olabilir (birim_kok_testi) ya da Cochrane-Orcutt gerekir.")
  sonuc(sprintf("%s deterministik trent", ad), deger = b, se = se, p = unname(p[test_j]), istatistik_adi = "katsayılar",
        yorum = paste0(paste(c(yorum, uyarilar_ek), collapse = " "), eksik_notu(y)),
        etki = list(ad = "R2", deger = 1 - sum((z - X %*% b)^2) / sum((z - mean(z))^2), yorum = "dönüştürülmüş ölçekte belirlilik"),
        varsayimlar = list(
          varsayim("Artıklar ilişkisiz", lb$p >= alfa, sprintf("Ljung-Box p = %s, Durbin-Watson d = %s.", sayi(lb$p, 3), sayi(dw, 3)),
                   "cochrane_orcutt() ile AR(1) hatalı model kurun ya da birim kökü sınayın."),
          varsayim("Artıklar normal", if (T >= 8) stats::shapiro.test(e)$p.value >= alfa else NA,
                   if (T >= 8) sprintf("Shapiro-Wilk p = %s.", sayi(stats::shapiro.test(e)$p.value, 3)) else "T < 8, denetlenmedi.",
                   "Küçük örneklemde t testi yaklaşık kalır; dönüşüm deneyin.")),
        ek = list(tur = tur, katsayilar = katsayilar, uyum = uyum, artik = e, olcutler = ol$ek$olcutler,
                  durbin_watson = dw, L = L, sd = sd, ongoru = ongoru))
}

#' Deterministik mevsimsellik: kukla değişkenli EKK
#'
#' $y_t = \alpha_0 + \sum_{j \ne \text{kılavuz}} \alpha_j S_{tj} [+ \beta t] + \varepsilon_t$.
#' Bir kukla kılavuz olarak dışarıda bırakılır (tam çoklu bağlantı). Mevsimsellik kararı ortak $F$ testiyle
#' ($H_0$: tüm $\alpha_j = 0$) verilir; kaynağın tek tek $t$ testleri `ek$katsayilar`'da (klasik yolu).
#' @param s Periyot (4 çeyrek, 12 ay).
#' @param ilk_mevsim İlk gözlemin mevsimi (1..s); ts verilirse oradan alınır.
#' @param kilavuz Dışarıda bırakılan mevsim (varsayılan s, kaynakta $S_4$).
#' @param trent TRUE ise $\beta t$ terimi eklenir (trent ve mevsim birlikte).
#' @export
mevsim_kuklasi <- function(y, s = NULL, ilk_mevsim = NULL, kilavuz = NULL, trent = FALSE, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  y <- seri_al(y, eksik, en_az = 6)
  if (is.null(s)) s <- attr(y, "frekans")
  s <- tam_sayi_denetle(s, "s", 2)
  if (is.null(ilk_mevsim)) ilk_mevsim <- if (attr(y, "frekans") == s) attr(y, "baslangic")[2] else 1
  if (is.null(kilavuz)) kilavuz <- s
  x <- as.numeric(y); T <- length(x)
  if (T < 2 * s) stop(sprintf("Mevsim etkisini ayırmak için en az iki tam periyot (%d gözlem) gerekli.", 2 * s), call. = FALSE)
  m <- mevsim_no(T, s, ilk_mevsim)
  digerleri <- setdiff(seq_len(s), kilavuz)
  S <- vapply(digerleri, function(j) as.numeric(m == j), numeric(T))
  colnames(S) <- paste0("S", digerleri)
  X <- cbind(sabit = 1, S)
  X0 <- matrix(1, T, 1, dimnames = list(NULL, "sabit"))
  if (trent) { X <- cbind(X, t = seq_len(T)); X0 <- cbind(X0, t = seq_len(T)) }
  tam <- stats::lm.fit(X, x); kisit <- stats::lm.fit(X0, x)
  sse1 <- sum(tam$residuals^2); sse0 <- sum(kisit$residuals^2)
  df1 <- s - 1; df2 <- T - ncol(X)
  F <- ((sse0 - sse1) / df1) / (sse1 / df2)
  p <- stats::pf(F, df1, df2, lower.tail = FALSE)
  V <- sse1 / df2 * chol2inv(qr.R(tam$qr))
  b <- tam$coefficients; se <- sqrt(diag(V)); tt <- b / se
  katsayilar <- data.frame(terim = colnames(X), tahmin = b, se = se, t = tt, p = 2 * stats::pt(-abs(tt), df2), row.names = NULL)
  etkiler <- c(stats::setNames(0, paste0("S", kilavuz)), stats::setNames(b[paste0("S", digerleri)], paste0("S", digerleri)))
  etkiler <- etkiler[paste0("S", seq_len(s))]
  eta2 <- (sse0 - sse1) / sse0
  tek <- katsayilar[grepl("^S", katsayilar$terim), ]
  yorum <- sprintf("Ortak F(%d, %d) = %s, %s: %s. Kılavuz mevsim S%d alınınca diğer mevsimler %s ile %s birim farklı; trent dışı değişkenliğin %s kadarını mevsim kuklaları açıklıyor.",
                   df1, df2, sayi(F), karar_metni(p, alfa),
                   if (p < alfa) "deterministik mevsimsellikten söz edilebilir" else "deterministik mevsimsellik gösterilemedi",
                   kilavuz, sayi(min(b[paste0("S", digerleri)])), sayi(max(b[paste0("S", digerleri)])), yuzde(eta2))
  if (any(tek$p < alfa) != (p < alfa))
    yorum <- paste(yorum, "Tek tek t testleri (klasik yolu) ortak F ile farklı karar veriyor; birden çok t testi birinci tür hatayı şişirir, F esas alınır.")
  sonuc("Deterministik mevsimsellik (kukla değişkenli EKK)", deger = F, p = p, istatistik_adi = "F",
        yorum = paste0(yorum, eksik_notu(y)),
        etki = list(ad = "kısmi eta kare", deger = eta2, yorum = "mevsimin açıkladığı pay"),
        ek = list(katsayilar = katsayilar, mevsim_etkileri = etkiler, sd = c(df1, df2), kilavuz = kilavuz, s = s,
                  uyum = as.numeric(X %*% b), X = X))
}
