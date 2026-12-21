# Klasik ayrıştırma yöntemi.

#' Mevsim ortalamalarını endekse çevirme
#'
#' Toplamsal: ortalamaların ortalaması her birinden çıkarılır (endekslerin toplamı 0).
#' Çarpımsal: ortalamaların ortalamasına bölünür (endekslerin ortalaması 1, toplamı s). kaynak
#' çarpımsalda "çarpımı 1" diyor; ortalamaya bölmek çarpımı değil ortalamayı 1 yapar.
#' @export
endeks_merkezle <- function(ortalamalar, tur = c("toplamsal", "carpimsal")) {
  tur <- match.arg(tur)
  if (tur == "toplamsal") ortalamalar - mean(ortalamalar) else ortalamalar / mean(ortalamalar)
}

#' Klasik ayrıştırma (toplamsal ya da çarpımsal)
#'
#' Adımlar: (1) periyot kadar germeli MHO; (2) seri - MHO (seri / MHO) = mevsim + hata;
#' (3) her mevsimin ortalaması; (4) ortalamalar merkezlenir: saf mevsim endeksi $\hat M_t$;
#' (5) seri - endeks (seri / endeks) = mevsimden arındırılmış seri, buna $\beta_0 + \beta_1 t$ EKK ile
#' uydurulur: saf trent $\hat T_t$; (6) $\hat y_t = \hat T_t + \hat M_t$ ($\hat T_t \times \hat M_t$), öngörü
#' aynı denklemle ileri taşınır. Mevsim endeksi `stats::decompose` ile aynı tanımdır.
#' @param s Periyot.
#' @param ilk_mevsim İlk gözlemin mevsimi (1..s).
#' @param h Öngörü ufku.
#' @export
ayristir <- function(y, s = NULL, tur = c("toplamsal", "carpimsal"), ilk_mevsim = NULL, h = 0, alfa = 0.05, eksik = "hata") {
  tur <- match.arg(tur)
  y <- seri_al(y, eksik, en_az = 6)
  if (is.null(s)) s <- attr(y, "frekans")
  s <- tam_sayi_denetle(s, "s", 2)
  if (is.null(ilk_mevsim)) ilk_mevsim <- if (attr(y, "frekans") == s) attr(y, "baslangic")[2] else 1
  x <- as.numeric(y); T <- length(x)
  if (T < 2 * s) stop(sprintf("Ayrıştırma için en az iki tam periyot (%d gözlem) gerekli.", 2 * s), call. = FALSE)
  if (tur == "carpimsal" && any(x <= 0)) stop("Çarpımsal model pozitif seri ister.", call. = FALSE)
  carp <- tur == "carpimsal"
  mho <- hareketli_ortalama(x, s, "mho")
  mevsim_ham <- if (carp) x / mho else x - mho
  m <- mevsim_no(T, s, ilk_mevsim)
  ortalamalar <- vapply(seq_len(s), function(j) mean(mevsim_ham[m == j], na.rm = TRUE), numeric(1))
  endeks <- endeks_merkezle(ortalamalar, tur)
  Mt <- endeks[m]
  arin <- if (carp) x / Mt else x - Mt
  t <- seq_len(T)
  tr <- stats::lm.fit(cbind(1, t), arin)
  b <- tr$coefficients
  Tt <- b[1] + b[2] * t
  yhat <- if (carp) Tt * Mt else Tt + Mt
  e <- x - yhat
  # Trent katsayılarının anlamlılığı (geçerlilik koşulu 1, kaynak).
  s2 <- sum(tr$residuals^2) / (T - 2)
  se <- sqrt(diag(s2 * solve(crossprod(cbind(1, t)))))
  p_b1 <- 2 * stats::pt(-abs(b[2] / se[2]), T - 2)
  ol <- uyum_olcutleri(x, yhat)
  lb <- portmanteau(e, gecikme = max(1, min(2 * s, T %/% 4)), amac = "artik")
  tablo <- data.frame(donem = donem_etiketi(T, attr(y, "frekans"), attr(y, "baslangic")), y = x, mevsim_no = m, mho = mho,
                      mevsim_ham = mevsim_ham, endeks = Mt, arindirilmis = arin, trent = Tt, tahmin = yhat, hata = e)
  ongoru <- NULL
  if (h > 0) ongoru <- ayristirma_ongoru(b[1], b[2], endeks, T + seq_len(h), tur, ilk_mevsim)$ek$tablo
  u1 <- ol$ek$olcutler["Theil_U1"]
  yorum <- sprintf("%s ayrıştırma (s = %d): mevsim endeksleri %s; trent dönem başına %s (p = %s). Uyum: RMSE %s, Theil U1 %s. %s",
                   if (carp) "Çarpımsal" else "Toplamsal", s, paste(sayi(endeks, 4), collapse = ", "),
                   sayi(b[2]), sayi(p_b1, 3), sayi(ol$ek$olcutler["RMSE"]), sayi(u1, 3),
                   if (lb$p < alfa) "Hatalar akgürültü değil: yöntem bu seriyi yeterince açıklamıyor (döngüsel bileşen ya da doğrusal olmayan trent olabilir)."
                   else "Hatalar akgürültü ile uyumlu.")
  sonuc(sprintf("Klasik ayrıştırma (%s)", tur), deger = endeks, istatistik_adi = "mevsim endeksleri",
        yorum = paste0(yorum, eksik_notu(y)),
        varsayimlar = list(
          varsayim("Trent katsayısı anlamlı", p_b1 < alfa, sprintf("beta_1 = %s, p = %s.", sayi(b[2]), sayi(p_b1, 3)), "Trent yoksa ayrıştırma yerine mevsim kuklası ya da Winters kullanın."),
          varsayim("Hatalar akgürültü", lb$p >= alfa, sprintf("Ljung-Box p = %s.", sayi(lb$p, 3)), "Box-Jenkins (mevsimsel ARIMA) ya da Winters deneyin."),
          varsayim("Endeks merkezli", abs(if (carp) mean(endeks) - 1 else sum(endeks)) < 1e-8,
                   if (carp) "endekslerin ortalaması 1." else "endekslerin toplamı 0.", "")),
        ek = list(tur = tur, s = s, mevsim_ortalamalari = ortalamalar, endeks = endeks, trent_katsayilari = b,
                  tablo = tablo, olcutler = ol$ek$olcutler, ongoru = ongoru))
}

#' Ayrıştırma ile öngörü
#'
#' $\hat y_t = (\hat\beta_0 + \hat\beta_1 t) + \hat M_t$ (çarpımsalda çarpım), $t$ dönemin sıra numarası.
#' @param b0,b1 Trent doğrusu.
#' @param endeks s uzunluğunda mevsim endeksi.
#' @param t Öngörü yapılacak dönemlerin sıra numaraları.
#' @param ilk_mevsim t = 1 döneminin mevsimi.
#' @export
ayristirma_ongoru <- function(b0, b1, endeks, t, tur = c("toplamsal", "carpimsal"), ilk_mevsim = 1) {
  tur <- match.arg(tur)
  s <- length(endeks)
  m <- ((ilk_mevsim - 1) + t - 1) %% s + 1
  Tt <- b0 + b1 * t
  f <- if (tur == "carpimsal") Tt * endeks[m] else Tt + endeks[m]
  tablo <- data.frame(t = t, mevsim_no = m, trent = Tt, endeks = endeks[m], ongoru = f)
  sonuc("Ayrıştırma öngörüsü", deger = f, istatistik_adi = "öngörü",
        yorum = sprintf("t = %s için trent %s, mevsim endeksi %s, öngörü %s.", paste(t, collapse = ", "),
                        paste(sayi(Tt), collapse = ", "), paste(sayi(endeks[m]), collapse = ", "), paste(sayi(f), collapse = ", ")),
        ek = list(tablo = tablo))
}
