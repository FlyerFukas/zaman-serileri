# Normallik incelemesi.

momentler <- function(x) {
  m <- x - mean(x)
  m2 <- mean(m^2)
  list(carpiklik = mean(m^3) / m2^1.5, basiklik = mean(m^4) / m2^2)
}

#' Jarque-Bera normallik testi
#'
#' $JB = \frac{T - k}{6}\left(Ç^2 + \frac{(B - 3)^2}{4}\right) \sim \chi^2_2$; $Ç$ çarpıklık, $B$ basıklık
#' (momentler $T$'ye bölünerek). Varsayılan $k = 0$ (Jarque-Bera, tseries); kaynak $(T-2)/6$ yazıyor:
#' `k_parametre = 2` (regresyon artığında kestirilen parametre sayısı).
#' $H_0$: seri normal dağılımdan geliyor. Bu testte $H_0$'ın reddedilmemesi istenir.
#' @export
jarque_bera <- function(y, k_parametre = 0, alfa = 0.05, eksik = "hata") {
  alfa_denetle(alfa)
  y <- seri_al(y, eksik, en_az = 8)
  T <- length(y)
  mo <- momentler(as.numeric(y))
  fazla <- mo$basiklik - 3
  JB <- (T - k_parametre) / 6 * (mo$carpiklik^2 + fazla^2 / 4)
  p <- stats::pchisq(JB, 2, lower.tail = FALSE)
  neden <- if (abs(mo$carpiklik) > abs(fazla) / 2) "çarpıklık" else "basıklık (kalın / ince kuyruk)"
  yorum <- if (p < alfa) sprintf("JB = %s, %s: normallik reddedildi; sapmanın ana kaynağı %s (Ç = %s, B - 3 = %s). Öngörü aralıkları normal varsayımıyla kurulacaksa güvenilmez olabilir.",
                                 sayi(JB), karar_metni(p, alfa), neden, sayi(mo$carpiklik, 3), sayi(fazla, 3))
           else sprintf("JB = %s, %s: normallikten anlamlı sapma yok (Ç = %s, B - 3 = %s). Küçük T'de JB'nin gücü düşüktür; Shapiro-Wilk ile birlikte okuyun.",
                        sayi(JB), karar_metni(p, alfa), sayi(mo$carpiklik, 3), sayi(fazla, 3))
  sonuc("Jarque-Bera normallik testi", deger = JB, p = p, istatistik_adi = "JB", yorum = paste0(yorum, eksik_notu(y)),
        etki = list(ad = "çarpıklık", deger = mo$carpiklik, yorum = "0 simetrik"),
        varsayimlar = list(varsayim("Örneklem büyüklüğü", T >= 30, sprintf("T = %d; JB asimptotik bir testtir.", T),
                                    "T < 30 için Shapiro-Wilk'i esas alın.")),
        ek = list(carpiklik = mo$carpiklik, basiklik = mo$basiklik, fazla_basiklik = fazla, carpan = (T - k_parametre) / 6, T = T))
}

#' Normallik testleri bir arada
#'
#' Kaynağın listesi: Kolmogorov-Smirnov (Lilliefors düzeltmeli), Shapiro-Wilk, Anderson-Darling,
#' Jarque-Bera, Cramér-von Mises, ki-kare (Pearson). Shapiro-Wilk çoğu alternatife karşı en güçlüsüdür.
#' @return sonuc; `deger` = Shapiro-Wilk W, `ek$tablo` tüm testler.
#' @export
normallik_testleri <- function(y, alfa = 0.05, eksik = "hata") {
  y <- seri_al(y, eksik, en_az = 8)
  x <- as.numeric(y)
  sw <- stats::shapiro.test(x)
  testler <- list(
    "Shapiro-Wilk" = sw,
    "Anderson-Darling" = nortest::ad.test(x),
    "Cramér-von Mises" = nortest::cvm.test(x),
    "Kolmogorov-Smirnov (Lilliefors)" = nortest::lillie.test(x),
    "Ki-kare (Pearson)" = nortest::pearson.test(x))
  jb <- jarque_bera(y, alfa = alfa)
  tablo <- data.frame(test = c(names(testler), "Jarque-Bera"),
                      istatistik = c(vapply(testler, function(t) unname(t$statistic), numeric(1)), jb$deger),
                      p = c(vapply(testler, function(t) t$p.value, numeric(1)), jb$p))
  tablo$red <- tablo$p < alfa
  yorum <- sprintf("%d testin %d tanesi normalliği %%%s düzeyinde reddediyor. Karar için Shapiro-Wilk (W = %s, p = %s) esas alınır; testler aynı sonucu vermiyorsa sapma küçüktür ve kuyruk / çarpıklık ayrıntısına (JB) bakın.",
                   nrow(tablo), sum(tablo$red), 100 * alfa, sayi(sw$statistic), sayi(sw$p.value, 3))
  sonuc("Normallik testleri", deger = unname(sw$statistic), p = sw$p.value, istatistik_adi = "Shapiro-Wilk W",
        yorum = paste0(yorum, eksik_notu(y)), ek = list(tablo = tablo))
}
