# Gecikme, fark ve hareketli ortalamalar.

# k dönem geri kaydırma: B^k y_t = y_{t-k}; ilk k değer NA.
geri_kaydir <- function(y, k) if (k == 0) y else c(rep(NA_real_, min(k, length(y))), utils::head(y, -k))

# Tek bir fark: y_t - y_{t-s}.
fark1 <- function(y, s = 1) y - geri_kaydir(y, s)

#' Gecikmeli seriler tablosu
#'
#' $y_{t-k} = B^k y_t$. Her sütun bir gecikme; ilk $k$ satır boştur (NA).
#' @param y Seri (vektör ya da ts).
#' @param gecikmeler Gecikme sayıları, ör. 1:2.
#' @return sonuc; `ek$tablo` data.frame (donem, y, y_t-1, ...).
#' @export
gecikme_tablosu <- function(y, gecikmeler = 1:2, eksik = "hata") {
  y <- seri_al(y, eksik, en_az = 2)
  tablo <- data.frame(donem = donem_etiketi(length(y), attr(y, "frekans"), attr(y, "baslangic")), y = as.numeric(y))
  for (k in gecikmeler) tablo[[paste0("y_t-", k)]] <- geri_kaydir(as.numeric(y), tam_sayi_denetle(k, "gecikme", 1))
  sonuc("Gecikmeli seriler (B^k y_t = y_{t-k})", deger = length(y),
        yorum = sprintf("%d gözlemlik seriden %s gecikmeli seriler üretildi; k gecikmeli seride ilk k dönem kaybolur.%s",
                        length(y), paste(gecikmeler, collapse = ", "), eksik_notu(y)),
        istatistik_adi = "gözlem sayısı", ek = list(tablo = tablo))
}

#' Fark alma
#'
#' $\Delta_s^m y_t = \Delta_s^{m-1}(y_t - y_{t-s})$. `d` kez birinci fark, ardından `D` kez `s`
#' gecikmeli (mevsimsel) fark alınır; iki işlem sıradan bağımsızdır.
#' @param d Birinci fark sayısı.
#' @param D Mevsimsel fark sayısı.
#' @param s Mevsimsel farkın gecikmesi (periyot).
#' @return Uzunluğu korunmuş vektör; hesaplanamayan baştaki değerler NA.
#' @export
fark <- function(y, d = 1, D = 0, s = 1) {
  # Baştaki NA (önceki bir farktan) kabul edilir; uzunluk korunduğu için hizalama bozulmaz.
  if (!is.numeric(y)) stop("y sayısal olmalı.", call. = FALSE)
  y <- as.numeric(y)
  d <- tam_sayi_denetle(d, "d"); D <- tam_sayi_denetle(D, "D"); s <- tam_sayi_denetle(s, "s", 1)
  for (i in seq_len(d)) y <- fark1(y, 1)
  for (i in seq_len(D)) y <- fark1(y, s)
  y
}

#' Fark tablosu
#'
#' Birden çok fark işlemini yan yana verir. `islemler` her biri `c(d, D, s)`
#' olan adlı bir liste; varsayılan $\Delta$, $\Delta^2$, $\Delta_4$, $\Delta_4^2$, $\Delta_2\Delta_4$.
#' @export
fark_tablosu <- function(y, islemler = list("fark" = c(1, 0, 1), "fark2" = c(2, 0, 1), "fark_s4" = c(0, 1, 4),
                                            "fark2_s4" = c(0, 2, 4), "fark_s2_s4" = NULL), eksik = "hata") {
  y <- seri_al(y, eksik, en_az = 2)
  tablo <- data.frame(donem = donem_etiketi(length(y), attr(y, "frekans"), attr(y, "baslangic")), y = as.numeric(y))
  for (ad in names(islemler)) {
    i <- islemler[[ad]]
    tablo[[ad]] <- if (is.null(i)) fark1(fark1(as.numeric(y), 4), 2) else fark(as.numeric(y), i[1], i[2], i[3])
  }
  sonuc("Fark tablosu", deger = length(y), istatistik_adi = "gözlem sayısı",
        yorum = sprintf("Her fark işlemi serinin başından gecikme toplamı kadar gözlem kaybettirir; birinci fark doğrusal trendi, s gecikmeli fark periyodu s olan mevsimselliği giderir.%s", eksik_notu(y)),
        ek = list(tablo = tablo))
}

#' Basit ve merkezi hareketli ortalama
#'
#' BHO: $(y_t + \dots + y_{t-k+1})/k$, yalnız geçmiş.
#' MHO tek $k$: $t$ çevresinde $k$ gözlemin ortalaması; çift $k$: uçlara 1/2 ağırlık,
#' $(\tfrac12 y_{t-k/2} + y_{t-k/2+1} + \dots + \tfrac12 y_{t+k/2})/k$ 
#' kaynak B9).
#' @param k Germe sayısı.
#' @param tur "bho" ya da "mho".
#' @return Uzunluğu korunmuş vektör (hesaplanamayan dönemler NA).
#' @export
hareketli_ortalama <- function(y, k, tur = c("bho", "mho")) {
  tur <- match.arg(tur)
  y <- as.numeric(seri_al(y, en_az = 2))
  k <- tam_sayi_denetle(k, "k", 2)
  if (k > length(y)) stop("Germe sayısı k gözlem sayısından büyük olamaz.", call. = FALSE)
  n <- length(y)
  if (tur == "bho") {
    cs <- c(0, cumsum(y))
    return(c(rep(NA_real_, k - 1), (cs[(k + 1):(n + 1)] - cs[1:(n - k + 1)]) / k))
  }
  w <- if (k %% 2 == 1) rep(1, k) / k else c(0.5, rep(1, k - 1), 0.5) / k
  h <- (length(w) - 1) / 2
  out <- rep(NA_real_, n)
  if (n > 2 * h) for (t in (h + 1):(n - h)) out[t] <- sum(w * y[(t - h):(t + h)])
  out
}

#' Hareketli ortalama tablosu
#'
#' Birden çok germe sayısı için BHO ve MHO sütunları.
#' @export
hareketli_ortalama_tablosu <- function(y, k = c(4, 7), tur = c("bho", "mho"), eksik = "hata") {
  y <- seri_al(y, eksik, en_az = 2)
  tablo <- data.frame(donem = donem_etiketi(length(y), attr(y, "frekans"), attr(y, "baslangic")), y = as.numeric(y))
  for (tt in tur) for (kk in k) tablo[[sprintf("%s_%d", tt, kk)]] <- hareketli_ortalama(y, kk, tt)
  kayip <- vapply(k, function(kk) kk - 1, numeric(1))
  sonuc("Hareketli ortalamalar", deger = length(y), istatistik_adi = "gözlem sayısı",
        yorum = sprintf("Germe sayısı büyüdükçe seri daha çok düzleşir ama daha çok dönem kaybolur (k = %s için BHO'da %s dönem). Mevsimsel seride k periyoda eşit seçilirse mevsim etkisi tamamen ortalanır.%s",
                        paste(k, collapse = ", "), paste(kayip, collapse = ", "), eksik_notu(y)),
        ek = list(tablo = tablo))
}
