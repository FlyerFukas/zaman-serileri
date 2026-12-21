# Girdi denetimi ve ortak küçük yardımcılar.

yuzde <- function(x, basamak = 1) paste0("%", formatC(100 * x, format = "f", digits = basamak))
sayi <- function(x, basamak = 4) format(signif(x, basamak), big.mark = "", scientific = FALSE, trim = TRUE)

# Eksik değer politikası (KATALOG ortak kuralı): "hata" (varsayılan) ya da "dusur" / "cikar".
# Zaman serisinde eksik değeri düşürmek aralıkları eşitsiz yapar; bu yüzden düşen sayı her zaman bildirilir.
eksik_politikasi <- function(eksik) {
  eksik <- match.arg(eksik, c("hata", "dusur", "cikar"))
  if (eksik == "cikar") "dusur" else eksik
}

#' Seriyi sayısal vektöre çevirir (iç işlev, dışa açık değil)
#'
#' Kabul edilen: sayısal vektör, `ts`, tek sütunlu data.frame ya da sayısal sütun adı verilmiş data.frame.
#' Dönem bilgisi (`frekans`, `baslangic`) `ts`'den alınır, yoksa 1 / 1.
#' @noRd
seri_al <- function(y, eksik = "hata", ad = "y", en_az = 3, sutun = NULL) {
  frekans <- 1
  baslangic <- c(1, 1)
  if (is.data.frame(y)) {
    if (!is.null(sutun)) y <- y[[sutun]]
    else if (ncol(y) == 1) y <- y[[1]]
    else stop(sprintf("%s: çok sütunlu data.frame için sutun = verin.", ad), call. = FALSE)
  }
  if (stats::is.ts(y)) {
    frekans <- stats::frequency(y)
    baslangic <- stats::start(y)
  }
  if (!is.numeric(y)) stop(sprintf("%s sayısal bir vektör ya da ts olmalı.", ad), call. = FALSE)
  y <- as.numeric(y)
  dusen <- 0L
  if (anyNA(y)) {
    if (eksik_politikasi(eksik) == "hata")
      stop(sprintf("%s %d eksik değer içeriyor; zaman serisinde eksik gözlem aralıkları bozar. Önce doldurun ya da eksik = \"dusur\" verin.",
                   ad, sum(is.na(y))), call. = FALSE)
    dusen <- sum(is.na(y))
    y <- y[!is.na(y)]
  }
  if (any(!is.finite(y))) stop(sprintf("%s sonsuz değer içeriyor.", ad), call. = FALSE)
  if (length(y) < en_az) stop(sprintf("%s en az %d gözlem içermeli (şu an %d).", ad, en_az, length(y)), call. = FALSE)
  structure(y, frekans = frekans, baslangic = baslangic, dusen = dusen)
}

# Düşen eksik değer için yorum eki.
eksik_notu <- function(y) {
  d <- attr(y, "dusen")
  if (!is.null(d) && d > 0) sprintf(" %d eksik gözlem düşürüldü; aralıklar artık eşit olmayabilir.", d) else ""
}

alfa_denetle <- function(alfa) {
  if (!is.numeric(alfa) || length(alfa) != 1 || alfa <= 0 || alfa >= 0.5)
    stop("alfa (0, 0.5) aralığında tek bir sayı olmalı.", call. = FALSE)
  alfa
}

guven_denetle <- function(guven) {
  if (!is.numeric(guven) || length(guven) != 1 || guven <= 0 || guven >= 1)
    stop("guven (0, 1) aralığında tek bir sayı olmalı.", call. = FALSE)
  guven
}

tam_sayi_denetle <- function(x, ad, en_az = 0) {
  if (!is.numeric(x) || length(x) != 1 || x != round(x) || x < en_az)
    stop(sprintf("%s en az %d olan tek bir tam sayı olmalı.", ad, en_az), call. = FALSE)
  as.integer(x)
}

# Dönem etiketi: frekans 4 ise "1998 Ç1", 12 ise "1995-03", 1 ise sıra numarası.
donem_etiketi <- function(n, frekans = 1, baslangic = c(1, 1)) {
  if (frekans == 1) return(as.character(seq(baslangic[1], length.out = n)))
  sira <- (baslangic[2] - 1) + seq_len(n) - 1
  yil <- baslangic[1] + sira %/% frekans
  alt <- sira %% frekans + 1
  if (frekans == 4) paste0(yil, " Ç", alt)
  else if (frekans == 12) sprintf("%d-%02d", yil, alt)
  else paste0(yil, ":", alt)
}

# Mevsim numarası (1..s) her gözlem için.
mevsim_no <- function(n, s, ilk = 1) ((ilk - 1) + seq_len(n) - 1) %% s + 1

# Rastgele sayı üretecini dışarıdaki durumu bozmadan sabit tohumla çalıştırır.
tohumla <- function(tohum, ifade) {
  eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(eski)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", eski, envir = globalenv()))
  set.seed(tohum)
  ifade
}

# p-değerini anlamlılık diline çevirir.
karar_metni <- function(p, alfa) if (p < alfa) sprintf("p = %s < %s", sayi(p, 3), alfa) else sprintf("p = %s >= %s", sayi(p, 3), alfa)
