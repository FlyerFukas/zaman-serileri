# Sonuç nesnesi: KATALOG.md ortak kuralındaki R sözleşmesi (cikarimsal alan adları).
# Bu depo başka bir depoyu import etmez (depolar arası bağımlılık kritik karar);
# sözleşme kategorik-veri-analizi deposundakinin kopyasıdır, JSON anahtarları aynıdır.

#' Denetlenen tek bir varsayım
#'
#' @param ad Varsayımın adı.
#' @param saglandi TRUE / FALSE; veriyle sınanamıyorsa NA.
#' @param aciklama Denetimin sayısal özeti.
#' @param oneri Bozulursa ne yapılmalı.
#' @return "varsayim" sınıflı liste.
#' @export
varsayim <- function(ad, saglandi, aciklama, oneri = "") {
  structure(list(ad = ad, saglandi = if (is.na(saglandi)) NA else isTRUE(saglandi),
                 aciklama = aciklama, oneri = oneri), class = "varsayim")
}

#' Bir hesabın tam kaydı
#'
#' Her işlev bu nesneyi döndürür: değer, standart hata, güven aralığı, p (varsa),
#' etki büyüklüğü (varsa), denetlenen varsayımlar ve tek cümlelik Türkçe yorum.
#' `ek` yönteme özgü ara değerleri (tabaka tablosu, toplam tahmini, paylaştırma) taşır.
#'
#' @param yontem,deger,yorum Zorunlu alanlar.
#' @param se,guven_araligi,guven_duzeyi,p,istatistik_adi,etki,varsayimlar,ek İsteğe bağlı alanlar.
#' @return "sonuc" sınıflı liste.
#' @export
sonuc <- function(yontem, deger, yorum, se = NULL, guven_araligi = NULL, guven_duzeyi = NULL,
                  p = NULL, istatistik_adi = "", etki = NULL, varsayimlar = list(), ek = list()) {
  structure(list(yontem = yontem, deger = deger, se = se, guven_araligi = guven_araligi,
                 guven_duzeyi = guven_duzeyi, p = p, istatistik_adi = istatistik_adi, etki = etki,
                 varsayimlar = varsayimlar, yorum = yorum, ek = ek), class = "sonuc")
}

#' Bozulan varsayım yoksa TRUE (denetlenemeyenler bozuk sayılmaz)
#' @param s sonuc nesnesi.
#' @export
varsayimlar_saglandi <- function(s) all(vapply(s$varsayimlar, function(v) !isFALSE(v$saglandi), logical(1)))

#' Bozulan varsayımların metinleri
#' @param s sonuc nesnesi.
#' @export
uyarilar <- function(s) {
  bozuk <- Filter(function(v) isFALSE(v$saglandi), s$varsayimlar)
  vapply(bozuk, format, character(1))
}

#' @export
format.varsayim <- function(x, ...) {
  isaret <- if (is.na(x$saglandi)) "DENETLENEMEDİ" else if (x$saglandi) "SAĞLANDI" else "BOZULDU"
  metin <- sprintf("[%s] %s: %s", isaret, x$ad, x$aciklama)
  if (nzchar(x$oneri) && !isTRUE(x$saglandi)) metin <- paste0(metin, " Öneri: ", x$oneri)
  metin
}

#' @export
print.varsayim <- function(x, ...) {
  cat(format(x), "\n")
  invisible(x)
}

#' @export
print.sonuc <- function(x, ...) {
  g <- function(v) paste(if (is.numeric(v)) format(signif(v, 6)) else as.character(v), collapse = ", ")
  cat(x$yontem, "\n")
  cat(sprintf("  %s = %s\n", if (nzchar(x$istatistik_adi)) x$istatistik_adi else "değer", g(x$deger)))
  if (!is.null(x$se)) cat(sprintf("  standart hata = %s\n", g(x$se)))
  if (!is.null(x$guven_araligi)) {
    duzey <- if (!is.null(x$guven_duzeyi)) sprintf("%%%s ", format(signif(100 * x$guven_duzeyi, 4))) else ""
    cat(sprintf("  %sgüven aralığı = [%s, %s]\n", duzey, g(x$guven_araligi[1]), g(x$guven_araligi[2])))
  }
  if (!is.null(x$p)) cat(sprintf("  p = %s\n", format(signif(x$p, 4))))
  if (!is.null(x$etki)) cat(sprintf("  etki: %s = %s (%s)\n", x$etki$ad, format(signif(x$etki$deger, 4)), x$etki$yorum))
  for (v in x$varsayimlar) cat(" ", format(v), "\n")
  cat("  Yorum:", x$yorum, "\n")
  invisible(x)
}

#' JSON'a yazılabilir düz liste
#' @param s sonuc nesnesi.
#' @export
sozluk <- function(s) {
  temiz_ek <- Filter(function(e) !inherits(e, "sonuc") && !is.function(e), s$ek)
  list(yontem = s$yontem, istatistik_adi = s$istatistik_adi, deger = s$deger, se = s$se,
       guven_araligi = s$guven_araligi, guven_duzeyi = s$guven_duzeyi, p = s$p, etki = s$etki,
       varsayimlar = lapply(s$varsayimlar, unclass), yorum = s$yorum, ek = temiz_ek)
}

#' Sonucu JSON metnine çevirir (Python köprüsü için)
#' @param s sonuc nesnesi.
#' @export
sonuc_json <- function(s) {
  nesne <- if (inherits(s, "sonuc")) sozluk(s) else s
  # JSON'da karmaşık sayı yok: kökler {gercel, sanal} çiftine çevrilir.
  karmasik_ac <- function(x) {
    if (is.complex(x)) return(list(gercel = Re(x), sanal = Im(x)))
    if (is.list(x) && !is.data.frame(x)) return(lapply(x, karmasik_ac))
    x
  }
  nesne <- karmasik_ac(nesne)
  jsonlite::toJSON(nesne, auto_unbox = TRUE, null = "null", na = "null", digits = NA,
                   pretty = TRUE, dataframe = "rows")
}
