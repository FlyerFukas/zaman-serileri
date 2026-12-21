#' kaynaktaki çözümlü örneklerin verileri
#'
#' - `kamyon`: 1995:03-1996:03 aylık kamyon kaydı (gecikme tablosu).
#' - `fark`: Ocak-Aralık 12 aylık seri (fark tablosu).
#' - `kapasite`: 1998 Ç1-2001 Ç2 kapasite kullanım oranı, 14 çeyrek. Son iki değer (66, 67)
#'   sayfada görünmüyor; kaynağın BHO ve MHO sütunlarından hesapla çıkarıldı.
#' - `ayristirma`: 1988 Ç1-1990 Ç4 toplamsal ayrıştırma örneği: seri ve kaynakta yazan ara sütunlar.
#'   Kaynağın mevsim ortalamaları ve trent doğrusu serinin kaynağa yazılmamış devamından hesaplanmış.
#' - `ongoru`: endeks [3, -2, 5, -6], trent 4 + 10t, 1995:I başlangıç.
#' @export
ornek_verileri <- function() {
  list(
    kamyon = stats::ts(c(570, 770, 634, 630, 941, 780, 745, 550, 1329, 948, 1261, 555, 1006), start = c(1995, 3), frequency = 12),
    fark = stats::ts(c(4, 3, 6, 23, 6, 5, 21, 7, 4, 12, 3, 7), start = c(1, 1), frequency = 12),
    kapasite = stats::ts(c(78, 76, 74, 71, 66, 72, 70, 71, 71, 75, 76, 75, 66, 67), start = c(1998, 1), frequency = 4),
    ayristirma = list(
      y = stats::ts(c(17754, 18220, 18223, 18047, 19030, 19122, 18921, 19023, 19147, 19397, 19405, 19605), start = c(1988, 1), frequency = 4),
      mho = c(NA, NA, 18221, 18493, 18693, 18902, 19039, 19088, 19183, 19316, 19518, 19731),
      mevsim = c(NA, NA, 2.50, -445.8, 337.25, 220.00, -117.6, -64.63, -35.50, 81.25, -112.8, -125.8),
      mevsim_ortalama_paylari = list(c(337.25, -35.5, 203.63, -284.1), c(220, 81.25, -182.1, -405),
                                     c(2.5, -117.6, -112.8, 341.75, 374.13), c(-445.8, -64.63, -125.8, 66)),
      mevsim_ortalamalari = c(55.32, -71.47, 97.6, -142.53),
      endeks = c(70.59, -56.20, 112.87, -127.25),
      trent = c(17683.4, 18276.2, 18110.1, 18174.3, 18959.4, 19178.2, 18808.1, 19150.3, 19076.4, 19453.2, 19292.1, 19732.3),
      trent_tahmin = c(17887.16, 18060.69, 18234.22, 18407.76, 18581.29, 18754.83, 18928.36, 19101.89, 19275.43, 19448.96, 19622.50, 19796.03),
      tahmin = c(17957.7, 18004.5, 18347.1, 18280.5, 18651.9, 18698.6, 19041.2, 18974.6, 19346.0, 19392.8, 19735.4, 19668.8)),
    ongoru = list(endeks = c(3, -2, 5, -6), b0 = 4, b1 = 10, baslangic = c(1995, 1), son = c(2025, 1), hedef = c(2026, 2)))
}
