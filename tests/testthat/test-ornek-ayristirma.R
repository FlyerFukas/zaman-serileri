# kaynak: toplamsal ayrıştırma örneği.

dv <- ornek_verileri()
A <- dv$ayristirma

test_that("MHO ve mevsim (y - MHO) sütunları", {
  a <- ayristir(A$y)
  yakin(a$ek$tablo$mho[3:10], A$mho[3:10], 0.6)              # kaynakta MHO tam sayıya yuvarlanmış
  yakin(a$ek$tablo$mevsim_ham[3:10], A$mevsim[3:10], 0.13)
  expect_equal(a$ek$tablo$mho[3], 18220.5)                   # 2.50 farkını veren değer
  expect_equal(a$ek$tablo$y[7] - 112.87, 18808.13)           # 1989 Ç3 = 18921 (Trent sütunu ile)
})

test_that("mevsim ortalamaları kaynağın yazdığı paylardan", {
  o <- vapply(A$mevsim_ortalama_paylari, mean, numeric(1))
  yakin(o[1:3], A$mevsim_ortalamalari[1:3], 0.01)
  yakin(o[4], -142.56, 0.005)                                # kaynakta -142.53 (ara yuvarlama)
  yakin(mean(A$mevsim_ortalamalari), -15.27, 0.005)
})

test_that("endeks merkezleme (toplamı 0)", {
  e <- endeks_merkezle(A$mevsim_ortalamalari)
  yakin(e, A$endeks, 0.011)
  expect_equal(sum(e), 0, tolerance = 1e-12)
})

test_that("Trent = y - Endeks ve Tahmin = Trent^ + Endeks", {
  endeks <- rep(A$endeks, 3)
  yakin(as.numeric(A$y) - endeks, A$trent, 0.051)
  yakin(A$trent_tahmin + endeks, A$tahmin, 0.051)
  # Kaynağın trent doğrusu: eğim 173.53, kesişim 17713.63 (sabit farklar)
  expect_true(all(abs(diff(A$trent_tahmin) - 173.535) < 0.01))
})

test_that("kaynağın trent doğrusu görünen 12 dönemden çıkmıyor (seri devamı eksik): doğrulanamadı", {
  b <- coef(lm(A$trent ~ seq_len(12)))
  expect_equal(unname(round(b, 2)), c(17783.69, 160.13))
  expect_false(isTRUE(all.equal(unname(b[2]), 173.53, tolerance = 1e-3)))
})

test_that("2026:II öngörüsü 1262", {
  o <- ayristirma_ongoru(4, 10, c(3, -2, 5, -6), t = 126)
  expect_equal(o$deger, 1262)
  expect_equal(o$ek$tablo$mevsim_no, 2)
})

test_that("1995:I - 2025:I 125 değil 121 dönem duzeltilen", {
  donem <- (2025 - 1995) * 4 + 1
  expect_equal(donem, 121)
  expect_equal(donem + 5, 126)                               # 2026:II
  expect_equal(ayristirma_ongoru(4, 10, c(3, -2, 5, -6), t = 125)$ek$tablo$mevsim_no, 1)  # 125 = 2026:I
})

test_that("çarpımsal endekslerin çarpımı değil ortalaması 1 duzeltilen", {
  e <- endeks_merkezle(c(1.10, 0.95, 1.20, 0.80), "carpimsal")
  expect_equal(mean(e), 1)
  expect_false(isTRUE(all.equal(prod(e), 1)))
})

test_that("toplamsal ayrıştırma adımları decompose ile aynı endeksi verir", {
  set.seed(2)
  y <- ts(100 + 2 * (1:24) + rep(c(10, -4, 6, -12), 6) + rnorm(24), frequency = 4)
  a <- ayristir(y, h = 4)
  expect_equal(a$deger, decompose(y)$figure)
  expect_equal(a$ek$tablo$tahmin, a$ek$tablo$trent + a$ek$tablo$endeks)
  expect_equal(nrow(a$ek$ongoru), 4)
})
