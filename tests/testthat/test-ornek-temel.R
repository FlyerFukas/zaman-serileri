# kaynak: gecikme, fark, hareketli ortalamalar.

dv <- ornek_verileri()

test_that("kamyon gecikme tablosu", {
  tb <- gecikme_tablosu(dv$kamyon, 1:2)$ek$tablo
  expect_equal(tb$y, c(570, 770, 634, 630, 941, 780, 745, 550, 1329, 948, 1261, 555, 1006))
  expect_equal(tb$`y_t-1`[-1], tb$y[-13])
  expect_equal(tb$`y_t-2`[3:13], c(570, 770, 634, 630, 941, 780, 745, 550, 1329, 948, 1261))  # kaynağın 11 sayısı
  expect_equal(tb$donem[c(1, 11)], c("1995-03", "1996-01"))
})

test_that("y_t-2 sütununun hizası kaymış, 04 satırında '-' eksik duzeltilen", {
  tb <- gecikme_tablosu(dv$kamyon, 2)$ek$tablo
  expect_true(is.na(tb$`y_t-2`[2]))         # kaynakta 04 satırında 570 yazıyor
  expect_equal(tb$`y_t-2`[3], 570)
})

test_that("fark tablosunun beş sütunu", {
  tb <- fark_tablosu(dv$fark)$ek$tablo
  expect_equal(tb$fark[-1], c(-1, 3, 17, -17, -1, 16, -14, -3, 8, -9, 4))
  expect_equal(tb$fark2[-(1:2)], c(4, 14, -34, 16, 17, -30, 11, 11, -17, 13))
  expect_equal(tb$fark_s4[-(1:4)], c(2, 2, 15, -16, -2, 7, -18, 0))
  expect_equal(tb$fark2_s4[-(1:8)], c(-4, 5, -33, 16))
  expect_equal(tb$fark_s2_s4[-(1:6)], c(13, -18, -17, 23, -16, -7))
  expect_equal(fark(dv$fark, d = 2), tb$fark2)
  # Delta^2 y_t = y_t - 2 y_{t-1} + y_{t-2}
  y <- as.numeric(dv$fark)
  expect_equal(tb$fark2[3:12], y[3:12] - 2 * y[2:11] + y[1:10])
})

test_that("son sütun başlığında fazladan Delta; değerler Delta_2 Delta_4 y_t duzeltilen", {
  y <- as.numeric(dv$fark)
  uc_fark <- fark(fark(fark(y, 1), 0, 1, 4), 0, 1, 2)       # başlıktaki Delta_2 Delta_4 Delta y_t
  expect_true(is.na(uc_fark[7]))                             # kaynağın ilk değeri (13) Temmuz'da; üçlü fark Ağustos'ta başlar
  expect_false(isTRUE(all.equal(uc_fark[8:12], c(-18, -17, 23, -16, -7))))
})

test_that("BHO k = 4 ve k = 7", {
  b4 <- hareketli_ortalama(dv$kapasite, 4, "bho")
  b7 <- hareketli_ortalama(dv$kapasite, 7, "bho")
  yakin(b4[4:13], c(74.75, 71.75, 70.75, 69.75, 69.75, 71.00, 71.75, 73.25, 74.25, 73.00))
  yakin(b7[7:13], c(72.43, 71.43, 70.71, 70.86, 71.57, 72.86, 72.00))
})

test_that("görünmeyen 13. ve 14. gözlem kaynağın kendi sütunlarından çıkıyor", {
  # BHO4(13) = 73.00 ve BHO7(13) = 72.00 ikisi de y13 = 66 veriyor; MHO4(12) = 72.00 y14 = 67 veriyor.
  y <- as.numeric(dv$kapasite)
  expect_equal(4 * 73.00 - sum(y[10:12]), 66)
  expect_equal(7 * 72.00 - sum(y[7:12]), 66)
  expect_equal(2 * (4 * 72.00 - (y[10] / 2 + y[11] + y[12] + y[13])), 67)
  expect_equal(mean(y[8:14]), 501 / 7)                       # MHO7(2000 Ç3) = 71.57 bağımsız denetim
})

test_that("MHO k = 4 (çift) ve k = 7 (tek)", {
  m4 <- hareketli_ortalama(dv$kapasite, 4, "mho")
  m7 <- hareketli_ortalama(dv$kapasite, 7, "mho")
  yakin(m4[c(3:5, 7:12)], c(73.25, 71.25, 70.25, 70.38, 71.38, 72.50, 73.75, 73.63, 72.00))
  yakin(m7[4:11], c(72.43, 71.43, 70.71, 70.86, 71.57, 72.86, 72.00, 71.57))
  expect_equal(sum(!is.na(m4)), 10); expect_equal(sum(!is.na(m7)), 8)
  # Açık hesaplar
  expect_equal(m4[3], ((78 / 2) + 76 + 74 + 71 + (66 / 2)) / 4)
  expect_equal(m4[4], ((76 / 2) + 74 + 71 + 66 + (72 / 2)) / 4)
})

test_that("MHO4(1999 Ç2) 69.25 değil 69.75 duzeltilen", {
  m4 <- hareketli_ortalama(dv$kapasite, 4, "mho")
  expect_equal(m4[6], 69.75)
  expect_false(isTRUE(all.equal(m4[6], 69.25)))
})

test_that("çift germe formülünün paydası 2 değil k duzeltilen", {
  y <- as.numeric(dv$kapasite)
  pay <- y[1] / 2 + sum(y[2:4]) + y[5] / 2
  expect_equal(hareketli_ortalama(y, 4, "mho")[3], pay / 4)
  expect_false(isTRUE(all.equal(pay / 2, 73.25)))            # kaynağın yazdığı payda kaynağın kendi sonucunu vermiyor
})
