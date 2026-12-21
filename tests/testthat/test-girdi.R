# Girdi denetimi, eksik değer politikası, ts bilgisinin korunması, sonuç nesnesi.

test_that("eksik değer: varsayılan hata, dusur ile sayısı yoruma yazılır", {
  y <- c(1, 4, 2, NA, 5, 3, 6, 2, 7, 4)
  expect_error(otokorelasyon(y), "eksik değer")
  s <- otokorelasyon(y, gecikme = 2, eksik = "dusur")
  expect_match(s$yorum, "1 eksik gözlem düşürüldü")
  expect_equal(otokorelasyon(y, gecikme = 2, eksik = "cikar")$deger, s$deger)
})

test_that("ts frekansı ve başlangıcı mevsim ve dönem etiketine taşınır", {
  y <- ts(c(5, 8, 3, 1, 6, 9, 4, 2, 7, 10, 5, 3), frequency = 4, start = c(2020, 2))
  a <- ayristir(y)
  expect_equal(a$ek$tablo$mevsim_no[1:4], c(2, 3, 4, 1))
  expect_equal(a$ek$tablo$donem[1], "2020 Ç2")
  expect_equal(gecikme_tablosu(ts(1:5, frequency = 12, start = c(2024, 11)))$ek$tablo$donem[3], "2025-01")
})

test_that("geçersiz argümanlar anlaşılır hata verir", {
  expect_error(otokorelasyon("a"), "sayısal")
  expect_error(otokorelasyon(1:2), "en az 3")
  expect_error(hareketli_ortalama(1:5, 9), "büyük olamaz")
  expect_error(birim_kok_testi(rnorm(30), alfa = 0.2), "0.01, 0.05")
  expect_error(ussel_duzlestirme(1:10, "basit", alfa = 1.2), "aralığında")
  expect_error(ayristir(1:6, s = 4), "iki tam periyot")
  expect_error(deterministik_trent(c(1, -2, 3, 4, 5), "ustel"), "pozitif")
  expect_error(uyum_olcutleri(1:3, 1:4), "aynı uzunlukta")
  expect_error(durbin_watson(1:10, 1:9), "aynı sayıda")
})

test_that("data.frame girdisi: tek sütun ya da sutun =", {
  d <- data.frame(a = c(3, 5, 4, 6, 7, 5, 8), b = 1:7)
  expect_error(otokorelasyon(d), "sutun")
  expect_equal(seri_al(d, sutun = "a")[1:3], c(3, 5, 4), ignore_attr = TRUE)
})

test_that("sonuc nesnesi JSON'a çevrilir, sözleşme alanları tam", {
  s <- portmanteau(rnorm(40), 5)
  j <- jsonlite::fromJSON(sonuc_json(s))
  expect_true(all(c("yontem", "deger", "se", "guven_araligi", "p", "etki", "varsayimlar", "yorum", "ek") %in% names(j)))
  expect_output(print(s), "Ljung-Box")
})

test_that("MAPE sıfır içeren seride tanımsız, uyarıyla", {
  o <- uyum_olcutleri(c(0, 2, 3), c(1, 2, 2))
  expect_true(is.na(o$ek$olcutler["MAPE"]))
  expect_match(o$yorum, "tanımsız")
})

test_that("karmaşık kökler işaretiyle, sınırdaki kökler uyarıyla yazılır", {
  k <- kok_denetimi(ar = c(0.2, -0.8), isaret = "r")
  expect_match(k$yorum, "[0-9] [+] [0-9.]+i, [0-9.]+ - [0-9.]+i")
  s <- kok_denetimi(ma = 0.995, isaret = "r")
  expect_true(s$deger[["tersinir"]])
  expect_match(s$yorum, "MA kökü birim çembere çok yakın")
  expect_no_match(kok_denetimi(ma = 0.5, isaret = "r")$yorum, "çok yakın")
})

test_that("mevsim kuklası yorumundaki aralık kılavuzun 0'ını içermez", {
  set.seed(5)
  y <- ts(100 + rep(c(-20, -25, -22, 0), 6) + rnorm(24), frequency = 4)
  m <- mevsim_kuklasi(y, kilavuz = 4)
  expect_no_match(m$yorum, "ile 0 birim")
})
