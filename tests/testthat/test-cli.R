# inst/cli.R JSON köprüsü (Python projelerinin çağırdığı yol).

cli_calistir <- function(girdi) {
  betik <- system.file("cli.R", package = "zamanserileri")
  if (!nzchar(betik)) betik <- testthat::test_path("..", "..", "inst", "cli.R")
  rscript <- file.path(R.home("bin"), "Rscript")
  dosya <- tempfile(fileext = ".json")
  writeLines(girdi, dosya, useBytes = TRUE)
  cikti <- suppressWarnings(system2(rscript, c(shQuote(betik), shQuote(dosya)), stdout = TRUE, stderr = FALSE))
  list(json = jsonlite::fromJSON(paste(cikti, collapse = "\n")), durum = attr(cikti, "status"))
}

test_that("cli.R portmanteau ve ayristir (frekanslı seri, tablo satır satır)", {
  r <- cli_calistir('{"islem": "portmanteau", "argumanlar": {"y": [3,5,4,6,8,7,9,8,10,12,11,13,12,14], "gecikme": 3}}')
  y <- c(3, 5, 4, 6, 8, 7, 9, 8, 10, 12, 11, 13, 12, 14)
  expect_equal(r$json$deger, unname(Box.test(y, 3, "Ljung-Box")$statistic), tolerance = 1e-10)
  a <- cli_calistir('{"islem": "ayristir", "argumanlar": {"y": [10,4,7,2,12,5,9,3,13,7,10,4], "frekans": 4, "baslangic": [2023, 1], "h": 2}}')
  expect_equal(nrow(a$json$ek$tablo), 12)
  expect_equal(a$json$ek$tablo$donem[1], "2023 Ç1")
  expect_equal(nrow(a$json$ek$ongoru), 2)
})

test_that("cli.R ar1_ongoru iki adımlı çağrı ve izinsiz işlem", {
  set.seed(1); x <- cumsum(rnorm(30, 1)); y <- 3 + 2 * x + as.numeric(arima.sim(list(ar = 0.5), 30))
  g <- jsonlite::toJSON(list(islem = "ar1_ongoru", argumanlar = list(y = y, x = x, x_gelecek = x[30] + 1:2)), auto_unbox = TRUE, digits = NA)
  r <- cli_calistir(g)
  ref <- ar1_ongoru(ar1_hatali_regresyon(y, x), x[30] + 1:2)
  expect_equal(r$json$deger, ref$deger, tolerance = 1e-8)
  h <- cli_calistir('{"islem": "system", "argumanlar": {}}')
  expect_match(h$json$hata, "islem şunlardan biri")
  expect_equal(h$durum, 1)
})

test_that("karmaşık kökler JSON'a gercel / sanal çifti olarak yazılır", {
  j <- jsonlite::fromJSON(sonuc_json(kok_denetimi(ar = c(0.2, -0.8), isaret = "r")))
  expect_equal(length(j$ek$ar_kokleri$gercel), 2)
  expect_equal(abs(j$ek$ar_kokleri$sanal[1]), sqrt(3.16) / 1.6, tolerance = 1e-6)   # 1 - 0.2B + 0.8B^2 = 0
})

test_that("kısa seride büyük gecikme varsayımı bozuk raporlanır", {
  p <- portmanteau(c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8), gecikme = 10)
  expect_false(p$varsayimlar[[1]]$saglandi)
})
