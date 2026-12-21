# Simülasyon: testlerin I. tür hatası ve kestiricilerin davranışı.

test_that("Ljung-Box: akgürültüde red oranı ~ %5", {
  set.seed(300)
  p <- replicate(1000, portmanteau(rnorm(100), 10)$p)
  expect_lt(abs(mean(p < 0.05) - 0.05), 0.02)
})

test_that("DF (sabitli): rastgele yürüyüşte MacKinnon %5 kritik değeriyle red oranı ~ %5", {
  set.seed(301)
  red <- replicate(800, { b <- birim_kok_testi(cumsum(rnorm(100)), "sabit", p_tekrar = 0); b$deger < b$ek$kritik[["0.05"]] })
  expect_lt(abs(mean(red) - 0.05), 0.025)
})

test_that("DF simülasyon p-değeri H0 altında yaklaşık düzgün", {
  set.seed(302)
  p <- replicate(150, birim_kok_testi(cumsum(rnorm(60)), "sabit", p_tekrar = 400, tohum = sample.int(1e6, 1))$p)
  expect_lt(abs(mean(p < 0.1) - 0.1), 0.07)
})

test_that("KPSS: durağan seride red oranı ~ %5", {
  set.seed(303)
  p <- replicate(600, kpss_testi(rnorm(150))$p)
  expect_lt(abs(mean(p < 0.05) - 0.05), 0.025)
})

test_that("Durbin-Watson: bağımsız hatada red oranı ~ %5; Cochrane-Orcutt phi'yi tutarlı kestirir", {
  set.seed(304)
  x <- 1:40 + rnorm(40)
  red <- replicate(500, durbin_watson(2 + x + rnorm(40), x)$p < 0.05)
  expect_lt(abs(mean(red) - 0.05), 0.025)
  phi <- replicate(200, { e <- arima.sim(list(ar = 0.6), 200); cochrane_orcutt(1 + 0.5 * (1:200) + e, 1:200)$ek$phi })
  expect_lt(abs(mean(phi) - 0.6), 0.05)
})

test_that("AR(1) hatalı öngörü aralığı ~ %95 kapsar", {
  set.seed(305)
  k <- replicate(400, {
    n <- 81; x <- cumsum(rnorm(n, 0.3)); y <- 2 + 1.5 * x + as.numeric(arima.sim(list(ar = 0.7), n))
    m <- ar1_hatali_regresyon(y[1:80], x[1:80]); o <- ar1_ongoru(m, x[81])
    y[81] >= o$ek$tablo$alt && y[81] <= o$ek$tablo$ust
  })
  expect_lt(abs(mean(k) - 0.95), 0.03)
})

test_that("Box-Jenkins: AR(1) sürecinde çoğunlukla ARIMA(1,0,0)", {
  set.seed(306)
  dogru <- replicate(20, { b <- box_jenkins(arima.sim(list(ar = 0.7), 200), en_cok_p = 2, en_cok_q = 2, d = 0); grepl("ARIMA(1,0,0)", b$yontem, fixed = TRUE) })
  expect_gte(mean(dogru), 0.7)
})
