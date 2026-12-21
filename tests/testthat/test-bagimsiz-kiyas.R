# Bağımsız uygulamalarla kıyas: stats, tseries, urca, nortest, lmtest, nlme.
# Her veri uydurma (simülasyon); kitap ve klasik verisi kullanılmaz.

set.seed(100)
x_ar <- as.numeric(arima.sim(list(ar = 0.6), 150))
x_rw <- cumsum(rnorm(150)) + 0.2 * (1:150)

test_that("ACF / PACF: stats::acf, stats::pacf", {
  expect_equal(otokorelasyon(x_ar, 12)$deger, as.numeric(acf(x_ar, 12, plot = FALSE)$acf[-1]))
  expect_equal(kismi_otokorelasyon(x_ar, 12)$deger, as.numeric(pacf(x_ar, 12, plot = FALSE)$acf))
  expect_equal(nrow(otokorelasyon(x_ar)$ek$tablo), floor(10 * log10(150)))   # acf'nin varsayılan gecikmesi
})

test_that("Ljung-Box ve Box-Pierce: stats::Box.test (fitdf dahil)", {
  for (K in c(5, 10, 20)) {
    lb <- Box.test(x_ar, K, "Ljung-Box", fitdf = 2)
    s <- portmanteau(x_ar, K, serbestlik_dusumu = 2)
    expect_equal(s$deger, unname(lb$statistic)); expect_equal(s$p, lb$p.value)
    expect_equal(portmanteau(x_ar, K, "box_pierce")$deger, unname(Box.test(x_ar, K, "Box-Pierce")$statistic))
  }
})

test_that("Jarque-Bera: tseries::jarque.bera.test", {
  skip_if_not_installed("tseries")
  for (v in list(x_ar, rexp(80), rt(60, 3))) {
    jb <- tseries::jarque.bera.test(v)
    expect_equal(jarque_bera(v)$deger, unname(jb$statistic)); expect_equal(jarque_bera(v)$p, jb$p.value)
  }
})

test_that("Normallik testleri: shapiro.test ve nortest", {
  v <- rgamma(50, 3)
  t <- normallik_testleri(v)$ek$tablo
  expect_equal(t$p[t$test == "Shapiro-Wilk"], shapiro.test(v)$p.value)
  expect_equal(t$p[t$test == "Anderson-Darling"], nortest::ad.test(v)$p.value)
  expect_equal(t$istatistik[t$test == "Kolmogorov-Smirnov (Lilliefors)"], unname(nortest::lillie.test(v)$statistic))
})

test_that("ADF istatistiği: urca::ur.df üç model, birçok gecikme", {
  skip_if_not_installed("urca")
  tip <- c(yok = "none", sabit = "drift", trent = "trend")
  for (m in names(tip)) for (p in c(0, 1, 4)) {
    u <- urca::ur.df(x_rw, type = tip[[m]], lags = p)
    b <- birim_kok_testi(x_rw, m, gecikme = p, p_tekrar = 0)
    expect_equal(b$deger, unname(u@teststat[1]), tolerance = 1e-10)
    # urca Fuller tablosunu kademeli T ile (n = 150 için T = 250 satırı) kullanır; MacKinnon yüzeyi gerçek T ile, fark 0.05 içinde
    expect_lt(max(abs(unname(b$ek$kritik) - unname(u@cval[1, ]))), 0.05)
  }
})

test_that("ADF: tseries::adf.test (trentli model) istatistiği ve kabaca p", {
  skip_if_not_installed("tseries")
  a <- suppressWarnings(tseries::adf.test(x_rw, k = 3))
  b <- birim_kok_testi(x_rw, "trent", gecikme = 3, p_tekrar = 2000)
  expect_equal(b$deger, unname(a$statistic), tolerance = 1e-10)
  expect_lt(abs(b$p - a$p.value), 0.1)                           # tseries tablo ara değeri, burada simülasyon
})

test_that("MacKinnon kritik değerleri: büyük T'de asimptotik değerler", {
  expect_equal(unname(mackinnon_kritik(1e8, "sabit")), c(-3.43035, -2.86154, -2.56677), tolerance = 1e-6)
  expect_equal(unname(mackinnon_kritik(1e8, "trent")[2]), -3.41049, tolerance = 1e-6)
})

test_that("KPSS: tseries::kpss.test düzey ve trent", {
  skip_if_not_installed("tseries")
  for (v in list(x_ar, x_rw)) {
    k1 <- suppressWarnings(tseries::kpss.test(v, "Level")); k2 <- suppressWarnings(tseries::kpss.test(v, "Trend"))
    expect_equal(kpss_testi(v)$deger, unname(k1$statistic)); expect_equal(kpss_testi(v)$p, k1$p.value)
    expect_equal(kpss_testi(v, "trent")$deger, unname(k2$statistic)); expect_equal(kpss_testi(v, "trent")$p, k2$p.value)
  }
})

test_that("Hareketli ortalamalar: stats::filter", {
  v <- rnorm(30)
  expect_equal(hareketli_ortalama(v, 5, "bho"), as.numeric(stats::filter(v, rep(1 / 5, 5), sides = 1)))
  expect_equal(hareketli_ortalama(v, 5, "mho"), as.numeric(stats::filter(v, rep(1 / 5, 5), sides = 2)))
  expect_equal(hareketli_ortalama(v, 12, "mho"), as.numeric(stats::filter(v, c(0.5, rep(1, 11), 0.5) / 12, sides = 2)))
})

test_that("Ayrıştırma: stats::decompose toplamsal ve çarpımsal (endeks, MHO)", {
  y <- ts(200 + 1:48 + rep(c(8, -2, 5, -11), 12) * (1 + (1:48) / 48) + rnorm(48), frequency = 4, start = c(2000, 2))
  for (tur in c("toplamsal", "carpimsal")) {
    d <- decompose(y, if (tur == "toplamsal") "additive" else "multiplicative")
    a <- ayristir(y, tur = tur)
    expect_equal(a$ek$tablo$mho, as.numeric(d$trend))
    expect_equal(a$ek$tablo$endeks, as.numeric(d$seasonal))
  }
})

test_that("Trent ve kukla regresyonu: lm, anova", {
  t <- 1:40; y <- 3 + 0.5 * t + rnorm(40)
  d <- deterministik_trent(y, h = 3)
  l <- lm(y ~ t)
  expect_equal(unname(d$deger), unname(coef(l)))
  expect_equal(d$se, unname(summary(l)$coefficients[, 2]))
  p <- predict(l, data.frame(t = 41:43), interval = "prediction")
  expect_equal(d$ek$ongoru$ongoru, unname(p[, 1])); expect_equal(d$ek$ongoru$ust, unname(p[, 3]))
})

test_that("Basit üstel düzleştirme ve Holt: stats::HoltWinters (aynı başlangıçla)", {
  v <- 50 + cumsum(rnorm(40))
  s <- ussel_duzlestirme(v[-1], "basit", alfa = 0.35, baslangic = list(S0 = v[1]))
  hw <- HoltWinters(v, alpha = 0.35, beta = FALSE, gamma = FALSE, l.start = v[1])
  expect_equal(s$ek$tablo$tahmin, as.numeric(fitted(hw)[, 1]))
  w <- 10 + 0.7 * (1:40) + rnorm(40)
  h <- ussel_duzlestirme(w[-(1:2)], "holt", alfa = 0.4, beta = 0.2, baslangic = list(S0 = w[2], T0 = w[2] - w[1]))
  hw2 <- HoltWinters(w, alpha = 0.4, beta = 0.2, gamma = FALSE)
  expect_equal(h$ek$tablo$tahmin, as.numeric(fitted(hw2)[, 1]))
  expect_equal(h$ek$tablo$S[-38], as.numeric(fitted(hw2)[-1, "level"]))   # fitted level = önceki dönemin düzeyi
  # Optimizasyon: HoltWinters'ın SSE'si ile aynı en iyi alfa (basit)
  so <- ussel_duzlestirme(v[-1], "basit", baslangic = list(S0 = v[1]))
  ho <- HoltWinters(v, beta = FALSE, gamma = FALSE, l.start = v[1])
  expect_equal(so$deger[["alfa"]], ho$alpha[[1]], tolerance = 1e-3)
})

test_that("Winters toplamsal ve çarpımsal: stats::HoltWinters (aynı başlangıçla)", {
  y <- ts(100 + 0.8 * (1:48) + rep(c(9, -3, 6, -12), 12) + rnorm(48), frequency = 4)
  for (tur in c("toplamsal", "carpimsal")) {
    hw <- HoltWinters(y, alpha = 0.3, beta = 0.1, gamma = 0.2, seasonal = if (tur == "toplamsal") "additive" else "multiplicative")
    bas <- list(S0 = hw$coefficients[["a"]], T0 = 0, M0 = 0)
    # HoltWinters'ın başlangıç durumunu (ilk periyottan) yeniden kurup aynı özyinelemeyi koşturuyoruz.
    st <- decompose(ts(y[1:8], frequency = 4), if (tur == "toplamsal") "additive" else "multiplicative")
    l0 <- st$trend[3]; b0 <- st$trend[4] - st$trend[3]
    s0 <- if (tur == "toplamsal") y[1:4] - l0 else y[1:4] / l0
    hw <- HoltWinters(y, alpha = 0.3, beta = 0.1, gamma = 0.2, seasonal = if (tur == "toplamsal") "additive" else "multiplicative",
                      l.start = l0, b.start = b0, s.start = s0)
    w <- ussel_duzlestirme(y[-(1:4)], "winters", alfa = 0.3, beta = 0.1, gamma = 0.2, s = 4, mevsim_turu = tur,
                           baslangic = list(S0 = l0, T0 = b0, M0 = s0))
    expect_equal(w$ek$tablo$tahmin, as.numeric(fitted(hw)[, "xhat"]))
  }
})

test_that("ARIMA: stats::arima katsayı, se, öngörü; klasik işareti", {
  y <- arima.sim(list(ar = 0.5, ma = 0.4), 300)
  m <- arima_kur(y, 1, 0, 1, h = 5)
  a <- arima(y, c(1, 0, 1), method = "CSS-ML")
  expect_equal(m$ek$katsayilar$tahmin, unname(coef(a)))
  expect_equal(unname(m$deger[["ma1"]]), -unname(coef(a)[["ma1"]]))   # klasik işareti
  expect_equal(m$ek$ongoru$ongoru, as.numeric(predict(a, 5)$pred))
  expect_equal(m$ek$ongoru$se, as.numeric(predict(a, 5)$se))
  ms <- arima_kur(ts(as.numeric(y)[1:120], frequency = 12), 1, 0, 0, P = 1, D = 0, Q = 0)
  expect_equal(unname(ms$ek$model$coef), unname(coef(arima(ts(as.numeric(y)[1:120], frequency = 12), c(1, 0, 0), list(order = c(1, 0, 0), period = 12)))))
})

test_that("Teorik ACF / PACF: stats::ARMAacf, R işaretiyle", {
  t <- teorik_acf(ar = c(0.5, -0.3), ma = 0.4, gecikme = 8, isaret = "r")
  expect_equal(t$deger, unname(ARMAacf(c(0.5, -0.3), 0.4, 8)[-1]))
  expect_equal(t$ek$tablo$rho_kk, unname(ARMAacf(c(0.5, -0.3), 0.4, 8, pacf = TRUE)))
})

# ---- Montgomery, Peck ve Vining (2012) 14. bölüm: uydurma veriyle ----

set.seed(200); n <- 40
xx <- cumsum(rnorm(n, 1, 0.4)) + 20
ee <- as.numeric(arima.sim(list(ar = 0.7), n, sd = 1.5))
yy <- 12 + 1.8 * xx + ee

test_that("Durbin-Watson: lmtest::dwtest (üç yön) ve d ~ 2(1 - r1)", {
  l <- lm(yy ~ xx)
  for (al in c("pozitif", "negatif", "iki_yonlu")) {
    d <- durbin_watson(yy, xx, al)
    ref <- lmtest::dwtest(l, alternative = c(pozitif = "greater", negatif = "less", iki_yonlu = "two.sided")[[al]])
    expect_equal(d$deger, unname(ref$statistic)); expect_equal(d$p, ref$p.value)
  }
  d <- durbin_watson(l)
  e <- residuals(l)
  expect_equal(d$deger, 2 * (1 - d$ek$r1), tolerance = 0.1)       # (14.5) yaklaşık eşitlik
  expect_equal(d$ek$dort_eksi_d, 4 - d$deger)
})

test_that("Cochrane-Orcutt: dönüşüm denklemi (14.7) ve phi kestirimi (14.8)", {
  co <- cochrane_orcutt(yy, xx, tekrar = FALSE)
  e <- residuals(lm(yy ~ xx))
  phi <- sum(e[-1] * e[-n]) / sum(e^2)
  expect_equal(co$ek$phi, phi)
  yp <- yy[-1] - phi * yy[-n]; xp <- xx[-1] - phi * xx[-n]
  l <- lm(yp ~ xp)
  expect_equal(unname(co$deger[2]), unname(coef(l)[2]))                    # eğim değişmez
  expect_equal(unname(co$deger[1]), unname(coef(l)[1] / (1 - phi)))        # beta0' = beta0 (1 - phi)
  expect_equal(co$se[2], unname(summary(l)$coefficients[2, 2]))
  expect_equal(co$ek$durbin_watson_donusmus, unname(lmtest::dwtest(l)$statistic))
})

test_that("Cochrane-Orcutt yinelemesi sabit noktaya yakınsar", {
  co <- cochrane_orcutt(yy, xx, phi_yontemi = "regresyon", tol = 1e-10)
  e <- as.numeric(yy - cbind(1, xx) %*% co$deger)
  expect_equal(co$ek$phi, sum(e[-1] * e[-n]) / sum(e[-n]^2), tolerance = 1e-8)
})

test_that("AR(1) hatalı regresyon (koşullu ML, 14.11): arima CSS ve nls ile aynı", {
  ml <- ar1_hatali_regresyon(yy, xx)
  a <- arima(yy, c(1, 0, 0), xreg = xx, method = "CSS")
  expect_equal(unname(ml$deger), unname(coef(a)), tolerance = 1e-4)
  d <- data.frame(y = yy[-1], yl = yy[-n], x = xx[-1], xl = xx[-n])
  nl <- nls(y ~ phi * yl + b0 * (1 - phi) + b1 * (x - phi * xl), d, start = list(phi = 0.5, b0 = 10, b1 = 2))
  expect_equal(unname(ml$deger), unname(coef(nl)), tolerance = 1e-6)
  expect_equal(unname(ml$se), unname(summary(nl)$coefficients[, 2]), tolerance = 1e-4)
  expect_equal(ml$ek$sse, sum(residuals(nl)^2), tolerance = 1e-8)
  # (14.13) kitap paydası T - k - 4
  expect_equal(ar1_hatali_regresyon(yy, xx, "kitap")$ek$sigma2_a, ml$ek$sse / (n - 1 - 4))
})

test_that("AR(1) hatalı öngörü (14.19-14.20): predict.Arima ile aynı ortalama ve se", {
  ml <- ar1_hatali_regresyon(yy, xx)
  xg <- xx[n] + c(1, 2, 3)
  o <- ar1_ongoru(ml, xg)
  a <- arima(yy, c(1, 0, 0), xreg = xx, method = "CSS")
  p <- predict(a, 3, newxreg = xg)
  expect_equal(o$deger, as.numeric(p$pred), tolerance = 1e-4)
  phi <- ml$ek$phi; tau <- 1:3
  expect_equal(o$se, sqrt(ml$ek$sigma2_a * (1 - phi^(2 * tau)) / (1 - phi^2)))
  # (14.22) x öngörülüyorsa varyansa beta1^2 sigma_x^2 eklenir
  o2 <- ar1_ongoru(ml, xg, sigma_x = c(0.5, 0.7, 0.9))
  expect_equal(o2$se^2 - o$se^2, unname(ml$deger[3])^2 * c(0.5, 0.7, 0.9)^2)
})

test_that("Gecikmeli değişkenli regresyon (14.26): lm ve lmtest::bgtest", {
  g <- gecikmeli_regresyon(yy, xx)
  l <- lm(yy[-1] ~ yy[-n] + xx[-1] + xx[-n])
  expect_equal(unname(g$deger[c(1, 3, 4, 2)]), unname(coef(l)[c(2, 3, 4, 1)]))
  expect_equal(g$ek$breusch_godfrey$p, lmtest::bgtest(l, order = 1)$p.value)
  k <- gecikmeli_regresyon(yy, xx, "kisa")
  expect_length(k$deger, 3)
})

test_that("AR(1) hatalı ML, nlme::gls(corAR1) tam olabilirliğine yakın", {
  skip_if_not_installed("nlme")
  g <- nlme::gls(yy ~ xx, correlation = nlme::corAR1(), method = "ML")
  ml <- ar1_hatali_regresyon(yy, xx)
  expect_equal(unname(ml$deger[3]), unname(coef(g)[2]), tolerance = 0.05)   # koşullu ve tam olabilirlik
})
