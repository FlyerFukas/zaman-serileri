# kaynak: ACF / PACF testleri, JB, durağanlık ve rastgele yürüyüş,
# trent ve ölçütler, birim kök, mevsim kuklası, üstel düzleştirme,
# ARIMA teorisi.

test_that("ACF formülü stats::acf ile aynı; Bartlett se", {
  set.seed(1); y <- as.numeric(arima.sim(list(ar = 0.5), 60))
  a <- otokorelasyon(y, gecikme = 4)
  expect_equal(a$deger, as.numeric(acf(y, 4, plot = FALSE)$acf[-1]))
  r <- a$deger
  expect_equal(a$se[3], sqrt((1 + 2 * (r[1]^2 + r[2]^2)) / 60))
  expect_error(otokorelasyon(y, gecikme = 59), "T - 2")
})

test_that("tek yönlü karar kuralı negatif otokorelasyonu kaçırır duzeltilen", {
  set.seed(4); y <- as.numeric(arima.sim(list(ma = -0.8), 200))
  a <- otokorelasyon(y, gecikme = 1)
  expect_lt(a$ek$tablo$t[1], -3)
  expect_true(a$ek$tablo$anlamli[1])
  expect_false(a$ek$tablo$t[1] > qt(0.975, 199))
})

test_that("PACF Durbin-Levinson, r_11 = r_1, Quenouille se = 1/sqrt(T)", {
  set.seed(2); y <- as.numeric(arima.sim(list(ar = c(0.5, 0.2)), 80))
  p <- kismi_otokorelasyon(y, gecikme = 5)
  expect_equal(p$deger, as.numeric(pacf(y, 5, plot = FALSE)$acf))
  expect_equal(p$deger[1], otokorelasyon(y, gecikme = 1)$deger)
  expect_equal(p$se, rep(1 / sqrt(80), 5))
  expect_equal(p$ek$tablo$t, p$deger * sqrt(80))
  d <- kismi_otokorelasyon(y, gecikme = 5, kural = "klasik")
  expect_equal(d$ek$kritik, qt(0.975, 79))
})

test_that("Ljung-Box ve Box-Pierce formülleri", {
  set.seed(3); y <- rnorm(50); r <- as.numeric(acf(y, 6, plot = FALSE)$acf[-1])
  expect_equal(portmanteau(y, 6)$deger, 50 * 52 * sum(r^2 / (50 - 1:6)))
  expect_equal(portmanteau(y, 6, "box_pierce")$deger, 50 * sum(r^2))
})

test_that("JB, kaynağın çarpanı (T - 2)/6 ve basıklıktan 3 çıkarma", {
  set.seed(5); y <- rexp(40)
  j <- jarque_bera(y); jd <- jarque_bera(y, k_parametre = 2)
  m <- y - mean(y); S <- mean(m^3) / mean(m^2)^1.5; K <- mean(m^4) / mean(m^2)^2
  expect_equal(j$deger, 40 / 6 * (S^2 + (K - 3)^2 / 4))
  expect_equal(jd$deger, 38 / 6 * (S^2 + (K - 3)^2 / 4))
  expect_equal(jd$ek$carpan, (40 - 2) / 6)
  expect_equal(j$p, pchisq(j$deger, 2, lower.tail = FALSE))
})

test_that("rastgele yürüyüş E = 0, V = t sigma^2 (simülasyon)", {
  set.seed(6); Y <- apply(matrix(rnorm(4000 * 50), 4000), 1, cumsum)
  expect_lt(abs(mean(Y[50, ])), 0.4)
  expect_equal(var(Y[10, ]) / var(Y[40, ]), 10 / 40, tolerance = 0.1)
  rw <- cumsum(rnorm(150))
  expect_false(birim_kok_testi(rw, "sabit", p_tekrar = 0)$deger < mackinnon_kritik(149, "sabit")[["0.05"]])
})

test_that("beş deterministik trent ve sınanan katsayı", {
  t <- 1:30; set.seed(7)
  y <- 5 + 2 * t + 0.3 * t^2 + rnorm(30)
  k <- deterministik_trent(y, "karesel")
  expect_equal(unname(k$deger), unname(coef(lm(y ~ t + I(t^2)))))
  expect_equal(k$p, summary(lm(y ~ t + I(t^2)))$coefficients[3, 4])
  ku <- deterministik_trent(y, "kubik")
  expect_equal(ku$p, summary(lm(y ~ t + I(t^2) + I(t^3)))$coefficients[4, 4])
  u <- deterministik_trent(exp(0.1 + 0.05 * t + rnorm(30, 0, 0.01)), "ustel")
  expect_equal(unname(u$deger[2]), 0.05, tolerance = 0.02)
  L <- 100; yl <- L / (1 + exp(3 - 0.3 * t)) * exp(rnorm(30, 0, 0.001))
  lo <- deterministik_trent(yl, "lojistik", L = L)
  expect_equal(unname(lo$deger), c(3, -0.3), tolerance = 0.02)
  expect_error(deterministik_trent(yl, "lojistik", L = 50), "en büyük")
})

test_that("MAE, MSE, RMSE, MAPE ve Theil U1 formülleri; 0.55 klasik kuralı", {
  y <- c(10, 12, 14, 13, 15); f <- c(11, 11, 15, 13, 14); e <- y - f
  s <- uyum_olcutleri(y, f, theil_esik = 0.55); o <- s$ek$olcutler
  expect_equal(unname(o[c("MAE", "MSE", "RMSE")]), c(mean(abs(e)), mean(e^2), sqrt(mean(e^2))))
  expect_equal(unname(o["MAPE"]), 100 * mean(abs(e) / y))
  expect_equal(unname(o["Theil_U1"]), sqrt(mean(e^2)) / (sqrt(mean(y^2)) + sqrt(mean(f^2))))
  expect_match(s$yorum, "Klasik kuralı")
})

test_that("Theil U1 < 0.55 naiften kötü modeli de 'çok iyi uyum' sayar duzeltilen", {
  set.seed(8); y <- 100 + cumsum(rnorm(40)); kotu <- c(y[1], y[-40]) + rnorm(40, 0, 3)
  o <- uyum_olcutleri(y, kotu)$ek$olcutler
  expect_lt(o[["Theil_U1"]], 0.55)
  expect_gt(o[["Theil_U2"]], 1)
})

test_that("DF'nin üç modeli ve Delta y = gamma y_{t-1} dönüşümü", {
  set.seed(9); y <- as.numeric(arima.sim(list(ar = 0.5), 100)) + 3
  for (m in c("yok", "sabit", "trent")) {
    b <- birim_kok_testi(y, m, p_tekrar = 0)
    expect_equal(b$ek$alfa1, b$ek$gamma + 1)
  }
  a1 <- coef(lm(y[-1] ~ y[-100]))[2]
  expect_equal(birim_kok_testi(y, "sabit", p_tekrar = 0)$ek$alfa1, unname(a1))
})

test_that("ADF yeniden parametrelemesi gamma = -(1 - sum alfa), beta_i = -sum_{j>=i} alfa_j", {
  set.seed(10); y <- as.numeric(arima.sim(list(ar = c(0.5, 0.2, 0.1)), 200)) + 2
  n <- 200; L <- function(k) y[(4 - k):(n - k)]
  seviye <- coef(lm(L(0) ~ L(1) + L(2) + L(3)))
  adf <- birim_kok_testi(y, "sabit", gecikme = 2, p_tekrar = 0)$ek$katsayilar
  a <- seviye[2:4]
  expect_equal(unname(adf["y_gecikme"]), unname(-(1 - sum(a))))
  expect_equal(unname(adf[c("dy_1", "dy_2")]), unname(c(-(a[2] + a[3]), -a[3])))
})

test_that("EKK birim kökte tutarsız değil, süper tutarlı duzeltilen", {
  set.seed(11)
  sapma <- sapply(c(50, 400), function(n) mean(replicate(300, {
    y <- cumsum(rnorm(n)); abs(coef(lm(y[-1] ~ y[-n]))[2] - 1) })))
  expect_lt(sapma[2], sapma[1] / 4)
})

test_that("kukla değişkenli mevsimsellik, ortak F ve kılavuz", {
  set.seed(14); y <- ts(20 + rep(c(3, -1, 4, -6), 8) + rnorm(32), frequency = 4)
  m <- mevsim_kuklasi(y)
  q <- factor(cycle(y), levels = c(4, 1, 2, 3))
  f <- lm(as.numeric(y) ~ q)
  expect_equal(m$deger, anova(lm(as.numeric(y) ~ 1), f)$F[2])
  expect_equal(unname(m$ek$mevsim_etkileri[1:3]), unname(coef(f)[2:4]))
  expect_equal(unname(m$ek$mevsim_etkileri[4]), 0)
})

test_that("üstel düzleştirme özyinelemeleri elle", {
  y <- c(10, 12, 11, 13, 14)
  b <- ussel_duzlestirme(y, "basit", alfa = 0.2)
  S <- mean(y); f <- numeric(5); for (t in 1:5) { f[t] <- S; S <- 0.2 * y[t] + 0.8 * S }
  expect_equal(b$ek$tablo$tahmin, f)
  br <- ussel_duzlestirme(y, "brown", alfa = 0.3, h = 2)
  S <- D <- y[1]; for (t in 1:5) { S <- 0.3 * y[t] + 0.7 * S; D <- 0.3 * S + 0.7 * D }
  expect_equal(br$ek$ongoru$ongoru, (2 * S - D) + 0.3 * (S - D) / 0.7 * 1:2)
  h <- ussel_duzlestirme(y, "holt", alfa = 0.5, beta = 0.4)
  k <- coef(lm(y ~ seq_along(y)))
  expect_equal(c(h$ek$baslangic$S0, h$ek$baslangic$T0), unname(k))
})

test_that("tahmin hatası Y_t - S_{t+1} değil Y_t - S_{t-1} duzeltilen", {
  y <- c(10, 12, 11, 13, 14)
  b <- ussel_duzlestirme(y, "basit", alfa = 0.2)
  S <- c(mean(y), b$ek$tablo$S)                                # S_0 .. S_5
  expect_equal(b$ek$tablo$hata, y - S[1:5])                    # Y_t - S_{t-1}
  expect_equal(S[2:6], S[1:5] + 0.2 * (y - S[1:5]))            # S_t = S_{t-1} + alfa (Y_t - S_{t-1})
})

test_that("AR(1) kökleri 1.25 (durağan) ve 0.833 (durağan değil)", {
  expect_equal(Re(kok_denetimi(ar = 0.8)$ek$ar_kokleri), 1.25)
  expect_true(kok_denetimi(ar = 0.8)$deger[["duragan"]])
  expect_equal(Re(kok_denetimi(ar = 1.2)$ek$ar_kokleri), 10 / 12)
  expect_false(kok_denetimi(ar = 1.2)$deger[["duragan"]])
})

test_that("phi = 1.2'de fark almak durağanlaştırmaz duzeltilen", {
  set.seed(12); y <- numeric(60); for (t in 2:60) y[t] <- 1.2 * y[t - 1] + rnorm(1)
  dy <- diff(y)
  expect_gt(abs(dy[59]) / abs(dy[30]), 50)                       # ~1.2^29
  expect_match(kok_denetimi(ar = 1.2)$yorum, "fark almak bunu durağanlaştırmaz")
})

test_that("MA(1) theta = 0.8 tersinir, AR(1) phi = 0.5 durağan", {
  expect_true(kok_denetimi(ma = 0.8)$deger[["tersinir"]])
  expect_equal(Mod(kok_denetimi(ma = 0.8)$ek$ma_kokleri), 1.25)
  expect_true(kok_denetimi(ar = 0.5)$deger[["duragan"]])
})

test_that("1 - B - 6B^2 = (1 - 3B)(1 + 2B), kökler 1/3 ve -1/2, durağan değil", {
  k <- kok_denetimi(ar = c(1, 6))
  expect_equal(sort(Re(k$ek$ar_kokleri)), c(-1 / 2, 1 / 3), tolerance = 1e-12)
  expect_false(k$deger[["duragan"]])
})

test_that("ikinci kök 1/2 değil -1/2 duzeltilen", {
  k <- Re(kok_denetimi(ar = c(1, 6))$ek$ar_kokleri)
  expect_false(any(abs(k - 0.5) < 1e-8))
  expect_true(any(abs(k + 0.5) < 1e-8))
})

test_that("AR(1) momentleri (kapalı biçim, ARMAacf, simülasyon)", {
  phi <- 0.8; s2 <- 2
  ta <- teorik_acf(ar = phi, gecikme = 5, sigma2 = s2)
  expect_equal(ta$ek$gamma0, s2 / (1 - phi^2), tolerance = 1e-10)
  expect_equal(ta$deger, phi^(1:5))
  expect_equal(ta$ek$tablo$rho_kk, c(phi, 0, 0, 0, 0), tolerance = 1e-12)
  set.seed(13); y <- arima.sim(list(ar = phi), 20000, sd = sqrt(s2))
  expect_equal(var(y), s2 / (1 - phi^2), tolerance = 0.05)
})

test_that("MA(1) momentleri ve PACF kapalı biçimi (klasik işareti)", {
  th <- 0.6; s2 <- 1.5
  ta <- teorik_acf(ma = th, gecikme = 6, sigma2 = s2)
  expect_equal(ta$ek$gamma0, (1 + th^2) * s2)
  expect_equal(ta$ek$tablo$gamma[1], -th * s2)
  expect_equal(ta$deger, c(-th / (1 + th^2), rep(0, 5)), tolerance = 1e-12)
  k <- 1:6
  expect_equal(ta$ek$tablo$rho_kk, -th^k * (1 - th^2) / (1 - th^(2 * (k + 1))), tolerance = 1e-10)
  expect_equal(-th * (1 - th^2) / (1 - th^4), -th / (1 + th^2))
})

test_that("E(e_{t-1}^2) gamma_0 değil sigma^2 duzeltilen", {
  ta <- teorik_acf(ma = 0.8, sigma2 = 1, gecikme = 1)
  expect_equal(ta$ek$gamma0, 1.64)
  expect_false(isTRUE(all.equal(ta$ek$gamma0, 1)))
})

test_that("y_t = 0.8 y_{t-1} + 1.5 y_{t-2} durağan değil, rho_1 tanımsız (soru silinmişti)", {
  expect_false(kok_denetimi(ar = c(0.8, 1.5))$deger[["duragan"]])
  expect_error(teorik_acf(ar = c(0.8, 1.5)), "durağan değil")
  expect_equal(0.8 / (1 - 1.5), -1.6)
})

test_that("AR(1) phi = 0.8 için rho_1 = 0.8", {
  expect_equal(teorik_acf(ar = 0.8, gecikme = 1)$deger, 0.8)
})

test_that("ARIMA modellerinin açık yazımı", {
  expect_equal(arima_denklemi(2, 0, 1)$deger, "y_t = φ1 y_{t-1} + φ2 y_{t-2} + ε_t - θ1 ε_{t-1}")
  expect_equal(arima_denklemi(1, 1, 2)$deger, "z_t = Δy_t, z_t = φ1 z_{t-1} + ε_t - θ1 ε_{t-1} - θ2 ε_{t-2}")
  expect_equal(arima_denklemi(1, 2, 1)$deger, "w_t = Δ^2y_t, w_t = φ1 w_{t-1} + ε_t - θ1 ε_{t-1}")
  expect_match(arima_denklemi(1, 1, 3)$deger, "θ3 ε_\\{t-3\\}$")
  expect_equal(arima_denklemi(1, 0, 3)$deger, "y_t = φ1 y_{t-1} + ε_t - θ1 ε_{t-1} - θ2 ε_{t-2} - θ3 ε_{t-3}")
})

test_that("ACF/PACF imzaları (AR, MA, ARMA)", {
  expect_match(teorik_acf(ar = 0.7)$yorum, "AR\\(1\\) imzası")
  expect_match(teorik_acf(ma = 0.7)$yorum, "MA\\(1\\) imzası")
  expect_match(teorik_acf(ar = 0.5, ma = 0.4)$yorum, "karma ARMA")
})
