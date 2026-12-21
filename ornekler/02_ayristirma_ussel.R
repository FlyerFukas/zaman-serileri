# Mevsimsel seri: ayrıştırma ve üstel düzleştirme (uydurma çeyreklik satış).
library(zamanserileri)
set.seed(7)
mevsim <- c(-30, 10, 45, -25)
satis <- ts(500 + 4 * (1:32) + rep(mevsim, 8) + rnorm(32, 0, 8), frequency = 4, start = c(2018, 1))

mevsim_kuklasi(satis, trent = TRUE)              # mevsimsellik var mı (ortak F testi)
a <- ayristir(satis, tur = "toplamsal", h = 4)   # endeksler, trent doğrusu, 4 çeyrek öngörü
a$ek$endeks
w <- ussel_duzlestirme(satis, yontem = "winters", h = 4)   # alfa, beta, gamma SSE ile kestirilir
w$ek$ongoru
w$ek$olcutler                                    # MAE, RMSE, MAPE, Theil U1 / U2
