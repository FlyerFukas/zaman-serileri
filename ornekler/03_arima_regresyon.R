# ARIMA ve hatası otokorelasyonlu regresyon (uydurma veri).
library(zamanserileri)
set.seed(11)
y <- arima.sim(list(ar = 0.6, ma = 0.3), n = 150) + 50

kok_denetimi(ar = 0.6, ma = 0.3, isaret = "r")    # durağan ve tersinir mi
b <- box_jenkins(y, en_cok_p = 2, en_cok_q = 2, h = 6)   # BIC ile seçim, artık denetimi, öngörü
head(b$ek$adaylar)
arima_denklemi(1, 1, 1)                           # açık yazım (klasik işaretiyle)

# Reklam harcaması -> satış, hatalar AR(1) (Montgomery ve diğ. 2012, 14. bölüm yöntemleri).
x <- 20 + cumsum(rnorm(40, 0.5, 1))
e <- as.numeric(arima.sim(list(ar = 0.7), n = 40, sd = 2))
satis <- 10 + 2 * x + e
durbin_watson(satis, x)                           # pozitif otokorelasyon var mı
cochrane_orcutt(satis, x)                         # dönüşümle düzeltilmiş katsayılar
m <- ar1_hatali_regresyon(satis, x)               # koşullu ML
ar1_ongoru(m, x_gelecek = tail(x, 1) + c(0.5, 1, 1.5))
