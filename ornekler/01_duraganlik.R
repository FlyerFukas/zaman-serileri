# Durağanlık incelemesi: uydurma aylık sipariş serisi (trent + gürültü).
library(zamanserileri)
set.seed(42)
siparis <- ts(200 + 1.5 * (1:72) + cumsum(rnorm(72, 0, 4)), frequency = 12, start = c(2020, 1))

otokorelasyon(siparis, gecikme = 12)          # yavaş sönen ACF: durağan değil işareti
birim_kok_testi(siparis, model = "trent", gecikme = "bic", p_tekrar = 2000, tohum = 1)
kpss_testi(siparis, tur = "trent")
duraganlik_karari(siparis)                    # ADF + KPSS ortak karar, kaç fark gerekli
