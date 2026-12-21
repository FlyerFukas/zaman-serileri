# zamanserileri: Zaman Serileri Analizi

<p align="center">
  <img src=".github/kapak.gif" alt="On bir yıllık aylık yolcu sayısı ve on ikinci yılın tahmini: ortalama sapma yüzde 6,7, 12 ayın 11'i aralıkta" width="100%">
</p>

[English](README.md)

Test edilmiş, Türkçe yorum veren bir zaman serisi R paketi; regresyon bölümü Montgomery, Peck ve Vining (2012) 14. bölüme dayanır. Bir seri için şu soruları cevaplar: durağan mı, trent ve mevsim var mı, nasıl ayrıştırılır, hangi
modelle öngörülür, regresyonun hataları ilişkili mi.

- **Temel:** gecikme ve fark tabloları (`gecikme_tablosu`, `fark`, `fark_tablosu`), basit / merkezi hareketli
  ortalama (`hareketli_ortalama`, çift germede 1/2 uç ağırlık)
- **İlişki ve akgürültü:** ACF (Bartlett), PACF (Durbin-Levinson, Quenouille), Ljung-Box / Box-Pierce
  (`portmanteau`, artıkta $K - (p+q)$ serbestlik), Jarque-Bera ve normallik testleri
- **Durağanlık:** DF / ADF üç modelde, MacKinnon (2010) kritik değerleri, simülasyon p-değeri, AIC / BIC gecikme
  seçimi (`birim_kok_testi`); KPSS (`kpss_testi`); ikisinin ortak kararı ve fark sayısı (`duraganlik_karari`)
- **Deterministik bileşenler:** doğrusal, karesel, kübik, üstel, lojistik trent (`deterministik_trent`), mevsim
  kuklaları ortak F testiyle (`mevsim_kuklasi`), uyum ölçütleri MAE, RMSE, MAPE, Theil $U_1$ / $U_2$
- **Ayrıştırma:** toplamsal ve çarpımsal klasik ayrıştırma, merkezlenmiş endeks, trent doğrusu ve öngörü (`ayristir`)
- **Üstel düzleştirme:** basit, Brown, Holt, Winters (toplamsal / çarpımsal); verilmeyen katsayı SSE ile kestirilir
- **ARIMA:** karakteristik kökler (`kok_denetimi`), teorik ACF / PACF, açık denklem, kurma + tanısal kontrol +
  öngörü (`arima_kur`, klasik ve R işaret kuralı), Box-Jenkins otomatik seçim (`box_jenkins`)
- **Zaman serisi regresyonu (kitap 14. bölüm):** Durbin-Watson, Cochrane-Orcutt, AR(1) hatalı regresyon (koşullu
  ML), açıklayıcı öngörülerken genişleyen aralıkla öngörü, gecikmeli değişkenli model

Her işlev aynı sonuç nesnesini döndürür: değer, standart hata, güven aralığı, p, etki büyüklüğü, **denetlenen
varsayımlar** (bozulursa önerilen alternatif) ve Türkçe yorum. Eksik değer politikası açıktır: varsayılan hata verir,
`eksik = "cikar"` ile atılır ve yorumda bildirilir. Python projeleri için JSON köprüsü vardır (`inst/cli.R`).

## Kurulum

```r
# install.packages("remotes")
remotes::install_github("FlyerFukas/time-series-forecasting")
```

Bağımlılık: R >= 4.1, `jsonlite`, `nortest`, `lmtest`. Bağımsız kıyas testleri için `tseries`, `urca`, `forecast`,
`nlme` (yoksa atlanır).

## Kullanım

```r
library(zamanserileri)
y <- ts(c(78, 76, 74, 71, 66, 72, 70, 71, 71, 75, 76, 75, 66, 67), frequency = 4, start = c(1998, 1))
hareketli_ortalama_tablosu(y, k = 4)          # BHO ve MHO sütunları, dönem etiketleriyle
duraganlik_karari(log(AirPassengers))         # ADF + KPSS: önerilen fark sayısı
box_jenkins(log(AirPassengers), d = 1, D = 1, s = 12, h = 12)   # aday tablosu, artık denetimi, öngörü
```

Python'dan:

```bash
echo {"islem": "akgurultu_testi", "argumanlar": {"y": [3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8]}} | Rscript inst/cli.R -
```

## Belgeler

- [dokuman/SECIM-REHBERI.md](dokuman/SECIM-REHBERI.md): hangi durumda hangi yöntem, yaygın yanlış kullanımlar
- `ornekler/`: uydurma veriyle çalışan örnekler ve Python köprüsü

## Testler

```bash
Rscript -e "testthat::test_local()"                    # tamamı
Rscript -e "testthat::test_local(filter = 'ornek')"     # yalnız örnek hesaplar
```

Çözümlü örnekler yeniden hesaplanır; sonuçlar `acf`, `pacf`, `Box.test`, `decompose`, `filter`,
`HoltWinters`, `arima`, `ARMAacf`, `tseries`, `urca`, `nortest`, `lmtest`, `nlme`, `nls` ile karşılaştırılır.

## Lisans

PolyForm Noncommercial 1.0.0 + ticari lisans ([LICENSE](LICENSE), [COMMERCIAL.md](COMMERCIAL.md)). Kitaptan
metin alınmadı; kitap yalnız bölüm / denklem numarasıyla anılır.
