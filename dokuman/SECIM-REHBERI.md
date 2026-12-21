# Seçim rehberi: hangi durumda hangi yöntem

## Karar ağacı

```
Elimde ne var?
│
├─ Tek bir seri, zaman sıralı, eşit aralıklı
│  │
│  ├─ 1. Bak: grafik + otokorelasyon(y)
│  │     yavaş sönen ACF        → durağan değil olabilir, adım 2
│  │     hızla sönen / kesilen  → durağan olabilir, adım 2 ile teyit
│  │
│  ├─ 2. Durağanlık: duraganlik_karari(y)
│  │     ADF (birim kök H0) + KPSS (durağanlık H0) birlikte okunur
│  │     ikisi de "durağan"      → d = 0
│  │     ikisi de "değil"        → fark al, tekrar (önerilen d)
│  │     çelişki                 → kırılma, uzun bellek ya da düşük güç; grafiğe bak
│  │     trent durağan (KPSS trent kabul, ADF trentli model red) → fark alma, trendi çıkar
│  │
│  ├─ 3. Mevsim var mı: mevsim_kuklasi(y, trent = TRUE)   (ortak F)
│  │     deterministik mevsim   → kuklalar ya da ayristir()
│  │     stokastik (yıldan yıla kayan) → mevsimsel fark D = 1; sınamak için forecast::nsdiffs()
│  │
│  ├─ 4. Amaç
│  │  │
│  │  ├─ Betimleme / bileşenleri raporlama ("mevsimden arındırılmış satış")
│  │  │     → ayristir(tur = "toplamsal")  mevsim etkisi düzeyden bağımsız
│  │  │     → ayristir(tur = "carpimsal")  mevsim dalgası düzeyle büyüyor
│  │  │
│  │  ├─ Kısa vadeli öngörü, az veri, yorumlanabilirlik
│  │  │     → ussel_duzlestirme(): trent yok "basit", trent var "holt" (ya da "brown"),
│  │  │       trent + mevsim "winters"
│  │  │
│  │  ├─ Uzun trent eğrisi (doyma, büyüme)
│  │  │     → deterministik_trent(): "lojistik" doyan, "ustel" sabit oranlı büyüme
│  │  │       (ufuk uzadıkça risk büyür: trent sonsuza uzatılır)
│  │  │
│  │  └─ İstatistiksel model, aralıklı öngörü
│  │        → box_jenkins(y [, d, D, s])  ya da arima_kur(p, d, q, ...)
│  │        → kurulan modelin artıkları: akgurultu_testi(serbestlik_dusumu = p + q),
│  │          normallik_testleri()
│  │
│  └─ Akgürültü mü (yapılacak model kalmadı mı): akgurultu_testi(y)
│
└─ İki seri: y'yi x ile açıklamak (regresyon, zaman sıralı veri)
   │
   ├─ EKK + durbin_watson(y, x)
   │     otokorelasyon yok              → EKK yeterli
   │     pozitif otokorelasyon          → önce eksik değişken / yanlış biçim ara
   │        bulunamazsa → cochrane_orcutt()  ya da  ar1_hatali_regresyon() (ML, öngörü için)
   │        öngörü      → ar1_ongoru(); x de öngörülüyorsa sigma_x ver
   │
   ├─ x'in etkisi gecikmeli geliyor (reklam, faiz)
   │     → gecikmeli_regresyon(); bgtest artık denetimi, ortak çarpan sınaması
   │
   └─ İki seri de birim köklü
         → düzeyde regresyon sahte olabilir (yüksek R², düşük DW): farklarla çalışın;
           eşbütünleşme bu deponun kapsamı dışında
```

## Yaygın yanlış kullanımlar

| Yanlış | Neden | Doğrusu |
|---|---|---|
| ADF "reddedilemedi" sonucunu "birim kök var" diye okumak | DF küçük örneklemde güçsüz; red edememek kanıt değil | KPSS ile birlikte: `duraganlik_karari` |
| Bartlett / Quenouille kararını tek yönlü vermek ($t_H > t_T$) | Negatif otokorelasyonu (aşırı fark) hiç görmez | $\lvert t\rvert$ |
| Artığa Ljung-Box'ı $K$ serbestlikle uygulamak | Kestirilen $p+q$ parametre serbestliği düşürür; test fazla iyimser | `serbestlik_dusumu = p + q` |
| Patlayıcı seriyi fark alarak durağanlaştırmak ($\phi > 1$) | Fark yalnız birim kökü giderir | Logaritma / büyüme oranı, yapısal model (B17) |
| Birinci farkı otomatik iki kez almak | Aşırı fark MA(1) $\theta \approx 1$ ve büyüyen varyans üretir | Her farktan sonra yeniden sına; ACF(1) $\approx -0.5$ uyarı işareti |
| Theil $U_1 < 0.55$'i "iyi uyum" saymak | $U_1$ düzeyi yüksek her seride küçük çıkar | $U_2 < 1$: modelin naiften iyi olduğu (B6) |
| Mevsimselliği tek tek kukla $t$ testleriyle kararlaştırmak | Çoklu test birinci tür hatayı şişirir | Ortak F (`mevsim_kuklasi`) |
| Çarpımsal endeksleri çarpımı 1 olacak biçimde merkezlemek | Ortalama 1 olmalı; aksi halde trent kayar | `endeks_merkezle(tur = "carpimsal")` (B10) |
| MAPE'yi sıfıra yakın değerli seride kullanmak | Bölme sıfıra gider, ölçüt patlar | MAE / RMSE ya da $U_2$ |
| ARIMA katsayısını başka kaynağın işaretiyle karşılaştırmak | Klasik MA'yı $-\theta$, R $+\theta$ yazar | `arima_kur` iki işareti de verir |
| Otokorelasyonlu hatalı regresyonda EKK standart hatalarına güvenmek | Pozitif otokorelasyonda standart hatalar küçük çıkar | `durbin_watson`, sonra `cochrane_orcutt` |
| Durbin-Watson'ı gecikmeli bağımlı değişkenli modelde kullanmak | $d$ 2'ye doğru yanlıdır | `gecikmeli_regresyon` (Breusch-Godfrey) |
| Kısa seride ADF gecikmesini büyük seçmek | Serbestlik tükenir, güç düşer | `gecikme = "bic"`, `gecikme_ust` |
| Öngörü aralığını kestirilen parametreleri biliniyor sayarak kesin okumak | Parametre belirsizliği aralığa girmez | Yorumdaki "yaklaşık" uyarısı; uzun ufukta temkin |

## Klasik yolu ile literatür yolu

kaynak bazı yerlerde literatürden ayrılıyor. Varsayılan literatür yoludur; klasik yolu parametreyle üretilir:

| Konu | Varsayılan | Klasik yolu |
|---|---|---|
| Bartlett / Quenouille kritik değeri | normal, iki yönlü | `kural = "klasik"` ($t$ tablosu) |
| Jarque-Bera çarpanı | $T/6$ | `k_parametre = 2` ($(T-2)/6$) |
| MA işareti | gösterimde klasik ($-\theta$), kestirimde R | `isaret = "klasik"` / `"r"` |
| Basit üstel başlangıç | ortalama | `S0 = "ilk"` |
| Cochrane-Orcutt $\hat\phi$ paydası | kitap (14.8) | `phi_yontemi = "regresyon"` |
