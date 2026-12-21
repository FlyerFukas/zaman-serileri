# Zaman serisi verisinde regresyon: otokorelasyonlu hatalar (ek yöntem; Montgomery, Peck ve Vining 2012,
# Introduction to Linear Regression Analysis, 5. bs., 14. bölüm s. 474-499; Furkan isteği 1 Kasım 2026).
# Formüller kitabın denklem numaralarıyla anılır, metin aktarılmaz.
#
# Model (14.2): y_t = b0 + b1 x_t + e_t, e_t = phi e_{t-1} + a_t, a_t ~ NID(0, sigma_a^2), |phi| < 1.
# Bu durumda (14.3): V(e_t) = sigma_a^2 / (1 - phi^2), Cov(e_t, e_{t-j}) = phi^j V(e_t), rho_k = phi^k.

# y ve açıklayıcıları (vektör, matris ya da data.frame) sabit sütunlu tasarım matrisine çevirir.
tasarim_al <- function(y, x) {
  y <- as.numeric(seri_al(y, en_az = 5))
  if (is.null(x)) X <- matrix(numeric(0), length(y), 0)
  else {
    X <- if (is.data.frame(x)) as.matrix(x) else if (is.matrix(x)) x else matrix(as.numeric(x), ncol = 1)
    if (is.null(colnames(X))) colnames(X) <- if (ncol(X) == 1) "x" else paste0("x", seq_len(ncol(X)))
  }
  if (nrow(X) != length(y)) stop("y ve x aynı sayıda gözlem içermeli.", call. = FALSE)
  if (anyNA(X)) stop("x eksik değer içeriyor.", call. = FALSE)
  storage.mode(X) <- "double"
  list(y = y, X = cbind(sabit = 1, X))
}

ols <- function(y, X) {
  f <- stats::lm.fit(X, y)
  sd <- length(y) - ncol(X)
  s2 <- sum(f$residuals^2) / sd
  V <- s2 * chol2inv(qr.R(f$qr))
  list(b = f$coefficients, se = sqrt(diag(V)), e = f$residuals, s2 = s2, sd = sd, V = V)
}

katsayi_tablosu <- function(b, se, sd, adlar) {
  t <- b / se
  data.frame(terim = adlar, tahmin = b, se = se, t = t, p = 2 * stats::pt(-abs(t), sd), row.names = NULL)
}

dw_d <- function(e) sum(diff(e)^2) / sum(e^2)
r1_kitap <- function(e) sum(e[-1] * e[-length(e)]) / sum(e^2)

#' Durbin-Watson testi
#'
#' (14.5) $d = \sum_{t=2}^T (e_t - e_{t-1})^2 / \sum_{t=1}^T e_t^2 \approx 2(1 - r_1)$, (14.6) $r_1$ artıkların
#' birinci gecikme otokorelasyonu. Hipotezler (14.4) $H_0: \phi = 0$, $H_1: \phi > 0$; negatif için $4 - d$
#' aynı kuralla, iki yönlüde iki tek yönlü test birlikte ($2\alpha$). $d_L, d_U$ sınır tablosu yerine
#' `lmtest::dwtest`'in kesin (Pan) p-değeri kullanılır; böylece "kararsız bölge" oluşmaz.
#' @param y Bağımlı seri ya da bir `lm` nesnesi.
#' @param x Açıklayıcı(lar); `y` lm ise kullanılmaz.
#' @param alternatif "pozitif", "negatif", "iki_yonlu".
#' @export
durbin_watson <- function(y, x = NULL, alternatif = c("pozitif", "negatif", "iki_yonlu"), alfa = 0.05) {
  alternatif <- match.arg(alternatif); alfa_denetle(alfa)
  model <- if (inherits(y, "lm")) y else { d <- tasarim_al(y, x); stats::lm(d$y ~ d$X - 1) }
  e <- as.numeric(stats::residuals(model))
  d <- dw_d(e); r1 <- r1_kitap(e)
  test <- lmtest::dwtest(model, alternative = c(pozitif = "greater", negatif = "less", iki_yonlu = "two.sided")[[alternatif]])
  p <- test$p.value
  yon <- c(pozitif = "pozitif", negatif = "negatif", iki_yonlu = "sıfırdan farklı")[[alternatif]]
  yorum <- if (p < alfa)
    sprintf("d = %s (r_1 = %s), %s: hatalarda %s birinci derece otokorelasyon var. EKK katsayıları yansız kalır ama en küçük varyanslı değildir; pozitif otokorelasyonda hata varyansı ve standart hatalar küçük çıkar, t / F testleri ve aralıklar fazla iyimserdir (kitap 14.1). Önce eksik açıklayıcı değişken arayın; bulunamazsa cochrane_orcutt() ya da ar1_hatali_regresyon().",
            sayi(d), sayi(r1, 3), karar_metni(p, alfa), yon)
  else sprintf("d = %s (r_1 = %s), %s: %s birinci derece otokorelasyon gösterilemedi; d 2'ye yakın. Daha yüksek dereceli yapı için Breusch-Godfrey ya da artıkların Ljung-Box testi.",
               sayi(d), sayi(r1, 3), karar_metni(p, alfa), yon)
  sonuc("Durbin-Watson testi (kitap 14.2)", deger = d, p = p, istatistik_adi = "d", yorum = yorum,
        etki = list(ad = "r_1", deger = r1, yorum = "artıkların birinci gecikme otokorelasyonu"),
        ek = list(r1 = r1, dort_eksi_d = 4 - d, alternatif = alternatif, p_yontemi = "kesin (lmtest::dwtest, Pan)", ek_yontem = TRUE))
}

#' Cochrane-Orcutt yöntemi
#'
#' (14.8) $\hat\phi = \sum_{t=2}^T e_t e_{t-1} / \sum_{t=1}^T e_t^2$ ile EKK artıklarından $\phi$ kestirilir;
#' (14.7) $y'_t = y_t - \hat\phi y_{t-1}$, $x'_t = x_t - \hat\phi x_{t-1}$ dönüşümüyle hatası bağımsız model elde
#' edilir, EKK uygulanır; $\beta'_0 = \beta_0(1 - \phi)$, eğim değişmez. Dönüştürülmüş artıklar hâlâ ilişkiliyse
#' yeni katsayılarla özgün veriden artık alınıp $\phi$ yeniden kestirilir (yineleme).
#' @param tekrar TRUE: $\phi$ yakınsayana kadar yinele; FALSE: tek adım (kitap örneğindeki gibi).
#' @param phi_yontemi "kitap" (14.8 paydası tüm artıklar) ya da "regresyon" ($e_t$'nin $e_{t-1}$'e orijinden regresyonu).
#' @export
cochrane_orcutt <- function(y, x, tekrar = TRUE, en_cok = 50, tol = 1e-7, phi_yontemi = c("kitap", "regresyon"), alfa = 0.05) {
  phi_yontemi <- match.arg(phi_yontemi); alfa_denetle(alfa)
  d <- tasarim_al(y, x); yv <- d$y; X <- d$X; n <- length(yv)
  o <- ols(yv, X)
  phi_kes <- function(e) if (phi_yontemi == "kitap") r1_kitap(e) else sum(e[-1] * e[-n]) / sum(e[-n]^2)
  e <- o$e; phi <- phi_kes(e); iz <- phi; adim <- 0
  repeat {
    adim <- adim + 1
    yp <- yv[-1] - phi * yv[-n]
    Xp <- X[-1, , drop = FALSE] - phi * X[-n, , drop = FALSE]
    tr <- ols(yp, Xp)
    if (!tekrar || adim >= en_cok) break
    yeni <- phi_kes(as.numeric(yv - X %*% tr$b))
    iz <- c(iz, yeni)
    if (abs(yeni - phi) < tol) { phi <- yeni; yp <- yv[-1] - phi * yv[-n]; Xp <- X[-1, , drop = FALSE] - phi * X[-n, , drop = FALSE]; tr <- ols(yp, Xp); break }
    phi <- yeni
  }
  dw_once <- durbin_watson(stats::lm(yv ~ X - 1), alfa = alfa)
  dw_sonra <- durbin_watson(stats::lm(yp ~ Xp - 1), alfa = alfa)
  kats <- katsayi_tablosu(tr$b, tr$se, tr$sd, colnames(X))
  kats$se_ekk <- o$se
  egim <- if (ncol(X) > 1) 2 else 1
  yorum <- sprintf("phi = %s (%s, %d adım). Dönüştürülmüş modelde Durbin-Watson d = %s (EKK'de %s): %s. %s katsayısı %s (se %s); EKK se %s idi, otokorelasyon hesaba katılınca standart hata %s.",
                   sayi(phi, 4), if (tekrar) "yakınsayana kadar yinelendi" else "tek adım", adim,
                   sayi(dw_sonra$deger), sayi(dw_once$deger),
                   if (dw_sonra$p >= alfa) "otokorelasyon giderildi" else "otokorelasyon sürüyor, daha yüksek dereceli hata yapısı ya da eksik değişken olabilir",
                   colnames(X)[egim], sayi(tr$b[egim]), sayi(tr$se[egim]), sayi(o$se[egim]),
                   if (tr$se[egim] > o$se[egim]) "büyüdü (EKK hassasiyeti abartıyordu)" else "küçüldü")
  sonuc("Cochrane-Orcutt yöntemi (kitap 14.3)", deger = stats::setNames(tr$b, colnames(X)), se = tr$se, istatistik_adi = "katsayılar",
        yorum = yorum,
        etki = list(ad = "phi", deger = phi, yorum = "hataların otokorelasyon parametresi"),
        varsayimlar = list(varsayim("Dönüştürülmüş hatalar ilişkisiz", dw_sonra$p >= alfa, sprintf("Durbin-Watson d = %s, p = %s.", sayi(dw_sonra$deger), sayi(dw_sonra$p, 3)),
                                    "AR(2) hata yapısı ya da eksik açıklayıcı düşünün."),
                           varsayim("|phi| < 1", abs(phi) < 1, sprintf("phi = %s.", sayi(phi, 4)), "phi 1'e çok yakınsa seriler birim köklü olabilir; fark alarak modelleyin.")),
        ek = list(phi = phi, phi_izi = iz, katsayilar = kats, sigma2_a = tr$s2, sd = tr$sd,
                  durbin_watson_ekk = dw_once$deger, durbin_watson_donusmus = dw_sonra$deger, p_dw_donusmus = dw_sonra$p,
                  son_y = yv[n], son_X = X[n, ], ek_yontem = TRUE))
}

#' AR(1) hatalı regresyon: koşullu en çok olabilirlik
#'
#' (14.10) $y_t = \phi y_{t-1} + (1 - \phi)\beta_0 + \beta_1(x_t - \phi x_{t-1}) + a_t$; olabilirliği en büyüklemek
#' (14.11) $SS_E = \sum_{t=2}^T [y_t - \phi y_{t-1} - (1-\phi)\beta_0 - \beta_1(x_t - \phi x_{t-1})]^2$'yi en
#' küçüklemektir: $y_1$'e koşullu en küçük kareler. Model parametrelerde doğrusal değil; burada $\phi$ üzerinde
#' profil (her $\phi$ için $\beta$ kapalı biçimde) ile kesin çözülür. $\hat\sigma_a^2$ (14.12) $SS_E/(T-1)$ ya da
#' serbestlik düzeltmeli; standart hatalar Taylor açılımındaki türev matrisinden, $\hat\sigma_a^2(X'X)^{-1}$.
#' Cochrane-Orcutt'tan farkı: daha karmaşık hata yapılarına genişletilebilir (kitap).
#' @param payda "serbestlik" ($T - 1 - (k+2)$, nls ile aynı) ya da "kitap" (14.13, $T - k - 4$) ya da "ml" ($T - 1$).
#' @export
ar1_hatali_regresyon <- function(y, x, payda = c("serbestlik", "kitap", "ml"), alfa = 0.05) {
  payda <- match.arg(payda); alfa_denetle(alfa)
  d <- tasarim_al(y, x); yv <- d$y; X <- d$X; n <- length(yv); k <- ncol(X) - 1
  profil <- function(phi) {
    yp <- yv[-1] - phi * yv[-n]; Xp <- X[-1, , drop = FALSE] - phi * X[-n, , drop = FALSE]
    f <- stats::lm.fit(Xp, yp); list(sse = sum(f$residuals^2), b = f$coefficients, e = f$residuals)
  }
  opt <- stats::optimize(function(p) profil(p)$sse, c(-0.999, 0.999), tol = 1e-12)
  phi <- opt$minimum; pr <- profil(phi); b <- pr$b
  J <- cbind(phi = yv[-n] - as.numeric(X[-n, , drop = FALSE] %*% b), X[-1, , drop = FALSE] - phi * X[-n, , drop = FALSE])
  m <- n - 1
  s2 <- pr$sse / switch(payda, serbestlik = m - ncol(J), kitap = n - k - 4, ml = m)
  V <- s2 * solve(crossprod(J))
  th <- c(phi = phi, b); se <- sqrt(diag(V))
  kats <- katsayi_tablosu(th, se, m - ncol(J), c("phi", colnames(X)))
  ekk <- ols(yv, X)
  lb <- portmanteau(pr$e, gecikme = max(1, min(10, m %/% 4)), serbestlik_dusumu = 0, amac = "artik")
  egim <- if (k > 0) 3 else 2
  yorum <- sprintf("Koşullu ML: phi = %s (se %s, p = %s); %s = %s (se %s; EKK %s, se %s). sigma_a^2 = %s. %s",
                   sayi(phi, 4), sayi(se[1], 3), sayi(kats$p[1], 3), kats$terim[egim], sayi(th[egim]), sayi(se[egim]),
                   sayi(ekk$b[egim - 1]), sayi(ekk$se[egim - 1]), sayi(s2),
                   if (lb$p >= alfa) "a_t artıkları akgürültü ile uyumlu; AR(1) hata yapısı yeterli."
                   else "a_t artıklarında otokorelasyon sürüyor; AR(2) ya da daha karmaşık hata yapısı deneyin.")
  sonuc("AR(1) hatalı regresyon, koşullu en çok olabilirlik (kitap 14.3)", deger = th, se = se, istatistik_adi = "parametreler",
        yorum = yorum, etki = list(ad = "phi", deger = phi, yorum = "hataların otokorelasyonu"),
        varsayimlar = list(varsayim("a_t akgürültü", lb$p >= alfa, sprintf("Ljung-Box p = %s.", sayi(lb$p, 3)), "Hata yapısının derecesini artırın (arima_kur ile xreg).")),
        ek = list(phi = phi, katsayilar = kats, sse = pr$sse, sigma2_a = s2, payda = payda, V = V,
                  son_y = yv[n], son_X = X[n, ], ek_yontem = TRUE))
}

#' AR(1) hatalı regresyonla öngörü ve öngörü aralığı
#'
#' (14.19) $\hat y_{T+\tau}(T) = \hat\phi\hat y_{T+\tau-1}(T) + (1 - \hat\phi)\hat\beta_0 + \hat\beta_1(x_{T+\tau} - \hat\phi x_{T+\tau-1})$,
#' $\hat y_T(T) = y_T$. Hata varyansı $\sigma_a^2(1 - \phi^{2\tau})/(1 - \phi^2)$, aralık (14.20).
#' Açıklayıcının gelecek değeri bilinmiyor ve öngörülüyorsa (14.21-14.25) varyansa $\beta_1^2\sigma_x^2(\tau)$
#' eklenir (`sigma_x`: x öngörü hatasının standart sapması, adım başına). EKK denklemini otokorelasyonu
#' yok sayarak kullanmak ("naif öngörü") son dönemin hatasındaki bilgiyi atar.
#' @param nesne `cochrane_orcutt()` ya da `ar1_hatali_regresyon()` sonucu.
#' @param x_gelecek Açıklayıcının T+1..T+h değerleri (h satır).
#' @param sigma_x Açıklayıcı öngörü hatasının standart sapmaları (h uzunlukta); yalnız tek açıklayıcıda.
#' @export
ar1_ongoru <- function(nesne, x_gelecek, sigma_x = NULL, guven = 0.95) {
  guven_denetle(guven)
  phi <- nesne$ek$phi
  b <- nesne$deger[names(nesne$deger) != "phi"]
  Xg <- cbind(1, if (is.matrix(x_gelecek) || is.data.frame(x_gelecek)) as.matrix(x_gelecek) else matrix(as.numeric(x_gelecek), ncol = 1))
  if (ncol(Xg) != length(b)) stop("x_gelecek sütun sayısı modeldeki açıklayıcı sayısıyla aynı olmalı.", call. = FALSE)
  h <- nrow(Xg)
  onceki_y <- nesne$ek$son_y; onceki_X <- nesne$ek$son_X
  f <- numeric(h)
  for (tau in seq_len(h)) {
    f[tau] <- phi * onceki_y + sum(b * (Xg[tau, ] - phi * onceki_X))
    onceki_y <- f[tau]; onceki_X <- Xg[tau, ]
  }
  tau <- seq_len(h)
  v <- nesne$ek$sigma2_a * (1 - phi^(2 * tau)) / (1 - phi^2)
  if (!is.null(sigma_x)) {
    if (length(b) != 2) stop("sigma_x yalnız tek açıklayıcılı modelde kullanılır (kitap 14.22).", call. = FALSE)
    if (length(sigma_x) != h) stop("sigma_x h uzunlukta olmalı.", call. = FALSE)
    v <- v + b[2]^2 * sigma_x^2
  }
  z <- stats::qnorm(1 - (1 - guven) / 2)
  naif <- as.numeric(Xg %*% b)
  tablo <- data.frame(adim = tau, ongoru = f, se = sqrt(v), alt = f - z * sqrt(v), ust = f + z * sqrt(v), naif_ongoru = naif)
  sonuc("AR(1) hatalı regresyonla öngörü (kitap 14.3)", deger = f, se = sqrt(v), istatistik_adi = "öngörü",
        guven_araligi = c(tablo$alt[1], tablo$ust[1]), guven_duzeyi = guven,
        yorum = sprintf("Bir adım ileri öngörü %s, %%%s öngörü aralığı [%s, %s]; otokorelasyonu yok sayan naif öngörü %s olurdu. Aralık genişliği phi^2 oranında ufukla büyür ve sigma_a / sqrt(1 - phi^2)'de doyar.%s Parametreler kestirildiği için güven düzeyi yaklaşıktır.",
                        sayi(f[1]), 100 * guven, sayi(tablo$alt[1]), sayi(tablo$ust[1]), sayi(naif[1]),
                        if (!is.null(sigma_x)) " Açıklayıcının öngörü belirsizliği aralığa eklendi." else ""),
        ek = list(tablo = tablo, ek_yontem = TRUE))
}

#' Gecikmeli değişkenli regresyon (kitap 14.26 ve sadeleştirilmiş biçimi)
#'
#' "tam": $y_t = \phi y_{t-1} + \beta_0 + \beta_1 x_t + \beta_2 x_{t-1} + a_t$; AR(1) hatalı modelin
#' $\beta_2 = -\phi\beta_1$ kısıtını kaldırır ve EKK ile kestirilir. "kisa": $x_{t-1}$ düşürülür.
#' Gecikmeli bağımlı değişken varken Durbin-Watson 2'ye doğru yanlıdır; artık denetimi Breusch-Godfrey ile.
#' "tam" modelde ortak çarpan kısıtı $H_0: \beta_2 + \phi\beta_1 = 0$ delta yöntemiyle sınanır: reddedilmezse
#' AR(1) hatalı model yeterlidir.
#' @export
gecikmeli_regresyon <- function(y, x, tur = c("tam", "kisa"), alfa = 0.05) {
  tur <- match.arg(tur); alfa_denetle(alfa)
  if (!is.null(dim(x)) && ncol(as.matrix(x)) > 1) stop("Bu biçim tek açıklayıcı içindir.", call. = FALSE)
  d <- tasarim_al(y, x); yv <- d$y; xv <- d$X[, 2]; n <- length(yv)
  Z <- cbind(y_gecikme = yv[-n], sabit = 1, x = xv[-1])
  if (tur == "tam") Z <- cbind(Z, x_gecikme = xv[-n])
  model <- stats::lm(yv[-1] ~ Z - 1)
  o <- ols(yv[-1], Z)
  kats <- katsayi_tablosu(o$b, o$se, o$sd, colnames(Z))
  bg <- lmtest::bgtest(model, order = 1)
  ortak <- NULL
  if (tur == "tam") {
    g <- o$b[4] + o$b[1] * o$b[3]
    grad <- c(o$b[3], 0, o$b[1], 1)
    se_g <- sqrt(as.numeric(t(grad) %*% o$V %*% grad))
    zz <- g / se_g
    ortak <- list(fark = unname(g), se = se_g, z = unname(zz), p = 2 * stats::pnorm(-abs(zz)))
  }
  yorum <- sprintf("phi (y_{t-1} katsayısı) = %s, x_t etkisi = %s (kısa dönem); uzun dönem etkisi %s. Breusch-Godfrey p = %s: %s.",
                   sayi(o$b[1], 4), sayi(o$b[3]),
                   sayi((o$b[3] + if (tur == "tam") o$b[4] else 0) / (1 - o$b[1])), sayi(bg$p.value, 3),
                   if (bg$p.value >= alfa) "artıklar ilişkisiz" else "artıklarda otokorelasyon var")
  if (!is.null(ortak)) yorum <- paste(yorum, sprintf("Ortak çarpan kısıtı (b2 = -phi b1): z = %s, p = %s; %s.", sayi(ortak$z, 3), sayi(ortak$p, 3),
                                                     if (ortak$p >= alfa) "reddedilmedi, daha az parametreli AR(1) hatalı model yeterli" else "reddedildi, gecikmeli model gerekli"))
  sonuc(sprintf("Gecikmeli değişkenli regresyon (%s, kitap 14.3)", tur), deger = stats::setNames(o$b, colnames(Z)), se = o$se,
        istatistik_adi = "katsayılar", yorum = yorum,
        varsayimlar = list(varsayim("Artıklar ilişkisiz (Breusch-Godfrey)", bg$p.value >= alfa, sprintf("LM = %s, p = %s.", sayi(unname(bg$statistic)), sayi(bg$p.value, 3)), "Gecikme ekleyin."),
                           varsayim("Durağanlık (|phi| < 1)", abs(o$b[1]) < 1, sprintf("phi = %s.", sayi(o$b[1], 4)), "Seriler birim köklü olabilir; fark alın.")),
        ek = list(katsayilar = kats, breusch_godfrey = list(istatistik = unname(bg$statistic), p = bg$p.value), ortak_carpan = ortak,
                  durbin_watson_uyari = "Gecikmeli bağımlı değişkenli modelde DW yanlıdır; Breusch-Godfrey kullanıldı.", ek_yontem = TRUE))
}
