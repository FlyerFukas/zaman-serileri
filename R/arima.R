# Box-Jenkins: AR, MA, ARMA, ARIMA.
#
# İşaret kuralı: not MA kısmını Box-Jenkins geleneğinde yazar, y_t = e_t - theta e_{t-1}.
# R (stats::arima) y_t = e_t + theta e_{t-1} kullanır. isaret = "klasik" verilen her girdi / çıktıda
# theta_klasik = -theta_R dönüşümü yapılır.

ma_r <- function(ma, isaret) if (is.null(ma) || !length(ma)) numeric(0) else if (isaret == "klasik") -ma else ma

#' Durağanlık ve tersinirlik koşulu: karakteristik denklemin kökleri
#'
#' AR: $1 - \phi_1 B - \dots - \phi_p B^p = 0$ köklerinin hepsi birim çemberin dışındaysa süreç durağandır;
#' MA: $1 - \theta_1 B - \dots - \theta_q B^q = 0$ (klasik işareti) kökleri dışarıdaysa tersinirdir.
#' Eşdeğer: $z^p - \phi_1 z^{p-1} - \dots - \phi_p = 0$ kökleri birim çemberin içinde.
#' @param ar AR katsayıları $\phi_1..\phi_p$.
#' @param ma MA katsayıları.
#' @param isaret "klasik" ($-\theta$) ya da "r" ($+\theta$).
#' @export
kok_denetimi <- function(ar = NULL, ma = NULL, isaret = c("klasik", "r")) {
  isaret <- match.arg(isaret)
  kok <- function(katsayi) if (is.null(katsayi) || !length(katsayi) || all(katsayi == 0)) complex(0) else polyroot(c(1, katsayi))
  ar_kok <- kok(if (is.null(ar)) NULL else -ar)
  ma_kok <- kok(ma_r(ma, isaret))
  durag <- if (length(ar_kok)) all(Mod(ar_kok) > 1 + 1e-10) else TRUE
  ters <- if (length(ma_kok)) all(Mod(ma_kok) > 1 + 1e-10) else TRUE
  bicim <- function(k) paste(vapply(k, function(z) if (abs(Im(z)) < 1e-10) sayi(Re(z), 4) else sprintf("%s %s %si", sayi(Re(z), 4), if (Im(z) < 0) "-" else "+", sayi(abs(Im(z)), 4)), character(1)), collapse = ", ")
  parcalar <- character(0)
  if (length(ar_kok)) parcalar <- c(parcalar, sprintf("AR kökleri %s (mutlak değerleri %s): %s", bicim(ar_kok), paste(sayi(Mod(ar_kok), 4), collapse = ", "),
                                                        if (durag) "hepsi birim çemberin dışında, süreç durağan" else "en az biri birim çemberin içinde ya da üstünde, süreç durağan değil"))
  if (length(ma_kok)) parcalar <- c(parcalar, sprintf("MA kökleri %s (mutlak değerleri %s): %s", bicim(ma_kok), paste(sayi(Mod(ma_kok), 4), collapse = ", "),
                                                        if (ters) "hepsi birim çemberin dışında, süreç tersinir" else "süreç tersinir değil"))
  if (!length(parcalar)) parcalar <- "AR ve MA kısmı yok: akgürültü, durağan ve tersinir."
  birim <- length(ar_kok) && any(abs(Mod(ar_kok) - 1) < 1e-8)
  # Sınırdaki kök: koşul sağlanıyor ama kestirimde ya da öngörüde sorun çıkarır (aşırı fark, sabit mevsim).
  sinir <- function(k) length(k) && any(Mod(k) > 1 + 1e-10 & Mod(k) < 1.01)
  if (sinir(ar_kok)) parcalar <- c(parcalar, "AR kökü birim çembere çok yakın (|kök| < 1.01): birim kökten ayırt edilemeyebilir, fark almayı düşünün")
  if (sinir(ma_kok)) parcalar <- c(parcalar, "MA kökü birim çembere çok yakın (|kök| < 1.01): seri fazla farklanmış ya da mevsimsellik deterministik olabilir")
  if (birim) parcalar <- c(parcalar, "Birim kök var: birinci fark alınarak durağanlaştırılır.")
  else if (!durag) parcalar <- c(parcalar, "Kök birim çemberin içinde: patlayan süreç; fark almak bunu durağanlaştırmaz.")
  sonuc("Karakteristik denklem kökleri", deger = c(duragan = durag, tersinir = ters), istatistik_adi = "koşullar",
        yorum = paste0(paste(sub("[.]$", "", parcalar), collapse = ". "), "."),
        varsayimlar = list(varsayim("Durağanlık (AR)", durag, if (length(ar_kok)) sprintf("en küçük |kök| = %s", sayi(min(Mod(ar_kok)), 4)) else "AR kısmı yok.", "Fark alın (birim kök) ya da modeli yeniden belirleyin."),
                           varsayim("Tersinirlik (MA)", ters, if (length(ma_kok)) sprintf("en küçük |kök| = %s", sayi(min(Mod(ma_kok)), 4)) else "MA kısmı yok.", "Kökleri tersine çevirip eşdeğer tersinir MA'yı kullanın.")),
        ek = list(ar_kokleri = ar_kok, ma_kokleri = ma_kok, ar_mutlak = Mod(ar_kok), ma_mutlak = Mod(ma_kok), birim_kok = birim))
}

#' Teorik ACF, PACF ve otokovaryanslar
#'
#' Durağan ARMA(p, q) sürecinin kitle otokorelasyonları. Kapalı biçimler:
#' AR(1) $\gamma_0 = \sigma^2/(1 - \phi^2)$, $\rho_k = \phi^k$, $\rho_{kk} = \phi$ ($k = 1$), 0 ($k \ge 2$);
#' MA(1) (klasik işareti) $\gamma_0 = (1 + \theta^2)\sigma^2$, $\gamma_1 = -\theta\sigma^2$, $\rho_1 = -\theta/(1 + \theta^2)$,
#' $\rho_{kk} = -\theta^k(1 - \theta^2)/(1 - \theta^{2(k+1)})$. Genel durumda $\psi$ ağırlıklarından.
#' @param sigma2 Hata varyansı (otokovaryans için).
#' @export
teorik_acf <- function(ar = NULL, ma = NULL, gecikme = 10, sigma2 = 1, isaret = c("klasik", "r")) {
  isaret <- match.arg(isaret)
  kd <- kok_denetimi(ar, ma, isaret)
  if (!kd$deger[["duragan"]]) stop("Süreç durağan değil; teorik ACF tanımsız (kök_denetimi).", call. = FALSE)
  ar <- if (is.null(ar)) numeric(0) else ar
  mr <- ma_r(ma, isaret)
  rho <- unname(stats::ARMAacf(ar = ar, ma = mr, lag.max = gecikme)[-1])
  pk <- unname(stats::ARMAacf(ar = ar, ma = mr, lag.max = gecikme, pacf = TRUE))
  psi <- c(1, stats::ARMAtoMA(ar = ar, ma = mr, lag.max = 2000))
  gamma0 <- sigma2 * sum(psi^2)
  tablo <- data.frame(gecikme = seq_len(gecikme), rho = rho, rho_kk = pk, gamma = gamma0 * rho)
  p <- length(ar); q <- length(mr)
  imza <- if (p > 0 && q == 0) sprintf("ACF üstel / sinüs biçiminde söner, PACF %d. gecikmeden sonra sıfır: AR(%d) imzası.", p, p)
          else if (p == 0 && q > 0) sprintf("ACF %d. gecikmeden sonra sıfır, PACF söner: MA(%d) imzası.", q, q)
          else if (p > 0 && q > 0) "ACF ve PACF ikisi de söner: karma ARMA imzası."
          else "Tüm otokorelasyonlar sıfır: akgürültü."
  sonuc(sprintf("Teorik ACF / PACF, ARMA(%d, %d)", p, q), deger = rho, istatistik_adi = "rho_k",
        yorum = sprintf("gamma_0 = %s, rho_1 = %s. %s", sayi(gamma0, 5), sayi(rho[1], 5), imza),
        ek = list(tablo = tablo, gamma0 = gamma0, psi = psi[1:min(length(psi), gecikme + 1)]))
}

#' ARIMA model denklemi
#'
#' ARIMA(p, d, q)(P, D, Q)_s modelini kaynağın yazımıyla açık denklem olarak verir:
#' fark alınmış seri $z_t = \Delta^d y_t$ (ikinci farkta $w_t$), MA terimleri eksi işaretli.
#' @export
arima_denklemi <- function(p, d = 0, q = 0, P = 0, D = 0, Q = 0, s = 1) {
  for (a in c("p", "d", "q", "P", "D", "Q")) tam_sayi_denetle(get(a), a)
  degisken <- if (d == 0 && D == 0) "y" else if (d + D == 1) "z" else "w"
  tanim <- if (degisken == "y") "" else {
    op <- paste0(if (d == 1) "Δ" else if (d > 1) paste0("Δ^", d) else "",
                 if (D == 1) paste0("Δ_", s) else if (D > 1) paste0("Δ_", s, "^", D) else "")
    sprintf("%s_t = %sy_t, ", degisken, op)
  }
  ar <- if (p > 0) paste0(" + ", paste(sprintf("φ%d %s_{t-%d}", seq_len(p), degisken, seq_len(p)), collapse = " + ")) else ""
  sar <- if (P > 0) paste0(" + ", paste(sprintf("Φ%d %s_{t-%d}", seq_len(P), degisken, s * seq_len(P)), collapse = " + ")) else ""
  ma <- if (q > 0) paste0(" - ", paste(sprintf("θ%d ε_{t-%d}", seq_len(q), seq_len(q)), collapse = " - ")) else ""
  sma <- if (Q > 0) paste0(" - ", paste(sprintf("Θ%d ε_{t-%d}", seq_len(Q), s * seq_len(Q)), collapse = " - ")) else ""
  sag <- sub("^ \\+ ", "", paste0(ar, sar, " + ε_t", ma, sma))
  denklem <- sprintf("%s%s_t = %s", tanim, degisken, sag)
  ad <- if (P + D + Q > 0) sprintf("ARIMA(%d,%d,%d)(%d,%d,%d)_%d", p, d, q, P, D, Q, s) else sprintf("ARIMA(%d,%d,%d)", p, d, q)
  sonuc(ad, deger = denklem, istatistik_adi = "denklem",
        yorum = sprintf("%s: %s (çarpımsal mevsimsel modelde çapraz terimler, ör. φΦ, bu açık yazımda gösterilmez).", ad, denklem))
}

#' ARIMA modeli kurma, tanısal kontrol ve öngörü
#'
#' `stats::arima` (koşullu kareler + en çok olabilirlik) ile kestirir; katsayıları hem R hem klasik işaretiyle
#' verir, durağanlık / tersinirlik köklerini, artıkların akgürültü (Ljung-Box, sd = toplam ARMA parametresi)
#' ve normallik (JB) denetimini, AIC / BIC'yi ve öngörü aralıklarını döndürür.
#' @param sabit Ortalama / sürüklenme terimi; varsayılan d + D = 0 ise TRUE.
#' @param h Öngörü ufku.
#' @export
arima_kur <- function(y, p = 0, d = 0, q = 0, P = 0, D = 0, Q = 0, s = NULL, sabit = NULL, h = 0, guven = 0.95,
                      isaret = c("klasik", "r"), alfa = 0.05, eksik = "hata") {
  isaret <- match.arg(isaret); guven_denetle(guven)
  y <- seri_al(y, eksik, en_az = 8)
  if (is.null(s)) s <- attr(y, "frekans")
  x <- stats::ts(as.numeric(y), frequency = max(1, s))
  if (is.null(sabit)) sabit <- d + D == 0
  mevsimsel <- P + D + Q > 0
  if (mevsimsel && s < 2) stop("Mevsimsel terim için s >= 2 verin.", call. = FALSE)
  fit <- tryCatch(stats::arima(x, order = c(p, d, q), seasonal = if (mevsimsel) list(order = c(P, D, Q), period = s) else c(0, 0, 0),
                               include.mean = sabit && d + D == 0, method = "CSS-ML"),
                  error = function(e) stop(sprintf("ARIMA kestirilemedi: %s", conditionMessage(e)), call. = FALSE))
  b <- fit$coef
  V <- fit$var.coef
  se <- if (length(b)) sqrt(pmax(diag(V), 0)) else numeric(0)
  z <- b / se
  kats <- data.frame(terim = names(b), tahmin = b, se = se, z = z, p = 2 * stats::pnorm(-abs(z)), row.names = NULL)
  ma_mask <- grepl("^s?ma", kats$terim)
  kats$tahmin_ders <- ifelse(ma_mask, -kats$tahmin, kats$tahmin)
  ar <- b[grepl("^ar", names(b))]; ma <- b[grepl("^ma", names(b))]
  sar <- b[grepl("^sar", names(b))]; sma <- b[grepl("^sma", names(b))]
  kd <- kok_denetimi(ar = ar, ma = ma, isaret = "r")
  kd_s <- if (mevsimsel) kok_denetimi(ar = sar, ma = sma, isaret = "r") else NULL
  e <- as.numeric(stats::residuals(fit))
  e <- e[(d + D * s + 1):length(e)]
  m <- p + q + P + Q
  K <- max(m + 1, min(if (mevsimsel) 2 * s else 10, length(e) %/% 4))
  lb <- portmanteau(e, gecikme = K, serbestlik_dusumu = m, amac = "artik")
  jb <- if (length(e) >= 8) jarque_bera(e) else NULL
  n_kul <- length(e)
  bic <- -2 * fit$loglik + log(n_kul) * (length(b) + 1)
  ongoru <- NULL
  if (h > 0) {
    pr <- stats::predict(fit, n.ahead = h)
    zq <- stats::qnorm(1 - (1 - guven) / 2)
    ongoru <- data.frame(adim = seq_len(h), ongoru = as.numeric(pr$pred), se = as.numeric(pr$se),
                         alt = as.numeric(pr$pred - zq * pr$se), ust = as.numeric(pr$pred + zq * pr$se))
  }
  ad <- arima_denklemi(p, d, q, P, D, Q, max(1, s))
  anlamsiz <- kats$terim[kats$p >= alfa]
  yorum <- sprintf("%s: AIC = %s, BIC = %s, sigma^2 = %s. %s %s%s",
                   ad$yontem, sayi(fit$aic, 6), sayi(bic, 6), sayi(fit$sigma2, 4),
                   if (length(anlamsiz)) sprintf("Anlamsız katsayılar: %s (daha küçük model deneyin).", paste(anlamsiz, collapse = ", ")) else "Tüm katsayılar anlamlı.",
                   if (lb$p >= alfa) sprintf("Artıklar akgürültü ile uyumlu (Ljung-Box p = %s): model öngörü için kullanılabilir.", sayi(lb$p, 3))
                   else sprintf("Artıklarda otokorelasyon kalmış (Ljung-Box p = %s): model yeniden belirlenmeli.", sayi(lb$p, 3)),
                   if (!is.null(jb) && jb$p < alfa) " Artıklar normal değil: öngörü aralıkları yaklaşıktır." else "")
  sonuc(ad$yontem, deger = if (isaret == "klasik") stats::setNames(kats$tahmin_ders, kats$terim) else b, se = se,
        istatistik_adi = sprintf("katsayılar (%s işareti)", isaret), yorum = paste0(yorum, eksik_notu(y)),
        varsayimlar = c(list(
          varsayim("Durağanlık", kd$deger[["duragan"]] && (is.null(kd_s) || kd_s$deger[["duragan"]]), kd$yorum, "Fark sayısını artırın."),
          varsayim("Tersinirlik", kd$deger[["tersinir"]] && (is.null(kd_s) || kd_s$deger[["tersinir"]]), "MA kökleri birim çemberin dışında olmalı.", "MA derecesini düşürün; fazla fark alınmış olabilir."),
          varsayim("Artıklar akgürültü", lb$p >= alfa, sprintf("Ljung-Box Q(%d) = %s, sd = %d, p = %s.", K, sayi(lb$deger), lb$ek$sd, sayi(lb$p, 3)), "Belirleme adımına dönün (ACF / PACF artıklarda).")),
          if (!is.null(jb)) list(varsayim("Artıklar normal", jb$p >= alfa, sprintf("JB = %s, p = %s.", sayi(jb$deger), sayi(jb$p, 3)), "Aralıkları bootstrap ile kurun ya da dönüşüm deneyin."))),
        ek = list(katsayilar = kats, sigma2 = fit$sigma2, aic = fit$aic, bic = bic, loglik = fit$loglik,
                  artik = e, ongoru = ongoru, denklem = ad$deger, ek_yontem = c("kestirim", "öngörü aralığı", "AIC/BIC"),
                  model = fit))
}

#' Box-Jenkins otomatik akışı
#'
#' Tanımlama (ADF + KPSS ile d), belirleme (p, q <= üst sınır arasında AIC ya da BIC), kestirim, tanısal
#' kontrol ve öngörü. Mevsimsel seri için `D` ve `s` elle verilir.
#' @export
box_jenkins <- function(y, en_cok_p = 3, en_cok_q = 3, d = NULL, D = 0, s = NULL, olcut = c("bic", "aic"), h = 0, alfa = 0.05, eksik = "hata") {
  olcut <- match.arg(olcut)
  y <- seri_al(y, eksik, en_az = 15)
  if (is.null(s)) s <- attr(y, "frekans")
  x <- as.numeric(y)
  tanim <- NULL
  if (is.null(d)) {
    xx <- if (D > 0) fark(x, 0, D, s)[-(1:(D * s))] else x
    tanim <- duraganlik_karari(xx, alfa = alfa)
    d <- as.integer(tanim$deger)
  }
  aday <- expand.grid(p = 0:en_cok_p, q = 0:en_cok_q)
  aday$aic <- aday$bic <- NA_real_
  for (i in seq_len(nrow(aday))) {
    m <- tryCatch(suppressWarnings(arima_kur(x, aday$p[i], d, aday$q[i], 0, D, 0, s = s, isaret = "r")), error = function(e) NULL)
    if (!is.null(m)) { aday$aic[i] <- m$ek$aic; aday$bic[i] <- m$ek$bic }
  }
  sira <- order(aday[[olcut]])
  en_iyi <- aday[sira[1], ]
  model <- arima_kur(x, en_iyi$p, d, en_iyi$q, 0, D, 0, s = s, h = h, alfa = alfa)
  model$yontem <- paste("Box-Jenkins:", model$yontem)
  model$yorum <- sprintf("Tanımlama: d = %d%s. Belirleme: %d aday içinde en küçük %s ARIMA(%d,%d,%d). %s",
                         d, if (!is.null(tanim)) sprintf(" (%s)", tanim$yorum) else " (verildi)", sum(!is.na(aday[[olcut]])), toupper(olcut),
                         en_iyi$p, d, en_iyi$q, model$yorum)
  model$ek$adaylar <- aday[sira, ]
  model$ek$tanimlama <- if (!is.null(tanim)) tanim$ek$tablo else NULL
  model
}
