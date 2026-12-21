# Birim kök (DF, ADF) ve KPSS durağanlık testleri.

# MacKinnon (2010) yanıt yüzeyi, tek seri (N = 1): c(T) = b_inf + b1/T + b2/T^2 + b3/T^3.
MACKINNON <- list(
  yok    = rbind(`0.01` = c(-2.56574, -2.2358, -3.627, 0),       `0.05` = c(-1.94100, -0.2686, -3.365, 31.223),
                 `0.10` = c(-1.61682, 0.2656, -2.714, 25.364)),
  sabit  = rbind(`0.01` = c(-3.43035, -6.5393, -16.786, -79.433), `0.05` = c(-2.86154, -2.8903, -4.234, -40.040),
                 `0.10` = c(-2.56677, -1.5384, -2.809, 0)),
  trent  = rbind(`0.01` = c(-3.95877, -9.0531, -28.428, -134.155), `0.05` = c(-3.41049, -4.3904, -9.036, -45.374),
                 `0.10` = c(-3.12705, -2.5856, -3.925, -22.380)))

#' MacKinnon kritik değerleri
#'
#' DF / ADF $\tau$ istatistiği için %1, %5, %10 kritik değerleri (MacKinnon 2010, tablo 2, N = 1).
#' @param T Regresyonda kullanılan gözlem sayısı.
#' @param model "yok" (sabitsiz), "sabit" (sürüklenme), "trent" (sürüklenme + trent).
#' @export
mackinnon_kritik <- function(T, model = c("sabit", "yok", "trent")) {
  model <- match.arg(model)
  b <- MACKINNON[[model]]
  stats::setNames(as.numeric(b %*% c(1, 1 / T, 1 / T^2, 1 / T^3)), rownames(b))
}

# ADF regresyon tasarımı: Δy_t = [α0] + [β t] + γ y_{t-1} + Σ_{i=1}^{p} δ_i Δy_{t-i} + ε_t.
adf_tasarim <- function(y, p, model) {
  n <- length(y)
  dy <- diff(y)
  satir <- (p + 1):(n - 1)                 # dy indisleri
  X <- cbind(y_gecikme = y[satir])
  if (model != "yok") X <- cbind(sabit = 1, X)
  if (model == "trent") X <- cbind(X, trent = satir + 1)
  for (i in seq_len(p)) {
    X <- cbind(X, dy[satir - i])
    colnames(X)[ncol(X)] <- paste0("dy_", i)
  }
  list(z = dy[satir], X = X)
}

adf_t <- function(y, p, model) {
  d <- adf_tasarim(y, p, model)
  f <- stats::lm.fit(d$X, d$z)
  sig2 <- sum(f$residuals^2) / (length(d$z) - ncol(d$X))
  XtXi <- chol2inv(qr.R(f$qr))[order(f$qr$pivot), order(f$qr$pivot), drop = FALSE]
  j <- which(colnames(d$X) == "y_gecikme")
  list(gamma = unname(f$coefficients[j]), se = sqrt(sig2 * XtXi[j, j]), T = length(d$z), fit = f, X = d$X, z = d$z, sig2 = sig2)
}

#' Dickey-Fuller ve Genişletilmiş Dickey-Fuller birim kök testi
#'
#' $\Delta y_t = [\alpha_0] + [\beta t] + \gamma y_{t-1} + \sum_{i=1}^{p}\delta_i\Delta y_{t-i} + \varepsilon_t$,
#' $H_0: \gamma = 0$ (birim kök, durağan değil, stokastik trent var), $H_1: \gamma < 0$.
#' Üç model kaynağın üç denklemidir: "yok" saf rastgele yürüyüş, "sabit" sürüklenmeli, "trent" sürüklenme +
#' deterministik trent. $p = 0$ DF, $p > 0$ ADF ($\delta_i$ kaynağın $\beta_i$'si).
#' @param gecikme ADF gecikme sayısı ya da "aic" / "bic" (en çok `gecikme_ust`, ortak örneklemde seçim).
#' @param p_tekrar p-değeri simülasyonunun tekrar sayısı (0: yalnız kritik değer).
#' @export
birim_kok_testi <- function(y, model = c("sabit", "yok", "trent"), gecikme = 0, gecikme_ust = NULL,
                            alfa = 0.05, p_tekrar = 2000, tohum = 1, eksik = "hata") {
  model <- match.arg(model)
  if (!alfa %in% c(0.01, 0.05, 0.10)) stop("alfa 0.01, 0.05 ya da 0.10 olmalı (MacKinnon tablosu).", call. = FALSE)
  y <- seri_al(y, eksik, en_az = 10)
  x <- as.numeric(y)
  n <- length(x)
  secim <- NULL
  if (is.character(gecikme)) {
    olcut <- match.arg(gecikme, c("aic", "bic"))
    ust <- if (is.null(gecikme_ust)) as.integer(floor(12 * (n / 100)^0.25)) else tam_sayi_denetle(gecikme_ust, "gecikme_ust")
    ust <- min(ust, n %/% 3)
    # Ortak örneklem: hepsi ust gecikmeyle aynı gözlemlerden kestirilir.
    bilgi <- vapply(0:ust, function(p) {
      d <- adf_tasarim(x, ust, model)
      X <- d$X[, seq_len(ncol(d$X) - (ust - p)), drop = FALSE]
      e <- stats::lm.fit(X, d$z)$residuals
      m <- length(d$z); k <- ncol(X)
      m * log(sum(e^2) / m) + (if (olcut == "aic") 2 else log(m)) * k
    }, numeric(1))
    gecikme <- which.min(bilgi) - 1L
    secim <- data.frame(gecikme = 0:ust, olcut = bilgi)
  } else gecikme <- tam_sayi_denetle(gecikme, "gecikme")
  a <- adf_t(x, gecikme, model)
  tau <- a$gamma / a$se
  kritik <- mackinnon_kritik(a$T, model)
  p <- NULL
  if (p_tekrar > 0) {
    sim <- tohumla(tohum, vapply(seq_len(p_tekrar), function(i) {
      rw <- cumsum(stats::rnorm(n))
      b <- adf_t(rw, gecikme, model)
      b$gamma / b$se
    }, numeric(1)))
    p <- (sum(sim <= tau) + 1) / (p_tekrar + 1)
  }
  red <- tau < kritik[sprintf("%.2f", alfa)]
  model_adi <- c(yok = "sabitsiz (saf rastgele yürüyüş)", sabit = "sabitli (sürüklenmeli yürüyüş)",
                 trent = "sabit + trentli (sürüklenme ve deterministik trent)")[[model]]
  yorum <- if (red)
    sprintf("%s modelde tau = %s < %%%s kritik değeri %s: birim kök reddedildi, seri durağan (stokastik trent yok). Fark almadan modellenebilir.",
            model_adi, sayi(tau), 100 * alfa, sayi(kritik[sprintf("%.2f", alfa)]))
  else sprintf("%s modelde tau = %s >= %%%s kritik değeri %s: birim kök reddedilemedi, seri durağan sayılmaz. Fark alıp testi farklı seriye tekrarlayın; bu sonuç birim kökü kanıtlamaz, DF testinin gücü küçük örneklemde düşüktür (KPSS ile birlikte okuyun).",
               model_adi, sayi(tau), 100 * alfa, sayi(kritik[sprintf("%.2f", alfa)]))
  if (!is.null(p)) yorum <- paste0(yorum, sprintf(" Simülasyon p ~ %s.", sayi(p, 3)))
  e <- a$fit$residuals
  lb <- if (length(e) > 12) portmanteau(e, gecikme = min(10, length(e) %/% 4), serbestlik_dusumu = 0, amac = "artik") else NULL
  varsayimlar <- list(varsayim("Regresyon hataları ilişkisiz", if (is.null(lb)) NA else lb$p >= 0.05,
                               if (is.null(lb)) "artık sayısı az, denetlenmedi." else sprintf("ADF regresyonu artıklarında Ljung-Box p = %s.", sayi(lb$p, 3)),
                               "Gecikme sayısını artırın (gecikme = \"aic\"); ilişkili hata DF'nin boyutunu bozar."))
  sonuc(if (gecikme == 0) "Dickey-Fuller birim kök testi" else sprintf("Genişletilmiş Dickey-Fuller testi (p = %d)", gecikme),
        deger = tau, p = p, istatistik_adi = "tau", yorum = paste0(yorum, eksik_notu(y)),
        etki = list(ad = "gamma", deger = a$gamma, yorum = "alfa_1 - 1; 0'a yakınsa yavaş geri dönüş"),
        varsayimlar = varsayimlar,
        ek = list(model = model, gecikme = gecikme, gamma = a$gamma, se_gamma = a$se, alfa1 = 1 + a$gamma,
                  kritik = kritik, T_kullanilan = a$T, katsayilar = stats::setNames(a$fit$coefficients, colnames(a$X)),
                  gecikme_secimi = secim, p_yontemi = if (is.null(p)) "yok" else sprintf("simülasyon (%d tekrar, tohum %d)", p_tekrar, tohum)))
}

#' KPSS durağanlık testi (ek yöntem)
#'
#' $H_0$: seri (düzey ya da trent) durağandır; DF'nin tersi. $\eta = \sum S_t^2 / (T^2\hat\sigma^2_{uzun})$,
#' $S_t$ artıkların birikimli toplamı, uzun dönem varyansı Bartlett ağırlıklı (Newey-West), gecikme
#' $\lfloor 4(T/100)^{1/4}\rfloor$. p-değeri Kwiatkowski ve diğ. (1992) tablosundan doğrusal ara değer (tseries ile aynı).
#' @param tur "duzey" ya da "trent".
#' @export
kpss_testi <- function(y, tur = c("duzey", "trent"), gecikme = NULL, alfa = 0.05, eksik = "hata") {
  tur <- match.arg(tur); alfa_denetle(alfa)
  y <- seri_al(y, eksik, en_az = 10)
  x <- as.numeric(y); n <- length(x); t <- seq_len(n)
  e <- if (tur == "duzey") x - mean(x) else stats::residuals(stats::lm(x ~ t))
  l <- if (is.null(gecikme)) as.integer(trunc(4 * (n / 100)^0.25)) else tam_sayi_denetle(gecikme, "gecikme")
  s2 <- sum(e^2) / n
  for (s in seq_len(l)) s2 <- s2 + 2 * (1 - s / (l + 1)) * sum(e[(s + 1):n] * e[1:(n - s)]) / n
  eta <- sum(cumsum(e)^2) / (n^2 * s2)
  tablo <- if (tur == "duzey") c(0.347, 0.463, 0.574, 0.739) else c(0.119, 0.146, 0.176, 0.216)
  pler <- c(0.10, 0.05, 0.025, 0.01)
  p <- stats::approx(tablo, pler, eta, rule = 2)$y
  sinir <- if (eta < tablo[1]) " (tablo sınırının dışında, p en az 0.10)" else if (eta > tablo[4]) " (tablo sınırının dışında, p en çok 0.01)" else ""
  yorum <- if (p < alfa) sprintf("KPSS eta = %s, p ~ %s%s: %s durağanlık reddedildi; birim kök ya da yapısal kırılma olabilir, fark alın.",
                                 sayi(eta), sayi(p, 3), sinir, if (tur == "duzey") "düzey" else "trent")
           else sprintf("KPSS eta = %s, p ~ %s%s: %s durağanlık reddedilemedi. DF birim kökü reddetmiş ve KPSS durağanlığı reddetmiyorsa ikisi aynı sonuca, yani durağanlığa işaret eder.",
                        sayi(eta), sayi(p, 3), sinir, if (tur == "duzey") "düzey" else "trent")
  sonuc(sprintf("KPSS %s durağanlık testi (ek yöntem)", if (tur == "duzey") "düzey" else "trent"),
        deger = eta, p = p, istatistik_adi = "eta", yorum = paste0(yorum, eksik_notu(y)),
        ek = list(gecikme = l, kritik = stats::setNames(tablo, pler), uzun_donem_varyans = s2, ek_yontem = TRUE))
}

#' Durağanlık kararı: DF + KPSS birlikte
#'
#' İki testin dört olası sonucu: ikisi de durağan diyorsa durağan; ikisi de durağan değil diyorsa fark al;
#' çelişkide (ikisi de reddedemiyor) veri yetersiz, (ikisi de reddediyor) kırılma ya da kesirli bütünleşme olabilir.
#' Fark sayısı `en_cok_fark`'a kadar artırılarak önerilir.
#' @export
duraganlik_karari <- function(y, model = c("sabit", "trent"), alfa = 0.05, en_cok_fark = 2, eksik = "hata") {
  model <- match.arg(model)
  y <- seri_al(y, eksik, en_az = 12)
  x <- as.numeric(y)
  adimlar <- list()
  d <- 0L
  repeat {
    df <- birim_kok_testi(x, model = model, gecikme = "aic", alfa = alfa, p_tekrar = 0)
    kp <- kpss_testi(x, tur = if (model == "trent" && d == 0) "trent" else "duzey", alfa = alfa)
    df_dur <- df$deger < df$ek$kritik[sprintf("%.2f", alfa)]
    kp_dur <- kp$p >= alfa
    adimlar[[length(adimlar) + 1]] <- data.frame(fark = d, adf_tau = df$deger, adf_kritik = unname(df$ek$kritik[sprintf("%.2f", alfa)]),
                                                 adf_duragan = df_dur, kpss_eta = kp$deger, kpss_p = kp$p, kpss_duragan = kp_dur)
    if ((df_dur && kp_dur) || d >= en_cok_fark || length(x) < 14) break
    x <- diff(x); d <- d + 1L
  }
  tablo <- do.call(rbind, adimlar)
  son <- tablo[nrow(tablo), ]
  durum <- if (son$adf_duragan && son$kpss_duragan) "iki test de durağanlık diyor"
           else if (!son$adf_duragan && !son$kpss_duragan) "iki test de durağan değil diyor"
           else "testler çelişiyor"
  sonuc("Durağanlık kararı (ADF + KPSS)", deger = son$fark, istatistik_adi = "önerilen fark sayısı d",
        yorum = sprintf("%d fark sonrası %s. Önerilen d = %d (ARIMA(p, %d, q)).%s", son$fark, durum, son$fark, son$fark, eksik_notu(y)),
        ek = list(tablo = tablo))
}
