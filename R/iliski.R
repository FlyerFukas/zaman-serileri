# Otokorelasyon, kısmi otokorelasyon ve portmanteau testleri.

acf_degerleri <- function(y, K) {
  m <- y - mean(y)
  payda <- sum(m^2)
  vapply(seq_len(K), function(k) sum(m[1:(length(y) - k)] * m[(1 + k):length(y)]) / payda, numeric(1))
}

# Durbin-Levinson: r_kk = (r_k - sum r_{k-1,j} r_{k-j}) / (1 - sum r_{k-1,j} r_j).
pacf_degerleri <- function(r) {
  K <- length(r)
  pk <- numeric(K)
  onceki <- numeric(0)
  for (k in seq_len(K)) {
    if (k == 1) { rkk <- r[1]; yeni <- rkk }
    else {
      j <- seq_len(k - 1)
      rkk <- (r[k] - sum(onceki * r[k - j])) / (1 - sum(onceki * r[j]))
      yeni <- c(onceki - rkk * rev(onceki), rkk)
    }
    pk[k] <- rkk
    onceki <- yeni
  }
  pk
}

varsayilan_gecikme <- function(n) max(1L, min(as.integer(floor(10 * log10(n))), n - 2L))

kritik_deger <- function(alfa, T, kural) {
  if (kural == "klasik") stats::qt(1 - alfa / 2, T - 1) else stats::qnorm(1 - alfa / 2)
}

#' Otokorelasyon fonksiyonu ve Bartlett testi
#'
#' $r_k = \sum_{t=1}^{T-k}(y_t - \bar y)(y_{t+k} - \bar y) / \sum (y_t - \bar y)^2$ ve her gecikme için
#' $H_0: \rho_k = 0$; Bartlett standart hatası $\sqrt{(1 + 2\sum_{i<k} r_i^2)/T}$.
#' Karar iki yönlüdür ($|t|$); not tek yönlü yazmış.
#' @param gecikme En büyük gecikme $K$ (varsayılan $10\log_{10}T$, R `acf` ile aynı).
#' @param kural "normal" (asimptotik, varsayılan) ya da "klasik" ($t_{\alpha/2, T-1}$).
#' @return sonuc; `deger` = $r_1..r_K$, `ek$tablo` gecikme başına r, se, t, p, anlamlı.
#' @export
otokorelasyon <- function(y, gecikme = NULL, alfa = 0.05, kural = c("normal", "klasik"), eksik = "hata") {
  kural <- match.arg(kural); alfa_denetle(alfa)
  y <- seri_al(y, eksik)
  T <- length(y)
  K <- if (is.null(gecikme)) varsayilan_gecikme(T) else tam_sayi_denetle(gecikme, "gecikme", 1)
  if (K > T - 2) stop(sprintf("gecikme en çok T - 2 = %d olabilir.", T - 2), call. = FALSE)
  r <- acf_degerleri(as.numeric(y), K)
  se <- sqrt((1 + 2 * c(0, cumsum(r^2))[seq_len(K)]) / T)
  t <- r / se
  p <- if (kural == "klasik") 2 * stats::pt(-abs(t), T - 1) else 2 * stats::pnorm(-abs(t))
  kd <- kritik_deger(alfa, T, kural)
  tablo <- data.frame(gecikme = seq_len(K), r = r, se = se, t = t, p = p, anlamli = abs(t) > kd)
  anl <- which(tablo$anlamli)
  yorum <- if (length(anl) == 0)
    sprintf("%d gecikmenin hiçbirinde otokorelasyon %%%s düzeyinde anlamlı değil; seri akgürültüden ayırt edilemiyor (ya da modellenecek bağımlılık yok).", K, 100 * alfa)
  else sprintf("Anlamlı otokorelasyon görülen gecikmeler: %s (en büyük |r| = %s, gecikme %d). Yavaş sönen ACF durağan olmama ya da AR yapısı, birkaç gecikmede kesilen ACF MA yapısı işaretidir.",
               paste(anl, collapse = ", "), sayi(max(abs(r)), 3), which.max(abs(r)))
  sonuc("Otokorelasyon fonksiyonu (ACF), Bartlett testi", deger = r, se = se, istatistik_adi = "r_k",
        yorum = paste0(yorum, eksik_notu(y)),
        etki = list(ad = "r_1", deger = r[1], yorum = "birinci gecikme otokorelasyonu"),
        varsayimlar = list(duraganlik_notu()),
        ek = list(tablo = tablo, kritik = kd, kural = kural, T = T))
}

duraganlik_notu <- function() varsayim("Durağanlık", NA,
  "ACF ve testlerinin dağılımı durağan seri varsayar; veriyle burada sınanmadı.",
  "Önce birim_kok_testi() ya da kpss_testi() ile sınayın; durağan değilse fark alın.")

#' Kısmi otokorelasyon fonksiyonu ve Quenouille testi
#'
#' Durbin-Levinson özyinelemesi, $t = r_{kk}\sqrt T$; $r_{11} = r_1$.
#' @inheritParams otokorelasyon
#' @export
kismi_otokorelasyon <- function(y, gecikme = NULL, alfa = 0.05, kural = c("normal", "klasik"), eksik = "hata") {
  kural <- match.arg(kural); alfa_denetle(alfa)
  y <- seri_al(y, eksik)
  T <- length(y)
  K <- if (is.null(gecikme)) varsayilan_gecikme(T) else tam_sayi_denetle(gecikme, "gecikme", 1)
  if (K > T - 2) stop(sprintf("gecikme en çok T - 2 = %d olabilir.", T - 2), call. = FALSE)
  rkk <- pacf_degerleri(acf_degerleri(as.numeric(y), K))
  se <- rep(1 / sqrt(T), K)
  t <- rkk / se
  p <- if (kural == "klasik") 2 * stats::pt(-abs(t), T - 1) else 2 * stats::pnorm(-abs(t))
  kd <- kritik_deger(alfa, T, kural)
  tablo <- data.frame(gecikme = seq_len(K), r_kk = rkk, se = se, t = t, p = p, anlamli = abs(t) > kd)
  anl <- which(tablo$anlamli)
  yorum <- if (length(anl) == 0) sprintf("Hiçbir gecikmede kısmi otokorelasyon anlamlı değil (%d gecikme).", K)
  else sprintf("Anlamlı kısmi otokorelasyon görülen gecikmeler: %s. PACF %d. gecikmeden sonra kesiliyor ve ACF yavaş sönüyorsa AR(%d) uygun adaydır.",
               paste(anl, collapse = ", "), max(anl), max(anl))
  sonuc("Kısmi otokorelasyon fonksiyonu (PACF), Quenouille testi", deger = rkk, se = se, istatistik_adi = "r_kk",
        yorum = paste0(yorum, eksik_notu(y)), varsayimlar = list(duraganlik_notu()),
        ek = list(tablo = tablo, kritik = kd, kural = kural, T = T))
}

#' Portmanteau testleri: Ljung-Box ve Box-Pierce
#'
#' $H_0: \rho_1 = \dots = \rho_K = 0$. Ljung-Box $Q = T(T+2)\sum_{i=1}^K r_i^2/(T-i)$, Box-Pierce $Q = T\sum r_i^2$,
#' $\chi^2_{K - m}$. Model artıklarına uygulanırken `serbestlik_dusumu` = kestirilen ARMA parametre
#' sayısı ($m = p + q$) verilir.
#' @param amac "ham" (ham seride bağımlılık aranır; red istenir) ya da "artik" (model artığı; red istenmez).
#' @export
portmanteau <- function(y, gecikme = NULL, yontem = c("ljung_box", "box_pierce"), serbestlik_dusumu = 0,
                        alfa = 0.05, amac = c("ham", "artik"), eksik = "hata") {
  yontem <- match.arg(yontem); amac <- match.arg(amac); alfa_denetle(alfa)
  y <- seri_al(y, eksik)
  T <- length(y)
  K <- if (is.null(gecikme)) min(10L, T - 2L) else tam_sayi_denetle(gecikme, "gecikme", 1)
  df <- K - serbestlik_dusumu
  if (df < 1) stop("gecikme, serbestlik_dusumu'ndan büyük olmalı.", call. = FALSE)
  r <- acf_degerleri(as.numeric(y), K)
  Q <- if (yontem == "ljung_box") T * (T + 2) * sum(r^2 / (T - seq_len(K))) else T * sum(r^2)
  p <- stats::pchisq(Q, df, lower.tail = FALSE)
  ad <- if (yontem == "ljung_box") "Ljung-Box" else "Box-Pierce"
  red <- p < alfa
  yorum <- if (amac == "ham") {
    if (red) sprintf("%s Q = %s, sd = %d, %s: ilk %d gecikmenin en az birinde otokorelasyon var; seri geçmişinden öngörülebilir, zaman serisi modeli kurulabilir.", ad, sayi(Q), df, karar_metni(p, alfa), K)
    else sprintf("%s Q = %s, sd = %d, %s: ilk %d gecikmede otokorelasyon gösterilemedi; seri akgürültüden ayırt edilemiyor, geçmiş değerlerden öngörü kazancı beklenmez.", ad, sayi(Q), df, karar_metni(p, alfa), K)
  } else {
    if (red) sprintf("%s Q = %s, sd = %d, %s: artıklarda otokorelasyon kalmış; model seriyi tam açıklamıyor, belirleme adımına dönün.", ad, sayi(Q), df, karar_metni(p, alfa))
    else sprintf("%s Q = %s, sd = %d, %s: artıklar akgürültü ile uyumlu; tanısal kontrolün bu adımı geçildi (uyum ayrıca kanıtlanmış olmaz).", ad, sayi(Q), df, karar_metni(p, alfa))
  }
  sonuc(sprintf("%s portmanteau testi", ad), deger = Q, p = p, istatistik_adi = "Q",
        yorum = paste0(yorum, eksik_notu(y)),
        varsayimlar = list(varsayim("Gecikme sayısı yeterli", K <= T / 4,
                                    sprintf("K = %d, T = %d (K <= T/4 önerilir).", K, T),
                                    "Gecikme sayısını T/4'ün altına indirin; çok büyük K testin gücünü düşürür.")),
        ek = list(sd = df, gecikme = K, r = r, amac = amac))
}

#' Akgürültü denetimi
#'
#' Ljung-Box ile ACF'yi birlikte okur: seri $E = \mu$, sabit varyans ve sıfır otokovaryans koşullarına
#' uyuyor mu? Ortalama ve varyans sabitliği yarıların karşılaştırmasıyla kabaca bakılır.
#' @export
akgurultu_testi <- function(y, gecikme = NULL, alfa = 0.05, serbestlik_dusumu = 0, eksik = "hata") {
  y <- seri_al(y, eksik, en_az = 6)
  lb <- portmanteau(y, gecikme, serbestlik_dusumu = serbestlik_dusumu, alfa = alfa, amac = "artik")
  n <- length(y); h <- n %/% 2
  a <- as.numeric(y[1:h]); b <- as.numeric(y[(h + 1):n])
  pv <- stats::var.test(a, b)$p.value
  pm <- stats::t.test(a, b)$p.value
  sonuc("Akgürültü denetimi", deger = lb$deger, p = lb$p, istatistik_adi = "Ljung-Box Q",
        yorum = if (lb$p >= alfa && pv >= alfa && pm >= alfa)
          "Seri akgürültü koşullarıyla çelişmiyor: otokorelasyon, ortalama kayması ve varyans değişimi görülmedi."
        else "Seri akgürültü değil: aşağıdaki bozulan koşullara bakın.",
        varsayimlar = list(
          varsayim("Otokorelasyon yok", lb$p >= alfa, sprintf("Ljung-Box Q = %s, p = %s.", sayi(lb$deger), sayi(lb$p, 3)), "ARMA bileşeni ekleyin."),
          varsayim("Sabit ortalama", pm >= alfa, sprintf("iki yarının ortalama farkı Welch p = %s.", sayi(pm, 3)), "Trent ya da seviye kayması var; fark alın ya da trent modelleyin."),
          varsayim("Sabit varyans", pv >= alfa, sprintf("iki yarının varyans oranı F p = %s.", sayi(pv, 3)), "Logaritma dönüşümü deneyin (çarpımsal yapı).")),
        ek = list(ljung_box = sozluk(lb)))
}
