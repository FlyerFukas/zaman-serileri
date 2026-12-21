# JSON köprüsü: Python ya da başka bir dilden zamanserileri işlevlerini çağırır.
#
#   Rscript cli.R girdi.json        (ya da "-" ile standart girişten)
#
# Girdi: {"islem": "<işlev adı>", "argumanlar": {...}}
# Seri "y": [..] sayı dizisi; isteğe bağlı "frekans" ve "baslangic" ([yıl, dönem]) verilirse ts yapılır.
# Çıktı: sonuc nesnesinin JSON'u (ek içindeki tablolar satır satır). Hata: {"hata": "<mesaj>"}, çıkış kodu 1.
# ar1_ongoru iki adımlıdır: {"islem": "ar1_ongoru", "argumanlar": {"y": .., "x": .., "x_gelecek": [..], "yontem": "ml" | "co"}}.

IZINLI <- c("otokorelasyon", "kismi_otokorelasyon", "portmanteau", "akgurultu_testi", "jarque_bera", "normallik_testleri",
            "birim_kok_testi", "kpss_testi", "duraganlik_karari", "deterministik_trent", "mevsim_kuklasi", "uyum_olcutleri",
            "ayristir", "ayristirma_ongoru", "ussel_duzlestirme", "arima_kur", "box_jenkins", "kok_denetimi", "teorik_acf",
            "arima_denklemi", "durbin_watson", "cochrane_orcutt", "ar1_hatali_regresyon", "ar1_ongoru", "gecikmeli_regresyon",
            "gecikme_tablosu", "fark_tablosu", "hareketli_ortalama_tablosu")

paketi_yukle <- function() {
  if (suppressWarnings(requireNamespace("zamanserileri", quietly = TRUE))) return(asNamespace("zamanserileri"))
  betik <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  kok <- normalizePath(file.path(dirname(betik), ".."), mustWork = FALSE)
  ortam <- new.env()
  for (f in list.files(file.path(kok, "R"), "[.]R$", full.names = TRUE)) sys.source(f, ortam, keep.source = FALSE)
  ortam
}

yaz <- function(metin) writeLines(enc2utf8(as.character(metin)), stdout(), useBytes = TRUE)

calistir <- function() {
  arg <- commandArgs(TRUE)
  metin <- if (length(arg) && arg[1] != "-") readLines(arg[1], encoding = "UTF-8", warn = FALSE)
           else readLines(file("stdin"), encoding = "UTF-8", warn = FALSE)
  girdi <- jsonlite::fromJSON(paste(metin, collapse = "\n"), simplifyVector = TRUE)
  if (is.null(girdi$islem) || !(girdi$islem %in% IZINLI))
    stop(sprintf("islem şunlardan biri olmalı: %s.", paste(IZINLI, collapse = ", ")), call. = FALSE)
  ns <- paketi_yukle()
  a <- as.list(girdi$argumanlar)
  if (!is.null(a$y) && !is.null(a$frekans)) {
    a$y <- stats::ts(as.numeric(a$y), frequency = a$frekans, start = if (is.null(a$baslangic)) c(1, 1) else a$baslangic)
  }
  a$frekans <- NULL; a$baslangic <- NULL
  if (girdi$islem == "ar1_ongoru") {
    yontem <- if (is.null(a$yontem)) "ml" else a$yontem
    model <- if (yontem == "co") get("cochrane_orcutt", envir = ns)(a$y, a$x) else get("ar1_hatali_regresyon", envir = ns)(a$y, a$x)
    sonuc <- get("ar1_ongoru", envir = ns)(model, x_gelecek = a$x_gelecek, sigma_x = a$sigma_x)
  } else {
    sonuc <- do.call(get(girdi$islem, envir = ns), a)
  }
  if (!is.null(sonuc$ek$model)) sonuc$ek$model <- NULL
  yaz(get("sonuc_json", envir = ns)(sonuc))
}

tryCatch(calistir(), error = function(e) {
  yaz(jsonlite::toJSON(list(hata = conditionMessage(e)), auto_unbox = TRUE))
  quit(status = 1)
})
