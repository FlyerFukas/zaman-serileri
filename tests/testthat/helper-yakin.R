# Kaynağın yuvarlamasına izin veren mutlak toleranslı karşılaştırma.
yakin <- function(gercek, beklenen, mutlak = 0.005) {
  g <- unname(unlist(gercek))
  expect_length(g, length(beklenen))
  expect_true(all(abs(g - beklenen) <= mutlak),
              label = sprintf("[%s] ~ [%s] (+/- %g)", paste(signif(g, 6), collapse = ", "),
                              paste(beklenen, collapse = ", "), mutlak))
}

dv <- ornek_verileri()
