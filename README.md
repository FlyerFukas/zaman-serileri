# Time Series Forecasting

<p align="center">
  <img src=".github/kapak.gif" alt="Eleven years of monthly airline passengers, then a forecast for the twelfth: 6.7 percent average miss, 11 of 12 months inside the band" width="100%">
</p>

<p align="center"><b>Forecast the next year from your monthly numbers, and get told when the model is not good enough yet.</b></p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-PolyForm%20Noncommercial-0b2545" alt="license: PolyForm Noncommercial"></a>
  <a href="DESCRIPTION"><img src="https://img.shields.io/badge/R-4.1%2B-276DC3" alt="R: 4.1%2B"></a>
  <a href="tests/testthat"><img src="https://img.shields.io/badge/tests-295%20passing-2e7d32" alt="tests: 295 passing"></a>
</p>

<p align="center">
  <a href="#try-it">Try it</a> · <a href="#what-it-answers">What it answers</a> · <a href="#why-trust-it">Why trust it</a> · <a href="README.tr.md">Türkçe</a>
</p>


Give it a sales, traffic or demand series. It checks whether the series is stable, picks a model, forecasts with an interval, and writes down in plain words what it found.

## The test above

I gave it the classic airline passenger data from 1949 to 1959 and asked for 1960. The real numbers stayed hidden until the end.

| | Result |
|---|---|
| Average miss over 12 months | **6.7%** |
| Months inside the 95% band | **11 of 12** |

It also warned that the chosen model left a pattern in its errors and should be refined. A tool that tells you that is worth more than one that only gives a number.

## Try it

```r
# install.packages("remotes")
remotes::install_github("FlyerFukas/time-series-forecasting")

library(zamanserileri)
y <- log(window(AirPassengers, end = c(1959, 12)))
box_jenkins(y, d = 1, D = 1, s = 12, h = 12)   # model choice, residual check, 12-month forecast
duraganlik_karari(y)                            # is the series stable? how many differences?
```

Every result comes back with the value, an interval, a p-value, the assumptions it checked and a sentence in Turkish that explains it.

## What it answers

| Question | Function |
|---|---|
| Is my series stable, or does it drift? | `duraganlik_karari`, `birim_kok_testi`, `kpss_testi` |
| Is there a trend or a season? | `deterministik_trent`, `mevsim_kuklasi`, `ayristir` |
| What comes next? | `box_jenkins`, `arima_kur`, Holt and Winters smoothing |
| Are these just random ups and downs? | `portmanteau`, `acf_tablosu` |
| My regression runs over time: can I trust it? | Durbin-Watson, Cochrane-Orcutt, AR(1) errors |

It needs only `jsonlite`, `nortest` and `lmtest`. Python projects can call it through a small JSON bridge in `inst/cli.R`.

## Why trust it

295 automated checks. Results are compared with R's own `arima`, `acf` and `HoltWinters`, and with the `tseries`, `urca`, `forecast` and `nlme` packages. Worked examples are recomputed by hand, and simulations check the tests behave as they should.

Related: [regression-analysis](https://github.com/FlyerFukas/regression-analysis) for regression, [linear-programming](https://github.com/FlyerFukas/linear-programming) for planning decisions.

## Licence

Source-available. Free for personal use, study and research under [PolyForm Noncommercial 1.0.0](LICENSE). Commercial use needs a licence: see [COMMERCIAL.md](COMMERCIAL.md).
