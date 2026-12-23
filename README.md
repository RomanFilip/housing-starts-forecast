# US Housing Starts Forecast (MATLAB)

A 12-month-ahead forecast of monthly **US housing starts** (FRED series [`HOUSTNSA`](https://fred.stlouisfed.org/series/HOUSTNSA), not seasonally adjusted, thousands of units, 1959-01 to 2026-09, 813 observations). Four different model families are compared on a strictly chronological hold-out, the best one is re-fitted on all data, and the forecast is reported with a 95 % interval.

![Forecast](results/forecast.png)

## Highlights

- **Four genuinely different models**: Seasonal Naive (benchmark), multiplicative Holt-Winters, SARIMA(1,1,1)(1,1,1)<sub>12</sub> and a harmonic regression (linear trend + Fourier terms, number of harmonics chosen by BIC).
- **Honest validation**: chronological split, test set = the last 12 months, no shuffling and no cross-validation across time. Winner chosen by lowest test MAPE, then re-fitted on 100 % of the data.
- **Prediction intervals**: analytic forecast variance for SARIMA; lower bound clipped at zero because the count cannot be negative.
- **Single self-contained script** with local functions only; Holt-Winters is hand-written and optimised with `fminsearch`, and the normal / Student-t quantiles do not need the Statistics Toolbox.

## Results (test set: last 12 months, 2025-10 to 2026-09)

| Model | MAPE [%] | MAE | RMSE |
|---|---:|---:|---:|
| Seasonal Naive | 6.08 | 6.70 | 8.14 |
| Holt-Winters (multiplicative) | 7.79 | 9.18 | 11.57 |
| SARIMA(1,1,1)(1,1,1)<sub>12</sub> **(winner)** | 5.92 | 6.91 | 8.61 |
| Harmonic regression (K=2) | 12.43 | 13.66 | 16.04 |

SARIMA wins on MAPE, but only by about 0.16 percentage points over the Seasonal Naive benchmark, which is actually better on MAE and RMSE. With a single 12-point test window this difference is within noise, so the ranking should not be over-interpreted.

## Forecast (re-fitted on all 813 observations)

| Month | Forecast [thousand units] | 95 % interval |
|---|---:|---:|
| 2026-10 | 104.9 | 84.1 – 125.7 |
| 2026-11 | 95.0 | 70.3 – 119.7 |
| 2026-12 | 90.1 | 61.7 – 118.4 |
| 2027-01 | 87.8 | 56.3 – 119.3 |
| 2027-02 | 91.2 | 56.8 – 125.6 |
| 2027-03 | 106.7 | 69.7 – 143.7 |
| 2027-04 | 114.3 | 74.8 – 153.8 |
| 2027-05 | 110.5 | 68.6 – 152.3 |
| 2027-06 | 119.1 | 75.0 – 163.2 |
| 2027-07 | 114.7 | 68.5 – 160.9 |
| 2027-08 | 107.5 | 59.3 – 155.7 |
| 2027-09 | 104.6 | 54.5 – 154.7 |

The model expects the usual seasonal pattern (trough in January 2027, peak in June 2027). Intervals are wide, so the forecast says more about the seasonal shape than about any single month.

## Method in short

| Step | What is done |
|---|---|
| Split | Train 1959-01 to 2025-09 (801 obs.), test 2025-10 to 2026-09 (12 obs.) |
| Seasonal Naive | Repeats the value from the same month of the previous year |
| Holt-Winters | Multiplicative level/trend/season; α = 0.584, β = 0.0045, γ = 0.362 fitted by minimising one-step SSE |
| SARIMA | d = 1, D = 1, zero constant; maximum likelihood (`arima`, `estimate`); Ljung-Box test on residuals |
| Harmonic regression | Linear trend + K sin/cos pairs, K = 2 selected by BIC over 1..6 |
| Final model | Winner by test MAPE, re-fitted on all data, 12-month forecast with 95 % interval |

## Limitations

- The Ljung-Box test rejects white-noise residuals for SARIMA (Q = 38.94, 20 d.f., p = 0.0068), so the model does not capture all autocorrelation and its intervals should be taken as indicative. The orders were fixed in advance and not searched (for example by AIC/BIC).
- One short test window only. Rolling-origin evaluation and a Diebold-Mariano test would give a more reliable comparison.
- The 2008-09 housing crash and the 2020 pandemic are structural breaks that none of the models treat explicitly.
- Intervals assume normal residuals with constant variance, while the series is more volatile at higher levels.
- Univariate only: no interest rates or other drivers.

Full write-up (data, model equations, estimates, diagnostics, limitations): [docs/METHODOLOGY.md](docs/METHODOLOGY.md).

## Reproduce

Requirements: MATLAB R2025b and the **Econometrics Toolbox** (`arima`, `estimate`, `lbqtest`).

```
matlab -batch "housing_starts_forecast"
```

The script reads `data/housing_starts.xlsx` and writes `results/forecast.xlsx` (sheets `Final_Forecast`, `Model_Comparison`) and `results/forecast.png`. Paths are resolved relative to the script, so it can be run from anywhere.

## Repository layout

```
housing_starts_forecast.m   # whole pipeline (script + local functions)
data/housing_starts.xlsx    # cleaned series: date, value (no missing values)
results/forecast.xlsx       # final forecast and model comparison
results/forecast.png        # two-panel figure
docs/METHODOLOGY.md         # models, estimates, diagnostics, limitations
```

## Data

Source: U.S. Census Bureau and U.S. Department of Housing and Urban Development, *New Privately-Owned Housing Units Started: Total Units* [HOUSTNSA], retrieved from FRED, Federal Reserve Bank of St. Louis: <https://fred.stlouisfed.org/series/HOUSTNSA>. Please check the FRED terms of use before reusing the data.

## License

Code: MIT, see [LICENSE](LICENSE). The data belong to their original source (see above).
