# Methodology and results

Detailed notes behind the [README](../README.md): data, validation design, the four models, diagnostics and limitations. All numbers come from the console output of `housing_starts_forecast.m` and from `results/forecast.xlsx`.

![Forecast](../results/forecast.png)

## 1. Data

| Item | Value |
|---|---|
| Series | `HOUSTNSA` - New Privately-Owned Housing Units Started: Total Units, not seasonally adjusted |
| Source | U.S. Census Bureau and U.S. Department of Housing and Urban Development, via FRED |
| Frequency, unit | monthly, thousands of units |
| Range | 1959-01 to 2026-09, N = 813 observations, no missing values |
| Last value | 103.8 (2026-09); historical maximum 234.0 (1973-05) |

Why this series: housing starts are a leading indicator for construction and the wider economy (they react to interest rates, credit conditions and developers' expectations), the history is long (over 800 points), and the unadjusted series has a strong yearly cycle, which makes it a good test bed for models that handle seasonality in different ways.

## 2. Validation design

- **Chronological split, no shuffling, no cross-validation across time.** Training set: 1959-01 to 2025-09 (801 observations). Test set: the last $h = 12$ observations, 2025-10 to 2026-09.
- **Horizon $h = 12$** equals one full seasonal cycle, so every calendar month appears in the test set exactly once and the metrics are not biased towards one season.
- **Metrics** on the test set, with $e_t = y_t - \hat y_t$:

$$\mathrm{MAPE} = \frac{100}{h}\sum_{t}\left|\frac{e_t}{y_t}\right|,\qquad \mathrm{MAE} = \frac{1}{h}\sum_t |e_t|,\qquad \mathrm{RMSE} = \sqrt{\frac{1}{h}\sum_t e_t^2}.$$

- **Model selection**: lowest test MAPE. The winner is then re-fitted on all 813 observations and used for the 12-month forecast.

## 3. Models

### 3.1 Seasonal Naive (benchmark)

$$\hat y_{n+i} = y_{n+i-12}.$$

No parameters. If a more complex model cannot beat this, its complexity is not paying off.

### 3.2 Holt-Winters, multiplicative

Level $L_t$, trend $T_t$ and seasonal indices $S_t$ with period $s = 12$:

$$L_t = \alpha\,\frac{y_t}{S_{t-s}} + (1-\alpha)(L_{t-1}+T_{t-1}),\qquad
T_t = \beta\,(L_t - L_{t-1}) + (1-\beta)\,T_{t-1},\qquad
S_t = \gamma\,\frac{y_t}{L_t} + (1-\gamma)\,S_{t-s},$$

$$\hat y_{n+i} = (L_n + i\,T_n)\,S_{n+i-s}.$$

The seasonal swings grow with the level of the series, which is why the multiplicative form is used. The parameters are found by minimising the sum of squared one-step errors with `fminsearch` (logistic transform into $(0,1)$, three start points): $\alpha = 0.584$, $\beta = 0.0045$, $\gamma = 0.362$. Initial values come from the first two seasons.

### 3.3 SARIMA(1,1,1)(1,1,1)<sub>12</sub>

$$(1-\phi_1 B)(1-\Phi_1 B^{12})(1-B)(1-B^{12})\,y_t = (1+\theta_1 B)(1+\Theta_1 B^{12})\,\varepsilon_t.$$

Both a regular and a seasonal difference are applied, so the constant is fixed at zero. Estimated by maximum likelihood (`arima`, `estimate`) on the training set:

| Parameter | Estimate | Std. error | p-value |
|---|---:|---:|---:|
| AR{1} ($\phi_1$) | -0.07916 | 0.0874 | 0.365 |
| SAR{12} ($\Phi_1$) | 0.07073 | 0.0374 | 0.059 |
| MA{1} ($\theta_1$) | -0.27886 | 0.0835 | 0.0008 |
| SMA{12} ($\Theta_1$) | -0.85728 | 0.0183 | < 0.0001 |
| Variance $\sigma^2_\varepsilon$ | 113.04 | 4.936 | - |

The seasonal MA term dominates and is close to the invertibility boundary, which is typical for series with an almost deterministic seasonal pattern. The AR terms are weak.

**Residual diagnostics.** Ljung-Box test on the residuals, 24 lags, 20 degrees of freedom (24 lags minus 4 estimated ARMA parameters): $Q = 38.944$, $p = 0.0068$. White noise is rejected, so some autocorrelation remains and the model is not fully adequate. It is still usable for forecasting, but its intervals should be read as indicative.

### 3.4 Harmonic regression (trend + Fourier terms)

$$y_t = \beta_0 + \beta_1 t + \sum_{k=1}^{K}\left[a_k \sin\!\left(\frac{2\pi k t}{12}\right) + b_k \cos\!\left(\frac{2\pi k t}{12}\right)\right] + \varepsilon_t.$$

A deterministic model: a few smooth periodic terms describe the season and a linear trend describes the long-run level. Coefficients by least squares; $K$ chosen by BIC, $\mathrm{BIC}(K) = n\ln(\mathrm{RSS}/n) + p\ln n$:

| $K$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| BIC | 5577.03 | **5549.85** | 5562.43 | 5574.03 | 5584.32 | 5597.59 |

$K = 2$ is selected, with coefficients $(\beta_0, \beta_1, a_1, b_1, a_2, b_2) = (134.5,\ -0.03812,\ -6.996,\ -22.23,\ -9.494,\ -3.276)$. For $K = 6$ the last sine column is identically zero (the sine of $\pi t$ at integer $t$), so MATLAB warns about a rank-deficient matrix; this does not affect the choice of $K = 2$.

## 4. Results on the test set

| Model | MAPE [%] | MAE | RMSE |
|---|---:|---:|---:|
| Seasonal Naive | 6.080 | 6.700 | 8.136 |
| Holt-Winters (multiplicative) | 7.786 | 9.183 | 11.567 |
| **SARIMA(1,1,1)(1,1,1)<sub>12</sub>** | **5.925** | 6.915 | 8.613 |
| Harmonic regression ($K = 2$) | 12.433 | 13.657 | 16.039 |

- SARIMA is the winner by the stated criterion (lowest MAPE), but its lead over Seasonal Naive is only 0.156 percentage points of MAPE, and Seasonal Naive is better on MAE and RMSE. With a single 12-point window this is within noise.
- Holt-Winters is clearly worse. Its parameters are fitted on one-step errors, not on 12-step-ahead accuracy, which may play a role, but this was not tested.
- Harmonic regression is last: a fixed seasonal profile and a linear trend cannot follow the cyclical swings in the level of the series.

## 5. Final forecast

SARIMA is re-fitted on all 813 observations. The 95 % interval is $\hat y \pm 1.96\sqrt{\mathrm{MSE}_i}$ from the analytic forecast variance, with the lower bound clipped at zero. The 12 monthly values and intervals are in the [README](../README.md) and in `results/forecast.xlsx`.

Reading the forecast:

- It follows the usual seasonal shape: a winter trough (January 2027, 87.8 thousand units) and a spring-summer peak (June 2027, 119.1).
- The point forecast lies below the same month of the last observed year in 10 of 12 months (the exceptions are May and September 2027), i.e. a mildly lower level rather than a recovery.
- The intervals are wide (June 2027: 75.0 to 163.2) and widen with the horizon, so the forecast is more informative about the seasonal shape than about the exact value of any single month.
- Because the series is not seasonally adjusted, much of the month-to-month movement reflects weather and the calendar, not the business cycle.

## 6. Limitations

- **Residual autocorrelation** (Ljung-Box rejection above); SARIMA orders were fixed in advance and not searched.
- **One short test window.** A rolling-origin evaluation and a Diebold-Mariano test would make the model comparison much more reliable.
- **Structural breaks** (the 2008-09 housing crash and the 2020 pandemic) are not modelled explicitly; the harmonic regression with a linear trend suffers most.
- **Interval assumptions**: normal residuals with constant variance, while the series is more volatile at higher levels. A log transform might help and was not tried.
- **Univariate only**: no interest rates, mortgage data or other drivers.
- **Differencing choice**: $d = 1$, $D = 1$ were chosen in advance without a unit-root test; the seasonal MA coefficient close to $-1$ hints at some over-differencing.

## 7. Possible next steps

1. Rolling-origin evaluation over many windows and a Diebold-Mariano test against Seasonal Naive.
2. SARIMA order search by AIC/BIC, with a comparison of $D = 0$ and $D = 1$.
3. A log or Box-Cox transform to stabilise the variance.
4. Intervention terms for the breaks, or a shorter training window.
5. Exogenous drivers (for example a SARIMAX with mortgage rates).
