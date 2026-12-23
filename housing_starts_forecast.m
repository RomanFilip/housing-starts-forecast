%% housing_starts_forecast.m - 12-month forecast of US housing starts (HOUSTNSA, FRED)
% New Privately-Owned Housing Units Started: Total Units, not seasonally adjusted,
% monthly data from 1959-01, in thousands of units.
%
% Input : data/housing_starts.xlsx            (columns: date, value)
% Output: results/forecast.xlsx               (sheets: Final_Forecast, Model_Comparison)
%         results/forecast.png                (two-panel figure)
% Run   : matlab -batch "housing_starts_forecast"
% Needs : MATLAB R2025b with the Econometrics Toolbox (arima, estimate, lbqtest)
%
% Models: (1) Seasonal Naive, (2) multiplicative Holt-Winters,
%         (3) SARIMA(1,1,1)(1,1,1)_12, (4) harmonic regression (trend + Fourier terms)
% Split : strictly chronological, test set = the last h = 12 observations.
% Winner: lowest test MAPE; it is re-fitted on 100 % of the data and forecasts
%         12 months ahead with a 95 % interval.

clear; clc; close all;
root = fileparts(mfilename('fullpath'));
if ~exist(fullfile(root,'results'),'dir'), mkdir(fullfile(root,'results')); end

%% 1) Load data
T = readtable(fullfile(root,'data','housing_starts.xlsx'));
dates = T{:,1};
if ~isdatetime(dates), dates = datetime(dates); end
y = T{:,2};
y = y(:);
N = numel(y);
s = 12;          % seasonal period
h = 12;          % forecast horizon = size of the test set
fprintf('Observations N = %d, from %s to %s\n', N, ...
    datestr(dates(1),'yyyy-mm'), datestr(dates(end),'yyyy-mm'));

%% 2) Chronological split (no shuffling, no cross-validation)
nTrain = N - h;
yTrain = y(1:nTrain);
yTest  = y(nTrain+1:end);
dTest  = dates(nTrain+1:end);

%% 3) Fit models on the training data and forecast the test set
names = {'Seasonal Naive'; 'Holt-Winters (mult.)'; 'SARIMA(1,1,1)(1,1,1)_12'; 'Harmonic regression'};
% display names for the figure (_{12} renders as a subscript in the TeX interpreter)
namesDisp = {'Seasonal Naive'; 'Holt-Winters (mult.)'; 'SARIMA(1,1,1)(1,1,1)_{12}'; 'Harmonic regression'};
fc = zeros(h, 4);   % test-set forecasts

% (1) Seasonal Naive
fc(:,1) = seasonalNaive(yTrain, s, h);

% (2) Multiplicative Holt-Winters - optimise alpha, beta, gamma
hwP = fitHoltWinters(yTrain, s);
[~, fc(:,2)] = hwFilter(hwP, yTrain, s, h);
fprintf('\nHolt-Winters: alpha=%.4f beta=%.4f gamma=%.4f\n', hwP(1), hwP(2), hwP(3));

% (3) SARIMA(1,1,1)(1,1,1)_12 - maximum likelihood
% with d = 1 and D = 1 the constant is zero (differenced series has no drift)
mdl = arima('ARLags',1,'D',1,'MALags',1,'SARLags',s,'SMALags',s,'Seasonality',s,'Constant',0);
estMdl = estimate(mdl, yTrain, 'Display', 'off');
fprintf('\nSARIMA parameters (training set):\n');
disp(summarize(estMdl).Table);
fc(:,3) = forecast(estMdl, h, 'Y0', yTrain);

% Ljung-Box test on residuals (lag 24, df = lags minus ARMA parameters: 24 - 4 = 20)
res = infer(estMdl, yTrain);
res = res(s+2:end);                 % drop the initial (pre-sample) residuals
[hLB, pLB, statLB] = lbqtest(res, 'Lags', 24, 'DOF', 20);
fprintf('Ljung-Box test (lag 24, DOF 20): H0 "residuals are white noise" %s, Q = %.3f, p = %.4f\n', ...
    ternary(hLB==0,'NOT REJECTED','REJECTED'), statLB, pLB);

% (4) Harmonic regression - choose K by BIC (K = 1..6)
[Kbest, bicVals] = selectK(yTrain, s, 6);
fprintf('\nHarmonic regression: BIC for K=1..6: %s\n', mat2str(round(bicVals,2)));
fprintf('Selected K = %d\n', Kbest);
Xtr = harmDesign(1:nTrain, s, Kbest);
beta = Xtr \ yTrain;
fprintf('Coefficients (trend + Fourier): %s\n', mat2str(beta', 4));
fc(:,4) = harmDesign(nTrain+1:N, s, Kbest) * beta;

%% 4) Test-set metrics
nM = numel(names);
MAPE = zeros(nM,1); MAE = zeros(nM,1); RMSE = zeros(nM,1);
for m = 1:nM
    e = yTest - fc(:,m);
    MAPE(m) = mean(abs(e ./ yTest)) * 100;
    MAE(m)  = mean(abs(e));
    RMSE(m) = sqrt(mean(e.^2));
end
[~, win] = min(MAPE);              % winner strictly by lowest MAPE
isWinner = false(nM,1); isWinner(win) = true;

fprintf('\n%-26s %10s %10s %10s\n', 'Model', 'MAPE [%]', 'MAE', 'RMSE');
for m = 1:nM
    fprintf('%-26s %10.3f %10.3f %10.3f\n', names{m}, MAPE(m), MAE(m), RMSE(m));
end
fprintf('\nWINNER (lowest test MAPE): %s\n', names{win});

Tcmp = table(names, MAPE, MAE, RMSE, isWinner, ...
    'VariableNames', {'Model','MAPE','MAE','RMSE','Winner'});

%% 5) Re-fit the winner on 100 % of the data and forecast 12 months with a 95 % interval
dFut = dates(end) + calmonths(1:h)';
z = norm_inv(0.975);               % N(0,1) quantile for a 95 % interval
switch win
    case 1   % Seasonal Naive
        fF = seasonalNaive(y, s, h);
        % residual-based interval: e_t = y_t - y_{t-12}; sigma from the whole history;
        % assumes normality, variance grows with the number of seasonal cycles k = ceil(i/12)
        sig = std(y(s+1:end) - y(1:end-s));
        k = ceil((1:h)'/s);
        se = sig * sqrt(k);
        lo = fF - z*se; up = fF + z*se;
    case 2   % Holt-Winters
        hwF = fitHoltWinters(y, s);
        [fitted, fF] = hwFilter(hwF, y, s, h);
        % residual-based interval: sigma from one-step errors (from the 2nd season),
        % variance grows roughly linearly with the horizon: se_i = sigma*sqrt(i)
        % (simplified approximation, not an exact analytic formula)
        r = y(s+1:end) - fitted(s+1:end);
        sig = std(r);
        se = sig * sqrt((1:h)');
        lo = fF - z*se; up = fF + z*se;
    case 3   % SARIMA - analytic forecast variance
        estF = estimate(mdl, y, 'Display', 'off');
        [fF, mse] = forecast(estF, h, 'Y0', y);
        se = sqrt(mse);
        lo = fF - z*se; up = fF + z*se;
    case 4   % Harmonic regression - exact OLS prediction interval
        [Kf, ~] = selectK(y, s, 6);
        X = harmDesign(1:N, s, Kf);
        b = X \ y;
        p = size(X,2);
        sig2 = sum((y - X*b).^2) / (N - p);
        Xf = harmDesign(N+1:N+h, s, Kf);
        fF = Xf * b;
        XtXi = inv(X'*X);
        se = sqrt(sig2 * (1 + sum((Xf*XtXi).*Xf, 2)));
        tq = t_inv(0.975, N - p);
        lo = fF - tq*se; up = fF + tq*se;
end
lo = max(lo, 0);   % the number of housing starts cannot be negative
Tfc = table(dFut, fF, lo, up, 'VariableNames', {'Date','Forecast','Lower_95','Upper_95'});
fprintf('\nFinal forecast (%s), next 12 months:\n', names{win});
disp(Tfc);

%% 6) Save results
xlsxFile = fullfile(root,'results','forecast.xlsx');
if exist(xlsxFile,'file'), delete(xlsxFile); end
writetable(Tfc,  xlsxFile, 'Sheet', 'Final_Forecast');
writetable(Tcmp, xlsxFile, 'Sheet', 'Model_Comparison');

%% 7) Figure (two panels)
fig = figure('Visible','off','Position',[100 100 1200 900]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing','compact');

% top panel: full history
ax1 = nexttile(tl);
plot(ax1, dates, y, 'k-', 'LineWidth', 0.8); hold(ax1,'on');
plot(ax1, dFut, fF, 'r-', 'LineWidth', 1.5);
grid(ax1,'on');
title(ax1, 'HOUSTNSA - full history since 1959 and final forecast');
xlabel(ax1, 'Date'); ylabel(ax1, 'Housing units started [thousands]');
legend(ax1, {'Historical data', ['Forecast: ' namesDisp{win}]}, 'Location','northeast');

% bottom panel: detail of the last 36 months
ax2 = nexttile(tl);
idx = (N-35):N;
plot(ax2, dates(idx), y(idx), 'k-o', 'LineWidth', 1.5, 'MarkerSize', 3); hold(ax2,'on');
col = lines(4);
for m = 1:nM
    plot(ax2, dTest, fc(:,m), '--', 'Color', col(m,:), 'LineWidth', 1.3);
end
fill(ax2, [dFut; flipud(dFut)], [lo; flipud(up)], 'r', ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none');
plot(ax2, dFut, fF, 'r-', 'LineWidth', 2);
grid(ax2,'on');
title(ax2, 'Last 36 months: models on the test set and final forecast with 95% interval');
xlabel(ax2, 'Date'); ylabel(ax2, 'Housing units started [thousands]');
legend(ax2, [{'Actual'}; namesDisp; {'95% interval'; ['Final forecast: ' namesDisp{win}]}], ...
    'Location','northwest');
exportgraphics(fig, fullfile(root,'results','forecast.png'), 'Resolution', 300);
close(fig);
fprintf('\nDone: results/forecast.xlsx and results/forecast.png saved.\n');

%% ===================== LOCAL FUNCTIONS =====================

function f = seasonalNaive(y, s, h)
% Seasonal naive model: y_hat(t+i) = y(t+i-s), repeats the last seasonal cycle
    n = numel(y);
    f = zeros(h,1);
    for i = 1:h
        f(i) = y(n - s + mod(i-1, s) + 1);
    end
end

function X = harmDesign(t, s, K)
% Design matrix: constant, linear trend, K sin/cos pairs (period s)
    t = t(:);
    X = [ones(numel(t),1), t];
    for k = 1:K
        X = [X, sin(2*pi*k*t/s), cos(2*pi*k*t/s)]; %#ok<AGROW>
    end
end

function [Kbest, bicVals] = selectK(y, s, Kmax)
% Choose the number of harmonics K = 1..Kmax by BIC (Gaussian OLS likelihood)
    n = numel(y);
    bicVals = zeros(1,Kmax);
    for K = 1:Kmax
        X = harmDesign(1:n, s, K);
        b = X \ y;
        rss = sum((y - X*b).^2);
        p = size(X,2);
        bicVals(K) = n*log(rss/n) + p*log(n);
    end
    [~, Kbest] = min(bicVals);
end

function [fitted, fcst] = hwFilter(par, y, s, h)
% Multiplicative Holt-Winters: filtering + h-step-ahead forecast
% par = [alpha beta gamma]; initialised from the first two seasons
    a = par(1); b = par(2); g = par(3);
    n = numel(y);
    L = mean(y(1:s));
    Tr = (mean(y(s+1:2*s)) - mean(y(1:s))) / s;
    S = y(1:s) / L;                  % initial seasonal indices
    S = S(:);
    fitted = nan(n,1);
    for t = 1:n
        idx = mod(t-1, s) + 1;
        fitted(t) = (L + Tr) * S(idx);        % one-step-ahead forecast
        Lnew = a * (y(t)/S(idx)) + (1-a) * (L + Tr);
        Tr   = b * (Lnew - L) + (1-b) * Tr;
        S(idx) = g * (y(t)/Lnew) + (1-g) * S(idx);
        L = Lnew;
    end
    fcst = zeros(h,1);
    for i = 1:h
        idx = mod(n+i-1, s) + 1;
        fcst(i) = (L + i*Tr) * S(idx);
    end
end

function par = fitHoltWinters(y, s)
% Optimise alpha, beta, gamma by minimising the SSE of one-step errors
% (fminsearch on unconstrained parameters, logistic transform into (0,1))
    sse = @(u) hwSSE(1./(1+exp(-u)), y, s);
    best = Inf; ub = zeros(3,1);
    starts = [-1 -3 -1; 0 -2 0; -2 -4 -2];
    opts = optimset('MaxIter',2000,'MaxFunEvals',4000,'Display','off');
    for k = 1:size(starts,1)
        [u, fv] = fminsearch(sse, starts(k,:), opts);
        if fv < best, best = fv; ub = u; end
    end
    par = 1./(1+exp(-ub(:)'));
end

function v = hwSSE(par, y, s)
    [f, ~] = hwFilter(par, y, s, 1);
    e = y - f;
    v = sum(e(s+1:end).^2);     % the first cycle is initialisation
    if ~isfinite(v), v = 1e12; end
end

function q = norm_inv(p)
% Standard normal quantile (no Statistics Toolbox needed)
    q = -sqrt(2) * erfcinv(2*p);
end

function q = t_inv(p, nu)
% Student t quantile (no Statistics Toolbox needed): inversion via betaincinv
    x = betaincinv(2*min(p,1-p), nu/2, 0.5);   % x = nu/(nu+t^2)
    q = sqrt(nu*(1-x)/x);
    if p < 0.5, q = -q; end
end

function r = ternary(c, a, b)
    if c, r = a; else, r = b; end
end
