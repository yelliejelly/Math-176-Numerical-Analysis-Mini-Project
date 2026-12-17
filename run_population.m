%% RUN_POPULATION  Reproduce every number, table and figure in the Group 15 report.
%  Logistic growth model of the Philippine population, 1960-2025, fitted by
%  nonlinear least squares. Levenberg-Marquardt (LM) is compared with three
%  baselines: Gauss-Newton (GN), damped Gauss-Newton and gradient descent.
%
%  Data: data/ph_population.csv (World Bank, indicator SP.POP.TOTL; see
%  README.md for the download link). Runs in MATLAB (R2016b or later) and
%  GNU Octave (7 or later); no toolboxes are needed. Takes a few minutes,
%  mostly for the two studies of starting points (Sections 3 and 4).
%  Outputs: results/results.txt, results/results.tex, figures/fig*.png/pdf
%
%  MATH 176 Mini-Project, Group 15, UP Mindanao, December 2026.

clear; clc; close all;
% Failed Gauss-Newton runs make J rank deficient; hide MATLAB's warnings
warning('off', 'MATLAB:rankDeficientMatrix');
if ~exist('results', 'dir'), mkdir('results'); end
if ~exist('figures', 'dir'), mkdir('figures'); end
fid = fopen(fullfile('results', 'results.txt'), 'w');
tex = fopen(fullfile('results', 'results.tex'), 'w');

% ---- Parameters (all choices made in the report) ------------------------
beta0  = [200; 0.03; 40];   % start: K = 200 M, r = 3%/yr, midpoint 2000
tol    = 1e-10;             % step tolerance for all methods
maxit  = 200;               % iteration limit for GN, damped GN and LM
maxGD  = 20000;             % iteration limit for gradient descent
tolS   = 1e-6;              % success: relative error in beta below this
yr0    = 1960;              % time origin: t = year - 1960
ysplit = 2010;              % train on years <= 2010, test on later years
nK = 41;  nr = 41;          % grid of starting points for the basin study
K0s = linspace(100, 500, nK);
r0s = logspace(-3, 0, nr);
T0s = 0:20:100;             % starting midpoints for the second study
n2  = 21;                   % that study uses an n2-by-n2 grid for each t0
col = [0 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.5 0.5 0.5; 0.49 0.18 0.56];

%% 1. Data ----------------------------------------------------------------
D = dlmread(fullfile('data', 'ph_population.csv'), ',', 1, 0);
year = D(:, 1);  P = D(:, 2) / 1e6;          % population in millions
t = year - yr0;  m = numel(t);
logf(fid, '=== 1. Data: %d years, %d-%d, %.2f M to %.2f M ===\n', ...
     m, year(1), year(end), P(1), P(end));

%% 2. Fit the whole series with every method ------------------------------
model = @logistic_model;
[bGN, iGN] = gauss_newton(model, t, P, beta0, tol, maxit);
[bDG, iDG] = damped_gauss_newton(model, t, P, beta0, tol, maxit);
[bLM, iLM] = levenberg_marquardt(model, t, P, beta0, tol, maxit);
[bGD, iGD] = gradient_descent(model, t, P, beta0, tol, maxGD);
bstar = bLM;
% Independent check with a derivative-free method (base MATLAB)
sse = @(b) sum((P - model(b, t)).^2);
opt = optimset('TolX', 1e-12, 'TolFun', 1e-12, 'MaxFunEvals', 1e5, 'MaxIter', 1e5);
bNM = fminsearch(sse, beta0, opt);
% Standard errors from the linearised model at the solution
[f, J] = model(bstar, t);
% Asymptotic linear rate of Gauss-Newton: spectral radius of the matrix in
% equation (5) of the report, (J'*J)^(-1) * sum_i R_i * Hessian(f_i)
R = P - f;  H = zeros(3);
for j = 1:3                                   % central differences of J'*R
    h = zeros(3, 1);  h(j) = 1e-5 * abs(bstar(j));
    [~, Jp] = model(bstar + h, t);  [~, Jm] = model(bstar - h, t);
    H(:, j) = (Jp - Jm)' * R / (2 * h(j));
end
rho = max(abs(eig((J' * J) \ H)));
s2 = sum((P - f).^2) / (m - 3);
se = sqrt(diag(s2 * inv(J' * J)));
Js = J * diag(abs(bstar));                    % columns scaled by |beta|
rmse = sqrt(mean((P - f).^2));
logf(fid, '=== 2. Fit 1960-2025 from beta0 = [%g %g %g] ===\n', beta0);
logf(fid, '  Gauss-Newton : K = %.4f, r = %.6f, t0 = %.4f, SSE = %.6f, %d it, conv %d\n', ...
     bGN, iGN.sse, iGN.iter, iGN.converged);
logf(fid, '  Lev.-Marquardt: K = %.4f, r = %.6f, t0 = %.4f, SSE = %.6f, %d it, conv %d\n', ...
     bLM, iLM.sse, iLM.iter, iLM.converged);
logf(fid, '  fminsearch   : K = %.4f, r = %.6f, t0 = %.4f, SSE = %.6f\n', bNM, sse(bNM));
logf(fid, '  std. errors  : K %.4f, r %.6f, t0 %.4f;  RMSE %.4f M\n', se, rmse);
logf(fid, '  cond(J) = %.3e, cond(J*diag|beta|) = %.3e\n', cond(J), cond(Js));
logf(fid, '  midpoint year %.1f, K = %.1f M\n', yr0 + bstar(3), bstar(1));

% Error history e_k = max_i |beta_k(i) - beta*(i)| / |beta*(i)|
relerr = @(H) max(abs(H - repmat(bstar, 1, size(H, 2))) ./ repmat(abs(bstar), 1, size(H, 2)), [], 1);
eGN = relerr(iGN.hist);  eLM = relerr(iLM.hist);
eDG = relerr(iDG.hist);  eGD = relerr(iGD.hist);
% Iterations needed to reach relative error tolS (column 1 is iteration 0)
first = @(e) find(e < tolS, 1) - 1;
six = [first(eGN), first(eDG), first(eLM), first(eGD)];
calls = [iGN.nfev, iDG.nfev, iLM.nfev, iGD.nfev];
logf(fid, '  Iterations to relative error %g: GN %d, damped GN %d, LM %d, grad. descent %d\n', tolS, six);
logf(fid, '  Model calls until stop:          GN %d, damped GN %d, LM %d, grad. descent %d\n', calls);
logf(fid, '  Final relative error:            GN %.1e, damped GN %.1e, grad. descent %.1e\n', ...
     eGN(end), eDG(end), eGD(end));
% Observed linear rate of Gauss-Newton: ratio of successive errors
ok = eGN > 1e-12 & eGN < 1e-2;
rate = eGN(2:end) ./ eGN(1:end-1);
rateGN = median(rate(ok(1:end-1) & ok(2:end)));
logf(fid, '  GN error ratio e(k+1)/e(k) near the solution: %.3f\n\n', rateGN);

%% 3. Basin of convergence: many starting points ---------------------------
% ok(b, a, q) = true if method q (1 GN, 2 damped GN, 3 LM) reaches beta*
solver = {@gauss_newton, @damped_gauss_newton, @levenberg_marquardt};
names  = {'Gauss-Newton', 'Damped Gauss-Newton', 'Levenberg-Marquardt'};
ok = false(nr, nK, 3);  its = nan(nr, nK, 3);  cls = its;
flatGN = false(nr, nK);  blowGN = flatGN;
sflat = sum((P - mean(P)).^2);               % SSE of the constant model
limDG = 0;  KDG = [];                        % how damped GN fails
for a = 1:nK
    for b = 1:nr
        for q = 1:3
            [x, in] = solver{q}(model, t, P, [K0s(a); r0s(b); beta0(3)], tol, maxit);
            if in.converged && max(abs(x - bstar) ./ abs(bstar)) < tolS
                ok(b, a, q) = true;  its(b, a, q) = in.iter;  cls(b, a, q) = in.nfev;
            elseif q == 1 && (any(~isfinite(x)) || in.sse > 1e10)
                blowGN(b, a) = true;         % iterates overflow
            elseif q == 1 && abs(in.sse - sflat) < 1e-6 * in.sse
                flatGN(b, a) = true;         % stuck at the constant model
            elseif q == 2
                limDG = limDG + ~in.converged;  KDG(end+1) = x(1);
            end
        end
    end
end
nst = nK * nr;
pct = zeros(1, 3);  qIt = zeros(3, 3);  qCl = qIt;   % rows: quartiles 1, 2, 3
logf(fid, '=== 3. Basin study: %d starts, K0 in [%g, %g], r0 in [%g, %g], t0 = %g ===\n', ...
     nst, K0s(1), K0s(end), r0s(1), r0s(end), beta0(3));
for q = 1:3
    good = ok(:, :, q);  v = its(:, :, q);  w = cls(:, :, q);
    pct(q) = 100 * mean(good(:));
    qIt(:, q) = quartiles(v(good));  qCl(:, q) = quartiles(w(good));
    logf(fid, '  %-20s reaches beta* from %5.1f%%; iterations %g (%g-%g); model calls %g (%g-%g)\n', ...
         names{q}, pct(q), qIt([2 1 3], q), qCl([2 1 3], q));
end
okGN = ok(:, :, 1);  okDG = ok(:, :, 2);  okLM = ok(:, :, 3);
logf(fid, '  (median and quartiles over the successful starts)\n');
logf(fid, '  GN failures: constant model P = mean %.1f%%, overflow %.1f%%, other %.1f%%\n', ...
     100 * mean(flatGN(:)), 100 * mean(blowGN(:)), 100 * mean(~okGN(:) & ~flatGN(:) & ~blowGN(:)));
limDG = 100 * limDG / numel(KDG);
logf(fid, '  Damped GN failures: %.1f%% hit the iteration limit; median final K = %.0f M\n', ...
     limDG, median(KDG));
logf(fid, '  LM fails: %.1f%% (%d starts)\n\n', 100 * mean(~okLM(:)), sum(~okLM(:)));

%% 3b. Same study for other starting midpoints t0 --------------------------
K2 = linspace(100, 500, n2);  r2 = logspace(-3, 0, n2);
pT = zeros(3, numel(T0s));
for c = 1:numel(T0s)
    for a = 1:n2
        for b = 1:n2
            for q = 1:3
                [x, in] = solver{q}(model, t, P, [K2(a); r2(b); T0s(c)], tol, maxit);
                pT(q, c) = pT(q, c) + (in.converged && max(abs(x - bstar) ./ abs(bstar)) < tolS);
            end
        end
    end
end
pT = 100 * pT / n2^2;
logf(fid, '=== 3b. Success (%%) on a %d x %d grid for each starting midpoint t0 ===\n', n2, n2);
logf(fid, '  %-20s%s\n', 't0', sprintf('%7d', T0s));
for q = 1:3
    logf(fid, '  %-20s%s\n', names{q}, sprintf('%7.1f', pT(q, :)));
end
logf(fid, '\n');

%% 4. Prediction test: train on 1960-2010, test on 2011-2025 --------------
tr = year <= ysplit;  te = ~tr;
[bTr, iTr] = levenberg_marquardt(model, t(tr), P(tr), beta0, tol, maxit);
pE = polyfit(t(tr), log(P(tr)), 1);           % exponential: linear LS on log P
pLog = model(bTr, t);  pExp = exp(polyval(pE, t));
rmseLog = sqrt(mean((P(te) - pLog(te)).^2));
rmseExp = sqrt(mean((P(te) - pExp(te)).^2));
eLog25 = 100 * (pLog(end) - P(end)) / P(end);
eExp25 = 100 * (pExp(end) - P(end)) / P(end);
logf(fid, '=== 4. Train %d-%d, test %d-%d ===\n', year(1), ysplit, ysplit+1, year(end));
logf(fid, '  logistic   : K = %.2f, r = %.5f, t0 = %.2f; test RMSE %.3f M; 2025 error %+.2f%%\n', ...
     bTr, rmseLog, eLog25);
logf(fid, '  exponential: rate %.5f/yr; test RMSE %.3f M; 2025 error %+.2f%%\n', ...
     pE(1), rmseExp, eExp25);

% How much does the estimate of K depend on the last year used?
ycut = [2000 2010 2020];  Kcut = zeros(1, 3);
for k = 1:3
    u = year <= ycut(k);
    b = levenberg_marquardt(model, t(u), P(u), beta0, tol, maxit);
    Kcut(k) = b(1);
    logf(fid, '  K fitted on %d-%d: %.1f M\n', year(1), ycut(k), Kcut(k));
end

%% 5. Projections from the full fit ---------------------------------------
yrs = [2030 2050 2075];
proj = model(bstar, yrs - yr0);
logf(fid, '\n=== 5. Logistic projections (full fit) ===\n');
for k = 1:numel(yrs)
    logf(fid, '  %d: %.1f M\n', yrs(k), proj(k));
end
fclose(fid);

%% LaTeX macros for the report --------------------------------------------
texdef(tex, 'Nyr', '%d', m);  texdef(tex, 'PfirstM', '%.1f', P(1));
texdef(tex, 'PlastM', '%.1f', P(end));  texdef(tex, 'Ylast', '%d', year(end));
texdef(tex, 'Khat', '%.1f', bstar(1));  texdef(tex, 'rhat', '%.4f', bstar(2));
texdef(tex, 'tzhat', '%.2f', bstar(3)); texdef(tex, 'midyr', '%.0f', yr0 + bstar(3));
texdef(tex, 'Kse', '%.1f', se(1));  texdef(tex, 'rse', '%.4f', se(2));
texdef(tex, 'tzse', '%.2f', se(3)); texdef(tex, 'RMSE', '%.2f', rmse);
texdef(tex, 'SSE', '%.3f', iLM.sse);
texdef(tex, 'itGN', '%d', iGN.iter);  texdef(tex, 'itLM', '%d', iLM.iter);
yn = {'no', 'yes'};
texdef(tex, 'convGN', '%s', yn{iGN.converged + 1});
texdef(tex, 'dGNLM', '%s', sci_tex(max(abs(bGN - bLM) ./ abs(bLM))));
texdef(tex, 'dNMLM', '%s', sci_tex(max(abs(bNM - bLM) ./ abs(bLM))));
texdef(tex, 'condJ', '%s', sci_tex(cond(J)));  texdef(tex, 'condJs', '%.1f', cond(Js));
texdef(tex, 'rateGN', '%.2f', rateGN);
texdef(tex, 'rhoGN', '%.3f', rho);
texdef(tex, 'Nst', '%d', nst);
tag = {'GN', 'DG', 'LM'};
for q = 1:3
    texdef(tex, ['pct' tag{q}], '%.1f', pct(q));
    texdef(tex, ['med' tag{q}], '%s', sprintf('%g (%g--%g)', qIt([2 1 3], q)));
    texdef(tex, ['call' tag{q}], '%s', sprintf('%g (%g--%g)', qCl([2 1 3], q)));
    texdef(tex, ['row' tag{q}], '%s', strtrim(sprintf('& %.1f ', pT(q, :))));
end
tag = {'GN', 'DG', 'LM', 'GD'};
for q = 1:4
    texdef(tex, ['six' tag{q}], '%d', six(q));
    texdef(tex, ['ncall' tag{q}], '%d', calls(q));
end
texdef(tex, 'itDG', '%d', iDG.iter);  texdef(tex, 'itGD', '%d', iGD.iter);
texdef(tex, 'limDG', '%.1f', limDG);  texdef(tex, 'KfailDG', '%.0f', median(KDG));
texdef(tex, 'LMworst', '%.1f', min(pT(3, :)));
texdef(tex, 'nLMfail', '%d', sum(~okLM(:)));
texdef(tex, 'Kcuta', '%.0f', Kcut(1));  texdef(tex, 'Kcutb', '%.0f', Kcut(2));
texdef(tex, 'Kcutc', '%.0f', Kcut(3));
texdef(tex, 'pctFlat', '%.1f', 100 * mean(flatGN(:)));
texdef(tex, 'pctBlow', '%.1f', 100 * mean(blowGN(:)));
texdef(tex, 'Pmean', '%.1f', mean(P));
texdef(tex, 'KTr', '%.1f', bTr(1));
texdef(tex, 'rmseLog', '%.2f', rmseLog);  texdef(tex, 'rmseExp', '%.2f', rmseExp);
texdef(tex, 'eLog', '%+.1f', eLog25);   texdef(tex, 'eExp', '%+.1f', eExp25);
texdef(tex, 'rExp', '%.4f', pE(1));
texdef(tex, 'ProjA', '%.1f', proj(1));  texdef(tex, 'ProjB', '%.1f', proj(2));
texdef(tex, 'ProjC', '%.1f', proj(3));
fclose(tex);

%% Figures ----------------------------------------------------------------
% Figure 1: data, fits and residuals
f1 = figure('Color', 'w', 'Position', [100 100 900 340]);
subplot(1, 2, 1);
tt = (0:0.25:115)';
plot(year, P, 'k.', 'MarkerSize', 10); hold on;
plot(yr0 + tt, model(bstar, tt), '-', 'Color', col(1,:), 'LineWidth', 1.5);
plot(yr0 + tt, model(bTr, tt), '--', 'Color', col(3,:), 'LineWidth', 1.2);
tE = (0:0.25:70)';
plot(yr0 + tE, exp(polyval(pE, tE)), ':', 'Color', col(2,:), 'LineWidth', 1.5);
plot([yr0 yr0 + tt(end)], bstar(1) * [1 1], '-', 'Color', col(4,:));
yl = ylim;  plot([ysplit ysplit] + 0.5, yl, ':', 'Color', col(4,:));
grid on; box on; xlim([yr0 yr0 + tt(end)]);
xlabel('Year'); ylabel('Population (millions)');
legend({'World Bank data', 'Logistic, fit 1960-2025', 'Logistic, fit 1960-2010', ...
        'Exponential, fit 1960-2010', 'Carrying capacity K'}, 'Location', 'southeast', 'FontSize', 7);
title('(a) Data and fitted models');
subplot(1, 2, 2);
bar(year, P - f, 'FaceColor', col(1,:), 'EdgeColor', 'none'); grid on; box on;
xlabel('Year'); ylabel('Residual (millions)'); xlim([yr0 - 1, year(end) + 1]);
title('(b) Residuals of the full logistic fit');
save_fig(f1, 'fig1_fit');

% Figure 2: convergence history and basin of convergence
% (the last LM iterate is beta* itself, so its zero error is not plotted)
f2 = figure('Color', 'w', 'Position', [100 100 900 360]);
subplot(1, 2, 1);
semilogy(0:numel(eGN)-1, max(eGN, 1e-16), '-o', 'Color', col(1,:), 'LineWidth', 1.2, ...
         'MarkerFaceColor', 'w'); hold on;
semilogy(0:numel(eLM)-2, eLM(1:end-1), '-s', 'Color', col(2,:), 'LineWidth', 1.2, ...
         'MarkerFaceColor', col(2,:));
semilogy(0:30, eGD(1:31), '-', 'Color', col(5,:), 'LineWidth', 1.5);
grid on; box on; xlim([0 30]); ylim([1e-13 1]); set(gca, 'YTick', 10.^(-12:3:0));
xlabel('Iteration k'); ylabel('max_i |\beta_k(i) - \beta^*(i)| / |\beta^*(i)|');
legend({'Gauss-Newton', 'Levenberg-Marquardt', 'Gradient descent'}, 'Location', 'southeast');
title('(a) Error history from \beta_0');
subplot(1, 2, 2);
% 1 = all methods, 2 = damped GN and LM, 3 = LM only, 4 = LM fails
mp = 4 * ones(nr, nK);  mp(okLM) = 3;  mp(okLM & okDG) = 2;  mp(okLM & okDG & okGN) = 1;
imagesc(K0s, log10(r0s), mp, [1 4]); set(gca, 'YDir', 'normal'); hold on;
colormap(gca, [col(3,:); 0.55 0.78 0.92; col(2,:); 0.15 0.15 0.15]);
plot(bstar(1), log10(bstar(2)), 'kp', 'MarkerFaceColor', 'y', 'MarkerSize', 12);
cb = colorbar;  tk = [1.375 2.125 2.875 3.625];
lab = {'all three', 'GN fails', 'LM only', 'LM fails'};
if exist('OCTAVE_VERSION', 'builtin')
    set(cb, 'YTick', tk, 'YTickLabel', lab);
else
    set(cb, 'Ticks', tk, 'TickLabels', lab);
end
xlabel('Starting K_0 (millions)'); ylabel('log_{10} of starting r_0');
title('(b) Methods that reach \beta^*');
save_fig(f2, 'fig2_convergence');

fprintf('\nDone. See results/ and figures/.\n');
