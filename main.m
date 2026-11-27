clc
close all
clearvars
% Paths
addpath(genpath('mcmcstat-master'));
addpath(genpath('functions'));
% Settings
cfg.errTol      = 0.1;        % max allowed numerical integration error
cfg.rowStep     = 50;         % use every n-th row of the data
cfg.nsimu       = 15000;
cfg.burnin      = 3500;
cfg.thin        = 5;

%rng(cfg.seed);
% Load data with checks
files.turbo = fullfile('DATA', 'heinakuu25Turbot.mat');
heinaturbo = load(files.turbo);
temp = load('DATA/2026/mie_grid800.mat');
miegrid800 = temp.mie;


assert(isfield(heinaturbo, 'heinaturboABS'), 'Variable heinaturboABS not found.');
A = heinaturbo.heinaturboABS(1:10001, :);
%A = normalize(A,1,"range");
A = abs(min(min(A)));
%A = A + abs(min(min(A)));
lambda  = linspace(0.956, 1.702, 128); % [um]

%% Synthetic recovery experiment
tn = 10;
t = (1:tn).';

% Match integral_fun and the MCMC params exactly:
% [mu, sigma, I0, baseline, logSigmaN]
thetaTrue = [
    linspace(log(1), log(7), tn).', ... %mu
    repmat(0.15, tn, 1), ... %sigma
    repmat(0.2, tn, 1), ... %I0
    repmat(0.15, tn, 1), ... %bsln
    repmat(log(0.15), tn, 1) %covnoise
];

Aclean = zeros(tn, size(miegrid800.Q_ext, 1));
A = zeros(size(Aclean));

for j = 1:tn
    [I, ~, numerror] = integral_fun(miegrid800, thetaTrue(j,:));

    if any(~isfinite(I(:))) || ~isfinite(numerror) || numerror > 0.05
        error('Invalid synthetic spectrum %d. PDF error = %.3g', ...
            j, numerror);
    end

    Aclean(j,:) = I(:).';
    A(j,:) = Aclean(j,:) ...
        + exp(thetaTrue(j,5)) * randn(1, size(Aclean,2));
end
%% Preallocate
tn  = size(A, 1);
wvln = numel(lambda);
nr  = numel(miegrid800.radius);
nKeep = numel(cfg.burnin+1:cfg.thin:cfg.nsimu+1);   % thinned samples per row
All_params = NaN(7, tn);
posteriorLimits = NaN(2, 5, tn);
ALL_I        = NaN(tn, wvln);
ALL_N        = NaN(tn, nr);
ALL_status   = repmat({'pending'}, tn, 1);
mu_chains    = NaN(nKeep, tn);

% Common data and model structures
fields = fieldnames(miegrid800);
for k = 1:numel(fields)
    name = fields{k};
    if ~isstruct(miegrid800.(name))
        data.(name) = miegrid800.(name);
    end
end
data.xdata = 1;
model.ssfun = @mie_ssfun; % must return Inf when integral_fun reports isValid = false
model.modelfun = @modelfun;
options.updatesigma = 0;
options.nsimu      = cfg.nsimu;
options.method     = 'dram';
options.verbosity  = 0;
options.burnintime = cfg.burnin;
options.waitbar    = 0;

theta_prev = []; % warm start from the previous row
tStart = tic;

% Main loop
for j = 1:tn
    data.ydata = [lambda', A(j, :)'];
    % A row 400
    %  BestOnGrid             3.6133             0.005          0.11835    -1.6926     0.073561
    %Row 1/1 | mu1 = 3.605, sigma = 0.036, I0 = 0.123, Baseline = -1.748, CovNoise = 0.076 | numErr = 4.44e-16 | accept = 0.48 | ETA 0.0 min
    %I_rmse = 0.0740

    % SeparatedRadius        6.2866              0.05         0.072079    -3.7608     0.076019
    % Row 1/1 | mu1 = 6.232, sigma = 0.076, I0 = 0.080, Baseline = -4.103, CovNoise = 0.072 | numErr = 0.00e+00 | accept = 0.35 | ETA 0.0 min
    %I_rmse = 0.0695

    params = {
        {'mu',  log(1), log(0.5), log(25)};
        {'sigma', 0.15, 0.001, 1};
        {'I0', 0.2, 0, 1};
        {'Baseline', 0.15, 0, 5};
        {'covNoise', log(0.15), log(1e-6), log(1)};
    };
    options.qcov = [0.005, 0.005, 0.005, 0.005, 0.005].^2;
    % Run MCMC
    [results, chain] = mcmcrun(model, data, params, options);
    % Post-process chain
    idx = (cfg.burnin + 1):cfg.thin:size(chain, 1);
    C = chain(idx, :);
    if isempty(C) || any(~isfinite(C(:)))
        error('Chain is empty or contains non-finite values.');
    end
    thetaHat = median(C, 1);
    % Store credible limits on the same scale as All_params.
    limits = prctile(C, [2.5 97.5], 1);
    limits(:, [1, 5]) = exp(limits(:, [1, 5]));
    posteriorLimits(:, :, j) = limits;
    [Intensity, N, numerror] = integral_fun(data, thetaHat);
    % Store
    All_params(1, j) = exp(thetaHat(1));
    All_params(2,j) = thetaHat(2);
    All_params(3,j) = thetaHat(3);
    All_params(4,j) = thetaHat(4);
    All_params(5,j) = exp(thetaHat(5));
    All_params(6,j) = numerror;
    ALL_I(j, :)     = Intensity(:)';
    ALL_N(j, :)     = N(:)';

    ALL_status{j}   = 'ok';
    mu_chains(1:size(C, 1), j) = C(:, 1);
    if isfield(results, 'rejected')
        All_params(7,j) = 1 - results.rejected;
    end
    % Progress
    elapsed = toc(tStart);
    fprintf('Row %d/%d | mu1 = %.3f, sigma = %.3f, I0 = %.3f, Baseline = %.3f, CovNoise = %.3f | numErr = %.2e | accept = %.2f | ETA %.1f min\n', ...
        j, tn, exp(thetaHat(1)), thetaHat(2), thetaHat(3), thetaHat(4), exp(thetaHat(5)), numerror, All_params(7,j), elapsed / j * (tn - j) / 60);
end

I_rmse = rmse(A, ALL_I);
ALL_rmse(j) = sqrt(mean((data.ydata(:,2) - Intensity(:)).^2));
%%
% One row per original spectrum, one column per fitted parameter.
paramObs = All_params(1:5, :).';
nSpectra = size(paramObs, 1);
t = (1:nSpectra).';
spectralRows = 1:nSpectra;

assert(size(A, 1) == nSpectra && size(ALL_I, 1) == nSpectra ...
    && size(ALL_N, 1) == nSpectra, ...
    'All_params, A, ALL_I, and ALL_N must describe the same spectra.');

[gp_params, ~, tFine] = gp_fun_t(paramObs, t, 200);

% Early spectra are yellow and late spectra are dark blue.
timeColors = flipud(parula(256));
timeLimits = [1, max(2, nSpectra)];
colorIndex = 1 + round(255 * (t - t(1)) / (timeLimits(2) - timeLimits(1)));
rowColors = timeColors(colorIndex, :);

fig = figure('Name', 'MCMC fit summaries', 'Color', 'w');
colormap(fig, timeColors);

% Display order: radius, width, I0, baseline, noise SD.
plotColumns = [1, 2, 3, 4, 5];
titles = {'Median particle radius', 'Lognormal width', ...
          'Mie contribution I_0', 'Fitted baseline', 'Residual noise'};
yLabels = {'Radius (\mum)', 'Log-radius standard deviation', ...
           'I_0', 'Absorbance offset', 'Standard deviation (absorbance)'};

for k = 1:numel(plotColumns)
    col = plotColumns(k);
    observed = paramObs(:, col);
    interpolated = gp_params(:, col);

    subplot(3, 3, k);
    plot(tFine, interpolated, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.4, 'DisplayName', 'GP trend');
    hold('on');
    scatter(t, observed, 36, t, 'filled', 'DisplayName', 'MCMC estimates');

    clim(timeLimits);
    xlim(timeLimits);
    title(titles{k});
    xlabel('Spectrum index');
    ylabel(yLabels{k});
    grid('on');

    if k == 1
        legend('Location', 'best');
    end
end

subplot(3, 3, 6);
hold('on');
radiusColumns = 1:min(200, numel(data.radius));
for j = 1:nSpectra
    plot(data.radius(radiusColumns), ALL_N(j, radiusColumns), ...
        'Color', rowColors(j, :));
end
title('Inferred particle radius distributions');
xlabel('Particle radius (\mum)');
ylabel('Number-weighted probability density (\mum^{-1})');
grid('on');

subplot(3, 3, 7);
hold('on');
for j = spectralRows
    plot(lambda(:), A(j, :).', '-', 'Color', rowColors(j, :));
    plot(lambda(:), ALL_I(j, :).', '--', 'Color', rowColors(j, :));
end
title('Measured (solid) and fitted (dashed)');
xlabel('Wavelength (\mum)');
ylabel('Absorbance');
grid('on');

subplot(3, 3, 8);
hold('on');
for j = spectralRows
    plot(lambda(:), (A(j, :) - ALL_I(j, :)).', 'Color', rowColors(j, :));
end
yline(0, ':', 'Color', [0.5 0.5 0.5]);
title('Residual spectra (A - I)');
xlabel('Wavelength (\mum)');
ylabel('Absorbance residual');
grid('on');

% One shared colorbar gives the acquisition order for all panels.
clim(timeLimits);
cb = colorbar('eastoutside');
cb.Label.String = 'Spectrum index (early to late)';

%% Compare recovered parameters with the truth
% Synthetic recovery plots
% Plotting order: [median radius, lognormal width, I0, baseline, noise SD]

t = (1:size(A, 1)).';
paramObs = All_params(1:5, :).';
nSpectra = numel(t);
truthOnPlotScale = thetaTrue;
truthOnPlotScale(:, [1, 5]) = exp(thetaTrue(:, [1, 5]));

names = {'Median particle radius', 'Lognormal width', ...
         'Mie contribution I_0', 'Baseline', 'Noise standard deviation'};

yLabels = {'Radius (\mum)', 'Log-radius standard deviation', ...
           'I_0', 'Absorbance offset', 'Standard deviation (absorbance)'};

% Thesis figures from the synthetic recovery experiment
reportDir = fullfile(fileparts(mfilename('fullpath')), 'results_figures');
if ~isfolder(reportDir)
    mkdir(reportDir);
end

% True parameters versus MCMC estimates
f = figure('Name', 'Synthetic parameter recovery', 'Color', 'w');

for p = 1:5
    truth = truthOnPlotScale(:, p);
    estimate = paramObs(:, p);
    lower = reshape(posteriorLimits(1, p, :), [], 1);
    upper = reshape(posteriorLimits(2, p, :), [], 1);

    subplot(2, 3, p);
    plot(t, truth, 'k-o', 'LineWidth', 1.4, ...
        'DisplayName', 'True value');
    hold('on');
    plot([t, t].', [lower, upper].', 'r-', 'LineWidth', 1, ...
        'HandleVisibility', 'off');
    plot(NaN, NaN, 'r-', 'DisplayName', '95% credible interval');
    plot(t, estimate, 'r--s', 'LineWidth', 1.2, ...
        'DisplayName', 'MCMC estimate');

    title(names{p});
    xlabel('Synthetic spectrum index');
    ylabel(yLabels{p});
    xticks(t);
    grid('on');
    legend('Location', 'best');
end

exportReportPlot(f, findall(f, 'Type', 'axes'), ...
    findall(f, 'Type', 'legend'), ...
    fullfile(reportDir, 'synthetic_parameter_recovery.pdf'), 18, 12, 9);

subplot(2, 3, 6);
plot(t, All_params(7, :).', 'o-', 'LineWidth', 1.2);
title('MCMC acceptance');
xlabel('Synthetic spectrum index');
ylabel('Acceptance rate');
xticks(t);
ylim([0 1]);
grid('on');

exportReportPlot(f, findall(f, 'Type', 'axes'), ...
    findall(f, 'Type', 'legend'), ...
    fullfile(reportDir, 'synthetic_parameter_diagnostics.pdf'), 18, 12, 9);

% Spectra, residuals, size distributions and RMSE
timeColors = flipud(parula(256));
timeLimits = [1, max(2, nSpectra)];
colorIndex = 1 + round(255 * (t - 1) / (timeLimits(2) - 1));
rowColors = timeColors(colorIndex, :);

r = data.radius(:).';
Ntrue = zeros(nSpectra, numel(r));

for j = 1:nSpectra
    [~, Ntrue(j,:), ~] = integral_fun(data, thetaTrue(j,:));
end

f = figure('Name', 'Synthetic spectra recovery', 'Color', 'w');
colormap(f, timeColors);

subplot(2, 2, 1);
plotRecoverySpectra(lambda, A, Aclean, ALL_I, rowColors);

subplot(2, 2, 2);
plotRecoveryResiduals(lambda, A - ALL_I, rowColors);

subplot(2, 2, 3);
plotRecoveryDistributions(r, Ntrue, ALL_N, rowColors);

subplot(2, 2, 4);
ALL_rmse = sqrt(mean((A - ALL_I).^2, 2));
plot(t, ALL_rmse, 'o-', 'LineWidth', 1.2);
hold('on');
plot(t, truthOnPlotScale(:, 5), 'k--', 'LineWidth', 1.2);
legend('Fit RMSE', 'True noise SD', 'Location', 'best');
title('Fit error and simulated noise');
xlabel('Synthetic spectrum index');
ylabel('Absorbance units');
xticks(t);
grid('on');

clim(timeLimits);
cb = colorbar('eastoutside');
cb.Label.String = 'Synthetic spectrum index';
cb.Ticks = t;
cb.FontSize = 9;

exportReportPlot(f, findall(f, 'Type', 'axes'), ...
    findall(f, 'Type', 'legend'), ...
    fullfile(reportDir, 'synthetic_spectra_recovery.pdf'), 18, 12, 9);

% Export focused figures for the thesis. The combined figure above is useful
% for checking a run, including its RMSE summary.
f = figure('Name', 'Spectral fit and residuals', 'Color', 'w');
colormap(f, timeColors);
spectraAx = subplot(2, 1, 1);
plotRecoverySpectra(lambda, A, Aclean, ALL_I, rowColors);
title('(a) Synthetic spectra and fits');
xlabel('');
residualAx = subplot(2, 1, 2);
plotRecoveryResiduals(lambda, A - ALL_I, rowColors);
title('(b) Residuals');
linkaxes([spectraAx, residualAx], 'x');
addSpectrumColorbar(t, timeLimits);
spectraAx.Position(3) = residualAx.Position(3);
exportReportPlot(f, [spectraAx, residualAx], findall(f, 'Type', 'legend'), ...
    fullfile(reportDir, 'synthetic_spectral_fit.pdf'), 15, 12, 10);

f = figure('Name', 'Synthetic radius distributions', 'Color', 'w');
colormap(f, timeColors);
subplot(1, 1, 1);
plotRecoveryDistributions(r, Ntrue, ALL_N, rowColors);
addSpectrumColorbar(t, timeLimits);
exportReportPlot(f, gca, findall(f, 'Type', 'legend'), ...
    fullfile(reportDir, 'synthetic_radius_distributions.pdf'), 15, 9, 10);


% Retained median-radius chain for the final spectrum
f = figure('Name', 'Final spectrum radius chain', 'Color', 'w');
plot(exp(C(:, 1)), 'LineWidth', 0.7);
hold('on');
yline(truthOnPlotScale(end, 1), 'r--', 'True median radius', ...
    'LineWidth', 1.2);
xlabel('Retained sample index');
ylabel('Median radius (\mum)');
title('Final spectrum: retained MCMC samples');
grid('on');

%%
% Keep this helper at the end of the script
function exportReportPlot(f, ax, lgd, filename, w, h, fontSize)
set(ax,  'FontUnits', 'points', 'FontSize', fontSize);
set(lgd, 'FontUnits', 'points', 'FontSize', fontSize);

f.PaperUnits = 'centimeters';
f.PaperSize = [w h];
f.PaperPositionMode = 'manual';
f.PaperPosition = [0 0 w h];

drawnow;
print(f, filename, '-dpdf');
end


function padDataLimits(ax, x, y)
xlim(ax, paddedLimits(x, 0.02));
ylim(ax, paddedLimits(y, 0.05));
end

function limits = paddedLimits(values, fraction)
values = values(isfinite(values));
lo = min(values(:));
hi = max(values(:));
padding = fraction * (hi - lo);

if padding == 0
    padding = fraction * max(abs(lo), 1);
end

limits = [lo - padding, hi + padding];
end

function addSpectrumColorbar(t, timeLimits)
clim(timeLimits);
cb = colorbar('eastoutside');
cb.Label.String = 'Synthetic spectrum index';
cb.Ticks = t;
cb.FontSize = 10;
end

function plotRecoverySpectra(lambda, A, Aclean, ALL_I, rowColors)
hold('on');
for j = 1:size(rowColors, 1)
    plot(lambda(:), A(j,:).', '.', ...
        'Color', rowColors(j,:));
    plot(lambda(:), Aclean(j,:).', '-', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
    plot(lambda(:), ALL_I(j,:).', '--', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
end

% Legend handles describe line styles independently of time colour.
markers = [
    plot(NaN, NaN, 'k.')
    plot(NaN, NaN, 'k-', 'LineWidth', 1.2)
    plot(NaN, NaN, 'k--', 'LineWidth', 1.2)
];
legend(markers, {'Synthetic observations', ...
    'Noise-free truth', 'MCMC prediction'}, 'Location', 'best');
title('Synthetic and fitted spectra');
xlabel('Wavelength (\mum)');
ylabel('Absorbance');
grid('on');
end

function plotRecoveryResiduals(lambda, residual, rowColors)
hold('on');
for j = 1:size(rowColors, 1)
    plot(lambda(:), residual(j,:).', ...
        'Color', rowColors(j,:), 'LineWidth', 1);
end
yline(0, 'k:');
title('Observation minus MCMC prediction');
xlabel('Wavelength (\mum)');
ylabel('Absorbance residual');
grid('on');
end

function plotRecoveryDistributions(r, Ntrue, ALL_N, rowColors)
hold('on');
for j = 1:size(rowColors, 1)
    plot(r, Ntrue(j,:), '-', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
    plot(r, ALL_N(j,:), '--', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
end
markers = [
    plot(NaN, NaN, 'k-', 'LineWidth', 1.2)
    plot(NaN, NaN, 'k--', 'LineWidth', 1.2)
];
legend(markers, {'True distribution', 'Estimated distribution'}, ...
    'Location', 'best');
title('Cell radius distributions');
xlabel('Radius (\mum)');
ylabel('Number probability density (\mum^{-1})');
grid('on');
end

