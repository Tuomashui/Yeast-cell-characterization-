clc
close all
clearvars
% Paths
addpath(genpath('mcmcstat-master'));
addpath(genpath('functions'));
% Settings
cfg.errTol      = 0.1;        % max allowed numerical integration error
cfg.rowStep     = 100;         % use every n-th row of the data
cfg.nsimu       = 25000;
cfg.burnin      = 3500;
cfg.thin        = 10;

%rng(cfg.seed);
% Load data with checks
files.turbo = fullfile('DATA', 'heinakuu25Turbot.mat');
heinaturbo = load(files.turbo);
temp = load('DATA/2026/mie_grid800.mat');
miegrid800 = temp.mie;


assert(isfield(heinaturbo, 'heinaturboABS'), 'Variable heinaturboABS not found.');
A = heinaturbo.heinaturboABS(1:10001, :);
%A = normalize(A,1,"range");
A = A(1:250:10000,:);
%A = A + abs(min(min(A)));
lambda  = linspace(0.956, 1.702, 128); % [um]

%% Synthetic recovery experiment
rng(42);

tn = 6;
t = (1:tn).';

% Match integral_fun and the MCMC params exactly:
% [mu, sigma, I0, baseline, logSigmaN]
thetaTrue = [
    linspace(2, 4, tn).', ...
    repmat(0.15, tn, 1), ...
    repmat(0.10, tn, 1), ...
    repmat(0.10, tn, 1), ...
    repmat(log(0.01), tn, 1)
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
        {'mu',  3, 1, 25};
        {'sigma', 0.05, 0.001, 1};
        {'I0', 0.1, 0, 1};
        {'Baseline', 0, 0, 3};
        {'covNoise', log(0.5), log(1e-6), log(1)};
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
    [Intensity, N, numerror] = integral_fun(data, thetaHat);
    % Store
    All_params(1, j) = thetaHat(1);
    All_params(2,j) = thetaHat(2);
    All_params(3,j) = thetaHat(3);
    All_params(4,j) = thetaHat(4);
    All_params(5,j) = thetaHat(5);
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
        j, tn, thetaHat(1), thetaHat(2), thetaHat(3), thetaHat(4), exp(thetaHat(5)), numerror, All_params(7,j), elapsed / j * (tn - j) / 60);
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
timeLimits = [t(1), t(end)];
colorIndex = 1 + round(255 * (t - t(1)) / (t(end) - t(1)));
rowColors = timeColors(colorIndex, :);

fig = figure('Name', 'MCMC fit summaries', 'Color', 'w');
layout = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
colormap(fig, timeColors);

% Display order: radius, width, I0, baseline, noise SD.
plotColumns = [1, 3, 2, 5, 4];
titles = {'Median particle radius', 'Lognormal width', ...
          'Mie contribution I_0', 'Fitted baseline', 'Residual noise'};
yLabels = {'Radius (\mum)', 'Log-radius standard deviation', ...
           'I_0', 'Absorbance offset', 'Standard deviation (absorbance)'};

for k = 1:numel(plotColumns)
    col = plotColumns(k);
    observed = paramObs(:, col);
    interpolated = gp_params(:, col);

    if col == 5
        observed = exp(observed);
        interpolated = exp(interpolated);
    end

    ax = nexttile(layout);
    plot(ax, tFine, interpolated, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.4, 'DisplayName', 'GP trend');
    hold(ax, 'on');
    scatter(ax, t, observed, 36, t, 'filled', 'DisplayName', 'MCMC estimates');

    clim(ax, timeLimits);
    xlim(ax, timeLimits);
    title(ax, titles{k});
    xlabel(ax, 'Spectrum index');
    ylabel(ax, yLabels{k});
    grid(ax, 'on');

    if k == 1
        legend(ax, 'Location', 'best');
    end
end

ax = nexttile(layout);
hold(ax, 'on');
radiusColumns = 1:min(200, numel(data.radius));
for j = 1:nSpectra
    plot(ax, data.radius(radiusColumns), ALL_N(j, radiusColumns), ...
        'Color', rowColors(j, :));
end
title(ax, 'Inferred particle radius distributions');
xlabel(ax, 'Particle radius (\mum)');
ylabel(ax, 'Number-weighted probability density (\mum^{-1})');
grid(ax, 'on');

ax = nexttile(layout);
hold(ax, 'on');
for j = spectralRows
    plot(ax, lambda(:), A(j, :).', '-', 'Color', rowColors(j, :));
    plot(ax, lambda(:), ALL_I(j, :).', '--', 'Color', rowColors(j, :));
end
title(ax, 'Measured (solid) and fitted (dashed)');
xlabel(ax, 'Wavelength (\mum)');
ylabel(ax, 'Absorbance');
grid(ax, 'on');

ax = nexttile(layout);
hold(ax, 'on');
for j = spectralRows
    plot(ax, lambda(:), (A(j, :) - ALL_I(j, :)).', 'Color', rowColors(j, :));
end
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
title(ax, 'Residual spectra (A - I)');
xlabel(ax, 'Wavelength (\mum)');
ylabel(ax, 'Absorbance residual');
grid(ax, 'on');

% One shared colorbar gives the acquisition order for all panels.
clim(ax, timeLimits);
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = 'Spectrum index (early to late)';

%% Compare recovered parameters with the truth
% Synthetic recovery plots
% Parameter order: [mu, sigma, I0, baseline, logSigmaN]

t = (1:size(A, 1)).';
paramObs = All_params(1:5, :).';
nSpectra = numel(t);

names = {'Median particle radius', 'Lognormal width', ...
         'Mie contribution I_0', 'Baseline', 'Noise standard deviation'};

yLabels = {'Radius (\mum)', 'Log-radius standard deviation', ...
           'I_0', 'Absorbance offset', 'Standard deviation (absorbance)'};

% True parameters versus MCMC estimates
f = figure('Name', 'Synthetic parameter recovery', 'Color', 'w');
tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for p = 1:5
    truth = thetaTrue(:, p);
    estimate = paramObs(:, p);

    if p == 5
        truth = exp(truth);
        estimate = exp(estimate);
    end

    ax = nexttile;
    plot(ax, t, truth, 'k-o', 'LineWidth', 1.4, ...
        'DisplayName', 'True value');
    hold(ax, 'on');
    plot(ax, t, estimate, 'r--s', 'LineWidth', 1.2, ...
        'DisplayName', 'MCMC estimate');

    title(ax, names{p});
    xlabel(ax, 'Synthetic spectrum index');
    ylabel(ax, yLabels{p});
    xticks(ax, t);
    grid(ax, 'on');
    legend(ax, 'Location', 'best');
end

ax = nexttile;
plot(ax, t, All_params(7, :).', 'o-', 'LineWidth', 1.2);
title(ax, 'MCMC acceptance');
xlabel(ax, 'Synthetic spectrum index');
ylabel(ax, 'Acceptance rate');
xticks(ax, t);
ylim(ax, [0 1]);
grid(ax, 'on');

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
layout = tiledlayout(f, 2, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
colormap(f, timeColors);

ax = nexttile(layout);
hold(ax, 'on');
for j = 1:nSpectra
    plot(ax, lambda(:), A(j,:).', '.', ...
        'Color', rowColors(j,:));
    plot(ax, lambda(:), Aclean(j,:).', '-', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
    plot(ax, lambda(:), ALL_I(j,:).', '--', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
end

% Legend handles describe line styles independently of time colour.
markers = [
    plot(ax, NaN, NaN, 'k.')
    plot(ax, NaN, NaN, 'k-', 'LineWidth', 1.2)
    plot(ax, NaN, NaN, 'k--', 'LineWidth', 1.2)
];
legend(ax, markers, {'Synthetic observations', ...
    'Noise-free truth', 'MCMC prediction'}, 'Location', 'best');
title(ax, 'Synthetic and fitted spectra');
xlabel(ax, 'Wavelength (\mum)');
ylabel(ax, 'Absorbance');
grid(ax, 'on');

ax = nexttile(layout);
hold(ax, 'on');
for j = 1:nSpectra
    plot(ax, lambda(:), (A(j,:) - ALL_I(j,:)).', ...
        'Color', rowColors(j,:), 'LineWidth', 1);
end
yline(ax, 0, 'k:');
title(ax, 'Observation minus MCMC prediction');
xlabel(ax, 'Wavelength (\mum)');
ylabel(ax, 'Absorbance residual');
grid(ax, 'on');

ax = nexttile(layout);
hold(ax, 'on');
for j = 1:nSpectra
    plot(ax, r, Ntrue(j,:), '-', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
    plot(ax, r, ALL_N(j,:), '--', ...
        'Color', rowColors(j,:), 'LineWidth', 1.2);
end
markers = [
    plot(ax, NaN, NaN, 'k-', 'LineWidth', 1.2)
    plot(ax, NaN, NaN, 'k--', 'LineWidth', 1.2)
];
legend(ax, markers, {'True distribution', 'Estimated distribution'}, ...
    'Location', 'best');
title(ax, 'Cell radius distributions');
xlabel(ax, 'Radius (\mum)');
ylabel(ax, 'Number probability density (\mum^{-1})');
grid(ax, 'on');

ax = nexttile(layout);
ALL_rmse = sqrt(mean((A - ALL_I).^2, 2));
plot(ax, t, ALL_rmse, 'o-', 'LineWidth', 1.2);
hold(ax, 'on');
plot(ax, t, exp(thetaTrue(:,5)), 'k--', 'LineWidth', 1.2);
legend(ax, 'Fit RMSE', 'True noise SD', 'Location', 'best');
title(ax, 'Fit error and simulated noise');
xlabel(ax, 'Synthetic spectrum index');
ylabel(ax, 'Absorbance units');
xticks(ax, t);
grid(ax, 'on');

clim(ax, timeLimits);
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = 'Synthetic spectrum index';
cb.Ticks = t;

% Retained median-radius chain for the final spectrum
f = figure('Name', 'Final spectrum radius chain', 'Color', 'w');
ax = axes(f);
plot(ax, C(:,1), 'LineWidth', 0.7);
hold(ax, 'on');
yline(ax, thetaTrue(end,1), 'r--', 'True median radius', ...
    'LineWidth', 1.2);
xlabel(ax, 'Retained sample index');
ylabel(ax, 'Median radius (\mum)');
title(ax, 'Final spectrum: retained MCMC samples');
grid(ax, 'on');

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