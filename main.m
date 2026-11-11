clc
close all
clearvars
% Paths
addpath(genpath('mcmcstat-master'));
addpath(genpath('functions'));
% Settings
cfg.errTol      = 0.1;        % max allowed numerical integration error
cfg.rowStep     = 100;         % use every n-th row of the data
cfg.nsimu       = 15000;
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
A = A([1:17, 19:end],:);
% A = A(500,:);
lambda  = linspace(0.956, 1.702, 128); % [um]

t = [0 950 3500 8000];
rows = t + 1;
labels = {'t_0', 't_{950}', 't_{3500}', 't_{8000}'};

w = 7.5;      % PDF width in cm
h = 5.0;      % PDF height in cm
fontSize = 9; % Axis and legend text in points

if ~isfolder('figs')
    mkdir('figs');
end

%% Absorbance over time
f = figure('Units', 'centimeters', 'Position', [2 2 w h], ...
    'Color', 'white');
ax = axes(f);

y = A(:,1);
plot(ax, 0:numel(y)-1, y, 'LineWidth', 1);
hold(ax, 'on');

markers = gobjects(size(t));
for k = 1:numel(t)
    markers(k) = plot(ax, t(k), y(rows(k)), 'o', ...
        'MarkerSize', 4, 'MarkerFaceColor', 'auto', 'LineWidth', 0.5);
end

grid(ax, 'on');
xlabel(ax, 'Time (t)');
ylabel(ax, 'Absorbance');
lgd = legend(ax, markers, labels, 'Location', 'best');
hold(ax, 'off');
padDataLimits(ax, 0:numel(y)-1, y);
exportReportPlot(f, ax, lgd, 'figs/one_wvl_time.pdf', w, h, fontSize);

% Spectra at the same four time points
f = figure('Units', 'centimeters', 'Position', [2 2 w h], ...
    'Color', 'white');
ax = axes(f);

curves = plot(ax, lambda(:), A(rows,:).', 'LineWidth', 1);
grid(ax, 'on');
xlabel(ax, 'Wavelength (\mum)');
ylabel(ax, 'Absorbance');
lgd = legend(ax, curves, labels, 'Location', 'best');
padDataLimits(ax, lambda, A(rows,:));
exportReportPlot(f, ax, lgd, 'figs/rawAbsorbance.pdf', w, h, fontSize);
%% Mie extinction and scattering
qExt  = miegrid800.Q_ext(end, :);
qScaF = miegrid800.Q_scaF(end, :);
x = miegrid800.radius;  % Same sample indices as plot(qExt)

f = figure('Units', 'centimeters', 'Position', [2 2 w h], ...
    'Color', 'white');
ax = axes(f);

pExt = plot(ax, x, qExt, 'LineWidth', 1);
hold(ax, 'on');
pSca = plot(ax, x, qScaF, 'LineWidth', 1);
hold(ax, 'off');

grid(ax, 'on');
xlabel(ax, 'Sample index');
ylabel(ax, 'Efficiency factor Q');
lgd = legend(ax, [pExt pSca], {'Q_{ext}', 'Q_{scaF}'}, ...
    'Location', 'best');

padDataLimits(ax, x, [qExt; qScaF]);
exportReportPlot(f, ax, lgd, 'figs/miegrid800.pdf', w, h, fontSize);
%% Preallocate
tn  = size(A, 1);
wvln = numel(lambda);
nr  = numel(miegrid800.radius);
nKeep = numel(cfg.burnin+1:cfg.thin:cfg.nsimu+1);   % thinned samples per row
ALL_mu1      = NaN(tn, 1);
ALL_I0       = NaN(tn, 1);
ALL_sigma1   = NaN(tn, 1);
ALL_baseline = NaN(tn, 1);
ALL_covnoise = NaN(tn, 1);
ALL_I        = NaN(tn, wvln);
ALL_N        = NaN(tn, nr);
ALL_numerror = NaN(tn, 1);
ALL_accept   = NaN(tn, 1);       % MCMC acceptance rate
ALL_status   = repmat({'pending'}, tn, 1);
mu_chains    = NaN(nKeep, tn);

%% Common data and model structures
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

%% Main loop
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
        {'Baseline', 0, -3, 10};
        {'covNoise', log(0.5), log(1e-6), log(1)};
    };
    options.qcov = [0.01, 0.01, 0.01, 0.01, 0.01].^2;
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
    ALL_mu1(j)      = thetaHat(1);
    ALL_sigma1(j)   = thetaHat(2);
    ALL_I0(j)       = thetaHat(3);
    ALL_baseline(j) = thetaHat(4);
    All_covnoise(j) = thetaHat(5);
    ALL_I(j, :)     = Intensity(:)';
    ALL_N(j, :)     = N(:)';
    ALL_numerror(j) = numerror;
    ALL_status{j}   = 'ok';
    mu_chains(1:size(C, 1), j) = C(:, 1);
    if isfield(results, 'rejected')
        ALL_accept(j) = 1 - results.rejected;
    end
    % Progress
    elapsed = toc(tStart);
    fprintf('Row %d/%d | mu1 = %.3f, sigma = %.3f, I0 = %.3f, Baseline = %.3f, CovNoise = %.3f | numErr = %.2e | accept = %.2f | ETA %.1f min\n', ...
        j, tn, thetaHat(1), thetaHat(2), thetaHat(3), thetaHat(4), exp(thetaHat(5)), numerror, ALL_accept(j), elapsed / j * (tn - j) / 60);
end

I_rmse = rmse(A, ALL_I)
ALL_rmse(j) = sqrt(mean((data.ydata(:,2) - Intensity(:)).^2));
%%
% Row order represents acquisition order.
nSpectra = size(ALL_I, 1);
spectrumIndex = (2:10:nSpectra).';
spectralRows = 1:5:nSpectra;

% Use the same color for a given spectrum in every panel.
timeColors = flipud(parula(256));
timeLimits = [1, max(2, nSpectra)];
colorIndex = 1 + round(255 * (0:nSpectra-1) / (timeLimits(2) - 1));
rowColors = timeColors(colorIndex, :);

fig = figure('Name', 'MCMC fit summaries', 'Color', 'w');
layout = tiledlayout(fig, 3, 3, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
colormap(fig, timeColors);

% Summary plots. The gray line connects successive points.
values = {ALL_mu1(spectrumIndex, 1), ...
          ALL_sigma1(spectrumIndex, 1), ...
          ALL_I0(spectrumIndex, 1), ...
          ALL_baseline(spectrumIndex, 1), ...
          exp(All_covnoise(1, spectrumIndex))};
titles = {'Median particle radius', 'Lognormal width', ...
          'Mie contribution I_0', 'Fitted baseline', 'Residual noise'};
yLabels = {'Radius (\mum)', 'Log-radius standard deviation', ...
           'I_0', 'Absorbance offset', 'Standard deviation (absorbance)'};

for k = 1:numel(values)
    ax = nexttile(layout);
    plot(ax, spectrumIndex, values{k}(:), '-', 'Color', [0.8 0.8 0.8]);
    hold(ax, 'on');
    scatter(ax, spectrumIndex, values{k}(:), 30, spectrumIndex, 'filled');
    caxis(ax, timeLimits);
    title(ax, titles{k});
    xlabel(ax, 'Spectrum index');
    ylabel(ax, yLabels{k});
    grid(ax, 'on');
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
    plot(ax, lambda(:), (A(j, :) - ALL_I(j, :)).', ...
        'Color', rowColors(j, :));
end
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
title(ax, 'Residual spectra (A - I)');
xlabel(ax, 'Wavelength (\mum)');
ylabel(ax, 'Absorbance residual');
grid(ax, 'on');

% One shared colorbar gives the acquisition order for all panels.
caxis(ax, timeLimits);
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = 'Spectrum index (early to late)';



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