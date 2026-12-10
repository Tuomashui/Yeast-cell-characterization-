clc
close all
clearvars

% Settings to edit
% Select acquisition rows (t) and which measured spectra to fit:
% "Raw", "Nonnegative", or "Both".
t = 1:500:8000;
dataToFit = "raw"; % nonnegative, both, raw
scriptDir = fileparts(mfilename('fullpath'));
repo = fileparts(scriptDir);
assert(isfolder(fullfile(repo, 'DATA')), ...
    'DATA folder not found at the project root: %s', fullfile(repo, 'DATA'));
addpath(scriptDir);
addpath(genpath(fullfile(repo, 'mcmcstat-master')));
addpath(genpath(fullfile(repo, 'functions')));

%% MCMC settings
cfg.nsimu = 15000;
cfg.burnin = 4500;
cfg.thin = 5;
n = numel(t);

% Load measured spectra and Mie grid
files.turbo = fullfile(repo, 'DATA', 'heinakuu25Turbot.mat');
heinaturbo = load(files.turbo, 'heinaturboABS');
temp = load(fullfile(repo, 'DATA', '2026', 'mie_grid800.mat'), 'mie');
miegrid800 = temp.mie;
data = miegrid800;
data.minRadius = 0.5;
data.xdata = 1;
lambda = data.lambda(:).';

allRaw = double(heinaturbo.heinaturboABS(t, :));
shift = abs(min(heinaturbo.heinaturboABS(:)));
allNonnegative = allRaw + shift;

switch lower(dataToFit)
    case "raw"
        A = allRaw;
        names = "Raw";
    case "nonnegative"
        A = allNonnegative;
        names = "Nonnegative";
    case "both"
        A = [allRaw; allNonnegative];
        names = ["Raw", "Nonnegative"];
    otherwise
        error('dataToFit must be "Raw", "Nonnegative", or "Both".');
end
tn = size(A, 1);

%% Initialize each chain from a unimodal fit, then split it into two modes
baselineBounds = repmat([-Inf Inf], tn, 1);
nonnegativeRows = false(tn, 1);
for d = 1:numel(names)
    if names(d) == "Nonnegative"
        rows = (d - 1) * n + (1:n);
        nonnegativeRows(rows) = true;
    end
end
baselineBounds(nonnegativeRows, :) = repmat([0 3], sum(nonnegativeRows), 1);
initialSingle = mie_grid_starts(data, A, baselineBounds);
initial = zeros(tn, 8);
initial(:, 1) = initialSingle(:, 1) - log(1.8);  % log bud median
initial(:, 2) = log(1.8);                       % log mother/bud ratio
initial(:, 3) = max(0.04, min(0.45, initialSingle(:, 2)));
initial(:, 4) = max(0.04, min(0.45, initialSingle(:, 2)));
budFractionStart = 0.35;
initial(:, 5) = log(budFractionStart / (1 - budFractionStart));
initial(:, 6:8) = initialSingle(:, [3 4 5]);
seeds = 1700 + (1:tn);

model.ssfun = @multimodal_ssfun;
model.modelfun = @multimodal_modelfun;
model.sigma2 = 1;
options.method = 'dram';
options.updatesigma = 0;
options.nsimu = cfg.nsimu;
options.burnintime = cfg.burnin;
options.verbosity = 0;
options.waitbar = 0;
proposalSD = [0.025, 0.025, 0.015, 0.015, 0.10, 0.012, 0.080, 0.040];
options.qcov = diag(proposalSD.^2);
options.adascale = 2.6;

% All_params rows: bud radius, mother radius, radius ratio, bud width,
% mother width, bud fraction, I0, baseline, noise SD, numerical error, acceptance.
All_params = NaN(11, tn);
posteriorLimits = NaN(2, 9, tn);
ALL_I = NaN(tn, numel(lambda));
ALL_N = NaN(tn, numel(data.radius));
ALL_N_components = NaN(2, numel(data.radius), tn);
ALL_status = repmat({'pending'}, tn, 1);
mu_chains = NaN(numel(cfg.burnin+1:cfg.thin:cfg.nsimu), tn);
retainedChains = cell(tn, 1);

%% Fit selected measured spectra
tStart = tic;
for j = 1:tn
    data.ydata = [lambda', A(j, :)'];
    params = {
        {'muBud', initial(j, 1), log(0.5), log(10)};
        {'logMotherBudRatio', initial(j, 2), log(1.15), log(2.5)};
        {'sigmaBud', initial(j, 3), 0.01, 0.8};
        {'sigmaMother', initial(j, 4), 0.01, 0.8};
        {'logitBudFraction', initial(j, 5), log(0.1/0.9), log(0.9/0.1)};
        {'I0', initial(j, 6), 0, 1};
        {'Baseline', initial(j, 7), baselineBounds(j, 1), baselineBounds(j, 2)};
        {'covNoise', initial(j, 8), log(1e-6), log(1)};
    };
    rng(seeds(j), 'twister');
    [results, chain] = mcmcrun(model, data, params, options);

    idx = (cfg.burnin + 1):cfg.thin:size(chain, 1);
    C = chain(idx, :);
    if isempty(C) || any(~isfinite(C(:)))
        error('Chain is empty or contains non-finite values.');
    end
    retainedChains{j} = C;

    % Summarize transformed draws so intervals match the reported units.
    budFractionSamples = 1 ./ (1 + exp(-C(:, 5)));
    parameterSamples = [exp(C(:, 1)), exp(C(:, 1) + C(:, 2)), exp(C(:, 2)), ...
        C(:, 3), C(:, 4), budFractionSamples, C(:, 6), C(:, 7), exp(C(:, 8))];
    posteriorLimits(:, :, j) = prctile(parameterSamples, [2.5 97.5], 1);
    All_params(1:9, j) = median(parameterSamples, 1).';

    thetaHat = median(C, 1);
    [Intensity, N, numerror, components] = multimodal_integral_fun(data, thetaHat(1:7));
    All_params(10, j) = numerror;
    ALL_I(j, :) = Intensity(:).';
    ALL_N(j, :) = N(:).';
    ALL_N_components(:, :, j) = components;
    ALL_status{j} = 'ok';
    mu_chains(1:size(C, 1), j) = C(:, 1) + C(:, 2);
    if isfield(results, 'rejected')
        All_params(11, j) = 1 - results.rejected;
    end

    elapsed = toc(tStart);
    fprintf(['Row %d/%d | bud %.3f um | mother %.3f um | bud fraction %.2f | ' ...
        'numerical error %.2e | acceptance %.2f | ETA %.1f min\n'], ...
        j, tn, All_params(1, j), All_params(2, j), All_params(6, j), ...
        numerror, All_params(11, j), elapsed / j * (tn - j) / 60);
end

%% Plot spectra and estimated size distributions
ALL_rmse = sqrt(mean((A - ALL_I).^2, 2));
I_rmse = sqrt(mean((A - ALL_I).^2, 1));
out = fullfile(repo, 'results_figures_multimodal_measured');
if ~isfolder(out)
    mkdir(out);
end
for d = 1:numel(names)
    figure('Name', char(names(d) + " multimodal fit"), 'Color', 'w');
    for k = 1:n
        row = (d - 1) * n + k;
        subplot(n, 2, 2*k - 1);
        plot(lambda, A(row, :), 'r.', 'MarkerSize', 5);
        hold on;
        plot(lambda, ALL_I(row, :), 'b-', 'LineWidth', 1.2);
        grid on;
        ylabel('Absorbance');
        title(sprintf('%s, row %d', char(names(d)), t(k)));
        if k == n, xlabel('Wavelength (\mum)'); end

        subplot(n, 2, 2*k);
        plot(data.radius(:), ALL_N(row, :).', 'k-', 'LineWidth', 1.3);
        hold on;
        plot(data.radius(:), squeeze(ALL_N_components(1, :, row)).', 'b--', 'LineWidth', 1.0);
        plot(data.radius(:), squeeze(ALL_N_components(2, :, row)).', 'r--', 'LineWidth', 1.0);
        xlim([data.minRadius 8]);
        grid on;
        ylabel('Number density');
        title(sprintf('Bud %.2f \\mum; mother %.2f \\mum', ...
            All_params(1, row), All_params(2, row)));
        if k == n, xlabel('Radius (\mum)'); end
        if k == 1
            legend('Mixture', 'Bud component', 'Mother component', 'Location', 'best');
        end
    end
    exportgraphics(gcf, fullfile(out, lower(names(d)) + "_multimodal_fit.pdf"), ...
        'ContentType', 'vector');
end

save(fullfile(out, 'multimodal_measured_results.mat'), 'cfg', 't', 'n', ...
    'dataToFit', 'names', 'files', 'A', 'All_params', 'posteriorLimits', ...
    'ALL_I', 'ALL_N', 'ALL_N_components', 'ALL_status', 'mu_chains', ...
    'retainedChains', 'ALL_rmse', 'I_rmse', 'shift', 'lambda');

function ss = multimodal_ssfun(theta, data)
    [I, ~, numError] = multimodal_integral_fun(data, theta(1:7));
    sigmaNoise = exp(theta(8));
    if ~isfinite(numError) || numError > 0.05 || any(~isfinite(I(:))) || ...
            ~isfinite(sigmaNoise) || sigmaNoise <= 0
        ss = Inf;
        return
    end
    residual = data.ydata(:, 2) - I(:);
    nObs = numel(residual);
    ss = sum((residual / sigmaNoise).^2) + ...
        2 * nObs * log(sigmaNoise) + nObs * log(2*pi);
end

function I = multimodal_modelfun(data, theta)
    I = multimodal_integral_fun(data, theta(1:7));
end
