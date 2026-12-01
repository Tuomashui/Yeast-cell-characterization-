clc
close all
clearvars

%% Settings
repo = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(repo, 'mcmcstat-master')));
addpath(genpath(fullfile(repo, 'functions')));
cfg.nsimu = 15000;
cfg.burnin = 3500;
cfg.thin = 5;
t = [1 950 3500 8000];
n = numel(t);

%% Load measured spectra and Mie grid
files.turbo = fullfile(repo, 'DATA', 'heinakuu25Turbot.mat');
heinaturbo = load(files.turbo, 'heinaturboABS');
temp = load(fullfile(repo, 'DATA', '2026', 'mie_grid800.mat'), 'mie');
miegrid800 = temp.mie;
data = miegrid800;
data.minRadius = 0.5;
data.xdata = 1;
lambda = data.lambda(:).';
raw = double(heinaturbo.heinaturboABS(t, :));
rawReference = mean(heinaturbo.heinaturboABS, 1).';
shift = abs(min(heinaturbo.heinaturboABS(:)));

%% Generate four synthetic spectra on the same wavelength grid
thetaTrue = [linspace(log(1), log(7), n).', repmat([0.15 0.2 0.15 log(0.15)], n, 1)];
Aclean = zeros(n, numel(lambda));
for j = 1:n
    I = integral_fun(data, thetaTrue(j, :));
    Aclean(j, :) = I(:).';
end
rng(42, 'twister');
synthetic = Aclean + 0.15 * randn(numel(lambda), n).';
% Column order in All_params follows the rows of A: raw, shifted, synthetic.
A = [raw; raw + shift; synthetic];
tn = size(A, 1);

%% Initialize the chains
baselineBounds = repmat([-Inf Inf], tn, 1);
baselineBounds(n+1:2*n, :) = repmat([0 3], n, 1);
initial = mie_grid_starts(data, A, baselineBounds);
seeds = 1700 + [1:n, 1:n, n+(1:n)];
model.ssfun = @mie_ssfun;
model.modelfun = @modelfun;
model.sigma2 = 1;
options.method = 'dram';
options.updatesigma = 0;
options.nsimu = cfg.nsimu;
options.burnintime = cfg.burnin;
options.verbosity = 0;
options.waitbar = 0;
% Initial proposal SDs for mu, sigma, I0, Baseline and covNoise.
proposalSD = [0.015, 0.010, 0.012, 0.080, 0.040];
options.qcov = diag(proposalSD.^2);
% DRAM replaces qcov during adaptation; this scales the adapted step sizes.
options.adascale = 2.6;

% All_params rows: exp(mu), sigma, I0, Baseline, exp(covNoise), numerical error, acceptance.
All_params = NaN(7, tn);
posteriorLimits = NaN(2, 5, tn);
ALL_I = NaN(tn, numel(lambda));
ALL_N = NaN(tn, numel(data.radius));
ALL_status = repmat({'pending'}, tn, 1);
mu_chains = NaN(numel(cfg.burnin+1:cfg.thin:cfg.nsimu), tn);
retainedChains = cell(tn, 1);

%% Main MCMC loop
tStart = tic;
for j = 1:tn
    data.ydata = [lambda', A(j, :)'];
    params = {
        {'mu', initial(j, 1), log(0.5), log(25)};
        {'sigma', initial(j, 2), 0.001, 1};
        {'I0', initial(j, 3), 0, 1};
        {'Baseline', initial(j, 4), baselineBounds(j, 1), baselineBounds(j, 2)};
        {'covNoise', initial(j, 5), log(1e-6), log(1)};
    };
    rng(seeds(j), 'twister');
    % Run MCMC
    [results, chain] = mcmcrun(model, data, params, options);
    % Post-process chain
    idx = (cfg.burnin + 1):cfg.thin:size(chain, 1);
    C = chain(idx, :);
    if isempty(C) || any(~isfinite(C(:)))
        error('Chain is empty or contains non-finite values.');
    end
    retainedChains{j} = C; % Used for spectral bands after fitting.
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

%% Figures, tables and refractive-index comparison
ALL_rmse = sqrt(mean((A - ALL_I).^2, 2));  % One value per spectrum
I_rmse = sqrt(mean((A - ALL_I).^2, 1));    % One value per wavelength
out = fullfile(repo, 'results_figures');
report_mie_fits(out, data, t, A, thetaTrue, rawReference, shift, ...
    All_params, posteriorLimits, retainedChains);
indexComparison = compare_mie_indices(fullfile(repo, 'DATA', '2026'), raw, t, data, out);
disp(indexComparison);
