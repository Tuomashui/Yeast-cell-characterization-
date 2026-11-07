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
A = heinaturbo.heinaturboABS(1000:100:8000, :);
%A = normalize(A,1,"range");
A = A;
% A = A(500,:);
lambda  = linspace(0.956, 1.702, 128); % [um]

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
        {'I0', 0.072079, 0, 1};
        {'Baseline', -3.7608, -10, 10};
        {'covNoise', log(0.5), log(1e-6), log(1)};
    };
    options.qcov = [0.05, 0.05, 0.05, 0.05, 0.05].^2;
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
close all; clc;
% Spectrum index. Replace with acquisition times if available.
spectrumIndex = (2:2:size(ALL_I, 1)).';
pcatest = (A-ALL_I)';
pcatestnorm = normalize(pcatest,2,"zscore");
[c, s] = pca(pcatest');

figure('Name', 'MCMC fit summaries', 'Color', 'w');
tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile
plot(spectrumIndex, ALL_mu1(2:2:end,1), 'o-');
title('Median particle radius');
xlabel('Spectrum index');
ylabel('Radius (\mum)');
grid on

nexttile
plot(spectrumIndex, ALL_sigma1(2:2:end,1), 'o-');
title('Lognormal width');
xlabel('Spectrum index');
ylabel('Log-radius standard deviation');
grid on

nexttile
plot(spectrumIndex, ALL_I0(2:2:end,1), 'o-');
title('Mie contribution I_0');
xlabel('Spectrum index');
ylabel('I_0');
grid on

nexttile
plot(spectrumIndex, ALL_baseline(2:2:end,1), 'o-');
title('Fitted baseline');
xlabel('Spectrum index');
ylabel('Absorbance offset');
grid on

nexttile
% thetaHat(5) stores log(noise standard deviation).
plot(spectrumIndex, exp(All_covnoise(1,2:2:end)), 'o-');
title('Residual noise');
xlabel('Spectrum index');
ylabel('Standard deviation (absorbance)');
grid on

nexttile
plot(data.radius(:), ALL_N.');
title('Inferred particle radius distributions');
xlabel('Particle radius (\mum)');
ylabel('Number-weighted probability density (\mum^{-1})');
grid on

nexttile
plot(lambda(:), ALL_I(1:5:end,:).'); hold on; plot(lambda(:), A(1:5:end,:).');
title('Fitted NIR spectra');
xlabel('Wavelength (\mum)');
ylabel('Predicted absorbance');
grid on

nexttile
plot(lambda(:), A(1:5:end,:).' - ALL_I(1:5:end,:).');
title('A - I');
xlabel('Wavelength (\mum)');
ylabel('Chemical compounds absorbance');
grid on

