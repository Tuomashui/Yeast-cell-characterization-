clc
close all
clearvars
% Paths
addpath(genpath('mcmcstat-master'));
addpath(genpath('functions'));
% Settings
cfg.errTol      = 0.05;        % max allowed numerical integration error
cfg.rowStep     = 100;         % use every n-th row of the data
cfg.nsimu       = 65000;
cfg.burnin      = 5500;
cfg.thin        = 1;
cfg.seed        = 0;
cfg.checkpoint  = 25;          % save partial results every n rows
cfg.outFile     = ['results_' datestr(now, 'yyyymmdd_HHMMSS') '.mat'];

% Parameter bounds: [mu, I0, sigma, logSigmaN]
lo   = [1,    0.001,  0.001, log(0.01), -2];
hi   = [25,  5, 1, log(2), 2];
def0 = [10,   1,  0.2, log(0.5), 0];        % fallback initial values
names = {'mu1', 'I0', 'sigma1', 'logSigmaN', 'Baseline'};

%rng(cfg.seed);
% Load data with checks
files.turbo = fullfile('DATA', 'heinakuu25Turbot.mat');
files.F     = fullfile('DATA', '2026', 'Q_sca50_0_plus_maxangle.mat');
files.B     = fullfile('DATA', '2026', 'Q_sca50_pi_miinus_maxangle.mat');
files.E     = fullfile('DATA', '2026', 'Q_ext50.mat');

for f = struct2cell(files)'
    if ~isfile(f{1})
        error('Missing data file: %s', f{1});
    end
end

heinaturbo = load(files.turbo);
Q_scaF     = load(files.F);
Q_scaB     = load(files.B);
Q_ext     = load(files.E);
assert(isfield(heinaturbo, 'heinaturboABS'), 'Variable heinaturboABS not found.');
assert(isfield(Q_scaF, 'Q_sca'), 'Variable Q_sca not found in forward file.');
assert(isfield(Q_scaB, 'Q_sca'), 'Variable Q_sca not found in backward file.');
A = heinaturbo.heinaturboABS(400, :);
%A = normalize(A,1,"range");
A = A;
% A = A(500,:);
Q_scaF  = Q_scaF.Q_sca;
Q_scaB  = Q_scaB.Q_sca;
Q_scaTotal = Q_ext.Q_sca_total;
lambda  = linspace(0.956, 1.702, 128); % [um]
Fdata = load(files.F);
if isfield(Fdata, 'radius')
    r = Fdata.radius;
else
    r = linspace(1, 25, size(Q_scaB, 2));
end
% Dimension checks
assert(isequal(size(Q_scaF), size(Q_scaB)), 'Forward and backward Q_sca must have the same size.');
assert(size(A, 2) == numel(lambda),'Spectrum length (%d) does not match lambda (%d).', size(A, 2), numel(lambda));
%assert(size(Q_scaF, 1) == numel(lambda), Q_scaF, rows, '(%d) must match number of wavelengths (%d).', size(Q_scaF, 1), numel(lambda));
assert(all(isfinite(Q_scaF(:))) && all(isfinite(Q_scaB(:))), 'Q_sca contains NaN or Inf.');

%% Preallocate
tn  = size(A, 1);
wvln = numel(lambda);
nr  = numel(r);
nKeep = numel(cfg.burnin+1:cfg.thin:cfg.nsimu+1);   % thinned samples per row
ALL_mu1      = NaN(tn, 1);
ALL_I0       = NaN(tn, 1);
ALL_sigma1   = NaN(tn, 1);
ALL_logSigmaN = NaN(tn, 1);
ALL_baseline = NaN(tn, 1);
ALL_I        = NaN(tn, wvln);
ALL_N        = NaN(tn, nr);
ALL_numerror = NaN(tn, 1);
ALL_accept   = NaN(tn, 1);       % MCMC acceptance rate
ALL_status   = repmat({'pending'}, tn, 1);
mu_chains    = NaN(nKeep, tn);

%% Common data and model structures
data.mieF = Q_scaF;
data.mieB = Q_scaB;
data.Q_ext = Q_ext.Q_ext;
data.scaTotal = Q_scaTotal;
data.r    = r;
data.xdata = 1;
data.lambda = lambda;
model.ssfun = @mie_ssfun; % must return Inf when integral_fun reports isValid = false
model.modelfun = @modelfun;
options.qcov = diag((0.00001 * (hi - lo)).^2);
model.sigma2 = 1;
options.updatesigma = 0;
options.nsimu      = cfg.nsimu;
options.method     = 'am';
options.verbosity  = 0;
options.burnintime = cfg.burnin;
options.waitbar    = 0;
theta_prev = []; % warm start from the previous row
tStart = tic;

%% Main loop
for j = 1:tn
    y = A(j, :)';

    % Skip unusable spectra
    if any(~isfinite(y))
        ALL_status{j} = 'skipped: non-finite data';
        warning('Row %d skipped: spectrum contains NaN or Inf.', j);
        continue
    end
    try
        data.ydata = [lambda', y];
        % Initial values: [mu, I0, sigma, logSigmaN]
        theta0 = def0;
        if ~isempty(theta_prev)
            theta0 = theta_prev;
        end
        theta0 = min(max(theta0, lo + 1e-6), hi - 1e-6);
        % Check the complete objective, including the noise parameter
        if ~isfinite(mie_ssfun(theta0, data))
            theta0 = min(max(def0, lo + 1e-6), hi - 1e-6);
            if ~isfinite(mie_ssfun(theta0, data))
                error('Initial parameters are invalid. Adjust def0 or the radius grid.');
            end
        end
                params = {
                    {names{1}, theta0(1), lo(1), hi(1)};
                    {names{2}, theta0(2), lo(2), hi(2)};
                    {names{3}, theta0(3), lo(3), hi(3)};
                    {names{4}, theta0(4), lo(4), hi(4)};
                    {names{5}, theta0(5), lo(5), hi(5)};
                };
        % Run MCMC
        [results, chain] = mcmcrun(model, data, params, options);
        % Post-process chain
        idx = (cfg.burnin + 1):cfg.thin:size(chain, 1);
        C = chain(idx, :);
        if isempty(C) || any(~isfinite(C(:)))
            error('Chain is empty or contains non-finite values.');
        end
        thetaHat = median(C, 1);
        [Intensity, N, numerror, isValid] = integral_fun(data, thetaHat, cfg.errTol);
        if ~isValid
            ALL_status{j} = sprintf('failed: median estimate rejected (numError = %.3g)', numerror);
            warning('Row %d: median estimate failed the integration error check.', j);
            continue
        end
        % Store
        ALL_mu1(j)      = thetaHat(1);
        ALL_I0(j)       = thetaHat(2);
        ALL_sigma1(j)   = thetaHat(3);
        ALL_logSigmaN(j) = thetaHat(4);
        ALL_baseline(j) = thetaHat(5);
        ALL_I(j, :)     = Intensity(:)';
        ALL_N(j, :)     = N(:)';
        ALL_numerror(j) = numerror;
        ALL_status{j}   = 'ok';
        mu_chains(1:size(C, 1), j) = C(:, 1);
        if isfield(results, 'rejected')
            ALL_accept(j) = 1 - results.rejected;
        end

        theta_prev = thetaHat;
        % Progress
        elapsed = toc(tStart);
        fprintf('Row %d/%d | mu1 = %.3f, I0 = %.3f, sigma = %.3f, LogsigmaN = %.3f | numErr = %.2e | accept = %.2f | ETA %.1f min\n', ...
            j, tn, thetaHat(1), thetaHat(2), thetaHat(3), exp(thetaHat(4)), numerror, ALL_accept(j), elapsed / j * (tn - j) / 60);
    catch ME
        ALL_status{j} = ['error: ' ME.message];
        warning('Row %d failed: %s', j, ME.message);
        theta_prev = [];         % do not propagate a possibly bad start
    end

    % Checkpoint
    if mod(j, cfg.checkpoint) == 0
        save(cfg.outFile, 'ALL_*', 'mu_chains', 'cfg', 'lambda', 'r', 'j');
    end
end

%save(cfg.outFile, 'ALL_*', 'mu_chains', 'cfg', 'lambda', 'r', 'A');
%
%nOk = sum(strcmp(ALL_status, 'ok'));
%fprintf('\nFinished: %d/%d rows succeeded. Results saved to %s\n', nOk, tn, cfg.outFile);
%if nOk < tn
%    failed = find(~strcmp(ALL_status, 'ok'));
%    fprintf('Rows not ok: %s\n', mat2str(failed(:)'));
%end
I_rmse = rmse(A, ALL_I)
%
% After fitting each spectrum
ALL_sigmaN(j) = exp(thetaHat(4));
ALL_rmse(j) = sqrt(mean((y(:) - Intensity(:)).^2));
%% Plots
close all
% After the loop
figure;
tiledlayout(3,1);
nexttile; plot(ALL_baseline, '.-'); ylabel('Baseline');
nexttile; plot(ALL_sigmaN, '.-'); ylabel('Noise SD');
nexttile; plot(ALL_rmse, '.-'); ylabel('RMSE');
xlabel('Spectrum');
figure('Name', 'MCMC results');
grid on; hold on;
plot(ALL_mu1, '-');
plot(ALL_sigma1, '-');
plot(ALL_I0, '-')
plot(ALL_logSigmaN, '-')
legend('\mu','\sigma','Consentration', 'LogSigmaN')
xlabel('Time index'); title('Parameter estimates');
figure;
semilogy(ALL_numerror, '.-'); grid on;
yline(cfg.errTol, '--r', 'Tolerance');
xlabel('Time index'); title('Integral numerical error');
figure;
mesh(r, 1:tn, ALL_N);
xlabel('Cell diameter'); ylabel('Time index'); title('Size distribution');
%
figure;
mesh(ALL_I)
hold on;
mesh(A)