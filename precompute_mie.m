clc
close all
clearvars

%% Settings
cfg.nD       = 400;                              % number of size grid points
cfg.Dmin     = 1;                                % smallest diameter [um]
cfg.Dmax     = 50;                              % largest diameter [um]
cfg.lambda   = linspace(0.956, 1.702, 128)';     % wavelengths [um]
cfg.dataFile = fullfile('DATA', 'heinakuu25Turbot.mat');
cfg.outDir   = fullfile('DATA', '2026');
cfg.fileF    = fullfile(cfg.outDir, 'Q_sca50_0_plus_maxangle.mat');
cfg.fileB    = fullfile(cfg.outDir, 'Q_sca50_pi_miinus_maxangle.mat');
cfg.fileExt  = fullfile(cfg.outDir, 'Q_ext50.mat');
cfg.tolExt   = 1e-3;     % allowed relative difference Q_ext vs Q_sca_total
cfg.tolFull  = 1e-3;     % allowed relative difference, windowed integral vs total

addpath(genpath('functions'));

%% Grids (defined once and saved with the results)
lambda = cfg.lambda;
D      = linspace(cfg.Dmin, cfg.Dmax, cfg.nD);   % diameter grid [um]
radius = D / 2;                                  % radius passed to miefun [um]
wvl    = numel(lambda);
nD     = numel(D);

% Consistency with the measured data
if isfile(cfg.dataFile)
    tmp = load(cfg.dataFile, 'heinaturboABS');
    assert(isfield(tmp, 'heinaturboABS'), 'Variable heinaturboABS not found.');
    assert(size(tmp.heinaturboABS, 2) == wvl, 'Data has %d wavelengths, lambda has %d.', size(tmp.heinaturboABS, 2), wvl);
    clear tmp
else
    warning('Data file %s not found; wavelength count not checked.', cfg.dataFile);
end

% Constants used by miefun (stored with the results)
[~, ~, ~, ~, info] = miefun(lambda(1), radius(1));
fprintf('m_water = %.3f, m_yeast = %.3f, NA = %.2f, acceptance half-angle = %.2f deg\n', info.m_water, info.m_yeast, info.NA, rad2deg(info.angle_max));

% Compute (one parfor iteration per wavelength, vectorized over radius)
QF = NaN(wvl, nD);      % partial scattering, forward window
QB = NaN(wvl, nD);      % partial scattering, backward window
QE = NaN(wvl, nD);      % extinction
QT = NaN(wvl, nD);      % total scattering from the coefficients
failed = false(wvl, 1);
errMsg = cell(wvl, 1);

tStart = tic;
parfor i = 1:wvl
    try
        [qF, qE, ~, qT] = miefun(lambda(i), radius, 'forward');
        qB = miefun(lambda(i), radius, 'backward');
        QF(i, :) = qF.';
        QB(i, :) = qB.';
        QE(i, :) = qE.';
        QT(i, :) = qT.';
    catch ME
        failed(i) = true;
        errMsg{i} = ME.message;
    end
end
fprintf('Mie computation finished in %.1f s.\n', toc(tStart));

% Validation
if any(failed)
    idx = find(failed, 1);
    error('Mie computation failed for %d wavelengths (first: index %d): %s', ...
        nnz(failed), idx, errMsg{idx});
end

allArr = {QF, QB, QE, QT};
names  = {'QF', 'QB', 'QE', 'QT'};
for k = 1:numel(allArr)
    assert(all(isfinite(allArr{k}), 'all'), '%s contains NaN or Inf.', names{k});
    assert(all(allArr{k} >= 0, 'all'), '%s contains negative values.', names{k});
end

% m is real, so extinction must equal total scattering
relExt = max(abs(QE - QT) ./ QT, [], 'all');
fprintf('Max relative difference Q_ext vs Q_sca_total: %.2e\n', relExt);
if relExt > cfg.tolExt
    warning('Q_ext and Q_sca_total differ by %.2e; check the Mie coefficients.', relExt);
end

% Windows cannot scatter more than the total
over = (QF + QB) > QT * (1 + cfg.tolFull);
if any(over, 'all')
    warning('Forward + backward window exceeds total scattering in %d entries.', nnz(over));
end

% Spot check: integrating over the full angle range must reproduce Q_sca_total
iL = round(wvl / 2);
iR = unique(round(linspace(1, nD, 4)));
[Qfull, ~, ~, Qtot] = miefun(lambda(iL), radius(iR), [0 pi]);
relFull = max(abs(Qfull - Qtot) ./ Qtot);
fprintf('Full-angle integral vs coefficient sum (spot check): %.2e\n', relFull);
if relFull > cfg.tolFull
    warning('Angular integration is under-resolved (%.2e). Increase the points per ripple in miefun.', relFull);
end

%% Save (existing files are backed up, not overwritten)
if ~isfolder(cfg.outDir)
    mkdir(cfg.outDir);
end
stamp = datestr(now, 'yyyymmdd_HHMMSS');

S = struct('Q_sca', QF, 'D', D, 'radius', radius, 'lambda', lambda, 'info', info, 'window', 'forward');
safe_save(cfg.fileF, S, stamp);

S = struct('Q_sca', QB, 'D', D, 'radius', radius, 'lambda', lambda, 'info', info, 'window', 'backward');
safe_save(cfg.fileB, S, stamp);

S = struct('Q_ext', QE, 'Q_sca_total', QT, 'D', D, 'radius', radius, 'lambda', lambda, 'info', info);
safe_save(cfg.fileExt, S, stamp);

%% Diagnostic plot
figure('Name', 'Mie efficiencies');
semilogy(D, QT(iL, :), D, QF(iL, :), D, QB(iL, :)); grid on;
xlabel('Diameter [\mum]'); ylabel('Efficiency');
legend('Total scattering', 'Forward window', 'Backward window', 'Location', 'best');
title(sprintf('\\lambda = %.3f \\mum', lambda(iL)));

%% Local functions
function safe_save(file, S, stamp)
if isfile(file)
    backup = strrep(file, '.mat', ['_backup_' stamp '.mat']);
    movefile(file, backup);
    fprintf('Existing file moved to %s\n', backup);
end
save(file, '-struct', 'S');
fprintf('Saved %s\n', file);
end
