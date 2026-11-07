clc
close all
clearvars

%% One structure for settings, grids, results, and diagnostics
mie = struct();
mie.cfg.nD = 1200;
mie.cfg.Dmin = 1;                  % diameter [um]
mie.cfg.Dmax = 50;                 % diameter [um]
mie.cfg.dataFile = fullfile('DATA', 'heinakuu25Turbot.mat');
mie.cfg.outDir = fullfile('DATA', '2026');
mie.cfg.outFile = fullfile(mie.cfg.outDir, 'mie_grid.mat');
mie.cfg.tolExt = 1e-3;
mie.cfg.tolFull = 1e-3;

addpath(genpath('functions'));
mie.lambda = linspace(0.956, 1.702, 128)';
mie.D = linspace(mie.cfg.Dmin, mie.cfg.Dmax, mie.cfg.nD);
mie.radius = mie.D / 2;

if isfile(mie.cfg.dataFile)
    tmp = load(mie.cfg.dataFile, 'heinaturboABS');
    assert(isfield(tmp, 'heinaturboABS'), 'Variable heinaturboABS not found.');
    assert(size(tmp.heinaturboABS, 2) == numel(mie.lambda), ...
        'Data has %d wavelengths, lambda has %d.', ...
        size(tmp.heinaturboABS, 2), numel(mie.lambda));
    clear tmp
else
    warning('Data file %s not found; wavelength count not checked.', mie.cfg.dataFile);
end

[~, ~, ~, ~, mie.info] = miefun(mie.lambda(1), mie.radius(1));
fprintf('m_water = %.3f, m_yeast = %.3f, NA = %.2f, acceptance half-angle = %.2f deg\n', ...
    mie.info.m_water, mie.info.m_yeast, mie.info.NA, rad2deg(mie.info.angle_max));

%% Temporary arrays allow MATLAB to classify parfor sliced outputs
lambda = mie.lambda;
radius = mie.radius;
QF = NaN(numel(lambda), numel(radius));
QB = QF;
QE = QF;
QT = QF;
failed = false(numel(lambda), 1);
errMsg = cell(numel(lambda), 1);
tStart = tic;
parfor i = 1:numel(lambda)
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
mie.diagnostics.elapsedSeconds = toc(tStart);
mie.diagnostics.failed = failed;
mie.diagnostics.errorMessages = errMsg;
mie.Q_scaF = QF;
mie.Q_scaB = QB;
mie.Q_ext = QE;
mie.Q_sca_total = QT;
clear lambda radius QF QB QE QT failed errMsg tStart
fprintf('Mie computation finished in %.1f s.\n', mie.diagnostics.elapsedSeconds);

%% Validation
if any(mie.diagnostics.failed)
    idx = find(mie.diagnostics.failed, 1);
    error('Mie computation failed for %d wavelengths (first: index %d): %s', ...
        nnz(mie.diagnostics.failed), idx, mie.diagnostics.errorMessages{idx});
end

names = {'Q_scaF', 'Q_scaB', 'Q_ext', 'Q_sca_total'};
for k = 1:numel(names)
    assert(all(isfinite(mie.(names{k})), 'all'), '%s contains NaN or Inf.', names{k});
    assert(all(mie.(names{k}) >= 0, 'all'), '%s contains negative values.', names{k});
end

mie.diagnostics.relExt = max(abs(mie.Q_ext - mie.Q_sca_total) ...
    ./ mie.Q_sca_total, [], 'all');
fprintf('Max relative difference Q_ext vs Q_sca_total: %.2e\n', mie.diagnostics.relExt);
if mie.diagnostics.relExt > mie.cfg.tolExt
    warning('Q_ext and Q_sca_total differ by %.2e; check the Mie coefficients.', ...
        mie.diagnostics.relExt);
end

mie.diagnostics.windowExceedsTotalCount = nnz( ...
    (mie.Q_scaF + mie.Q_scaB) > mie.Q_sca_total * (1 + mie.cfg.tolFull));
if mie.diagnostics.windowExceedsTotalCount > 0
    warning('Forward + backward window exceeds total scattering in %d entries.', ...
        mie.diagnostics.windowExceedsTotalCount);
end

mie.diagnostics.spotWavelengthIndex = round(numel(mie.lambda) / 2);
mie.diagnostics.spotRadiusIndices = unique(round(linspace(1, numel(mie.radius), 4)));
[Qfull, ~, ~, Qtot] = miefun(mie.lambda(mie.diagnostics.spotWavelengthIndex), ...
    mie.radius(mie.diagnostics.spotRadiusIndices), [0 pi]);
mie.diagnostics.relFull = max(abs(Qfull - Qtot) ./ Qtot);
fprintf('Full-angle integral vs coefficient sum (spot check): %.2e\n', ...
    mie.diagnostics.relFull);
if mie.diagnostics.relFull > mie.cfg.tolFull
    warning('Angular integration is under-resolved (%.2e). Increase the points per ripple in miefun.', ...
        mie.diagnostics.relFull);
end

%% Diagnostic plot
figure('Name', 'Mie efficiencies');
semilogy(mie.D, mie.Q_sca_total(mie.diagnostics.spotWavelengthIndex, :), ...
    mie.D, mie.Q_scaF(mie.diagnostics.spotWavelengthIndex, :), ...
    mie.D, mie.Q_scaB(mie.diagnostics.spotWavelengthIndex, :));
grid on;
xlabel('Diameter [\mum]'); ylabel('Efficiency');
legend('Total scattering', 'Forward window', 'Backward window', 'Location', 'best');
title(sprintf('\\lambda = %.3f \\mum', mie.lambda(mie.diagnostics.spotWavelengthIndex)));

%% Save one variable named mie in one MAT file
if ~isfolder(mie.cfg.outDir)
    mkdir(mie.cfg.outDir);
end
mie.createdAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
safe_save(mie.cfg.outFile, mie);
clear names k idx Qfull Qtot

function safe_save(file, mie)
if isfile(file)
    [folder, name, ext] = fileparts(file);
    backup = fullfile(folder, [name '_backup_' datestr(now, 'yyyymmdd_HHMMSS_FFF') ext]);
    assert(~isfile(backup), 'Backup already exists: %s', backup);
    [ok, msg] = movefile(file, backup);
    assert(ok, 'Could not back up existing file: %s', msg);
    fprintf('Existing file moved to %s\n', backup);
end
save(file, 'mie', '-v7.3');
fprintf('Saved %s\n', file);
end
