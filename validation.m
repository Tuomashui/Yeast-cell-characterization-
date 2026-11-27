clc; close all; clearvars;

repoDir = fileparts(mfilename('fullpath'));
addpath(fullfile(repoDir, 'functions'));

% Sample early through late spectra in the range analyzed by main.m.
rows = [400, 2500, 5000, 7500, 10000];
gridNames = ["mie_grid800.mat", "imag01_miegrid800.mat", ...
    "imag01_ri145_miegrid800.mat", "imag01_ri15_miegrid800.mat", ...
    "imag01_ri1525_miegrid800.mat", ...
    "imag01_ri138_miegrid800.mat"];
rmse = nan(numel(rows), numel(gridNames));
indices = nan(numel(gridNames), 1);

for j = 1:numel(gridNames)
    for i = 1:numel(rows)
        fprintf('\n%s | Heinaturbo row %d\n', gridNames(j), rows(i));
        fit = test_size_identifiability(repoDir, rows(i), [], false, gridNames(j));
        rmse(i, j) = fit.comparison.RMSE(1);
        indices(j) = fit.refractiveIndex;
        if i == 1
            fits(:, j) = fit.predicted(:, 1);
            if j == 1
                measured = fit.observed;
                wavelength = fit.wavelength_um;
            else
                assert(isequal(wavelength, fit.wavelength_um), ...
                    'The Mie tables must have matching wavelengths.');
            end
        end
    end
end

% Equal wavelength counts make this equivalent to RMSE over all residuals.
pooledRMSE = sqrt(mean(rmse.^2, 1));
fitSummary = table(gridNames.', real(indices), imag(indices), pooledRMSE.', ...
    'VariableNames', {'Grid', 'RealIndex', 'ImaginaryIndex', 'PooledRMSE'});
disp(sortrows(fitSummary, 'PooledRMSE'));

rowSummary = array2table([rows.', rmse], 'VariableNames', ...
    {'SpectrumRow', 'RI141_ZeroImag', 'RI141_Imag01', 'RI145_Imag01', 'RI150_Imag01', 'RI1525_Imag01', 'RI138_Imag01'});
disp(rowSummary);

[~, best] = min(pooledRMSE);
[~, bestComplex] = min(pooledRMSE(2:end));
bestComplex = bestComplex + 1;
fprintf('Best overall: %.3f %+.2fi (RMSE %.6g)\n', ...
    real(indices(best)), imag(indices(best)), pooledRMSE(best));
fprintf('Best with absorption: %.3f %+.2fi (RMSE %.6g)\n', ...
    real(indices(bestComplex)), imag(indices(bestComplex)), pooledRMSE(bestComplex));
fprintf('At real index 1.41, adding +0.01i changes pooled RMSE from %.6g to %.6g.\n', ...
    pooledRMSE(1), pooledRMSE(2));

figure('Name', 'Heinaturbo Mie grid comparison');
tiledlayout(2, 1);
nexttile
plot(wavelength, measured, 'k', 'LineWidth', 1.6);
hold on
plot(wavelength, fits);
ylabel('Absorbance');
title(sprintf('Heinaturbo spectrum row %d', rows(1)));
legend(["Measured"; compose("%.3f %+.2fi", real(indices), imag(indices))], 'Location', 'best');
nexttile
plot(wavelength, measured - fits);
yline(0, ':');
xlabel('Wavelength (\mum)');
ylabel('Measured minus fitted');
