function report = test_size_identifiability(repoDir, row, noiseSD, showPlots, gridName)
%TEST_SIZE_IDENTIFIABILITY Check which radii a single NIR spectrum can resolve.
%   report = test_size_identifiability()
%   report = test_size_identifiability(repoDir, row, noiseSD, showPlots, gridName)
%   gridName defaults to 'mie_grid800.mat'.
%   noiseSD is an optional independently measured per-wavelength noise SD.
%   Set showPlots to false for a batch run. No MCMC is run or files saved.

if nargin < 1 || isempty(repoDir)
    repoDir = fileparts(fileparts(mfilename('fullpath')));
end
if nargin < 2 || isempty(row)
    row = 400;
end
if nargin < 3
    noiseSD = [];
end
if nargin < 4
    showPlots = true;
end
if nargin < 5 || isempty(gridName)
    gridName = 'mie_grid800.mat';
end

observed = load(fullfile(repoDir, 'DATA', 'heinakuu25Turbot.mat'), 'heinaturboABS');
gridFile = load(fullfile(repoDir, 'DATA', '2026', gridName), 'mie');
grid = gridFile.mie;
if ~isfield(grid, 'Q_FS')
    grid.Q_FS = grid.Q_scaF;
end
validateattributes(row, {'numeric'}, {'scalar', 'integer', 'positive', ...
    '<=', size(observed.heinaturboABS, 1)});
A = double(observed.heinaturboABS);
A = A + abs(min(min(A)));
y = A(row, :).';
lambda = grid.lambda(:);
assert(numel(y) == numel(lambda) && all(isfinite(y)), ...
    'The selected spectrum must be finite and match the Mie wavelength grid.');
if ~isempty(noiseSD)
    validateattributes(noiseSD, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
end

% Use the same forward model as main.m.
muGrid = linspace(1, 25, 800);
widthGrid = [0.005, 0.01, 0.02, 0.035, 0.05, 0.1, 0.2, 0.4];
scaleBounds = [0, 5];
baselineBounds = [0, 20];
sse = inf(numel(muGrid), numel(widthGrid));
scale = nan(size(sse));
baseline = nan(size(sse));
spectra = zeros(numel(y), numel(muGrid), numel(widthGrid));

for j = 1:numel(widthGrid)
    for i = 1:numel(muGrid)
        x = integral_fun(grid, [muGrid(i), widthGrid(j), 1, 0]);
        if any(~isfinite(x))
            continue
        end
        [sse(i, j), scale(i, j), baseline(i, j)] = ...
            fitScaleAndBaseline(x, y, scaleBounds, baselineBounds);
        spectra(:, i, j) = x;
    end
end

[profileSSE, widthIndex] = min(sse, [], 2);
[bestSSE, bestRadiusIndex] = min(profileSSE);
assert(isfinite(bestSSE), 'No valid size distribution for %s.', gridName);
profileIndices = sub2ind(size(sse), (1:numel(muGrid)).', widthIndex);
profileRMSE = sqrt(profileSSE / numel(y));
report.profile = table(muGrid(:), reshape(widthGrid(widthIndex), [], 1), ...
    scale(profileIndices), baseline(profileIndices), profileRMSE, ...
    'VariableNames', {'MedianRadius_um', 'LognormalWidth', 'I0', 'Baseline', 'RMSE'});
if ~isempty(noiseSD)
    report.profile.DeltaChiSquare = (profileSSE - bestSSE) / noiseSD^2;
end

% Compare with the best fit at least 25% away in median radius.
bestRadius = muGrid(bestRadiusIndex);
separated = find(abs(muGrid - bestRadius) >= 0.25 * bestRadius & isfinite(profileSSE).');
assert(~isempty(separated), 'No valid separated radius for %s.', gridName);
[~, alternativeIndex] = min(profileSSE(separated));
alternativeRadiusIndex = separated(alternativeIndex);
comparison = [bestRadiusIndex; alternativeRadiusIndex];
report.comparison = report.profile(comparison, :);
report.comparison.Properties.RowNames = {'BestOnGrid', 'SeparatedRadius'};
report.row = row;
report.refractiveIndex = grid.info.m_yeast;
report.widthGrid = widthGrid;
report.rmseByRadiusAndWidth = sqrt(sse / numel(y));
report.wavelength_um = lambda;
report.observed = y;
report.noiseSD = noiseSD;
report.mieContribution = zeros(numel(y), 2);
for k = 1:numel(comparison)
    i = comparison(k);
    report.mieContribution(:, k) = scale(profileIndices(i)) * spectra(:, i, widthIndex(i));
end
report.predicted = report.mieContribution + report.comparison.Baseline.';
report.predictionDifferenceRMSE = sqrt(mean(diff(report.predicted, 1, 2).^2));

fprintf('Spectrum row %d. Radii and widths are evaluated on a discrete grid.\n', row);
disp(report.comparison)
fprintf('RMS difference between the two predictions: %.4g absorbance units\n', ...
    report.predictionDifferenceRMSE);
if ~isempty(noiseSD)
    fprintf('Supplied measurement noise SD: %.4g absorbance units\n', noiseSD);
end

if showPlots
    figure('Name', sprintf('Size identifiability | spectrum row %d', row));
    tiledlayout(2, 2, 'TileSpacing', 'compact');
    nexttile
    plot(muGrid, report.rmseByRadiusAndWidth, 'Color', [0.75, 0.75, 0.75]);
    hold on
    plot(muGrid, profileRMSE, 'k', 'LineWidth', 1.5);
    xlabel('Median radius (\mum)'); ylabel('Residual RMSE');
    title('Radius profile across tested widths');

    nexttile
    plot(muGrid, report.profile.Baseline, 'LineWidth', 1.5);
    xlabel('Median radius (\mum)'); ylabel('Fitted baseline');
    title('Baseline at best width for each radius');

    nexttile
    plot(lambda, [y, report.predicted], 'LineWidth', 1.2);
    xlabel('Wavelength (\mum)'); ylabel('Absorbance');
    legend('Measured', 'Best fit', 'Separated radius', 'Location', 'best');
    title('Can the spectra distinguish the radii?');

    nexttile
    plot(lambda, report.mieContribution, 'LineWidth', 1.2);
    hold on
    yline(-report.comparison.Baseline(1), '--');
    yline(-report.comparison.Baseline(2), ':');
    xlabel('Wavelength (\mum)'); ylabel('Absorbance contribution');
    legend('Best fit scattering', 'Separated radius scattering', ...
        'Best fit offset magnitude with sign reversed', ...
        'Separated fit offset with sign reversed', 'Location', 'best');
    title('Scattering and baseline cancellation');
end
end

function [sse, scale, baseline] = fitScaleAndBaseline(x, y, scaleBounds, baselineBounds)
% A bounded least-squares minimum is either interior or on a box edge.
xMean = mean(x);
yMean = mean(y);
xCentered = x - xMean;
centeredPower = sum(xCentered.^2);
if centeredPower > 0
    interiorScale = xCentered.' * (y - yMean) / centeredPower;
else
    interiorScale = 0;
end
interiorBaseline = yMean - interiorScale * xMean;
edgeBaselines = min(max(yMean - scaleBounds * xMean, baselineBounds(1)), baselineBounds(2));
if sum(x.^2) > 0
    edgeScales = (x.' * (y - baselineBounds)) / sum(x.^2);
else
    edgeScales = [0, 0];
end
edgeScales = min(max(edgeScales, scaleBounds(1)), scaleBounds(2));
scales = [scaleBounds, edgeScales];
baselines = [edgeBaselines, baselineBounds];
if interiorScale >= scaleBounds(1) && interiorScale <= scaleBounds(2) && ...
        interiorBaseline >= baselineBounds(1) && interiorBaseline <= baselineBounds(2)
    scales(end + 1) = interiorScale;
    baselines(end + 1) = interiorBaseline;
end
[sse, idx] = min(sum((y - (x * scales + baselines)).^2, 1));
scale = scales(idx);
baseline = baselines(idx);
end
