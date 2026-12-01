function summary = compare_mie_indices(folder, raw, rows, referenceGrid, out)
% Compare the best grid fits on identical raw spectra with signed baselines.
files = dir(fullfile(folder, 'imag*_miegrid800.mat'));
assert(~isempty(files), 'No complex-index Mie grids found in %s.', folder);
bounds = repmat([-Inf Inf], numel(rows), 1);
index = zeros(numel(files), 1);
rmse = zeros(numel(files), numel(rows));
for f = 1:numel(files)
    loaded = load(fullfile(folder, files(f).name), 'mie');
    grid = loaded.mie;
    assert(isequal(grid.lambda(:), referenceGrid.lambda(:)) && ...
        isequal(grid.radius(:), referenceGrid.radius(:)), 'Grid mismatch in %s.', files(f).name);
    grid.minRadius = referenceGrid.minRadius;
    index(f) = grid.info.m_yeast;
    initial = mie_grid_starts(grid, raw, bounds);
    for j = 1:numel(rows)
        prediction = integral_fun(grid, initial(j, :));
        rmse(f, j) = sqrt(mean((raw(j, :).' - prediction).^2));
    end
end
summary = table({files.name}.', real(index), imag(index), mean(rmse, 2), ...
    'VariableNames', {'File', 'RealIndex', 'ImagIndex', 'MeanRMSE'});
for j = 1:numel(rows)
    summary.(sprintf('Row%d', rows(j))) = rmse(:, j);
end
summary = sortrows(summary, 'RealIndex');

file = fopen(fullfile(out, 'mie_index_comparison.tex'), 'w');
assert(file ~= -1, 'Could not open the refractive-index table.');
cleanup = onCleanup(@() fclose(file));
fprintf(file, '\\begin{table}[htbp]\n\\centering\n');
fprintf(file, ['\\caption{Raw-spectrum RMSE in absorbance units for the complex yeast refractive-index grids. ' ...
    'Each entry uses the best fit on the common radius and width search grid, with a fitted scale and signed baseline. ' ...
    'The mean weights the acquisition rows equally.}\\label{tab:mie-indices}\n']);
fprintf(file, '\\begin{tabular}{l%s}\\hline\nIndex', repmat('r', 1, numel(rows)+1));
fprintf(file, ' & Row %d', rows);
fprintf(file, ' & Mean \\\\\n\\hline\n');
for f = 1:height(summary)
    fprintf(file, '$%.3f+%.3fi$', summary.RealIndex(f), summary.ImagIndex(f));
    fprintf(file, ' & %.4f', summary{f, 5:end});
    fprintf(file, ' & %.4f \\\\\n', summary.MeanRMSE(f));
end
fprintf(file, '\\hline\n\\end{tabular}\n\\end{table}\n');
end
