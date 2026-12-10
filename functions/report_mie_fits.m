function report_mie_fits(out, data, t, A, thetaTrue, rawReference, shift, All_params, posteriorLimits, retainedChains)
% Prepare spectral bands, EMSC comparisons, figures and tables after sampling.
if ~isfolder(out)
    mkdir(out);
end
n = numel(t);
hours = (t - 1) * 3 / 3600;
lambda = data.lambda(:);
names = ["Raw", "Nonnegative", "Synthetic"];
raw = A(1:n, :).';
synthetic = A(2*n+1:end, :).';
datasets = {raw, A(n+1:2*n, :).', synthetic};
[~, rawFit, ~, rawCoefficients] = emsc_fun(raw, rawReference);
truth = thetaTrue;
syntheticEmsc = zeros(size(synthetic));
syntheticScale = zeros(1, n);
for k = 1:n
    reference = mean(synthetic(:, (1:n) ~= k), 2);
    [~, syntheticEmsc(:, k), ~, coefficients] = emsc_fun(synthetic(:, k), reference);
    syntheticScale(k) = coefficients(2);
end
emscFit = {rawFit, rawFit + shift, syntheticEmsc};
emscScale = {rawCoefficients(2, :), rawCoefficients(2, :), syntheticScale};
estimates = zeros(n * numel(names), 15);
scores = zeros(n * numel(names), 5);

for d = 1:numel(names)
    observed = datasets{d};
    fit{d} = zeros(size(observed));
    bands{d} = zeros(numel(lambda), 2, n);
    for k = 1:n
        row = (d - 1) * n + k;
        C = retainedChains{row};
        spectra = zeros(numel(lambda), size(C, 1));
        for j = 1:size(C, 1)
            spectra(:, j) = integral_fun(data, C(j, :));
        end
        q = prctile(spectra, [2.5 50 97.5], 2);
        fit{d}(:, k) = q(:, 2);
        bands{d}(:, :, k) = q(:, [1 3]);
        limits = posteriorLimits(:, :, row);
        intervals = [limits(1, :); All_params(1:5, row).'; limits(2, :)];
        estimates(row, :) = intervals(:).';
        y = observed(:, k);
        scores(row, :) = [sqrt(mean((y - mean(y)).^2)), ...
            sqrt(mean((y - q(:, 2)).^2)), sqrt(mean((y - emscFit{d}(:, k)).^2)), ...
            emscScale{d}(k), All_params(7, row)];
    end
    figure('Name', char(names(d)), 'Color', 'w');
    for k = 1:n
        for panel = 1:2
            subplot(n, 2, 2*(k-1) + panel);
            lo = bands{d}(:, 1, k);
            hi = bands{d}(:, 2, k);
            mie = fit{d}(:, k);
            emsc = emscFit{d}(:, k);
            y = observed(:, k);
            if panel == 2
                bounds = [y-hi, y-lo];
                mie = y-mie;
                emsc = y-emsc;
            else
                bounds = [lo, hi];
            end
            fill([lambda; flipud(lambda)], [bounds(:, 1); flipud(bounds(:, 2))], ...
                [0.83 0.83 0.83], 'EdgeColor', 'none');
            hold on;
            if panel == 1
                plot(lambda, y, 'r.');
                title(sprintf('%s, row %d', names(d), t(k)));
            else
                title('Residuals');
            end
            plot(lambda, mie, 'b-', lambda, emsc, 'b--');
            if k == n, xlabel('Wavelength (\mum)'); end
            ylabel('Absorbance');
        end
    end
end
keys = table(repelem(names(:), n), repmat(t(:), numel(names), 1), ...
    repmat(hours(:), numel(names), 1), 'VariableNames', {'Dataset', 'AcquisitionRow', 'MatchedTime_h'});
referenceValues = [nan(2*n, 5); exp(truth(:, 1)), truth(:, 2:4), exp(truth(:, 5))];
trueNames = {'TrueRadius_um', 'TrueLogWidth', 'TrueI0', 'TrueBaseline', 'TrueNoiseSD'};
keys = [keys, array2table(referenceValues, 'VariableNames', trueNames)];
parameterNames = ["Radius_um", "LogWidth", "I0", "Baseline", "NoiseSD"];
intervalNames = parameterNames + ["_P025"; "_Median"; "_P975"];
parameterTable = [keys, array2table(estimates, 'VariableNames', cellstr(intervalNames(:)))];
fitTable = [keys(:, 1:3), array2table(scores, 'VariableNames', ...
    {'ConstantRMSE', 'MieRMSE', 'EMSCRMSE', 'EMSCScale', 'MieAcceptance'})];
disp(parameterTable(:, [1:4 10 13 16 19 22]));
disp(fitTable);
writeLatexTables(out, parameterTable, fitTable);
writeParameterSummary(out, names, t, estimates, truth, posteriorLimits);

figure('Name', 'Posterior median parameters', 'Color', 'w');
labels = {'exp(mu) (micrometres)', 'sigma', 'I0', 'Baseline', 'exp(covNoise)'};
known = truth;
known(:, [1 5]) = exp(known(:, [1 5]));
for p = 1:5
    subplot(3, 2, p);
    values = reshape(All_params(p, :), n, numel(names));
    plot(1:n, values(:, 1), 'ro', 1:n, values(:, 2), 'bs', ...
        1:n, values(:, 3), '^', 1:n, known(:, p), 'kx');
    set(gca, 'XTick', 1:n, 'XTickLabel', t);
    xlim([0.5 n+0.5]);
    title(labels{p}, 'Interpreter', 'none');
    xlabel('Acquisition row');
    if p == 1
        legend('Raw', 'Nonnegative', 'Synthetic', 'Synthetic truth', 'Location', 'best');
    end
end

%% Pasteable LaTeX figures
% Preamble: \usepackage{pgfplots} and \usepgfplotslibrary{groupplots}.
for d = 1:numel(names)
    panelTitles = compose('%.3f h (row %d)', [hours(:), t(:)]);
    if d == 3
        panelTitles = compose('Case %d, true radius %.2f $\\mu$m', [(1:n).', exp(thetaTrue(:, 1))]);
    end
    writeLatexFigure(out, names(d), lambda, datasets{d}, fit{d}, emscFit{d}, bands{d}, panelTitles);
end

end

function writeBand(file, lambda, lower, upper)
    writePlot(file, [lambda; flipud(lambda)], [lower; flipud(upper)], ...
        'draw=none, fill=gray!35, forget plot');
end
function writeLatexFigure(out, name, lambda, observed, mie, emsc, bands, panelTitles)
    key = lower(name);
    file = fopen(fullfile(out, "spectra_" + key + ".tex"), 'w');
    assert(file ~= -1, 'Unable to open the LaTeX figure output.');
    cleanup = onCleanup(@() fclose(file));
    plotHeight = '3.0cm';
    titleStyle = '\\small';
    labelStyle = '\\small';
    tickStyle = '\\scriptsize';
    gridStyle = 'grid=major';
    if name == "Synthetic"
        plotHeight = '3.7cm';
        titleStyle = '\\normalsize\\bfseries';
        labelStyle = '\\small';
        tickStyle = '\\small';
        gridStyle = 'grid=both,minor tick num=1,major grid style={gray!55},minor grid style={gray!25}';
    end
    fprintf(file, ['%% Requires pgfplots and its groupplots library.\n' ...
        '\\begin{figure}[htbp]\n\\centering\n\\begin{tikzpicture}\n' ...
        '\\begin{groupplot}[group style={group size=2 by %d, horizontal sep=1cm, vertical sep=0.8cm,' ...
        ' xlabels at=edge bottom, xticklabels at=edge bottom},\n' ...
        'width=0.40\\linewidth, height=%s, scale only axis, %s,\n' ...
        'title style={font=%s}, label style={font=%s}, tick label style={font=%s},\n' ...
        'xlabel={Wavelength ($\\mu$m)}]\n'], size(observed, 2), plotHeight, ...
        gridStyle, titleStyle, labelStyle, tickStyle);

    for k = 1:size(observed, 2)
        fprintf(file, '\\nextgroupplot[title={%s}, ylabel={Absorbance}]\n', panelTitles{k});
        writeBand(file, lambda, bands(:, 1, k), bands(:, 2, k));
        writePlot(file, lambda, observed(:, k), 'red!80!black, only marks, mark=*, mark size=0.6pt');
        writePlot(file, lambda, mie(:, k), 'blue!75!black, thick');
        writePlot(file, lambda, emsc(:, k), 'blue!75!black, densely dashed, thick');

        fprintf(file, '\\nextgroupplot[title={Residuals}]\n');
        writeBand(file, lambda, observed(:, k) - bands(:, 2, k), ...
            observed(:, k) - bands(:, 1, k));
        writePlot(file, lambda([1 end]), [0; 0], 'gray, thin');
        writePlot(file, lambda, observed(:, k) - mie(:, k), 'blue!75!black');
        writePlot(file, lambda, observed(:, k) - emsc(:, k), 'blue!75!black, densely dashed');
    end

    fprintf(file, ['\\end{groupplot}\n\\end{tikzpicture}\n' ...
        '\\caption{%s spectra (red points), Mie fits (solid blue) and EMSC fits (dashed blue). ' ...
        'Gray bands are pointwise 95\\%% Mie credible intervals. Residuals are observed minus fitted absorbance.}\n' ...
        '\\label{fig:spectra-%s}\n\\end{figure}\n'], name, key);
end

function writePlot(file, lambda, values, style)
    fprintf(file, '\\addplot[%s] coordinates {\n', style);
    fprintf(file, '(%.7g,%.7g)\n', [lambda(:), values(:)].');
    fprintf(file, '};\n');
end
function writeLatexTables(out, parameters, scores)
    file = fopen(fullfile(out, 'spectra_comparison_tables.tex'), 'w');
    assert(file ~= -1, 'Unable to open the LaTeX table output.');
    cleanup = onCleanup(@() fclose(file));
    fprintf(file, ['\\begin{table}[htbp]\n\\centering\n\\small\n\\setlength{\\tabcolsep}{3.5pt}\n' ...
        '\\caption{Posterior medians for Mie fits. Radius is the lognormal scale radius in micrometres (median before truncation). Synthetic cases use the listed rows as comparison labels. The true log-width, scale, baseline and noise standard deviation are 0.15, 0.20, 0.15 and 0.15, respectively.}\n' ...
        '\\label{tab:spectra-parameter-estimates}\n\\begin{tabular}{lrrrrrrr}\n\\hline\n' ...
        'Data & Row & True radius & Radius & Log-width & Scale & Baseline & Noise SD \\\\\n\\hline\n']);
    for k = 1:height(parameters)
        trueRadiusText = '--';
        if isfinite(parameters.TrueRadius_um(k))
            trueRadiusText = sprintf('%.3f', parameters.TrueRadius_um(k));
        end
        fprintf(file, '%s & %d & %s & %.3f & %.3f & %.3f & %.3f & %.3f \\\\\n', ...
            parameters.Dataset(k), parameters.AcquisitionRow(k), trueRadiusText, parameters.Radius_um_Median(k), ...
            parameters.LogWidth_Median(k), parameters.I0_Median(k), ...
            parameters.Baseline_Median(k), parameters.NoiseSD_Median(k));
    end
    fprintf(file, ['\\hline\n\\end{tabular}\n\\end{table}\n\n' ...
        '\\begin{table}[htbp]\n\\centering\n' ...
        '\\caption{In-sample RMSE in absorbance units. Measured EMSC uses the full raw time series as its reference. Each synthetic EMSC reference excludes the spectrum being fitted. Times apply to the measured rows.}\n' ...
        '\\label{tab:spectra-fit-comparison}\n\\begin{tabular}{lrrrrr}\n\\hline\n' ...
        'Data & Row & Time (h) & Constant & Mie & EMSC \\\\\n\\hline\n']);
    for k = 1:height(scores)
        timeText = '--';
        if scores.Dataset(k) ~= "Synthetic"
            timeText = sprintf('%.3f', scores.MatchedTime_h(k));
        end
        fprintf(file, '%s & %d & %s & %.4f & %.4f & %.4f \\\\\n', ...
            scores.Dataset(k), scores.AcquisitionRow(k), timeText, ...
            scores.ConstantRMSE(k), scores.MieRMSE(k), scores.EMSCRMSE(k));
    end
    fprintf(file, '\\hline\n\\end{tabular}\n\\end{table}\n');
    fprintf(file, ['\\begin{table}[htbp]\n\\centering\n' ...
        '\\caption{Joint MCMC acceptance (percent of iterations accepting an update, including delayed rejection). All five parameters are updated together. Each chain ran for 15,000 iterations, with 3,500 discarded and every fifth subsequent draw retained (2,300 draws).}\n' ...
        '\\label{tab:spectra-mcmc}\n\\begin{tabular}{rrrr}\n\\hline\nRow & Raw & Nonnegative & Synthetic \\\\\n\\hline\n']);
    n = height(scores) / 3;
    for k = 1:n
        fprintf(file, '%d & %.1f & %.1f & %.1f \\\\\n', scores.AcquisitionRow(k), ...
            100 * scores.MieAcceptance([k, n+k, 2*n+k]));
    end
    fprintf(file, '\\hline\n\\end{tabular}\n\\end{table}\n');
end

function writeParameterSummary(out, names, rows, estimates, truth, posteriorLimits)
    file = fopen(fullfile(out, 'spectra_parameter_medians.tex'), 'w');
    assert(file ~= -1);
    cleanup = onCleanup(@() fclose(file));
    titles = {'Radius parameter ($\mu$m)', 'Log-radius SD', 'Mie scale', ...
        'Baseline (absorbance)', 'Noise SD (absorbance)'};
    colors = {'red!75!black', 'blue!75!black'};
    markers = {'mark=square*', 'mark=triangle*'};
    truth(:, [1 5]) = exp(truth(:, [1 5]));
    fprintf(file, ['\\begin{tikzpicture}\n\\begin{groupplot}[group style={group size=2 by 3,' ...
        ' horizontal sep=1.0cm,vertical sep=1.0cm},width=.44\\linewidth,height=5.0cm,' ...
        'scale only axis,xtick={1,2,3,4},xticklabels={%d,%d,%d,%d},xmin=.6,xmax=4.4,' ...
        'grid=major,tick label style={font=\\scriptsize},title style={font=\\small},' ...
        'ylabel style={font=\\scriptsize}]\n'], rows);
    for p = 1:5
        if p == 4
            fprintf(file, '\\end{groupplot}\n\\end{tikzpicture}\n\\clearpage\n');
            fprintf(file, ['\\begin{tikzpicture}\n\\begin{groupplot}[group style={group size=2 by 2,' ...
                ' horizontal sep=1.0cm,vertical sep=1.0cm},width=.44\\linewidth,height=5.0cm,' ...
                'scale only axis,xtick={1,2,3,4},xticklabels={%d,%d,%d,%d},xmin=.6,xmax=4.4,' ...
                'grid=major,tick label style={font=\\scriptsize},title style={font=\\small},' ...
                'ylabel style={font=\\scriptsize}]\n'], rows);
        end
        for panel = 1:2
            if panel == 1
                datasetIndices = [1 2]; % raw and nonnegative
            else
                datasetIndices = 3; % synthetic fits and truth
            end
            ylabel = titles{p};
            if p == 1
                if panel == 1
                    fprintf(file, ['\\nextgroupplot[title={Raw vs nonnegative},ylabel={%s},' ...
                        'legend style={at={(0.98,0.78)},anchor=north east}]\n'], ylabel);
                else
                    fprintf(file, '\\nextgroupplot[title={Synthetic fit vs truth},ylabel={%s}]\n', ylabel);
                end
            else
                fprintf(file, '\\nextgroupplot[ylabel={%s}]\n', ylabel);
            end
            for idx = 1:numel(datasetIndices)
                d = datasetIndices(idx);
                if panel == 1
                    offset = (idx - 1.5) * 0.10;
                else
                    offset = -0.07;
                end
                x = (1:numel(rows)).' + offset;
                lower = zeros(numel(rows), 1);
                upper = zeros(numel(rows), 1);
                medianValue = zeros(numel(rows), 1);
                for k = 1:numel(rows)
                    row = (d - 1) * numel(rows) + k;
                    lower(k) = posteriorLimits(1, p, row);
                    upper(k) = posteriorLimits(2, p, row);
                    medianValue(k) = AllParameterMedian(estimates, row, p);
                end
                for k = 1:numel(rows)
                    fprintf(file, '\\addplot[black!65,very thick,forget plot] coordinates {(%.5g,%.7g) (%.5g,%.7g)};\n', ...
                        x(k), lower(k), x(k), upper(k));
                end
                if panel == 1
                    writePlot(file, x, medianValue, ...
                        sprintf('%s,thick,%s,mark size=2.2pt', colors{idx}, markers{idx}));
                else
                    writePlot(file, x, medianValue, ...
                        'blue!75!black,thick,mark=square*,mark size=2.2pt');
                    writePlot(file, (1:numel(rows)).' + 0.07, truth(:, p), ...
                        'black,thick,mark=diamond*,mark size=2.2pt');
                end
            end
            if p == 1 && panel == 1
                fprintf(file, '\\addlegendentry{Raw}\n\\addlegendentry{Nonnegative}\n');
            elseif p == 1 && panel == 2
                fprintf(file, '\\addlegendentry{Synthetic fit}\n\\addlegendentry{Truth}\n');
            end
        end
    end
    fprintf(file, '\\end{groupplot}\n\\end{tikzpicture}\n');
    fprintf(file, ['\\begin{center}\\small Dark interval bars show 95\\%% credible intervals. ' ...
        'Lines connect acquisition rows; the four x-axis labels are their row numbers.\\end{center}\n']);
end

function value = AllParameterMedian(estimates, row, parameter)
    value = estimates(row, 3 * parameter - 1);
end
