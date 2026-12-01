function initial = mie_grid_starts(data, A, baselineBounds)
% Profile scale and baseline for each grid shape, once per observed row.
    [parameters, spectra] = mieStartingGrid(data);
    initial = zeros(size(A, 1), 5);
    for j = 1:size(A, 1)
        initial(j, :) = profileStart(A(j, :).', parameters, spectra, baselineBounds(j, :));
    end
end
function [parameters, spectra] = mieStartingGrid(data)
    r = data.radius(:);
    dr = diff(r);
    weights = [dr(1); dr(1:end-1) + dr(2:end); dr(end)] / 2;
    if ~isfield(data, 'Q_FS')
        data.Q_FS = data.Q_scaF;
    end
    kernel = (data.Q_ext - data.Q_FS) .* (pi * r.'.^2);
    [radii, widths] = ndgrid([data.minRadius:0.025:8, 8.1:0.1:25], ...
        unique([logspace(-3, 0, 41), 0.15]));
    parameters = [log(radii(:)), widths(:)];
    spectra = zeros(size(kernel, 1), size(parameters, 1));
    valid = false(size(parameters, 1), 1);
    for first = 1:256:size(parameters, 1)
        idx = first:min(first + 255, size(parameters, 1));
        density = lognpdf(repmat(r, 1, numel(idx)), ...
            repmat(parameters(idx, 1).', numel(r), 1), ...
            repmat(parameters(idx, 2).', numel(r), 1)) .* weights;
        mass = sum(density, 1);
        expectedMass = logncdf(data.minRadius, parameters(idx, 1).', parameters(idx, 2).', 'upper');
        keep = isfinite(mass) & abs(1 - mass ./ expectedMass) <= 0.05;
        valid(idx(keep)) = true;
        spectra(:, idx(keep)) = kernel * (density(:, keep) ./ mass(keep));
    end
    parameters = parameters(valid, :);
    spectra = spectra(:, valid);
end

function initial = profileStart(y, parameters, spectra, bounds)
    centered = spectra - mean(spectra, 1);
    scale = (y - mean(y)).' * centered ./ max(realmin, sum(centered.^2, 1));
    scale = min(1, max(0, scale));
    offset = mean(y) - mean(spectra, 1) .* scale;
    % If the intercept hits a bound, refit the scale on that edge.
    onEdge = offset < bounds(1) | offset > bounds(2);
    offset = min(bounds(2), max(bounds(1), offset));
    edgeSpectra = spectra(:, onEdge);
    edgeScale = sum((y - offset(onEdge)) .* edgeSpectra, 1) ./ max(realmin, sum(edgeSpectra.^2, 1));
    scale(onEdge) = min(1, max(0, edgeScale));
    residual = y - spectra .* scale - offset;
    [rss, best] = min(sum(residual.^2, 1));
    offset = offset(best);
    noise = min(1, max(1e-6, sqrt(rss / numel(y))));
    initial = [parameters(best, :), scale(best), offset, log(noise)];
end
