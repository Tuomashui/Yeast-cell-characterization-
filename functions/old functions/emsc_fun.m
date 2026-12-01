function [emsc, fitted, corrected, coefficients, baseline] = emsc_fun(data, reference)
%EMSC_FUN Correct spectra stored as wavelength-by-spectrum columns.
% The first output preserves the original mean of each corrected spectrum.
    if nargin < 2
        reference = mean(data, 2);
    end

    % Center and scale the channel coordinate for a well-conditioned fit.
    lambda = linspace(-1, 1, size(data, 1)).';
    design = [ones(size(lambda)), reference(:), lambda, lambda.^2];
    assert(rank(design) == size(design, 2), 'EMSC reference is rank deficient.');
    coefficients = design \ data;
    fitted = design * coefficients;
    baseline = design(:, [1, 3, 4]) * coefficients([1, 3, 4], :);
    corrected = (data - baseline) ./ coefficients(2, :);
    emsc = mean(corrected, 1);
end
