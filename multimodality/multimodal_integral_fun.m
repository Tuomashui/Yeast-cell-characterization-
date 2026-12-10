function [I, N, numError, components] = multimodal_integral_fun(data, theta)
%MULTIMODAL_INTEGRAL_FUN Mie spectrum for a mother/bud lognormal mixture.
% theta = [muBud, logMotherBudRatio, sigmaBud, sigmaMother, ...
%         logitBudFraction, I0, Baseline]
% The component radii are lognormal medians in micrometres. The positive
% mother/bud ratio parameterization guarantees that the mother mode is larger.

    I = Inf;
    r = data.radius(:).';
    N = NaN(size(r));
    numError = Inf;
    components = NaN(2, numel(r));

    if numel(theta) < 7 || any(~isfinite(theta(1:7)))
        return
    end

    % Read the two size modes, their widths, mixture fraction and optical terms.
    muBud = theta(1);
    logMotherBudRatio = theta(2);
    sigmaBud = theta(3);
    sigmaMother = theta(4);
    logitBudFraction = theta(5);
    I0 = theta(6);
    baseline = theta(7);

    if sigmaBud <= 0 || sigmaMother <= 0 || I0 < 0
        return
    end

    % Numerically stable logistic transform for the bud number fraction.
    if logitBudFraction >= 0
        budFraction = 1 / (1 + exp(-logitBudFraction));
    else
        expLogit = exp(logitBudFraction);
        budFraction = expLogit / (1 + expLogit);
    end
    % The positive log-ratio makes the mother-cell median larger than the bud median.
    muMother = muBud + logMotherBudRatio;

    if ~isfield(data, 'Q_FS')
        data.Q_FS = data.Q_scaF;
    end

    % Evaluate both lognormal modes on the Mie radius grid.
    rawBud = lognpdf(r, muBud, sigmaBud);
    rawMother = lognpdf(r, muMother, sigmaMother);
    massBud = trapz(r, rawBud, 2);
    massMother = trapz(r, rawMother, 2);

    if any(~isfinite([massBud, massMother])) || massBud <= 0 || massMother <= 0
        return
    end

    % Compare grid-integrated mass with the expected mass above the radius cutoff.
    expectedBud = 1;
    expectedMother = 1;
    if isfield(data, 'minRadius')
        expectedBud = logncdf(data.minRadius, muBud, sigmaBud, 'upper');
        expectedMother = logncdf(data.minRadius, muMother, sigmaMother, 'upper');
    end
    errBud = abs(1 - massBud / expectedBud);
    errMother = abs(1 - massMother / expectedMother);
    numError = max(errBud, errMother);
    if ~isfinite(numError) || numError > 0.05
        return
    end
    % Normalize each mode, then weight by its number fraction.
    densityBud = rawBud / massBud;
    densityMother = rawMother / massMother;
    components = [budFraction * densityBud; (1 - budFraction) * densityMother];
    N = sum(components, 1);

    % Integrate particle cross-section over the mixture to predict absorbance.
    radiusKernel = pi * r.^2 .* (data.Q_ext - data.Q_FS);
    I = I0 * trapz(r, radiusKernel .* N, 2) + baseline;
end
