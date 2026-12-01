function [I, N, numError] = integral_fun(data, theta)
    
    mu = theta(1);   % log mean radius [um]
    sigma = theta(2);   % Lognormal width
    I0 = theta(3);   % Intensity scale
    b = theta(4);       % baseline
    r = data.radius(:).';
    
    % Lognormal number density on the radius grid
    N1 = lognpdf(r, mu, sigma);
    mass = trapz(r, N1, 2);
    
    % Initialize outputs for a rejected parameter set
    I = Inf;
    N = NaN(size(r));
    numError = Inf;
    
    if any(~isfinite(N1)) || ~isfinite(mass) || mass <= 0
        return
    end
    if ~isfield(data, 'Q_FS')
        data.Q_FS = data.Q_scaF;
    end
    
    % With a hard lower cutoff, compare quadrature with the upper-tail mass.
    expectedMass = 1;
    if isfield(data, 'minRadius')
        expectedMass = logncdf(data.minRadius, mu, sigma, 'upper');
    end
    numError = abs(1 - mass / expectedMass);
    if numError > 0.05
        return
    end
    
    N = N1 / mass;
    
    I = I0 * trapz(r, pi*r.^2 .* (data.Q_ext - data.Q_FS) .* N, 2) + b;
end
