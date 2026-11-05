function [I, N, numError, isValid] = integral_fun(data, theta, errTol)
    if nargin < 3
        errTol = 0.05;
    end
    
    mu = theta(1);   % Median radius [um]
    I0 = theta(2);   % Intensity scale
    sigma = theta(3);   % Lognormal width
    b = theta(5);       % baseline
    r = data.r;

    
    % Invalid parameters: lognpdf is undefined for mu1 <= 0 or sigma <= 0
    if any(~isfinite(theta)) || mu <= 0 || sigma <= 0
        I = NaN(size(data.mieF,1), 1);
        N = NaN(size(r));
        numError = Inf;
        isValid = false;
        return
    end
    
    % Lognormal particle size distribution
    N = lognpdf(r, log(mu), sigma);
    
    % Normalization error of the numerical integral (pdf should integrate to 1)
    numError = abs(1 - trapz(r, N));
    
    % Reject if the numerical error is too large or the pdf is not finite
    if ~isfinite(numError) || numError > errTol
        I = NaN(size(data.mieF,1), 1);
        isValid = false;
        return
    end
    
    % Integrate over particle radius
    %I_mieF = data.mieF .* N;
    %I_mieB = data.mieB .* N;
    %scatotal = data.scaTotal .* N;
    %I = (trapz(r, I_mieF, 2) + trapz(r, I_mieB, 2)) ./ ((2*(k.^2)) * trapz(r, scatotal .* (pi*r.^2), 2)); %  + trapz(r, I_mieB, 2))
    I = I0 * trapz(r, (data.Q_ext - data.mieF) .* (pi*r.^2 .* N), 2) + b;
    isValid = all(isfinite(I));  % negative predictions are allowed with a baseline
end