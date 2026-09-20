function [I, N_distr, numError] = integral_fun(data, theta)

Dmu    = theta(1);      % Median radius [um]
Dsigma = theta(2);      % Lognormal width
I0     = theta(3);      % Intensity/concentration scaling

% Radius [um]
r = data.r(:);

% Lognormal particle size distribution
N_distr = lognpdf(r, log(Dmu), Dsigma);

% Normalize distribution
numIntegral = trapz(r, N_distr);

if ~isfinite(numIntegral) || numIntegral <= 0
    I = NaN(size(data.mie,1),1);
    numError = NaN;
    return
end

N_distr = N_distr ./ numIntegral;

% Numerical normalization error
numError = abs(trapz(r,N_distr) - 1);

% Mie extinction cross section
% data.r is radius, not diameter
C_ext = data.mie .* (pi*r.^2)';

% Integrate over particle radius
I_mie = C_ext .* N_distr';

I = I0 .* trapz(r,I_mie,2);

end