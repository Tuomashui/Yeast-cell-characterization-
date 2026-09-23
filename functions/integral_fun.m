function [I, N_distr, numError] = integral_fun(data, theta)

Dmu    = theta(1);      % Median radius [um]
Dsigma = theta(2);      % Lognormal width
I0     = theta(3);      % Intensity/concentration scaling
b      = theta(4);
D = data.D;

% Lognormal particle size distribution
N_distr = lognpdf(D, Dmu, Dsigma);

% Normalize distribution
numIntegral = trapz(D, N_distr);

if ~isfinite(numIntegral) || numIntegral <= 0
    I = NaN(size(data.mie,1),1);
    numError = NaN;
    return
end

%N_distr = N_distr ./ numIntegral;

% Numerical normalization error
numError = abs(trapz(D,N_distr));

% Integrate over particle radius
I_mie = data.mie .* N_distr;
I = I0 * trapz(D,I_mie,2) + b;

end