function [I, N, numError] = integral_fun(data, theta)

mu1 = theta(1);      % Median radius [um]
I0 = theta(2);      % Lognormal width
s1 = theta(3);
D = data.D;

% Lognormal particle size distribution
N1 = lognpdf(D, log(mu1), s1^2);

N = N1;
N = N ./ max(N,[],2);
numError = abs(trapz(D,N));

% Integrate over particle radius
I_mieF = data.mieF .* N;
I_mieB = data.mieB .* N;
I = (trapz(D, I_mieF, 2) + trapz(D, I_mieB, 2)) * I0;
%I = I ./ max(max(I));
end
