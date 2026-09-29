function [I, N, numError] = integral_fun(data, theta)

mu1    = theta(1);      % Median radius [um]
mu2 = theta(2);      % Lognormal width
I0 = theta(3);      % Lognormal width
C = theta(4);
s1 = theta(5);
s2 = theta(6);
D = data.D;

% Lognormal particle size distribution
N1 = C*lognpdf(D, log(mu1) + s1^2, s1);
N2 = (1-C)*lognpdf(D, log(mu2) + s2^2, s2);

N = N1 + N2;
N = N ./ max(N,[],2);
numError = abs(trapz(D,N));

% Integrate over particle radius
I_mie = data.mie .* N;
I = -log10(trapz(D,I_mie,2) / I0);
%I = I ./ max(max(I));
end
