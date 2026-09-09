function [I, D, N_dist, numError] = integral_fun(data, opts)

D = opts.D;
N1 = lognpdf(D, opts.Dmu, opts.Dsigma);
%N2 = (1-w) * lognpdf(options.D, options.Dmu*options.muW, options.Dsigma * options.sigmaW);
N_dist = N1; %+ N2;
size(N_dist);
if size(N_dist,2) < 150
    disp('Check D datapoint amount!')
end
numError = trapz(D, N_dist, 2);
%size(data.mie)
%size(N_dist)
Imie_N = data.mie .* N_dist;
size(Imie_N)
I = opts.k * trapz(D,  Imie_N, 2);

%mie_tot = normalize(mie_tot,1,"range");
end