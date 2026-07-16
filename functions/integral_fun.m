function [mie_tot, D, N_dist, numError] = integral_fun(data, opts)

D = linspace(0.0001,20,300);
N1 = lognpdf(D, log(opts.Dmu), opts.Dsigma);
%N2 = (1-w) * lognpdf(options.D, options.Dmu*options.muW, options.Dsigma * options.sigmaW);
N_dist = N1; %+ N2;
size(N_dist);
if size(N_dist,2) < 150
    disp('Check D datapoint amount!')
end
numError = trapz(D, N_dist, 2);
dD = D(2)-D(1);
mie_tot = dD * (data.mie * N_dist.');
%mie_tot = normalize(mie_tot,1,"range");
end