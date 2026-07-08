function [mie_tot, numerical_error, D, N_dist] = totalintensity_fun(options)
D = options.D;
r = options.D./2;

%w = options.NW;
N1 = lognpdf(options.D, options.Dmu, options.Dsigma);
%N2 = (1-w) * lognpdf(options.D, options.Dmu*options.muW, options.Dsigma * options.sigmaW);
N_dist = N1; %+ N2;
size(N_dist);
if size(N_dist,2) < 150
    disp('Check D datapoint amount!')
end
numerical_error = trapz(D,N_dist,2);
theta = options.theta_s;
lambda = options.lambda;
T = size(N_dist,1);
wvl = length(lambda);
mie_tot = zeros(wvl,T);

for i = 1:wvl
    for t = 1:T
        I = mie_fun(theta, lambda(i), r, options.m_yeast, options.m_water);
        N = N_dist(t,:)';
        size(I);
        size(N);
        size(D);
        mie_tot(i,t) = trapz(D, I .* N, 1); % intensiteetti integraali 
    end
end

    mie_tot = normalize(mie_tot,2); %./ max(mie_tot, [], 1);
end