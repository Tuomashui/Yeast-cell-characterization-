function [mie_tot, D, N] = totalintensity_fun(options)
D = 0.001:options.Dresolution:options.Dmax;   % 1 x D
r = D./2;

N = lognpdf(D, options.Dmu, options.Dsigma); % T x D

theta = options.theta_s;
lambda = options.lambda;

T = size(N,1);
wvl = size(lambda,1);

mie_tot = zeros(T,wvl);

% Mie sama kaikille T
for i = 1:wvl
    I_mie = mie_fun(theta, lambda(i), r, options.m_yeast, options.m_water);
    I_mie = I_mie(:)';   % nD x wvl
    for t = 1:T
        mie_tot(t, i) = trapz(D, I_mie .* N(t,:));
    end
end

end