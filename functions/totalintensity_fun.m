function [mie_tot, D, N] = totalintensity_fun(options)
D = options.Dmin:options.Dresolution:options.Dmax; %mikrometri
N = lognpdf(D, options.mu, options.sigma);
mie_tot = zeros(0,0);
r = D./2;
% eli lasketaan mie funktio jokaiselle palluralle/koolle
for j = 1:size(options.theta_s,2)
    theta = options.theta_s(j);
    for i = 1:size(options.lambda,2)
        lambda = options.lambda(i);
        I_mie = mie_fun(theta, lambda, r, options.m_yeast, options.m_water);
        mie_tot(i,:) = I_mie; % aallonpituus x hiukkaskoko
    end
end
mie_tot = trapz(r, mie_tot .* N, 2) / length(D); % aallonpituus x 1
summa = sum(mie_tot)
end