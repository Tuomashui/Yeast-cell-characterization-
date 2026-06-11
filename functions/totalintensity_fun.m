function [mie_tot, D, N] = totalintensity_fun(options)
D = options.Dmin:options.Dresolution:options.Dmax; %mikrometri
N = lognpdf(D, options.mu, options.sigma);
mie_tot = zeros(0,0);

% eli lasketaan mie funktio jokaiselle palluralle/koolle
for i = 1:size(options.theta_s,2)
    theta = options.theta_s(i);

    for j = 1:size(options.lambda,2)
        lambda = options.lambda(j);
        I_sum = 0;
        for z = 1:length(D)
            r = D(z)/2;
            I_mie = mie_fun(theta, lambda, r);
            I_sum = I_sum + I_mie .* N;
        end
        mie_tot(i,j) = sum(I_sum);
    end
end