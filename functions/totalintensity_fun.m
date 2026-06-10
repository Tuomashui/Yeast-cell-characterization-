function [mie_tot, D, N] = totalintensity_fun(options)
D = 0.5:options.Dresolution:15; %mikrometri
N = lognpdf(D, options.mu, options.sigma);
mie_tot = zeros(0,0);
I_sum = zeros(0,0);
% eli lasketaan mie funktio jokaiselle palluralle/koolle
for i = 1:size(options.theta_s,2)
    theta = options.theta_s(i);
    for j = 1:size(options.lambda,2)
        lambda = options.lambda(j);
        for z = 1:length(D)
            r = D(z)/2;
            I_mie = mie_fun(theta, lambda, r);
            I_weighted = N(z) .* I_mie / length(D); 
            I_sum(z) = I_weighted;
        end
        mie_tot(i,j) = sum(I_sum);
    end
end
end