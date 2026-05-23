function itot = totalintensity_fun(options)
    D = 0.01:options.Dresolution:25;
    r = D/2;
    L = 1;
    N = lognpdf(D, options.mu, options.sigma);
    itot = zeros(size(options.theta_s,2), size(options.lambda,2));

    % eli lasketaan mie funktio jokaiselle palluralle/koolle
    for i = 1:size(options.theta_s,2)
        for j = 1:size(options.lambda,2)
        theta = options.theta_s(i);
        lambda = options.lambda(j);
        I_sum = 0;
        for z = 1:length(D)
            r = D(z)/2;
        [I_mie, I1, I2] = mie_fun(L, theta, lambda, r);
        I_weighted = N(z) .* I_mie / length(D); % pitää varmaan normalisoida D pisteiden määrällä tms
        I_sum = I_sum + I_weighted;
        end
        itot(i,j) = real(I_sum);
        end
    end
end