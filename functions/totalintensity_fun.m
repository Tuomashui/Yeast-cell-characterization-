function [itot, N, D, I1, I2] = totalintensity_fun(options)
    D = linspace(0.1, options.Dmax, 200);
    % r = D/2;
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
        I_weighted = N(z) .* I_mie; % pitää varmaan normalisoida D pisteiden määrällä tms
        I_sum = I_sum + I_weighted;
        end
        itot(i,j) = I_sum;
        % itot(i,j) = trapz(D, I_weighted);
                % itot(i,j) = trapz(I_weighted);
        end
    end
end