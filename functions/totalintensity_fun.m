function [itot, N, D, I1, I2] = totalintensity_fun(options)
    D = linspace(0.1, options.Dmax, 1000);
    r = D/2;
    L = 1;
    N = lognpdf(D, options.mu, options.sigma);
    itot = zeros(size(options.theta_s,2), size(options.lambda,2));

    for i = 1:size(options.theta_s,2)
        for j = 1:size(options.lambda,2)
        theta = options.theta_s(i);
        lambda = options.lambda(j);

        [I_mie, I1, I2] = mie_fun(L, theta, lambda, r);
        I_weighted = N .* I_mie;

        
        itot(i,j) = trapz(D, I_weighted);
        end
    end
end