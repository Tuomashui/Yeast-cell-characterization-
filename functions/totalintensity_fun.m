function [itot, D, N, I_mie, K_abs_tot, K_ext_tot, K_sca_tot] = totalintensity_fun(options)
    D = 0.01:options.Dresolution:25;
    r = D/2;
    L = 1;
    N = lognpdf(D, options.mu, options.sigma);
    itot = zeros(size(options.theta_s,2), size(options.lambda,2));
    K_abs_tot = zeros(0,0);
    K_ext_tot = zeros(0,0);
    K_sca_tot = zeros(0,0);

    % eli lasketaan mie funktio jokaiselle palluralle/koolle
    for i = 1:size(options.theta_s,2)
        theta = options.theta_s(i);
        for j = 1:size(options.lambda,2)
            lambda = options.lambda(j);
            I_sum = 0;
            abssum = 0;
            extsum = 0;
            scasum = 0;
        for z = 1:length(D)
            r = D(z)/2;
            [I_mie, K_abs, K_ext, K_sca] = mie_fun(L, theta, lambda, r);
            I_weighted = N(z) .* K_abs / length(D); % pitää varmaan normalisoida D pisteiden määrällä tms
            abssum = abssum + K_abs;
            extsum = extsum + K_ext;
            scasum = scasum + K_sca;
            I_sum = I_sum + I_weighted;
        end
        K_abs_tot(i,j) = abssum;
        K_ext_tot(i,j) = extsum;
        K_sca_tot(i,j) = scasum;
        itot(i,j) = I_sum;
        end
    end
end