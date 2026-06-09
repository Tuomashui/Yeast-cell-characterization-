function [itot, D, N, I_mie_tot, K_abs_tot, K_ext_tot, K_sca_tot] = totalintensity_fun(options)
if strcmpi(options.Distribution, 'True')
    D = 4:options.Dresolution:15; %mikrometri
else
    D = options.Dresolution;
end
N = lognpdf(D, options.mu, options.sigma);
itot = zeros(size(options.theta,2), size(D,2));
K_abs_tot = zeros(size(options.theta,2), size(D,2));
K_ext_tot = zeros(size(options.theta,2), size(D,2));
K_sca_tot = zeros(size(options.theta,2), size(D,2));
I_mie_tot = zeros(size(options.theta,2), size(D,2));
% eli lasketaan mie funktio jokaiselle palluralle/koolle
for i = 1:size(options.theta,2)
    theta = options.theta(i);
    for j = 1:size(options.lambda,2)
        lambda = options.lambda(j);
        I_sum = 0;
        abssum = 0;
        extsum = 0;
        scasum = 0;
        miesum = 0;
        for z = 1:length(D)
            r = D(z)/2;
            [I_mie, K_abs, K_ext, K_sca] = mie_fun(theta, lambda, r);
            I_weighted = (N(z) .* I_mie) ./ max(D); % pitää varmaan normalisoida D pisteiden määrällä tms
            abssum = abssum + K_abs;
            extsum = extsum + K_ext;
            scasum = scasum + K_sca;
            miesum = miesum + I_mie;
            I_sum = I_sum + I_weighted;
            I_mie_tot(i,z) = miesum;
            K_abs_tot(i,z) = abssum;
            K_ext_tot(i,z) = extsum;
            K_sca_tot(i,z) = scasum;
            itot(i,z) = I_sum;
        end

    end
end
end