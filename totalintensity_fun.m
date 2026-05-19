function [itot, N, D] = totalintensity_fun(options)

    options.theta_s = 1;
    options.lambda = linspace(0.956, 1.702, 128);
    % --- Discretization of particle sizes ---
    D = linspace(0.1, options.D, 128);   % avoid zero
    r = D/2;
    N = lognpdf(D, options.mu, options.sigma);
    N = N ./ trapz(D, N);

    itot = zeros(1, length(options.lambda));
    n_medium = 1.33;

    for i = 1:length(options.lambda)
        lambda = options.lambda(i);
        % size parameter vector (FULL VECTORISED D)
        x_vec = 2*pi*r*n_medium ./ lambda;
        % --- Mie coeffs
        % (IMPORTANT: mie_ab must support vector input!)
        [an, bn] = mie_ab(x_vec);
        % --- scattering intensity for ALL sizes at once ---
        [i1, i2] = mieIntensity(options.theta_s, an, bn);
        k = 2*pi / lambda;
        I_mie = (i1 + i2) / 2 * k^2;
        % --- vectorized weighting over size distribution ---
        I_weighted = N .* I_mie;
        % --- integrate over size ---
        itot(i) = trapz(D, I_weighted);
    end
end