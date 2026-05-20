function [itot, N, D] = totalintensity_fun(options)


    % --- Discretization of particle sizes ---
    D = linspace(0.1, options.D, options.matrixSize);   % avoid zero
    r = D./2;
    N = lognpdf(D, options.mu, options.sigma);
    N = N ./ trapz(D, N);

    itot = zeros(1, options.matrixSize);
    n_medium = 1.33;

    for i = 1:options.matrixSize
        lambda = options.lambda;
        theta = options.theta_s;
        % size parameter vector (FULL VECTORISED D)
        x_vec = 2*pi*r*n_medium / lambda;
        % --- Mie coeffs
        % (IMPORTANT: mie_ab must support vector input!)
        [an, bn] = mie_ab(x_vec);
        % --- scattering intensity for ALL sizes at once ---
        [i1, i2] = mieIntensity(theta, an, bn);
        k = 2*pi / lambda;
        I_mie = (i1 + i2) / 2 * k^2;
        % --- vectorized weighting over size distribution ---
        I_weighted = N .* I_mie;
        % --- integrate over size ---
        itot(i) = trapz(D, I_weighted);
    end
end