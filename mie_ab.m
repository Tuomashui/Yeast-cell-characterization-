function [an,bn] = mie_ab(x_vec)
    m = 1.41;   % refractive index (yeast)
    %nMax = round(x + 4*x^(1/3) + 2);
    Nmax = 5; % tämän muuttaminen vaikuttaa melko erikoisesti. Ymmärsin että tämä määrää, kuinka monta Mie-sarjan termiä otetaan mukaan laskuun.
    n = (1:Nmax).';     % N×1
    x = x_vec(:).';     % 1×M
    mx = m .* x;

    nu = n + 0.5;

    % (N × M) matrices
    NU  = repmat(nu, 1, numel(x));
    X   = repmat(x,  numel(nu), 1);
    MX  = repmat(mx, numel(nu), 1);

    % --- Bessel evaluations
    jx  = sqrt(pi ./ (2*X))  .* besselj(NU, X);
    jmx = sqrt(pi ./ (2*MX)) .* besselj(NU, MX);
    yx  = sqrt(pi ./ (2*X))  .* bessely(NU, X);

    % --- Riccati-Bessel ---
    psi_x  = X  .* jx;
    psi_mx = MX .* jmx;
    chi_x  = -X .* yx;
    xi_x = psi_x + 1i * chi_x;

    % --- derivatives ---
    psi_x_prev  = [sin(x);  psi_x(1:end-1,:)];
    psi_mx_prev = [sin(mx); psi_mx(1:end-1,:)];
    
    xi_x_prev = [psi_x(1,:) + 1i*chi_x(1,:); xi_x(1:end-1,:)];
    psi_x_der  = psi_x_prev  - (n./X)  .* psi_x;
    psi_mx_der = psi_mx_prev - (n./MX) .* psi_mx;
    xi_x_der   = xi_x_prev   - (n./X)  .* xi_x;

    % --- Mie coefficients ---
    an = real((m .* psi_mx .* psi_x_der - psi_x .* psi_mx_der) ./ ...
         (m .* psi_mx .* xi_x_der  - xi_x  .* psi_mx_der));

    bn = real((psi_mx .* psi_x_der - m .* psi_x .* psi_mx_der) ./ ...
         (psi_mx .* xi_x_der  - m .* xi_x .* psi_mx_der));

end