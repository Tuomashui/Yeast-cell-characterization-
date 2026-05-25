
function [I_mie, K_abs, K_ext, K_sca] = mie_fun(L, theta, lambda, r)
    m = 1.33;
    % r = 2;
    alpha = 2*pi*r/lambda;

    pi_L = pi_L_fun(L, theta);
    tau_L = tau_L_fun(L, theta);

    a_L = a_L_fun(m, L, theta, alpha);
    b_L = b_L_fun(m, L, theta, alpha);
    size(a_L);
    coeff = (2*L + 1) / (L*(L+1));
    S1 = sum( coeff .* (a_L.*pi_L + b_L.*tau_L));
    S2 = sum( coeff .* (a_L.*tau_L + b_L.*pi_L));

    I1 = abs(S1)^2;
    I2 = abs(S2)^2;
    K_ext = (2/alpha.^2) * sum((2*L+1) .* real(a_L+b_L));
    K_sca = (2/alpha.^2) * sum((2*L+1) .* (abs(a_L).^2 + abs(b_L).^2));
    K_abs = K_ext - K_sca;
    I_mie = (I1 + I2) ./ (2*alpha.^2);
end

function pi_L = pi_L_fun(L, theta)
    mu = cos(theta);
    P_temp = legendre(L ,mu);
    P = squeeze(P_temp(2,:));
    pi_L = P ./ sin(theta);
end

%*************************************%
function tau_L = tau_L_fun(L, theta)
    mu = cos(theta);
    % P_L^1
    P_L = legendre(L, mu);
    pi_L = -squeeze(P_L(2,:)) ./ sin(theta);
    % pi_(L-1)
    if L == 1
        pi_Lm1 = zeros(size(theta));
    else
        P_Lm1 = legendre(L-1, mu);
        pi_Lm1 = -squeeze(P_Lm1(2,:)) ./ sin(theta);
    end
    tau_L = L.*mu.*pi_L - (L+1).*pi_Lm1;
end

%*************************************%
function phi_L = phi_L_fun(L, alpha)
    z = alpha;
    phi_L = sqrt(pi*z/2) .* besselj(L + 0.5, z);
end
%*************************************%
function chi_L = chi_L_fun(L, alpha)
    z = alpha;
    chi_L = -sqrt(pi*z/2) .* besselh(L + 0.5, 2, z);
end

%*************************************%
function ksi_L = ksi_L_fun(L, alpha)
    phi_L = phi_L_fun(L, alpha);
    chi_L = chi_L_fun(L, alpha);
    ksi_L = phi_L + 1i*chi_L;
end

%*************************************%
function dphi = dphi_fun(L, alpha)
    h = 1e-6;
    dphi = (phi_L_fun(L, alpha + h) - phi_L_fun(L, alpha - h) ) ./ (2*h);
end

%*************************************%
function dxi = dksi_fun(L, alpha)
    h = 1e-6;
    dxi = (ksi_L_fun(L, alpha + h) - ksi_L_fun(L, alpha - h) ) ./ (2*h);
end
%*************************************%
%*************************************%
function a_L = a_L_fun(m, L, theta, alpha)
    phi_L = phi_L_fun(L,theta);
    ksi_L = ksi_L_fun(L, theta);
    dphi = dphi_fun(L, alpha);
    dksi = dksi_fun(L, alpha);

    a_L = (phi_L*(dphi/phi_L) - m*dphi) / (ksi_L*(dphi/phi_L) - m*dksi);
end

function b_L = b_L_fun(m, L, theta, alpha)
    phi_L = phi_L_fun(L, theta);
    ksi_L = ksi_L_fun(L, theta);
    dphi = dphi_fun(L, alpha);
    dksi = dksi_fun(L, alpha);

    b_L = (m*phi_L*(dphi/phi_L) - dphi) / (m*ksi_L*(dphi/phi_L) - dksi);
end
%*************************************%
%*************************************%