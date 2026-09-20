
function [I_mie, K_abs, K_ext, K_sca] = mie_fun(theta, lambda, r)
    m = 1.331;
    % r = 2;
    alpha = 2*pi*r/(lambda/m);
    M = ceil(alpha + 4*(alpha^(1/3) + 2));
    L = 1:M;
    pi_L = pi_L_fun(L, theta);
    tau_L = tau_L_fun(L, theta);
    %[pi_L, tau_L] = pi_tau_fun(theta, M);
    a_L = a_L_fun(m, L, alpha);
    b_L = b_L_fun(m, L, alpha);
    size(a_L);
    coeff = (2.*L + 1) ./ (L.*(L+1));
    S1 = sum( coeff * (a_L.*pi_L + b_L.*tau_L));
    S2 = sum( coeff * (a_L.*tau_L + b_L.*pi_L));
asdasd
    I1 = abs(S1).^2;
    I2 = abs(S2).^2;
    I1 = ((lambda/m)^2 / (8*pi^2)) * I1;
    I2 = ((lambda/m)^2 / (8*pi^2)) * I2;
    K_ext = ((lambda/m)^2/(2*pi)) * sum((2.*L+1) .* real(a_L+b_L));
    K_sca = ((lambda/m)^2/(2*pi)) * sum((2*L+1) .* (abs(a_L).^2 + abs(b_L).^2));
    K_abs = K_ext - K_sca;
    I_mie = (I1 + I2);
end

function pi_L = pi_L_fun(L, theta)
    mu = cos(theta);
    pi_L = zeros(length(L),1);
    for k = 1:length(L)
        P = legendre(L(k), mu);
        pi_L(k) = squeeze(P(2)) / sin(theta);
    end
end
%*************************************%
function tau_L = tau_L_fun(L, theta)
    mu = cos(theta);
    tau_L = zeros(length(L),1);
    for k = 1:length(L)
        P = legendre(L(k), mu);
        pi_L = -squeeze(P(2)) / sin(theta);
        if L(k) == 1
            pi_Lm1 = 0;
        else
            Pm = legendre(L(k)-1, mu);
            pi_Lm1 = -squeeze(Pm(2)) / sin(theta);
        end
        tau_L(k) = L(k)*mu*pi_L - (L(k)+1)*pi_Lm1;
    end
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
function a_L = a_L_fun(m, L, alpha)
    phi_L = phi_L_fun(L,alpha);
    ksi_L = ksi_L_fun(L, alpha);
    dphi = dphi_fun(L, alpha);
    dksi = dksi_fun(L, alpha);

    a_L = (phi_L*(dphi/phi_L) - m*dphi) / (ksi_L*(dphi/phi_L) - m*dksi);
end

function b_L = b_L_fun(m, L, alpha)
    phi_L = phi_L_fun(L, alpha);
    ksi_L = ksi_L_fun(L, alpha);
    dphi = dphi_fun(L, alpha);
    dksi = dksi_fun(L, alpha);

    b_L = (m*phi_L*(dphi/phi_L) - dphi) / (m*ksi_L*(dphi/phi_L) - dksi);
end
%*************************************%
%*************************************%


function [pi_n, tau_n] = pi_tau_fun(theta, M)

    pi_n  = zeros(M, length(theta));
    tau_n = zeros(M, length(theta));
    mu = cosd(theta);

    pi_n(1,:) = 1;
    pi_n(2,:) = 3*mu;
    tau_n(1,:) = mu;
    tau_n(2,:) = 6*mu.^2 - 3;

    for n = 3:M
        pi_n(n,:) = (2*n-1)/(n-1)*mu.*pi_n(n-1,:) - n/(n-1).*pi_n(n-2,:);
        tau_n(n,:) = n*mu.*pi_n(n,:) - (n+1)*pi_n(n-1,:);
    end

end