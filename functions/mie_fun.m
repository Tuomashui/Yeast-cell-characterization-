function I_mie = mie_fun(theta, lambda, r)
m_sph = 1.79;
m_yeast = 1.331;
lambda = lambda / m_yeast;
m = m_sph/m_yeast;
alpha = (2*pi*r)/lambda;
Lmax = ceil(alpha + 4*(alpha^(1/3) + 2));
L = 1:Lmax;

[pi_L, tau_L] = pi_tau_fun(Lmax, theta);

a_L = a_L_fun(L, alpha, m);
b_L = b_L_fun(L, alpha, m);
coeff = (2*L + 1) / (L.*(L+1));
%disp([size(a_L),size(b_L),size(pi_L),size(tau_L)])

I0 = abs(coeff.*a_L * pi_L + coeff.*b_L * tau_L).^2;
I90 = abs(coeff.*a_L * tau_L + coeff.*b_L * pi_L).^2;
I_sca = (I0 + I90) * (lambda/(2*pi))^2;
I_mie = I_sca / 2;

end

%*************************************%
function [pi_L, tau_L] = pi_tau_fun(Lmax, theta)
    mu = cos(theta);
    tau_L = zeros(length(1:Lmax), length(theta));
    pi_L = zeros(length(1:Lmax), length(theta));
    pi_L(1,:)=1;
    pi_L(2,:)=3*mu;
    tau_L(1,:) = mu;
    tau_L(2,:) = 6*mu.^2 - 3;
    for n=3:Lmax
        pi_L(n,:)= (2*n-1)/(n-1)*mu.*pi_L(n-1,:) - n/(n-1).*pi_L(n-2,:);
        tau_L(n,:)= n*mu.*pi_L(n,:) - (n+1)*pi_L(n-1,:);
    end
end


function psi = psi_fun(L, alpha)
    psi = sqrt(pi*alpha/2) * besselj(L + 0.5, alpha);
end
%*************************************%
function dpsi = dpsi_fun(L, alpha)
    dfb = 0.5 * (besselj(L - 0.5, alpha) - besselj(L + 1.5, alpha));
    dpsi = 0.5 * sqrt((pi/2)/alpha) * besselj(L + 0.5, alpha) + sqrt(pi*alpha/2) * dfb;
end

%*************************************%
function psim = psim_fun(L, alpha, m)
    z = m*alpha;
    psim = sqrt(pi*z/2) * besselj(L + 0.5, z);
end

%*************************************%
function dpsim = dpsim_fun(L, alpha, m)
    z = m*alpha;
    dfb = 0.5 * (besselj(L - 0.5, z) - besselj(L + 1.5, z));
    dpsim = 0.5 * sqrt((pi/2)/z) * besselj(L + 0.5, z) + sqrt(pi*z/2) * dfb;
end

%*************************************%
function xsi = xsi_fun(L, alpha)
    xsi = sqrt(pi*alpha/2) * besselh(L + 0.5, alpha);
end

%*************************************%
function dxsi = dxsi_fun(L, alpha)
    fdh = 0.5 * (besselh(L - 0.5, alpha) - besselh(L + 1.5, alpha));
    dxsi = 0.5 * sqrt((pi/2)/alpha) * besselh(L + 0.5, alpha) + sqrt(pi*alpha/2) * fdh;
end

%*************************************%
function a_L = a_L_fun(L, alpha, m)
    psi   = psi_fun(L, alpha);
    dpsi  = dpsi_fun(L, alpha);
    psim  = psim_fun(L, alpha, m);
    dpsim = dpsim_fun(L, alpha, m);
    xsi   = xsi_fun(L, alpha);
    dxsi  = dxsi_fun(L, alpha);
    a_L = (psi.*dpsim - m*psim.*dpsi) ./ (xsi.*dpsim - m*psim.*dxsi);
end

function b_L = b_L_fun(L, alpha, m)
    psi   = psi_fun(L, alpha);
    dpsi  = dpsi_fun(L, alpha);
    psim  = psim_fun(L, alpha, m);
    dpsim = dpsim_fun(L, alpha, m);
    xsi   = xsi_fun(L, alpha);
    dxsi  = dxsi_fun(L, alpha);
    b_L = (m*psi.*dpsim - psim.*dpsi) ./ (m*xsi.*dpsim - psim.*dxsi);
end
