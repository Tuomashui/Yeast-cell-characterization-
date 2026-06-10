function I_mie = mie_fun(theta, lambda, r)
m_sph = 1.79;
m_yeast = 1.331;
lambda = lambda / m_yeast;
m = m_sph/m_yeast;
alpha = (2*pi*r)/lambda;
Lmax = ceil(alpha + 4*(alpha^(1/3) + 2));
S1 = 0;
S2 = 0;
%K_ext = 0;
%K_sca = 0;
for L = 1:Lmax
    pi_L  = pi_L_fun(L, theta);
    tau_L = tau_L_fun(L, theta);
    a_L = a_L_fun(L, alpha, m);
    b_L = b_L_fun(L, alpha, m);
    coeff = (2*L + 1) / (L*(L+1));
    S1 = S1 + coeff * (a_L .* pi_L + b_L .* tau_L);
    S2 = S2 + coeff * (a_L .* tau_L + b_L .* pi_L);
    %K_ext = K_ext + (2*L+1) * real(a_L + b_L);
    %K_sca = K_sca + (2*L+1) * (abs(a_L).^2 + abs(b_L).^2);
end
I1 = abs(S1).^2;
I2 = abs(S2).^2;
%K_ext = (2/alpha^2) * K_ext;
%K_sca = (2/alpha^2) * K_sca;
%K_abs = K_ext - K_sca;
I_mie = (I1 + I2) / (lambda/(2*pi))^2;
%disp([K_abs K_ext K_sca])
end

function pi_L = pi_L_fun(L, theta)
    mu = cos(theta);
    if L == 1
        pi_L = 1;
    elseif L == 2
        pi_L = 3*mu;

    else
        fpi_nm2 = 1;
        fpi_nm1 = 3*mu;
        for n = 3:L
            fpi_n = (2*n-1)/(n-1)*mu*fpi_nm1 - n/(n-1)*fpi_nm2;
            fpi_nm2 = fpi_nm1;
            fpi_nm1 = fpi_n;
        end
        pi_L = fpi_nm1;
    end
end

%*************************************%
function tau_L = tau_L_fun(L, theta)
    mu = cos(theta);
    if L == 1
        tau_L = mu;
    elseif L == 2
        tau_L = 6*mu.^2 - 3;
    else
        fpi_nm2 = 1;
        fpi_nm1 = 3*mu;
        for n = 3:L
            fpi_n = (2*n-1)/(n-1)*mu*fpi_nm1 - n/(n-1)*fpi_nm2;
            ftau_n = n*mu*fpi_n - (n+1)*fpi_nm1;
            fpi_nm2 = fpi_nm1;
            fpi_nm1 = fpi_n;
        end
        tau_L = ftau_n;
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
    a_L = (psi*dpsim - m*psim*dpsi) / (xsi*dpsim - m*psim*dxsi);
end

function b_L = b_L_fun(L, alpha, m)
    psi   = psi_fun(L, alpha);
    dpsi  = dpsi_fun(L, alpha);
    psim  = psim_fun(L, alpha, m);
    dpsim = dpsim_fun(L, alpha, m);
    xsi   = xsi_fun(L, alpha);
    dxsi  = dxsi_fun(L, alpha);
    b_L = (m*psi*dpsim - psim*dpsi) / (m*xsi*dpsim - psim*dxsi);
end
