function I_mie = mie_fun(lambda)
    % INIT INFROMATION
    m_water = 1.331;
    m_yeast = 1.4;
    angle = asin(0.22) / 2;
    D = linspace(0.0001,20,300);
    r = D./2;
    %%%%%%%%%%%%%%%%%%%
    lambda = lambda / m_water;
    m = m_yeast / m_water;
    alpha = (2*pi*r(:)) / lambda;          % Nr x 1
    Lmax_vec = ceil(alpha + 4*(alpha.^(1/3) + 2));
    Lmax = max(Lmax_vec);
    L = 1:Lmax;                            % 1 x Lmax
    [pi_L, tau_L] = pi_tau_fun(Lmax, angle);
    
    a_L = a_L_fun(L, alpha, m);            % Nr x Lmax
    b_L = b_L_fun(L, alpha, m);            % Nr x Lmax
    mask = L <= Lmax_vec;                  % Nr x Lmax
    a_L(~mask) = 0;
    b_L(~mask) = 0;
    
    coeff = (2*L + 1) ./ (L .* (L + 1));   % 1 x Lmax
    S1 = (coeff .* a_L) * pi_L + (coeff .* b_L) * tau_L;
    S2 = (coeff .* a_L) * tau_L + (coeff .* b_L) * pi_L;
    
    I0 = abs(S1).^2;
    I90 = abs(S2).^2;
    I_sca = (I0 + I90) * lambda^2/(4*pi^2);
    I_mie = I_sca / 2;
    
    %size(a_L)   %= [length(r), Lmax]
    %size(b_L)   %= [length(r), Lmax]
    %size(pi_L)  %= [Lmax, length(theta)]
    %size(tau_L) %= [Lmax, length(theta)]
end

%*************************************%
function [pi_L, tau_L] = pi_tau_fun(Lmax, theta)
    mu = cos(theta);
    tau_L = zeros(length(1:Lmax), length(theta));
    pi_L = zeros(length(1:Lmax), length(theta));
    pi_L(1,:)= 1;
    pi_L(2,:)= 3*mu;
    tau_L(1,:) = mu;
    tau_L(2,:) = 6*mu.^2 - 3;
    for n=3:Lmax
        pi_L(n,:)= (2*n-1)/(n-1)*mu.*pi_L(n-1,:) - n/(n-1).*pi_L(n-2,:);
        tau_L(n,:)= n*mu.*pi_L(n,:) - (n+1)*pi_L(n-1,:);
    end
end

%*************************************%
function psi = psi_fun(nu, alpha)
    psi = sqrt(pi*alpha./2) .* besselj(nu + 0.5, alpha);
end

%*************************************%
function dpsi = dpsi_fun(nu, alpha)
    dfb = 0.5 * (besselj(nu - 0.5, alpha) - besselj(nu + 1.5, alpha));
    dpsi = 0.5 .* sqrt((pi/2)./alpha) .* besselj(nu + 0.5, alpha) + sqrt(pi*alpha./2) .* dfb;
end

%*************************************%
function psim = psim_fun(nu, alpha, m)
    z = m.*alpha;
    psim = sqrt(pi*z./2) .* besselj(nu + 0.5, z);
end

%*************************************%
function dpsim = dpsim_fun(nu, alpha, m)
    z = m*alpha;
    dfb = 0.5 .* (besselj(nu - 0.5, z) - besselj(nu + 1.5, z));
    dpsim = 0.5 .* sqrt((pi/2)./z) .* besselj(nu + 0.5, z) + sqrt(pi*z./2) .* dfb;
end

%*************************************%
function xsi = xsi_fun(nu, alpha)
    xsi = sqrt(pi*alpha./2) .* besselh(nu + 0.5, alpha);
end

%*************************************%
function dxsi = dxsi_fun(nu, alpha)
    fdh = 0.5 * (besselh(nu - 0.5, alpha) - besselh(nu + 1.5, alpha));
    dxsi = 0.5 * sqrt((pi/2)./alpha) .* besselh(nu + 0.5, alpha) + sqrt(pi*alpha./2) .* fdh;
end

%*************************************%
function a_L = a_L_fun(L, alpha, m)
    [nu, alpha] = meshgrid(L, alpha);
    psi   = psi_fun(nu, alpha);
    dpsi  = dpsi_fun(nu, alpha);
    psim  = psim_fun(nu, alpha, m);
    dpsim = dpsim_fun(nu, alpha, m);
    xsi   = xsi_fun(nu, alpha);
    dxsi  = dxsi_fun(nu, alpha);
    a_L = (psi.*dpsim - m*psim.*dpsi) ./ (xsi.*dpsim - m*psim.*dxsi);
end

%*************************************%
function b_L = b_L_fun(L, alpha, m)
    [nu, alpha] = meshgrid(L, alpha);
    psi   = psi_fun(nu, alpha);
    dpsi  = dpsi_fun(nu, alpha);
    psim  = psim_fun(nu, alpha, m);
    dpsim = dpsim_fun(nu, alpha, m);
    xsi   = xsi_fun(nu, alpha);
    dxsi  = dxsi_fun(nu, alpha);
    b_L = (m*psi.*dpsim - psim.*dpsi) ./ (m*xsi.*dpsim - psim.*dxsi);
end