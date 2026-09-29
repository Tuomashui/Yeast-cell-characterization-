function [Q_sca, Q_ext, interference] = miefun(lambda,D)
    % INIT INFROMATION
    m_water = 1.331;
    m_yeast = 1.40;

    % integrate from ~0, with points concentrated near forward scatter:
    angle_max = asin(0.22 / m_water); % or asin(0.22/n_medium) if not in air
    angle = [0, logspace(log10(1e-4), log10(angle_max), 150)];
    r = D/2;
    lambda = lambda / m_water;

    %%%%%%%%%%%%%%%%%%%
    m = m_yeast / m_water;
    k = 2*pi / lambda;
    x = (2*pi*r) / lambda;          % r x 1
    Lmax_vec = ceil(x + 4*(x.^(1/3) + 2));
    Lmax = max(Lmax_vec);
    L = 1:Lmax;                            % 1 x L
    [pi_L, tau_L] = pi_tau_fun(Lmax, angle);
    
    a_L = a_L_fun(L, x, m);            % r x L
    b_L = b_L_fun(L, x, m);            % r x L

    mask = L <= Lmax_vec;                  % r x L
    a_L(~mask) = 0;
    b_L(~mask) = 0;

    %size(a_L)
    %size(b_L)
    %size(L)
    %size(pi_L)
    %size(tau_L)
    %size((a_L*pi_L + b_L*tau_L))

    coeff = (2*L + 1) ./ (L .* (L + 1));   % 1 x L
    S1 = sum((coeff.*a_L)*pi_L + (coeff.*b_L)*tau_L);   % r x nAngle
    S2 = sum((coeff.*b_L)*pi_L + (coeff.*a_L)*tau_L);   % r x nAngle

    Q_ext = (2./x.^2) * sum((2*L + 1) * real(a_L + b_L)', 1); % Van de hulst 9.32
    I1 = abs(S1).^2;
    I2 = abs(S2).^2;
    interference = I1 + I2; % |S1|^2 + |S2|^2
    Q_sca = (1./x.^2) .* trapz(angle, (I1 + I2) .* sin(angle), 2);% If natural light of intensity 10 (watt/m2) is incident
                                                                    % on the sphere, the seattered light in any direction has partial linear
                                                                    % polarization. Its intensity (watt/m2) is
    %I_mie = I_sca / 2;                      % Van de Hulst 9.4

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