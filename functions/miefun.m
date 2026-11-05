function [Q_sca, Q_ext, intensity, Q_sca_total, info] = miefun(lambda, r, angleRange)
% MIEFUN  Mie efficiencies for a sphere in water, with partial scattering
%         integrated over a detector acceptance window.
%
%   lambda      scalar vacuum wavelength [um]
%   r           particle radii [um] (vector)
%   angleRange  'forward' (default), 'backward', or [theta_min theta_max]
%               in rad, measured from the forward direction.
%               'forward'  = [0, angle_max]
%               'backward' = [pi - angle_max, pi]
%               with angle_max = asin(NA / m_water).
%   info        struct with the constants used (m_water, m_yeast, NA,
%               angle_max), so they can be stored with the results.
%
%   Q_sca        partial scattering efficiency in angleRange   (r x 1)
%   Q_ext        extinction efficiency                         (r x 1)
%   intensity    |S1|^2 + |S2|^2 on the angular grid           (r x nAngle)
%   Q_sca_total  total scattering efficiency from coefficients (r x 1)
%                (use it to validate: Q_sca_total == Q_ext when m is real)

    % INIT INFORMATION
    m_water = 1.331;
    m_yeast = 1.41;
    NA      = 0.22;
    angle_max = asin(NA / m_water);          % acceptance half-angle in the medium

    info = struct('m_water', m_water, 'm_yeast', m_yeast, 'NA', NA, 'angle_max', angle_max);

    if nargin < 3 || isempty(angleRange)
        angleRange = 'forward';
    end
    if ischar(angleRange) || isstring(angleRange)
        switch lower(char(angleRange))
            case 'forward'
                angleRange = [0, angle_max];
            case 'backward'
                angleRange = [pi - angle_max, pi];
            otherwise
                error('angleRange must be ''forward'', ''backward'' or [theta_min theta_max].');
        end
    end

    assert(isscalar(lambda) && lambda > 0, 'lambda must be a positive scalar.');
    assert(all(r(:) > 0), 'r must be positive.');
    assert(numel(angleRange) == 2 && angleRange(2) > angleRange(1), 'angleRange must be [theta_min theta_max] with theta_max > theta_min.');

    r          = r(:);                       % r x 1
    lambda_med = lambda / m_water;           % wavelength in the medium
    m          = m_yeast / m_water;          % relative refractive index
    x          = (2*pi*r) ./ lambda_med;     % r x 1 size parameter

    % Angular grid: about 20 points per oscillation of the phase function
    span = angleRange(2) - angleRange(1);
    nAng = max(200, ceil(20 * max(x) * span / (2*pi)));
    angle = linspace(angleRange(1), angleRange(2), nAng);

    % Number of terms (Wiscombe-type cutoff, per particle)
    Lmax_vec = ceil(x + 4*(x.^(1/3) + 2));   % r x 1
    Lmax = max(Lmax_vec);
    L = 1:Lmax;                              % 1 x L

    [pi_L, tau_L] = pi_tau_fun(Lmax, angle); % expected L x nAngle
    assert(isequal(size(pi_L), [Lmax, nAng]), ...
        'pi_tau_fun must return Lmax x nAngle arrays.');

    a_L = a_L_fun(L, x, m);                  % r x L
    b_L = b_L_fun(L, x, m);                  % r x L
    mask = L <= Lmax_vec;                    % r x L
    a_L(~mask) = 0;
    b_L(~mask) = 0;

    % Amplitude functions. The matrix product already sums over L,
    % so no further sum is needed.
    coeff = (2*L + 1) ./ (L .* (L + 1));     % 1 x L
    S1 = (coeff .* a_L) * pi_L + (coeff .* b_L) * tau_L;   % r x nAngle
    S2 = (coeff .* b_L) * pi_L + (coeff .* a_L) * tau_L;   % r x nAngle

    intensity = abs(S1).^2 + abs(S2).^2;     % unpolarized intensity function

    % Partial scattering efficiency in the window (Bohren-Huffman normalization)
    Q_sca = (1 ./ x.^2) .* trapz(angle, intensity .* sin(angle), 2);   % r x 1

    % Extinction and total scattering from the coefficients (Van de Hulst 9.32)
    w = (2*L + 1)';                          % L x 1
    Q_ext       = (2 ./ x.^2) .* (real(a_L + b_L) * w);                 % r x 1
    Q_sca_total = (2 ./ x.^2) .* ((abs(a_L).^2 + abs(b_L).^2) * w);     % r x 1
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