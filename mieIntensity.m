function [I1, I2, S1, S2] = mieIntensity(theta, an, bn)
    Nmax = length(an);
    mu = cos(theta);
    S1 = zeros(size(theta));
    S2 = zeros(size(theta));
    % alustetaan kulmafunktiot
    pi_nm1 = zeros(size(theta));
    pi_n = ones(size(theta));
    
    for n = 1:Nmax
        % tau_n
        tau_n = n .* mu .* pi_n - (n + 1) .* pi_nm1;
        coeff = (2*n + 1) / (n*(n+1));
        % Mie amplitudes
        S1 = S1 + coeff .* (an(n) .* pi_n + bn(n) .* tau_n);
        S2 = S2 + coeff .* (an(n) .* tau_n + bn(n) .* pi_n);
        
        % rekursio pi_n:lle
        pi_np1 = ((2*n + 1)/(n + 1)) .* mu .* pi_n - (n/(n + 1)) .* pi_nm1;
        pi_nm1 = pi_n;
        pi_n = pi_np1;
    end
    % intensiteetit
    I1 = abs(S1).^2;
    I2 = abs(S2).^2;

end