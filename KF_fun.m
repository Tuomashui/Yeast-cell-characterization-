function [kalman_X_filter] = KF_fun(data)
    % data: M x N (aallonpituus x aika)
    % t: 1 x N tai N x 1, ajanhetket

    [M, N] = size(data);  % M = aallonpituudet, N = aika
    kalman_X_filter = zeros(M, N);
    kalman_Cov_filter = zeros(M, N);
    t = 1:N;
    % Kalman-parametrit
    lambda = 1;
    sigma_noise = 2;  % mittauskohinan std
    sigma = 2;        % prosessikohinan std

    % Alustukset: yksi rivi per aallonpituus
    x_pred = zeros(M, 1);      % ennuste aallonpituuksille
    Cov_pred = 50*ones(M, 1);  % ennustekovarianssi

    for i = 1:N  % kuljetaan ajan mukaan
        if i > 1
            dt = t(i) - t(i-1);
            F = exp(-lambda*dt);
            Q = (sigma^2/(2*lambda)) * (1 - exp(-2*lambda*dt));

            % Ennustevaihe kaikille aallonpituuksille
            x_pred = F * kalman_X_filter(:, i-1);
            Cov_pred = F^2 * kalman_Cov_filter(:, i-1) + Q;
        end

        % Mittauspäivitys
        H = 1;
        R = sigma_noise^2;
        S = Cov_pred + R;
        K = Cov_pred ./ S;
        x_pred = x_pred + K .* (data(:, i) - x_pred);
        Cov_pred = (1 - K) .* Cov_pred;

        % Tallenna
        kalman_X_filter(:, i) = x_pred;
        kalman_Cov_filter(:, i) = Cov_pred;
    end
end