function ss = ssfun(theta, data)
% TÄTÄ FUNKTIOTA EI KÄYTETÄ 22.6.2026
    y = data.ydata(:,2);
    opts.lambda = linspace(0.9, 1.7, 12); %mikrometri
    opts.Dresolution = 0.3; %mikrometri
    opts.Dmax = theta(1);
    opts.Dmin = 0.01;
    opts.mu = theta(2);
    opts.sigma = theta(3);
    opts.theta_s = pi/180 * 10;
    opts.m_yeast = 1.40;
    opts.m_water = 1.33;
    disp('haloo')
    i_mie = totalintensity_fun(opts);
    
    ss = sum((y - i_mie).^2);
end