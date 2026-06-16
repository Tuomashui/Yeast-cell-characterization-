function ss = ssfun(theta, data)
    y = data.ydata;
    opts.lambda =linspace(0.9, 1.7, 10); %mikrometri
    opts.Dresolution = 1; %mikrometri
    opts.Dmax = 8;
    opts.Dmin = 1;
    opts.mu = theta(2);
    opts.sigma = theta(1);
    opts.theta_s = pi/180 * 10;
    opts.m_yeast = 1.40;
    opts.m_water = 1.33;

    i_mie = totalintensity_fun(opts);
    ss = sum((y - i_mie).^2);
end