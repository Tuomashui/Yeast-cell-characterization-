function y = modelfun(~, theta)

    opts.lambda = linspace(0.9, 1.7, 15); %mikrometri
    opts.Dresolution = 0.3; %mikrometri
    opts.Dmax = 10;
    opts.Dmin = 0.001;
    opts.mu = theta(2);
    opts.sigma = theta(1);
    opts.theta_s = pi/180 * 10;
    opts.m_yeast = 1.40;
    opts.m_water = 1.33;
    I_mie = totalintensity_fun(opts);

    y = I_mie;

end