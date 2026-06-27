function y = modelfun(data, theta)
    t = data.xdata;
    opts.lambda = 0.956; %mikrometri
    opts.Dresolution = 0.1; %mikrometri
    opts.Dmax = theta(1);
    opts.Dmin = 0.01;
    opts.Dmu = 1;
    opts.Dsigma = 1;
    opts.theta_s = pi/180 * asind(0.22);
    opts.m_yeast = 1.4;
    opts.m_water = 1.331;
    I_mie = totalintensity_fun(opts);

    y = I_mie;

end