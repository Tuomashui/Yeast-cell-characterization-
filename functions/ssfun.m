function ss = ssfun(theta, data)
    y = data.ydata;
    opt.lambda = 1.15; %mikrometri
    opt.Dresolution = 1; %mikrometri
    opt.mu = theta(1);
    opt.sigma = theta(2);
    opt.theta_s = linspace(0.1, pi+0.1, 50);
    i_mie = totalintensity_fun(opt);
    ss = sum((y - i_mie).^2);
end