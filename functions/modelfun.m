function y = modelfun(data, theta)

    opt.lambda = 1;
    opt.Dresolution = 0.5;

    opt.mu = theta(1);
    opt.sigma = theta(2);

    opt.theta_s = linspace(0.01, pi, 50);

    [itot, ~, ~, ~, ~, ~, ~] = totalintensity_fun(opt);

    y = itot;

end