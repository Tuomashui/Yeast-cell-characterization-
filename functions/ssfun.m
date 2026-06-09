function ss = ssfun(theta, data)
    y = log(data.ydata);
    opt.lambda = 1;
    opt.Dresolution = theta(3); % MAX 25
    opt.mu = theta(1);
    opt.sigma = theta(2);
    opt.theta = pi/10;
    opt.Distribution = 'True';

    %tic
    [itot, ~, ~, ~, ~, ~, ~] = totalintensity_fun(opt);
    itot = log(itot);
    ss = sum((y - itot).^2);
end