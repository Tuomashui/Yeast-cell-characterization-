function ss = ssfun(theta, data)
    y = log(data.ydata);
    opt.lambda = 1;
    opt.Dresolution = theta(3); % MAX 25
    opt.mu = theta(1);
    opt.sigma = theta(2);
    opt.theta_s = linspace(0.01, pi,128); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
    %tic
    [itot, ~, ~, ~, ~, ~, ~] = totalintensity_fun(opt);
    itot = log(itot);
    ss = sum((y - itot).^2);
end