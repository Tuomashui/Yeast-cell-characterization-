function ss = ssfun(theta, data)

    options.lambda = linspace(0.956, 1.702, 128);
    options.D = theta(1);
    options.mu = theta(2);
    options.sigma = theta(3);
    amplitude = theta(4);
    options.theta_s = theta(5);
    y = data.ydata;
    [itot,~,~] = totalintensity_fun(options);
    %baseline = emsc_fun(y);
    %size(baseline)
    model_y = itot + amplitude;
   
    ss = sum((y - model_y).^2);
    %disp(ss);

end