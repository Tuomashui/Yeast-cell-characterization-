function ss = ssfun(theta, data)

    options.lambda = 0.500;
    options.matrixSize = 128;
    options.D = theta(1);
    options.mu = 0.3;
    options.sigma = 1;
    amplitude = 1;
    options.theta_s = 0.002;
    y = data.ydata;
    [itot,~,~] = totalintensity_fun(options);
    %baseline = emsc_fun(y);
    %size(baseline)
    model_y = itot + amplitude;
   
    ss = sum((y - model_y).^2);
    %disp(ss);

end