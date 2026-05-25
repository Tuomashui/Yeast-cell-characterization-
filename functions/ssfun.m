function ss = ssfun(theta, data)

    y = data.ydata;
    options.lambda = linspace(0.95,1.7,128);
    options.Dresolution = theta(1); % MAX 25
    options.mu = theta(2);
    options.sigma = theta(3);
    I0 = theta(4);
    options.theta_s = theta(5); %linspace(0.05,pi+0.05,100); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
    %tic
    itot = totalintensity_fun(options);
    %toc
    %Absorbance = -log(itot./I0);

    %baseline = emsc_fun(y);
    %size(baseline)
    %model_y = Absorbance;
   
    ss = sum((y - itot).^2);
    %disp(ss);

end