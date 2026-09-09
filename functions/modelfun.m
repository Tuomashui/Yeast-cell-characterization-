function I = modelfun(data, theta, opts)
    %y = data.ydata(:,2);
    opts.t = data.xdata;
    opts.Dmu = theta(1); %theta(2) ./ (1 + ((theta(2)-theta(1))/theta(1)).*exp(-theta(3).*opts.t));
    opts.Dsigma = theta(2);
    opts.k = theta(3);
    opts.D = linspace(0.0001, 50, 300);
    I = integral_fun(data, opts);
end