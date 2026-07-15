function model = modelfun(data, theta)
    y = data.ydata(:,2);
    opts.t = data.xdata;
    opts.Dmu = theta(2) ./ (1 + ((theta(2)-theta(1))/theta(1)).*exp(-theta(3).*opts.t)).^(1/theta(4));
    opts.Dsigma = theta(5) + theta(4).*opts.Dmu;


    I = integral_fun(data, opts);
    model = I;
end