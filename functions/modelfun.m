function model = modelfun(data, theta)
   
    y = data.ydata(:,2);
    opts.t = data.xdata;
    opts.Dmu = theta(1)+theta(2)*opts.t;
    opts.Dsigma = theta(3);

    opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
    opts.lambda = opts.lambda(1:10:end,:); %mikrometri

    % * opts.tsize;
    opts.m_water = 1.331;
    opts.m_yeast = 1.4;
    angle = asin(0.22);
    opts.theta_s = angle;
   
    opts.m_yeast = 1.4;
    opts.sigmaW = 1;
    opts.D = linspace(0.0001,35,300);
    model = totalintensity_fun(opts);
    %disp('täällä ei pitäisi olla')
end