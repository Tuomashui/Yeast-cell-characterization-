function y = modelfun(data, theta)
   
    opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
    opts.lambda = opts.lambda(1:5:30,:); %mikrometri
    
    opts.m_yeast = 1.4; % * opts.tsize;
    opts.m_water = 1.331;
    angle = asin(0.22);
    opts.theta_s = angle;
    opts.NW = theta(1);
    opts.Dmu = log(theta(2));
    opts.Dsigma = theta(3);
    opts.muW = theta(4);
    opts.sigmaW = theta(5);
    opts.D = linspace(0.0001,30,160);

    I = totalintensity_fun(opts);
    size(I);
    y = I';

end