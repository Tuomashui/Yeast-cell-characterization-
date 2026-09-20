function prior = priorfun(theta)
    
    prior = 0;
    % theta ~ lognormal
    prior = prior - 0.5*(theta(1)/0.05)^2;
end