function prior = priorfun(data, theta)
    prior = 0;
    % theta ~ lognormal
    prior = prior - 0.5*(theta(1)/0.05)^2;
    prior = prior - 0.5*(theta(2)/0.05)^2;
    prior = prior - 0.5*(theta(3)/0.05)^2;
    prior = prior - 0.5*(theta(4)/0.05)^2;
end