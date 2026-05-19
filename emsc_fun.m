function emsc = emsc_fun(data)
    [wvl, time] = size(data);
    emsc = zeros(wvl,time); % n= 1202 m = 120
    X = zeros(time,wvl);
    d1 = zeros(wvl,time);
    d2 = zeros(wvl,time);
    lambda = (1:wvl)';
    S_mean = mean(data, 2);
    for i = 1:time
        Y = data(:, i);
        X = [ones(wvl,1), S_mean, lambda, lambda.^2];
        beta = regress(Y, X);
        msc_a(i) = beta(1);
        msc_b(i) = beta(2);
        d1(i) = beta(3);
        d2(i) = beta(4);
        % Extended MSC
        emsc(:, i) = (Y - msc_a(i) - d1(i)*lambda - d2(i)*lambda.^2) / msc_b(i);
    end
    emsc = mean(emsc);
end