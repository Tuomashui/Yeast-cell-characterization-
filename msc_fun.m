function [msc] = msc_fun(data)
    [wvl, time] = size(data);
    msc = zeros(wvl, time);
    msc_a = zeros(1, wvl);
    msc_b = zeros(1, wvl);
    
    S_mean = mean(data, 1)';
    for i = 1:wvl
        Y = data(i, :)';
        %disp([size(Y), size(S_mean)])
        eX = [ones(time,1), S_mean];
        ebeta = regress(Y,eX);
        msc_a(i) = ebeta(1);
        msc_b(i) = ebeta(2);
        msc(i, :) = (Y - msc_a(i)) / msc_b(i);
    end
end