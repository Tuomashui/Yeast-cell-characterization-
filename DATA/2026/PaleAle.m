clc
close all
clearvars
load("mashdata.mat")
load("Boildata.mat")
load("YeastBloatdata.mat")
load("PAdata.mat")
wvl = linspace(956, 1701, 128);
mash = mash(550:2:end-5, 1:end-1); % sekoilu poistettu alusta
t1 = 1:size(mash,1);
figure; mesh(wvl, t1, mash); xlabel('wvl'); ylabel('Time')

Boiling = Boiling([15:22,40:47], 1:end-1);
t2 = 1:size(Boiling,1);
figure; mesh(wvl, t2, Boiling); xlabel('wvl'); ylabel('Time')

YeastBloat = YeastBloat(1:20:end, 1:end-1);
t2 = 1:size(YeastBloat,1);
figure; mesh(wvl, t2, YeastBloat); xlabel('wvl'); ylabel('Time')

paleAlefermentation = paleAlefermentation([1:10:10900, 11000:10:end-5], 1:end-1);
t2 = 1:size(paleAlefermentation,1);
figure; mesh(wvl, t2, paleAlefermentation); xlabel('wvl'); ylabel('Time')