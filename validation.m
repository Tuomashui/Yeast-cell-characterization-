clc; close all; clearvars;
addpath('functions')
% Use exactly the same parameters for every grid:
 mu1 = 8; sigma = 0.05; I0 = 1; Baseline = 0; CovNoise = 0.102;
 thetatest = [mu1, sigma, I0, Baseline, CovNoise];

% Evaluate integral_fun using separately prepared data structures
% containing matching radius grids and Mie tables.

temp = load('DATA/2026/mie_grid800.mat');
miegrid800 = temp.mie;
ext = miegrid800.Q_ext - miegrid800.Q_scaF;

test_size_identifiability

[I, N] = integral_fun(miegrid800, thetatest);

g = pi*miegrid800.radius.^2 .* N .* (ext(:,:));
%%
close all; subplot(1,2,1); plot(I); subplot(1,2,2); plot(N);