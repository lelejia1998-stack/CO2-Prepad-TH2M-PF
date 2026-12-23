%% Stage 1 : HM phase-field hydraulic fracturing (single phase, isothermal)
% Ref: Liu et al. (2025) Computers and Geotechnics 188, 107596
%   caseName = 'KGD'        -> Sec. 4.2 benchmark (vs. analytical solution)
%   caseName = 'S51_water'  -> Sec. 5.1 single pre-existing crack, water
clear; close all; clc;
caseName = 'KGD';

P   = stage1_params(caseName);
out = HF_solver(P);
stage1_plot(out, P);
save(['result_' caseName '.mat'], 'out', 'P', '-v7.3');
