%% Sec 4.1 Batch A: Water-only vs CO2-only on 45-deg Multi-Attribute NF (pb_m = 10 kPa)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

P1 = default_paper2_NF_params('Water_only', 'multi_attr');
P1.caseName = 'S41_WaterOnly';
out1 = TH2M_solver_NF(P1);

P2 = default_paper2_NF_params('CO2_only', 'multi_attr');
P2.caseName = 'S41_CO2Only';
out2 = TH2M_solver_NF(P2);

save(fullfile(p2Dir, 'res_S41_A.mat'), 'P1', 'out1', 'P2', 'out2', '-v7.3');
fprintf('=== S41 Batch A Complete ===\n');
