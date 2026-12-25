%% Sec 4.1 Batch B: CO2 Pre-Pad (Proposed Multi-NF) & CO2 Pre-Pad (No-NF reference) (pb_m = 10 kPa)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

P3 = default_paper2_NF_params('CO2_prepad', 'multi_attr');
P3.caseName = 'S41_CO2Prepad_MultiNF';
out3 = TH2M_solver_NF(P3);

P4 = default_paper2_NF_params('CO2_prepad', 'none');
P4.caseName = 'S41_CO2Prepad_NoNF';
out4 = TH2M_solver_NF(P4);

save(fullfile(p2Dir, 'res_S41_B.mat'), 'P3', 'out3', 'P4', 'out4', '-v7.3');
fprintf('=== S41 Batch B Complete ===\n');
