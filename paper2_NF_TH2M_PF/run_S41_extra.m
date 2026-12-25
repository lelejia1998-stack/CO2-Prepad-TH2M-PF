%% Sec 4.1 Extra: Conventional Single-Stage Pure Water (0-20 s @ 3e-5) + Clean 2-Stage Pure CO2 (no he_eff cap)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

% 1) Conventional single-stage Pure Water (equal Stage-2 water volume 6.0e-4 m^2, 0-20 s @ 3e-5)
Pw1 = default_paper2_NF_params('Water_only', 'multi_attr');
Pw1.t_switch    = 0;
Pw1.injSchedule = @(t) deal(Pw1.Q_water, 0, Pw1.T_water);
Pw1.tList       = [0, 0.5, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20];
Pw1.snapTimes   = [6, 12, 20];
Pw1.caseName    = 'S41_Water_1St_20s';
outW1 = TH2M_solver_NF(Pw1);

% 2) Clean 2-stage Pure SC-CO2 (0-20 s @ 1e-5 -> 20-40 s @ 3e-5, standard M.he)
Pc2 = default_paper2_NF_params('CO2_only', 'multi_attr');
Pc2.caseName = 'S41_CO2_2St_Clean';
outC2 = TH2M_solver_NF(Pc2);

save(fullfile(p2Dir, 'res_S41_extra.mat'), 'Pw1', 'outW1', 'Pc2', 'outC2', '-v7.3');
fprintf('=== S41 Extra Complete ===\n');
