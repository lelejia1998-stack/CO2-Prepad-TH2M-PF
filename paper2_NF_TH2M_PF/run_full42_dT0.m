%% Full-Domain Sec. 4.2 (CO2 Pre-Pad Injection Temperature Sensitivity): dT_CO2 = 0 K (Isothermal Pre-Pad)
% Exact V3-Clean full-domain baseline (reuses dT_CO2=40 K from res_full41_v3_B.mat!)
% Fixed Stage-2 water temperature T_water = Tr - 40 = 313.15 K; ONLY T_co2 varies!
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

B = load(fullfile(p2Dir, 'res_full41_v3_B.mat'), 'Pp');
P = B.Pp;
dT_co2 = 0;
P.T_co2 = P.Tr - dT_co2;   % 353.15 K (isothermal CO2 pre-pad)
P.T_water = P.Tr - 40;     % fixed 313.15 K Stage-2 water
P.injSchedule = @(t) deal(P.Q_water*(t>P.t_switch+1e-12), P.Q_co2*(t<=P.t_switch+1e-12), ...
                          P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
P.maxItG = 16;
P.snapTimes = [20, 34, 40];
P.caseName = 'Full42_dT0';

out = TH2M_solver_NF(P);
save(fullfile(p2Dir, 'res_full42_dT0.mat'), 'P', 'out', 'dT_co2', '-v7.3');
fprintf('=== Full42 dT_CO2 = 0 K Complete (Tmin=%.2f K) ===\n', min(out.hist.T_min));
