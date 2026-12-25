%% Full-Domain Sec. 4.3 (Pre-Pad CO2 Injection Rate): Q_CO2 = 0.8e-5 m^2/s (Weak Sub-Fracturing)
% Reuses baseline Q_CO2 = 1.8e-5 m^2/s from res_full41_v3_B.mat!
% Fixed Stage-2 water: 20-40 s @ Q_water = 5.0e-5 m^2/s, dT = 40 K for both fluids.
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

B = load(fullfile(p2Dir, 'res_full41_v3_B.mat'), 'Pp');
P = B.Pp;
Qco2 = 0.8e-5;
P.Q_co2 = Qco2;
P.injSchedule = @(t) deal(P.Q_water*(t>P.t_switch+1e-12), Qco2*(t<=P.t_switch+1e-12), ...
                          P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
P.maxItG = 16;
P.snapTimes = [20, 34, 40];
P.caseName = 'Full43_Qco2_08';

out = TH2M_solver_NF(P);
save(fullfile(p2Dir, 'res_full43_Qco2_08.mat'), 'P', 'out', 'Qco2', '-v7.3');
fprintf('=== Full43 Q_CO2 = 0.8e-5 Complete (Tmin=%.2f K) ===\n', min(out.hist.T_min));
