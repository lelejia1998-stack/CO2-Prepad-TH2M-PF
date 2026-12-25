%% Full-Domain Sec. 4.3 (Pre-Pad CO2 Injection Rate): Q_CO2 = 3.5e-5 m^2/s (Moderate Pre-Fracturing)
% Reuses baseline Q_CO2 = 1.8e-5 m^2/s from res_full41_v3_B.mat!
% Uses refined dt=1s on [10,20]s to smoothly resolve Stage-1 initiation & NF communication.
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

B = load(fullfile(p2Dir, 'res_full41_v3_B.mat'), 'Pp');
P = B.Pp;
Qco2 = 3.5e-5;
P.Q_co2 = Qco2;
P.tList = [0, 1, 2, 4, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, ...
           22, 24, 26, 28, 30, 32, 34, 36, 38, 40];
P.injSchedule = @(t) deal(P.Q_water*(t>P.t_switch+1e-12), Qco2*(t<=P.t_switch+1e-12), ...
                          P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
P.maxItG = 14;
P.snapTimes = [20, 34, 40];
P.caseName = 'Full43_Qco2_35';

out = TH2M_solver_NF(P);
save(fullfile(p2Dir, 'res_full43_Qco2_35.mat'), 'P', 'out', 'Qco2', '-v7.3');
fprintf('=== Full43 Q_CO2 = 3.5e-5 Complete (Tmin=%.2f K) ===\n', min(out.hist.T_min));
