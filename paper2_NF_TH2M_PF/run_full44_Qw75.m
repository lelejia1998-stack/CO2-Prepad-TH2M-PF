%% Full-Domain Sec. 4.4 (Stage-2 Water Injection Rate): Q_water = 7.5e-5 m^2/s (Equal V_w = 1.00e-3 m^2)
% Reuses baseline Q_water = 5.0e-5 m^2/s (dt_w = 20 s) from res_full41_v3_B.mat!
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

B = load(fullfile(p2Dir, 'res_full41_v3_B.mat'), 'Pp');
P = B.Pp;
Qw = 7.5e-5;
tEnd = 20.0 + 1.00e-3 / Qw;  % 33.3333 s
P.Q_water = Qw;
P.tList = [0, 1, 2, 4, 8, 12, 16, 20, ...
           21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, tEnd];
P.injSchedule = @(t) deal(Qw*(t>P.t_switch+1e-12), P.Q_co2*(t<=P.t_switch+1e-12), ...
                          P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
P.maxItG = 16;
P.snapTimes = [20, 27, tEnd];
P.caseName = 'Full44_Qw_75';

out = TH2M_solver_NF(P);
save(fullfile(p2Dir, 'res_full44_Qw_75.mat'), 'P', 'out', 'Qw', '-v7.3');
fprintf('=== Full44 Q_water = 7.5e-5 Complete (Vw=%.3e, Tmin=%.2f K) ===\n', out.hist.V_w_inj(end), min(out.hist.T_min));
