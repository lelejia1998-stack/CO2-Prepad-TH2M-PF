%% Full-Domain Sec. 4.4 (Stage-2 Water Injection Rate): Q_water = 2.5e-5 m^2/s (Equal V_w = 1.00e-3 m^2)
% Reuses baseline Q_water = 5.0e-5 m^2/s (dt_w = 20 s) from res_full41_v3_B.mat!
% Fixed Stage-1 CO2 pre-pad: 0-20 s @ Q_CO2 = 1.8e-5 m^2/s, dT = 40 K.
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

B = load(fullfile(p2Dir, 'res_full41_v3_B.mat'), 'Pp');
P = B.Pp;
Qw = 2.5e-5;
P.Q_water = Qw;
P.tList = [0, 1, 2, 4, 8, 12, 16, 20, ...
           22, 24, 26, 28, 30, 34, 38, 42, 46, 50, 55, 60];
P.injSchedule = @(t) deal(Qw*(t>P.t_switch+1e-12), P.Q_co2*(t<=P.t_switch+1e-12), ...
                          P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
P.maxItG = 16;
P.snapTimes = [20, 40, 60];
P.caseName = 'Full44_Qw_25';

out = TH2M_solver_NF(P);
save(fullfile(p2Dir, 'res_full44_Qw_25.mat'), 'P', 'out', 'Qw', '-v7.3');
fprintf('=== Full44 Q_water = 2.5e-5 Complete (Vw=%.3e, Tmin=%.2f K) ===\n', out.hist.V_w_inj(end), min(out.hist.T_min));
