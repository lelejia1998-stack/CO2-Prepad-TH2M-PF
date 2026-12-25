%% Bifurcation Probe B: CO2 Pre-Pad + Water & Pure CO2 at 45-deg, dSigma=3 MPa, Gc_NF = 10 N/m
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

% 1) CO2 Pre-Pad (20 s @ 1.5e-5 -> 20 s Water @ 3.0e-5)
Pp = default_paper2_NF_params('CO2_prepad', 'multi_attr');
Pp.Sxx       = -23e6;
Pp.Q_co2     = 1.5e-5;
Pp.NF.Gc_NF  = 10.0;
Pp.NF.k_NF   = 50 * Pp.km;
Pp.injSchedule = @(t) deal(Pp.Q_water*(t>Pp.t_switch+1e-12), Pp.Q_co2*(t<=Pp.t_switch+1e-12), ...
                           Pp.T_co2*(t<=Pp.t_switch+1e-12) + Pp.T_water*(t>Pp.t_switch+1e-12));
Pp.tList     = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
                21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
Pp.snapTimes = [20, 28, 40];
Pp.caseName  = 'Bif_CO2Prepad_Gc10';
outP = TH2M_solver_NF(Pp);

% 2) Pure SC-CO2 (20 s @ 3.0e-5)
Pc = Pp;
Pc.mode = 'CO2_only'; Pc.t_switch = 0;
Pc.injSchedule = @(t) deal(0, Pc.Q_water, Pc.T_co2);
Pc.tList     = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20];
Pc.snapTimes = [10, 20];
Pc.caseName  = 'Bif_PureCO2_Gc10';
outC = TH2M_solver_NF(Pc);

save(fullfile(p2Dir, 'res_bif_C.mat'), 'Pp', 'outP', 'Pc', 'outC', '-v7.3');
fprintf('=== Bifurcation Probe B (CO2 Pre-Pad & Pure CO2) Complete ===\n');
