%% Full-Domain Parallel 45-deg NF Probe B (Liu et al. 2025 Fig. 14 layout)
% Tests CO2 Pre-Pad + Water & Pure SC-CO2 at Gc_NF = 10 N/m, dSigma = 3 MPa
% on the exact 8 m x 4 m centrosymmetric parallel 45-deg NF full domain.

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Pp = default_paper2_NF_params('CO2_prepad', 'multi_attr');
Pp.fullDomain  = true;
Pp.halfSym     = false;
Pp.symFactor   = 1;
Pp.mesh        = struct('x',[0 8], 'y',[-2 2], 'fx',[3.60 4.40], 'fy',[-0.12 0.12], 'h',0.008, 'r',1.38);
Pp.ell         = 2 * Pp.mesh.h;  % 0.016 m
Pp.crack       = struct('xc',4.0, 'a0',0.024);
Pp.inj         = [4.0, 0.0];
Pp.Sxx         = -23e6;
Pp.Syy         = -20e6;
Pp.NF.segs     = [4.03, -0.04, 4.17,  0.10; ...
                  3.97,  0.04, 3.83, -0.10];
Pp.NF.Gc_NF    = 10.0;
Pp.NF.flatW_Gc = 1.1 * Pp.ell;
Pp.NF.halfW_Gc = 1.6 * Pp.ell;
Pp.NF.k_NF     = 50 * Pp.km;
Pp.NF.flatW    = 0.5 * Pp.ell;
Pp.NF.halfW    = 1.5 * Pp.ell;
Pp.Q_co2       = 1.5e-5;
Pp.injSchedule = @(t) deal(Pp.Q_water*(t>Pp.t_switch+1e-12), Pp.Q_co2*(t<=Pp.t_switch+1e-12), ...
                           Pp.T_co2*(t<=Pp.t_switch+1e-12) + Pp.T_water*(t>Pp.t_switch+1e-12));
Pp.tList       = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
                  21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
Pp.snapTimes   = [20, 28, 40];
Pp.printEvery  = true;
Pp.caseName    = 'Full_CO2Prepad_Gc10_dS3';

outP = TH2M_solver_NF(Pp);

Pc = Pp;
Pc.mode = 'CO2_only'; Pc.t_switch = 0;
Pc.injSchedule = @(t) deal(0, Pc.Q_water, Pc.T_co2);
Pc.tList       = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20];
Pc.snapTimes   = [10, 20];
Pc.caseName    = 'Full_PureCO2_Gc10_dS3';

outC = TH2M_solver_NF(Pc);

save(fullfile(p2Dir, 'res_full_probe_B.mat'), 'Pp', 'outP', 'Pc', 'outC', '-v7.3');
fprintf('=== Full-Domain Probe B Complete ===\n');
