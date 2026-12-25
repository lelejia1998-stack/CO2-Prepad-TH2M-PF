%% Full-Domain Parallel 45-deg NF: Strictly Equal-Volume 0-40 s Comparison — Batch B
% Runs (3) CO2 Pre-Pad + Water (0-20 s CO2 @ 1e-5 -> 20-40 s Water @ 3e-5, V_tot = 8.0e-4)
% Shares identical 0-20 s prefix with Pure CO2 in Batch A!

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.0e-5; Q2 = 3.0e-5; tsw = 20.0;
tL = [0, 0.5, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
      21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
snaps = [20, 28, 34, 40];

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
Pp.t_switch    = tsw;
Pp.Q_co2       = Q1;
Pp.Q_water     = Q2;
Pp.injSchedule = @(t) deal(Q2*(t>tsw+1e-12), Q1*(t<=tsw+1e-12), ...
                           Pp.T_co2*(t<=tsw+1e-12) + Pp.T_water*(t>tsw+1e-12));
Pp.tList       = tL;
Pp.snapTimes   = snaps;
Pp.printEvery  = true;
Pp.caseName    = 'FullFair_CO2Prepad_0_40s';

outP = TH2M_solver_NF(Pp);

save(fullfile(p2Dir, 'res_full41_fair_B.mat'), 'Pp', 'outP', '-v7.3');
fprintf('=== Full-Domain Fair 0-40 s Batch B Complete ===\n');
