%% Full-Domain Parallel 45-deg NF: Strictly Equal-Volume & Equal-Temperature 0-40 s Comparison (V2) — Batch B
% Runs (3) CO2 Pre-Pad + Water (0-20 s CO2 @ 1.5e-5 -> 20-40 s Water @ 4.5e-5, V_tot = 1.20e-3 m^2, dT=40 K)
% Shares bit-for-bit identical 0-20 s prefix with Pure SC-CO2 in Batch A!

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.5e-5; Q2 = 4.5e-5; tsw = 20.0;
tL = [0, 1, 2, 4, 8, 12, 16, 20, ...
      21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
snaps = [20, 28, 34, 40];

Pp = default_paper2_NF_params('CO2_prepad', 'multi_attr');
Pp.fullDomain     = true;
Pp.halfSym        = false;
Pp.symFactor      = 1;
Pp.mesh           = struct('x',[0 8], 'y',[-2 2], 'fx',[3.35 4.65], 'fy',[-0.13 0.13], 'h',0.009, 'r',1.38);
Pp.ell            = 2 * Pp.mesh.h;  % 0.018 m
Pp.crack          = struct('xc',4.0, 'a0',0.027);
Pp.inj            = [4.0, 0.0];
Pp.Sxx            = -23e6;
Pp.Syy            = -20e6;
Pp.km             = 1.3e-15;
Pp.mu_L           = 1.0e-3;
Pp.T_co2          = Pp.Tr - 40;
Pp.T_water        = Pp.Tr - 40;     % IDENTICAL injection temperature (dT = 40 K)
Pp.NF.segs        = [4.035, -0.045, 4.175,  0.095; ...
                     3.965,  0.045, 3.825, -0.095];
Pp.NF.Gc_NF       = 18.0;
Pp.NF.eta_CO2_m   = 0.18;
Pp.NF.eta_CO2_NF  = 0.50;
Pp.NF.flatW_Gc    = 1.1 * Pp.ell;
Pp.NF.halfW_Gc    = 1.6 * Pp.ell;
Pp.NF.k_NF        = 100 * Pp.km;
Pp.NF.flatW       = 0.5 * Pp.ell;
Pp.NF.halfW       = 1.5 * Pp.ell;
Pp.t_switch       = tsw;
Pp.Q_co2          = Q1;
Pp.Q_water        = Q2;
Pp.injSchedule    = @(t) deal(Q2*(t>tsw+1e-12), Q1*(t<=tsw+1e-12), ...
                              Pp.T_co2*(t<=tsw+1e-12) + Pp.T_water*(t>tsw+1e-12));
Pp.tList          = tL;
Pp.snapTimes      = snaps;
Pp.printEvery     = true;
Pp.caseName       = 'FullV2_CO2Prepad_0_40s';

outP = TH2M_solver_NF(Pp);

save(fullfile(p2Dir, 'res_full41_v2_B.mat'), 'Pp', 'outP', '-v7.3');
fprintf('=== Full-Domain V2 Equal-V Equal-T Batch B Complete ===\n');
