%% Full-Domain Parallel 45-deg NF: Strictly Equal-Volume 0-40 s Comparison — Batch A
% Matches exact user table (V_tot = 8.0e-4 m^2 for ALL 3 cases!):
%   Stage 1 (0-20 s):  Q1 = 1.0e-5 m^2/s  (V1 = 2.0e-4 m^2)
%   Stage 2 (20-40 s): Q2 = 3.0e-5 m^2/s  (V2 = 6.0e-4 m^2)
%   Total injected volume = 8.0e-4 m^2 identically!
% Batch A runs: (1) Pure Water (0-40 s) & (2) Pure CO2 (0-40 s).

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.0e-5; Q2 = 3.0e-5; tsw = 20.0;
tL = [0, 0.5, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
      21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
snaps = [20, 28, 34, 40];

P0 = default_paper2_NF_params('CO2_prepad', 'multi_attr');
P0.fullDomain  = true;
P0.halfSym     = false;
P0.symFactor   = 1;
P0.mesh        = struct('x',[0 8], 'y',[-2 2], 'fx',[3.60 4.40], 'fy',[-0.12 0.12], 'h',0.008, 'r',1.38);
P0.ell         = 2 * P0.mesh.h;  % 0.016 m
P0.crack       = struct('xc',4.0, 'a0',0.024);
P0.inj         = [4.0, 0.0];
P0.Sxx         = -23e6;
P0.Syy         = -20e6;
P0.NF.segs     = [4.03, -0.04, 4.17,  0.10; ...
                  3.97,  0.04, 3.83, -0.10];
P0.NF.Gc_NF    = 10.0;
P0.NF.flatW_Gc = 1.1 * P0.ell;
P0.NF.halfW_Gc = 1.6 * P0.ell;
P0.NF.k_NF     = 50 * P0.km;
P0.NF.flatW    = 0.5 * P0.ell;
P0.NF.halfW    = 1.5 * P0.ell;
P0.t_switch    = tsw;
P0.Q_co2       = Q1;
P0.Q_water     = Q2;
P0.tList       = tL;
P0.snapTimes   = snaps;
P0.printEvery  = true;

% 1) Pure Water (0-20 s Water @ 1e-5 -> 20-40 s Water @ 3e-5, V_tot = 8.0e-4)
Pw = P0;
Pw.mode = 'Water_only'; Pw.fluid = 'Water'; Pw.singlePhase = true;
Pw.injSchedule = @(t) deal(Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), 0, Pw.T_water);
Pw.caseName = 'FullFair_PureWater_0_40s';
outW = TH2M_solver_NF(Pw);

% 2) Pure SC-CO2 (0-20 s CO2 @ 1e-5 -> 20-40 s CO2 @ 3e-5, V_tot = 8.0e-4)
Pc = P0;
Pc.mode = 'CO2_only'; Pc.fluid = 'CO2'; Pc.singlePhase = false;
Pc.injSchedule = @(t) deal(0, Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), Pc.T_co2);
Pc.caseName = 'FullFair_PureCO2_0_40s';
outC = TH2M_solver_NF(Pc);

save(fullfile(p2Dir, 'res_full41_fair_A.mat'), 'Pw', 'outW', 'Pc', 'outC', '-v7.3');
fprintf('=== Full-Domain Fair 0-40 s Batch A Complete ===\n');
