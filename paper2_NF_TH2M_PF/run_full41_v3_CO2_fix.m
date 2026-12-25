%% Scheme B: Re-run ONLY V3 Pure SC-CO2 (with SUPG T-bound fix & refined Stage-2 dt=1s)
% Reuses already-verified clean V3 Pure Water (res_full41_v3_A.mat: outW)
% and V3 CO2 Pre-Pad (res_full41_v3_B.mat: outP) without re-running them!

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

A = load(fullfile(p2Dir, 'res_full41_v3_A.mat'), 'Pc');
Pc = A.Pc;
% Refine Stage-2 time step to dt=1 s on [30, 40] s to prevent rapid-extension staggered spikes
Pc.tList      = [0, 1, 2, 4, 8, 12, 16, 20, ...
                 21, 22, 23, 24, 26, 28, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40];
Pc.snapTimes  = [20, 28, 34, 40];
Pc.maxItG     = 14;
Pc.printEvery = true;
Pc.caseName   = 'FullV3_PureCO2_0_40s_fix';

outC_fix = TH2M_solver_NF(Pc);

fprintf('Pure SC-CO2 fix Tmin over all steps = %.2f K (expected >= 313.15 K)\n', min(outC_fix.hist.T_min));
save(fullfile(p2Dir, 'res_full41_v3_CO2_fix.mat'), 'Pc', 'outC_fix', '-v7.3');
fprintf('=== V3 Pure SC-CO2 Fix Complete ===\n');
