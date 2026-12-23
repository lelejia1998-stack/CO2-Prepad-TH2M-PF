%% Full 1/2-Symmetric 45-deg NF Process Comparison — Batch B (Cases 3 & 4)
% Case 3: CO2 Pre-Pad (20 s @ 1e-5) -> Water Main Frac (16 s @ 3e-5) + Proposed Multi-Attr NF
% Case 4: CO2 Pre-Pad (20 s @ 1e-5) -> Water Main Frac (16 s @ 3e-5) + Liu (2025) Gc-only NF

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

tPrepad = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
           21, 22, 23, 24, 25, 26, 28, 30, 32, 34, 36];
meshCfg = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.28], 'fy',[-0.12 0.12], 'h',0.005, 'r',1.32);

% --- Case 3: CO2 Pre-Pad + Proposed Multi-Attr 45-deg NF ---
P3 = default_NF_params('CO2_prepad', 'DualCap_hyst', 'multi_attr');
P3.halfSym     = true;
P3.symFactor   = 2;
P3.Sxx = -21e6;  P3.Syy = -20e6;
P3.BC.pb_m     = 0.3e6;
P3.BC.pb_f     = 1.0e3;
P3.artDiff     = 1.0;
P3.lumpMass    = true;
P3.mesh        = meshCfg;
P3.ell         = 2 * P3.mesh.h;
P3.NF.segs     = [4.03, -0.04, 4.17, 0.10];
P3.NF.Gc_NF    = 3.0;
P3.NF.flatW_Gc = 1.2 * P3.ell;
P3.NF.halfW_Gc = 1.7 * P3.ell;
P3.NF.k_NF     = 20 * P3.km;
P3.NF.flatW    = 0.5 * P3.ell;
P3.NF.halfW    = 1.5 * P3.ell;
P3.NF.pb_NF    = 2.0e3;
P3.NF.use_alp  = false;
P3.tList       = tPrepad;
P3.snapTimes   = [20, 26, 36];
P3.maxItG      = 20;
P3.printEvery  = true;
P3.caseName    = 'Case3_CO2Prepad_MultiNF';

out3 = TH2M_solver_NF(P3);

% --- Case 4: CO2 Pre-Pad + Liu (2025) Gc-only 45-deg NF ---
P4 = P3;
P4.NF.mode   = 'Gc_only';
P4.NF.use_Gc = true;
P4.NF.use_k  = false;
P4.NF.use_pb = false;
P4.NF.use_alp = false;
P4.caseName  = 'Case4_CO2Prepad_LiuGcOnly';

out4 = TH2M_solver_NF(P4);

save(fullfile(nfDir, 'res_NF_half45_B.mat'), 'P3', 'out3', 'P4', 'out4', '-v7.3');
fprintf('\n=== Batch B Completed (Case 3 Proposed Multi-Attr & Case 4 Liu Gc-only) ===\n');
