%% Full 1/2-Symmetric 45-deg NF Process Comparison — Batch A (Cases 1 & 2)
% Case 1: Water-only  + Proposed Multi-Attr 45-deg NF (16 s water @ 3e-5 m^2/s)
% Case 2: CO2-only    + Proposed Multi-Attr 45-deg NF (16 s CO2   @ 3e-5 m^2/s)
%
% Identical 1/2-sym domain, mesh, stress (dSigma=1 MPa), and physically
% self-consistent NF attributes (cubic-law k_NF=20*km, Young-Laplace pb_m=0.3 MPa,
% pb_NF=2 kPa, pb_f=1 kPa, Hansen-Doerr flat-top Gc_eff=5.6 N/m).

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

tMain = [0, 0.5, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16];
meshCfg = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.28], 'fy',[-0.12 0.12], 'h',0.005, 'r',1.32);

% --- Case 1: Water-only + Multi-Attr 45-deg NF (single-phase exact) ---
P1 = default_NF_params('Water_only', 'DualCap_hyst', 'multi_attr');
P1.halfSym     = true;
P1.symFactor   = 2;
P1.singlePhase = true;
P1.Sxx = -21e6;  P1.Syy = -20e6;
P1.BC.pb_m     = 0.3e6;
P1.BC.pb_f     = 1.0e3;
P1.artDiff     = 1.0;
P1.lumpMass    = true;
P1.mesh        = meshCfg;
P1.ell         = 2 * P1.mesh.h;
P1.NF.segs     = [4.03, -0.04, 4.17, 0.10];
P1.NF.Gc_NF    = 3.0;
P1.NF.flatW_Gc = 1.2 * P1.ell;
P1.NF.halfW_Gc = 1.7 * P1.ell;
P1.NF.k_NF     = 20 * P1.km;
P1.NF.flatW    = 0.5 * P1.ell;
P1.NF.halfW    = 1.5 * P1.ell;
P1.NF.pb_NF    = 2.0e3;
P1.NF.use_alp  = false;
P1.tList       = tMain;
P1.snapTimes   = [4, 10, 16];
P1.maxItG      = 20;
P1.printEvery  = true;
P1.caseName    = 'Case1_WaterOnly_MultiNF';

out1 = TH2M_solver_NF(P1);

% --- Case 2: CO2-only + Multi-Attr 45-deg NF (two-phase DualCap-Hyst) ---
P2 = P1;
P2.mode        = 'CO2_only';
P2.fluid       = 'CO2';
P2.singlePhase = false;
P2.injSchedule = @(t) deal(0, P2.Q_water, P2.T_co2);
P2.caseName    = 'Case2_CO2Only_MultiNF';

out2 = TH2M_solver_NF(P2);

save(fullfile(nfDir, 'res_NF_half45_A.mat'), 'P1', 'out1', 'P2', 'out2', '-v7.3');
fprintf('\n=== Batch A Completed (Case 1 Water-only & Case 2 CO2-only) ===\n');
