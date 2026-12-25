%% Sec 4.1 Unified 2-Stage Equal-Volume Comparison — Batch B (CO2 Pre-Pad + No-NF Reference)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

tL = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
      21, 22, 23, 24, 25, 26, 28, 30, 32, 34, 36, 38, 40];

Pp = default_paper2_NF_params('CO2_prepad', 'multi_attr');
Pp.km          = 4.0e-16;
Pp.mesh        = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.42], 'fy',[-0.12 0.12], 'h',0.006, 'r',1.35);
Pp.ell         = 2 * Pp.mesh.h;  % 0.012 m
Pp.BC.pb_m     = 10e3;
Pp.BC.pb_f     = 1.0e3;
Pp.NF.segs     = [4.03, -0.04, 4.17, 0.10];
Pp.NF.Gc_NF    = 3.0;
Pp.NF.flatW_Gc = 1.2 * Pp.ell;
Pp.NF.halfW_Gc = 1.7 * Pp.ell;
Pp.NF.k_NF     = 20 * Pp.km;
Pp.NF.flatW    = 0.5 * Pp.ell;
Pp.NF.halfW    = 1.5 * Pp.ell;
Pp.NF.pb_NF    = 2.0e3;
Pp.tList       = tL;
Pp.snapTimes   = [20, 26, 32, 40];
Pp.maxItG      = 20;
Pp.caseName    = 'S41_CO2Prepad_MultiNF';

outP = TH2M_solver_NF(Pp);

% Case 4: Intact Rock Reference (No NF, identical 2-stage CO2 Pre-Pad)
P0 = Pp;
P0.NF.mode = 'none'; P0.NF.segs = zeros(0,4);
P0.NF.use_Gc = false; P0.NF.use_k = false; P0.NF.use_pb = false; P0.NF.use_alp = false;
P0.caseName = 'S41_CO2Prepad_NoNF';

out0 = TH2M_solver_NF(P0);

save(fullfile(p2Dir, 'res_S41_fair_B.mat'), 'Pp', 'outP', 'P0', 'out0', '-v7.3');
fprintf('=== S41 Fair Batch B Complete ===\n');
