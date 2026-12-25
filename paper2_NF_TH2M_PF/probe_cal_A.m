%% Sec 4.1 Unified 2-Stage Equal-Volume Comparison (km = 4e-16 m^2, pb_m = 10 kPa)
% Exact Paper 1 base rock + 45-deg Multi-Attribute NF (1/2-sym, h=6 mm, fx=[4, 4.42])
% Unified schedule: 0-20 s @ Q1=1.0e-5 -> 20-40 s @ Q2=3.0e-5 (equal V_tot = 8.0e-4 m^2)
% Batch A: Pure Water (2-stage) & Pure SC-CO2 (2-stage)

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.0e-5; Q2 = 3.0e-5; tsw = 20.0;
tL = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
      21, 22, 23, 24, 25, 26, 28, 30, 32, 34, 36, 38, 40];

P0 = default_paper2_NF_params('CO2_prepad', 'multi_attr');
P0.km          = 4.0e-16;        % Exact Paper 1 Table 1 rock permeability
P0.mesh        = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.42], 'fy',[-0.12 0.12], 'h',0.006, 'r',1.35);
P0.ell         = 2 * P0.mesh.h;  % 0.012 m
P0.BC.pb_m     = 10e3;           % Exact Paper 1 Table 1 matrix entry pressure
P0.BC.pb_f     = 1.0e3;
P0.NF.segs     = [4.03, -0.04, 4.17, 0.10];
P0.NF.Gc_NF    = 3.0;
P0.NF.flatW_Gc = 1.2 * P0.ell;
P0.NF.halfW_Gc = 1.7 * P0.ell;
P0.NF.k_NF     = 20 * P0.km;
P0.NF.flatW    = 0.5 * P0.ell;
P0.NF.halfW    = 1.5 * P0.ell;
P0.NF.pb_NF    = 2.0e3;
P0.tList       = tL;
P0.snapTimes   = [20, 26, 32, 40];
P0.maxItG      = 20;

% Case 1: Unified 2-stage Pure Water
Pw = P0;
Pw.mode = 'Water_only'; Pw.fluid = 'Water'; Pw.singlePhase = true;
Pw.injSchedule = @(t) deal(Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), 0, Pw.T_water);
Pw.caseName = 'S41_Water_2St';
outW = TH2M_solver_NF(Pw);

% Case 2: Unified 2-stage Pure SC-CO2
Pc = P0;
Pc.mode = 'CO2_only'; Pc.fluid = 'CO2'; Pc.singlePhase = false;
Pc.injSchedule = @(t) deal(0, Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), Pc.T_co2);
Pc.caseName = 'S41_CO2_2St';
outC = TH2M_solver_NF(Pc);

save(fullfile(p2Dir, 'res_S41_fair_A.mat'), 'Pw', 'outW', 'Pc', 'outC', '-v7.3');
fprintf('=== S41 Fair Batch A Complete ===\n');
