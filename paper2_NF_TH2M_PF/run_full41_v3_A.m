%% Full-Domain Parallel 45-deg NF: V3 Equal-Volume & Equal-Temperature (dT=40 K) 0-40 s Comparison — Batch A
% Strictly fair unified schedule:
%   - 0-20 s @ Q1=1.8e-5 m^2/s -> 20-40 s @ Q2=5.0e-5 m^2/s (V_tot = 1.36e-3 m^2 for ALL 3 processes!)
%   - Identical injection temperature: T_water = T_co2 = Tr - 40 K = 313.15 K (dT = 40 K for ALL 3!)
%   - Purely NF-specific CO2 physicochemical weakening (eta_CO2_m=0.0, eta_CO2_NF=0.55 on Gc_NF0=20 N/m):
%       * Pure Water (S_CO2=0): intact Gc_NF=20 N/m -> clean straight crossing (y_NF=0)
%       * CO2-invaded NF: Gc_NF drops 20 -> ~9-10 N/m -> full symmetric 45-deg NF activation + horizontal wings
%   - km=1.4e-15 m^2, mu_w=1.0 mPa.s, k_NF=100*km -> Pure SC-CO2 arrests cleanly inside wide fine box fx=[3.25, 4.75]
% Batch A runs: (1) Pure Water (0-40 s) & (2) Pure SC-CO2 (0-40 s).

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.8e-5; Q2 = 5.0e-5; tsw = 20.0;
tL = [0, 1, 2, 4, 8, 12, 16, 20, ...
      21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
snaps = [20, 28, 34, 40];

P0 = default_paper2_NF_params('CO2_prepad', 'multi_attr');
P0.fullDomain     = true;
P0.halfSym        = false;
P0.symFactor      = 1;
P0.mesh           = struct('x',[0 8], 'y',[-2 2], 'fx',[3.25 4.75], 'fy',[-0.14 0.14], 'h',0.010, 'r',1.38);
P0.ell            = 2 * P0.mesh.h;  % 0.020 m
P0.crack          = struct('xc',4.0, 'a0',0.030);
P0.inj            = [4.0, 0.0];
P0.Sxx            = -23e6;
P0.Syy            = -20e6;
P0.km             = 1.4e-15;
P0.mu_L           = 1.0e-3;
P0.T_co2          = P0.Tr - 40;
P0.T_water        = P0.Tr - 40;     % IDENTICAL injection temperature (dT = 40 K)
P0.NF.segs        = [4.04, -0.05, 4.18,  0.09; ...
                     3.96,  0.05, 3.82, -0.09];
P0.NF.Gc_NF       = 20.0;
P0.NF.eta_CO2_m   = 0.00;           % Intact matrix Gc=50 N/m unchanged
P0.NF.eta_CO2_NF  = 0.55;           % Mineral-cemented NF interface weakening (20 -> ~9-10 N/m)
P0.NF.flatW_Gc    = 1.1 * P0.ell;
P0.NF.halfW_Gc    = 1.6 * P0.ell;
P0.NF.k_NF        = 100 * P0.km;
P0.NF.flatW       = 0.5 * P0.ell;
P0.NF.halfW       = 1.5 * P0.ell;
P0.t_switch       = tsw;
P0.Q_co2          = Q1;
P0.Q_water        = Q2;
P0.tList          = tL;
P0.snapTimes      = snaps;
P0.printEvery     = true;

% 1) Pure Water (0-20 s Water @ 1.8e-5 -> 20-40 s Water @ 5.0e-5, dT=40 K)
Pw = P0;
Pw.mode = 'Water_only'; Pw.fluid = 'Water'; Pw.singlePhase = true;
Pw.injSchedule = @(t) deal(Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), 0, Pw.T_water);
Pw.caseName = 'FullV3_PureWater_0_40s';
outW = TH2M_solver_NF(Pw);

% 2) Pure SC-CO2 (0-20 s CO2 @ 1.8e-5 -> 20-40 s CO2 @ 5.0e-5, dT=40 K)
Pc = P0;
Pc.mode = 'CO2_only'; Pc.fluid = 'CO2'; Pc.singlePhase = false;
Pc.injSchedule = @(t) deal(0, Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), Pc.T_co2);
Pc.caseName = 'FullV3_PureCO2_0_40s';
outC = TH2M_solver_NF(Pc);

save(fullfile(p2Dir, 'res_full41_v3_A.mat'), 'Pw', 'outW', 'Pc', 'outC', '-v7.3');
fprintf('=== Full-Domain V3 Equal-V Equal-T Batch A Complete ===\n');
