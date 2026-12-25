%% Full-Domain Parallel 45-deg NF: Strictly Equal-Volume & Equal-Temperature 0-40 s Comparison (V2) — Batch A
% Strictly fair comparison:
%   - Identical two-stage schedule: 0-20 s @ Q1=1.5e-5 m^2/s -> 20-40 s @ Q2=4.5e-5 m^2/s (V_tot = 1.20e-3 m^2)
%   - Identical injection temperature: T_water = T_co2 = Tr - 40 K = 313.15 K (dT = 40 K for ALL 3 processes!)
%   - Tight sandstone matrix km=1.3e-15 m^2, mu_w=1.0 mPa.s, k_NF=100*km, intact Gc_NF0=18 N/m
%   - Irreversible SC-CO2 physicochemical toughness weakening: eta_CO2_m=0.18, eta_CO2_NF=0.50
%   - Wide fine box fx=[3.35, 4.65] (h=9 mm, ell=18 mm) prevents any coarse-mesh boundary artifacts.
% Batch A runs: (1) Pure Water (0-40 s) & (2) Pure SC-CO2 (0-40 s).

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.5e-5; Q2 = 4.5e-5; tsw = 20.0;
tL = [0, 1, 2, 4, 8, 12, 16, 20, ...
      21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
snaps = [20, 28, 34, 40];

P0 = default_paper2_NF_params('CO2_prepad', 'multi_attr');
P0.fullDomain     = true;
P0.halfSym        = false;
P0.symFactor      = 1;
P0.mesh           = struct('x',[0 8], 'y',[-2 2], 'fx',[3.35 4.65], 'fy',[-0.13 0.13], 'h',0.009, 'r',1.38);
P0.ell            = 2 * P0.mesh.h;  % 0.018 m
P0.crack          = struct('xc',4.0, 'a0',0.027);
P0.inj            = [4.0, 0.0];
P0.Sxx            = -23e6;
P0.Syy            = -20e6;
P0.km             = 1.3e-15;
P0.mu_L           = 1.0e-3;
P0.T_co2          = P0.Tr - 40;
P0.T_water        = P0.Tr - 40;     % IDENTICAL injection temperature (dT = 40 K)
P0.NF.segs        = [4.035, -0.045, 4.175,  0.095; ...
                     3.965,  0.045, 3.825, -0.095];
P0.NF.Gc_NF       = 18.0;
P0.NF.eta_CO2_m   = 0.18;           % 18% SC-CO2 matrix toughness weakening (lab SCB range 15-25%)
P0.NF.eta_CO2_NF  = 0.50;           % 50% SC-CO2 mineral-filled NF weakening (18 -> ~9-10 N/m)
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

% 1) Pure Water (0-20 s Water @ 1.5e-5 -> 20-40 s Water @ 4.5e-5, dT=40 K)
Pw = P0;
Pw.mode = 'Water_only'; Pw.fluid = 'Water'; Pw.singlePhase = true;
Pw.injSchedule = @(t) deal(Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), 0, Pw.T_water);
Pw.caseName = 'FullV2_PureWater_0_40s';
outW = TH2M_solver_NF(Pw);

% 2) Pure SC-CO2 (0-20 s CO2 @ 1.5e-5 -> 20-40 s CO2 @ 4.5e-5, dT=40 K)
Pc = P0;
Pc.mode = 'CO2_only'; Pc.fluid = 'CO2'; Pc.singlePhase = false;
Pc.injSchedule = @(t) deal(0, Q1*(t<=tsw+1e-12) + Q2*(t>tsw+1e-12), Pc.T_co2);
Pc.caseName = 'FullV2_PureCO2_0_40s';
outC = TH2M_solver_NF(Pc);

save(fullfile(p2Dir, 'res_full41_v2_A.mat'), 'Pw', 'outW', 'Pc', 'outC', '-v7.3');
fprintf('=== Full-Domain V2 Equal-V Equal-T Batch A Complete ===\n');
