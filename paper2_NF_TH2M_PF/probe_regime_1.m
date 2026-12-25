%% Fast Physics Regime Probe 1: High-viscosity slickwater/gel (mu_w=3.0 mPa.s, km=2.0e-15 m^2)
% Strictly equal injection schedule (0-20 s @ Q1 -> 20-40 s @ Q2) AND equal T_inj (dT=40 K for ALL!)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.2e-5; Q2 = 3.5e-5; tsw = 20.0;
tL = [0, 2, 5, 10, 15, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40];

P0 = default_paper2_NF_params('CO2_prepad', 'multi_attr');
P0.fullDomain  = true;  P0.halfSym = false;  P0.symFactor = 1;
P0.mesh        = struct('x',[0 8], 'y',[-2 2], 'fx',[3.50 4.50], 'fy',[-0.14 0.14], 'h',0.010, 'r',1.38);
P0.ell         = 2 * P0.mesh.h;  % 0.020 m
P0.crack       = struct('xc',4.0, 'a0',0.030);
P0.inj         = [4.0, 0.0];
P0.Sxx         = -23e6; P0.Syy = -20e6;
P0.km          = 2.0e-15;
P0.mu_L        = 3.0e-3;  % 3.0 mPa.s slickwater/low-vis gel (km/mu_w = 6.67e-13 invariant)
P0.T_co2       = P0.Tr - 40;
P0.T_water     = P0.Tr - 40;  % IDENTICAL injection temperature dT = 40 K!
P0.NF.segs     = [4.04, -0.05, 4.18,  0.09; ...
                  3.96,  0.05, 3.82, -0.09];
P0.NF.Gc_NF    = 13.0;
P0.NF.flatW_Gc = 1.1 * P0.ell;
P0.NF.halfW_Gc = 1.6 * P0.ell;
P0.NF.k_NF     = 50 * P0.km;
P0.NF.flatW    = 0.5 * P0.ell;
P0.NF.halfW    = 1.5 * P0.ell;
P0.t_switch    = tsw; P0.Q_co2 = Q1; P0.Q_water = Q2;
P0.tList       = tL;  P0.snapTimes = [20, 40]; P0.printEvery = false;

Pw = P0; Pw.mode='Water_only'; Pw.fluid='Water'; Pw.singlePhase=true;
Pw.injSchedule = @(t) deal(Q1*(t<=tsw+1e-12)+Q2*(t>tsw+1e-12), 0, Pw.T_water);
Pw.caseName = 'P1_Water'; outW = TH2M_solver_NF(Pw);

Pc = P0; Pc.mode='CO2_only'; Pc.fluid='CO2'; Pc.singlePhase=false;
Pc.injSchedule = @(t) deal(0, Q1*(t<=tsw+1e-12)+Q2*(t>tsw+1e-12), Pc.T_co2);
Pc.caseName = 'P1_CO2'; outC = TH2M_solver_NF(Pc);

Pp = P0; Pp.mode='CO2_prepad'; Pp.fluid='CO2+Water'; Pp.singlePhase=false;
Pp.injSchedule = @(t) deal(Q2*(t>tsw+1e-12), Q1*(t<=tsw+1e-12), Pp.T_co2*(t<=tsw+1e-12)+Pp.T_water*(t>tsw+1e-12));
Pp.caseName = 'P1_Prepad'; outP = TH2M_solver_NF(Pp);

save(fullfile(p2Dir, 'res_probe_regime_1.mat'), 'Pw','outW','Pc','outC','Pp','outP','-v7.3');
outs = {outW, outC, outP}; nms = {'P1_Water','P1_CO2','P1_Prepad'};
fprintf('\n=== PROBE 1 (km=2e-15, mu_w=3.0mPa.s, Gc_NF=13, dT=40K both) ===\n');
for i=1:3
    h=outs{i}.hist; i20=find(abs(h.t-20)<1e-6,1);
    fprintf('%-10s | p20=%5.2f | ppk=%5.2f | p40=%5.2f | Lx=%.3f | yNF=%.3f | L40=%.3f | Vf=%6.2f | w=%.4f\n', ...
        nms{i}, h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.p_inj(end)/1e6, ...
        h.L_x(end), max(h.L_y_NF), h.L_tot(end), h.V_frac(end)*1e6, h.w_inj(end)*1e3);
end
