%% Comparative Experiment: Reversible Uniform BC vs Dual-Regime Capillary + Hysteresis
% Evaluates whether reversible BC (Liu et al. 2025) can capture CO2 pre-pad effects
% (residual gas-blocking, fluid-loss reduction, enhanced fracture efficiency)
% compared against:
%   Case 0: Water_only    (cold water baseline, 0..20 s -> equal water volume as pre-pad water stage)
%   Case 1: M1_RevBC      (CO2 pre-pad -> Water, reversible uniform BC model, Liu 2025)
%   Case 2: M2_DualCap    (CO2 pre-pad -> Water, matrix-fracture dual pb & kr, still reversible)
%   Case 3: M3_DualHyst   (CO2 pre-pad -> Water, dual pb & kr + Land drainage-imbibition trapping)

clear; close all; clc;
expDir = fileparts(mfilename('fullpath'));
addpath(expDir);
addpath(fullfile(expDir, '..', 'stage3'));

%% ---------------- Common Base Parameters (inherited from Stage 4) -------
baseP = stage3_params('CO2', 40);
% Use the verified 77x30 graded mesh (h = 5 mm, ell = 10 mm) for fast, fair comparison
baseP.mesh   = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.30], 'fy',[0 0.05], ...
                      'h',0.005, 'r',1.2);
baseP.ell    = 2 * baseP.mesh.h;

% Two-phase capillary & hysteresis parameters
% Matrix entry pressure pb_m = 10 kPa (tight rock), fracture entry pressure pb_f = 1 kPa
% Initial uniform pc0 = 1.05 kPa -> matrix is fully water-saturated (SL ~ 0.999),
% initial crack is also water-saturated (SL ~ 0.92).
baseP.BC = struct('pb_m',10e3, 'pb_f',1e3, 'lambda',1.8, ...
                  'Smax',0.999, 'Sr',0.02, 'kr_min',5e-4, ...
                  'C_Land',1.5, 'SL0_ref',0.999);
baseP.SL0 = 0.999;
baseP.pc0 = 1.05e3;
baseP.artDiff = 0.5;   % identical conservative upwind diffusion across all cases

% Pre-pad schedule: 0..20 s cold CO2 (Q=1e-5) -> 20..40 s cold water (Q=3e-5)
% Both at dT = 40 K (Tinj = 313.15 K, Tr = 353.15 K) so thermal cooling is identical
baseP.t_switch = 20.0;
baseP.Q_co2    = 1.0e-5;
baseP.Q_water  = 3.0e-5;
baseP.T_co2    = baseP.Tr - 40;
baseP.T_water  = baseP.Tr - 40;
baseP.dT       = 40;

baseP.maxItG   = 25;
baseP.maxItS   = 10;
baseP.tol_d    = 1e-3;
baseP.tol_u    = 1e-3;
baseP.tol_p    = 1e-3;
baseP.tol_pc   = 2e-3;
baseP.tol_T    = 5e-4;

tList_prepad = [0, 0.25, 0.5, 1:4, 6:2:20, 20.5:0.5:24, 25:1:40];
tList_water  = [0, 0.25, 0.5, 1:4, 5:1:20];   % exact same 20 s of water injection volume!

%% ---------------- Run 4 Cases -------------------------------------------
% Case 0: Water only (20 s cold water, same total water volume as pre-pad's water phase)
P0 = baseP;
P0.caseName      = 'C0_WaterOnly';
P0.fluid         = 'Water';
P0.twoPhaseModel = 'RevBC_uniform';
P0.t_switch      = 0;
P0.injSchedule   = @(t) deal(P0.Q_water, 0, P0.T_water);
P0.tList         = tList_water;
P0.snapTimes     = [10, 20];
out0 = TH2M_solver_exp(P0);

% Case 1: M1 - Reversible uniform BC (Liu 2025 baseline)
P1 = baseP;
P1.caseName      = 'C1_RevBC_Uniform';
P1.fluid         = 'CO2->Water';
P1.twoPhaseModel = 'RevBC_uniform';
P1.injSchedule   = @(t) prepad_sched(t, P1.t_switch, P1.Q_co2, P1.Q_water, P1.T_co2, P1.T_water);
P1.tList         = tList_prepad;
P1.snapTimes     = [20, 30, 40];
out1 = TH2M_solver_exp(P1);

% Case 2: M2 - Dual-regime matrix/fracture pb & kr (still reversible, no hysteresis)
P2 = baseP;
P2.caseName      = 'C2_DualCap_Rev';
P2.fluid         = 'CO2->Water';
P2.twoPhaseModel = 'DualCap_rev';
P2.injSchedule   = @(t) prepad_sched(t, P2.t_switch, P2.Q_co2, P2.Q_water, P2.T_co2, P2.T_water);
P2.tList         = tList_prepad;
P2.snapTimes     = [20, 30, 40];
out2 = TH2M_solver_exp(P2);

% Case 3: M3 - Dual-regime pb & kr + Drainage-Imbibition Hysteresis (Land Trapping)
P3 = baseP;
P3.caseName      = 'C3_DualCap_Hyst';
P3.fluid         = 'CO2->Water';
P3.twoPhaseModel = 'DualCap_hyst';
P3.injSchedule   = @(t) prepad_sched(t, P3.t_switch, P3.Q_co2, P3.Q_water, P3.T_co2, P3.T_water);
P3.tList         = tList_prepad;
P3.snapTimes     = [20, 30, 40];
out3 = TH2M_solver_exp(P3);

save(fullfile(expDir, 'results_BC_vs_Hyst.mat'), ...
     'P0','out0','P1','out1','P2','out2','P3','out3', '-v7.3');

%% ---------------- Quantitative Summary Table ----------------------------
fprintf('\n=========================================================================================\n');
fprintf('                      COMPARATIVE EXPERIMENT SUMMARY (Equal Water Vol = %.2e m^2)\n', ...
    baseP.Q_water * 20);
fprintf('=========================================================================================\n');
fprintf('%-20s | %8s | %7s | %8s | %8s | %8s | %8s | %8s\n', ...
    'Case', 'p_peak', 'L_end', 'w_end', 'V_frac', 'FluidEff', 'SC_wall', 'krL_wall');
fprintf('%-20s | %8s | %7s | %8s | %8s | %8s | %8s | %8s\n', ...
    '', '[MPa]', '[m]', '[mm]', '[mm^2]', '[%]', '(end)', '(end)');
fprintf('-----------------------------------------------------------------------------------------\n');
cases = {out0, out1, out2, out3};
names = {'C0: Water Only (20s)', 'C1: Rev BC (Liu25)', 'C2: DualCap (Rev)', 'C3: DualCap + Hyst'};
for i = 1:4
    h = cases{i}.hist;
    p_pk = max(h.p_inj)/1e6;
    L_e  = h.L(end);
    w_e  = h.w_inj(end)*1e3;
    Vf   = h.V_frac(end)*1e6;           % mm^2
    feff = 100 * h.V_frac(end) / max(h.V_w_inj(end), eps);
    sc_w = h.SC_wall(end);
    kr_w = h.krL_wall(end);
    fprintf('%-20s | %8.2f | %7.3f | %8.4f | %8.3f | %8.2f | %8.4f | %8.4f\n', ...
        names{i}, p_pk, L_e, w_e, Vf, feff, sc_w, kr_w);
end
fprintf('=========================================================================================\n');

%% ---------------- Plot 1: Main-Frac Curves (Aligned by Water Injection Time) ---
set(0,'DefaultFigureVisible','off');
fig1 = figure('Color','w','Position',[40 40 1400 780]);

t0 = out0.hist.t;
t1 = out1.hist.t - 20;  m1 = t1 >= 0;
t2 = out2.hist.t - 20;  m2 = t2 >= 0;
t3 = out3.hist.t - 20;  m3 = t3 >= 0;

c0 = [0.2 0.2 0.2];  c1 = [0.15 0.45 0.85];  c2 = [0.90 0.55 0.10];  c3 = [0.85 0.15 0.15];

subplot(2,3,1); hold on; grid on;
plot(out0.hist.t, out0.hist.p_inj/1e6, '--', 'Color',c0, 'LineWidth',1.6);
plot(out1.hist.t, out1.hist.p_inj/1e6, '-',  'Color',c1, 'LineWidth',1.8);
plot(out2.hist.t, out2.hist.p_inj/1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out3.hist.t, out3.hist.p_inj/1e6, '-',  'Color',c3, 'LineWidth',2.2);
xline(20, 'k:', 'Switch CO_2 \rightarrow Water', 'LabelVerticalAlignment','bottom');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure (Full Timeline)');
legend(names, 'Location','southeast', 'FontSize',8);

subplot(2,3,2); hold on; grid on;
plot(t0, out0.hist.L, '--', 'Color',c0, 'LineWidth',1.6);
plot(t1(m1), out1.hist.L(m1), '-',  'Color',c1, 'LineWidth',1.8);
plot(t2(m2), out2.hist.L(m2), '-.', 'Color',c2, 'LineWidth',1.8);
plot(t3(m3), out3.hist.L(m3), '-',  'Color',c3, 'LineWidth',2.2);
xlabel('Main-frac water injection time t_w [s]'); ylabel('Total fracture length 2L [m]');
title('(b) Fracture Length (Equal Water Vol)');
legend(names, 'Location','northwest', 'FontSize',8);

subplot(2,3,3); hold on; grid on;
plot(t0, out0.hist.V_frac*1e6, '--', 'Color',c0, 'LineWidth',1.6);
plot(t1(m1), out1.hist.V_frac(m1)*1e6, '-',  'Color',c1, 'LineWidth',1.8);
plot(t2(m2), out2.hist.V_frac(m2)*1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(t3(m3), out3.hist.V_frac(m3)*1e6, '-',  'Color',c3, 'LineWidth',2.2);
xlabel('Main-frac water injection time t_w [s]'); ylabel('Fracture volume [mm^2]');
title('(c) Fracture Volume / Fluid Efficiency');
legend(names, 'Location','northwest', 'FontSize',8);

subplot(2,3,4); hold on; grid on;
plot(out1.hist.t, out1.hist.SC_wall, '-',  'Color',c1, 'LineWidth',1.8);
plot(out2.hist.t, out2.hist.SC_wall, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out3.hist.t, out3.hist.SC_wall, '-',  'Color',c3, 'LineWidth',2.2);
plot(out3.hist.t, out3.hist.SCt_wall, ':', 'Color',c3, 'LineWidth',1.6);
xline(20, 'k:');
xlabel('Total time t [s]'); ylabel('Near-wall matrix S_{CO2} [-]');
title('(d) Matrix-Wall CO_2 Retention (Leak-off Zone)');
legend({'C1: Rev BC','C2: DualCap (Rev)','C3: DualCap+Hyst (Total S_{CO2})','C3: Trapped S_{C,t}'}, ...
       'Location','northeast', 'FontSize',8);

subplot(2,3,5); hold on; grid on;
plot(out0.hist.t, out0.hist.krL_wall, '--', 'Color',c0, 'LineWidth',1.6);
plot(out1.hist.t, out1.hist.krL_wall, '-',  'Color',c1, 'LineWidth',1.8);
plot(out2.hist.t, out2.hist.krL_wall, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out3.hist.t, out3.hist.krL_wall, '-',  'Color',c3, 'LineWidth',2.2);
xline(20, 'k:');
xlabel('Total time t [s]'); ylabel('Near-wall matrix k_{rL} [-]');
title('(e) Matrix-Wall Water Rel-Perm (Gas-Blocking)');
legend(names, 'Location','southwest', 'FontSize',8);

subplot(2,3,6); hold on; grid on;
plot(t0, out0.hist.w_inj*1e3, '--', 'Color',c0, 'LineWidth',1.6);
plot(t1(m1), out1.hist.w_inj(m1)*1e3, '-',  'Color',c1, 'LineWidth',1.8);
plot(t2(m2), out2.hist.w_inj(m2)*1e3, '-.', 'Color',c2, 'LineWidth',1.8);
plot(t3(m3), out3.hist.w_inj(m3)*1e3, '-',  'Color',c3, 'LineWidth',2.2);
xlabel('Main-frac water injection time t_w [s]'); ylabel('Crack opening w_{inj} [mm]');
title('(f) Injection-Point Crack Opening');
legend(names, 'Location','southeast', 'FontSize',8);

exportgraphics(fig1, fullfile(expDir, 'fig_compare_curves.png'), 'Resolution', 150);

%% ---------------- Plot 2: 2D Spatial Comparison at t = 40 s (End) -------
fig2 = figure('Color','w','Position',[50 50 1350 760]);
M = out1.M; xc = baseP.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
win  = [xc-0.25, xc+0.25, -0.10, 0.10];

outs = {out1, out2, out3};
ctitles = {'C1: Rev BC (Liu 2025)', 'C2: DualCap (Rev)', 'C3: DualCap + Hyst'};
for j = 1:3
    o = outs{j};
    subplot(3,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1), ...
          'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar;
    title([ctitles{j} ' | Phase-field d (t=40s)']);

    subplot(3,3,3+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,4,1), ...
          'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 0.6]); colorbar;
    title('CO_2 Saturation S_{CO2} (t=40s)');

    subplot(3,3,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.krL,4,1), ...
          'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar;
    title('Water Rel-Perm k_{rL} (t=40s)');
end
colormap(jet);
exportgraphics(fig2, fullfile(expDir, 'fig_compare_fields.png'), 'Resolution', 150);
fprintf('Saved plots to %s\n', expDir);

function [QL, QC, Tinj] = prepad_sched(t, t_sw, Q_co2, Q_water, T_co2, T_water)
if t <= t_sw + 1e-12
    QL = 0;  QC = Q_co2;  Tinj = T_co2;
else
    QL = Q_water;  QC = 0;  Tinj = T_water;
end
end
