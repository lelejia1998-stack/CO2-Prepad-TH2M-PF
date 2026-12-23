%% Strictly Fair Unified Two-Stage (0-20s: 1.0e-5 -> 20-40s: 3.0e-5 m^2/s) Comparison
% ALL 5 cases share IDENTICAL:
%   - Total duration: 0-40 s
%   - Stage 1 (0-20 s, pre-pad/energization): Q1 = 1.0e-5 m^2/s
%   - Stage 2 (20-40 s, main fracturing):     Q2 = 3.0e-5 m^2/s
%   - Total injected fluid volume:            V_tot = 8.0e-4 m^2
%   - Temperature difference:                 dT = 40 K
% Reuses the 3 CO2 Pre-Pad cases directly from res_S41.mat (exact same schedule!).
% Computes only the 2 matching two-stage control cases: Pure Water & Pure SC-CO2.

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

S41 = load(fullfile(outDir, 'res_S41.mat'), 'P_rev','out_rev','P_drev','out_drev','P_full','out_full');
out_rev  = S41.out_rev;
out_drev = S41.out_drev;
out_full = S41.out_full;
P_full   = S41.P_full;

Q1 = 1.0e-5;  Q2 = 3.0e-5;  tsw = 20.0;
tList_2st = [0, 0.5, 1, 2, 4, 6, 8, 12, 16, 20, 20.5, 21, 21.5, 22, 23, 24, 25, 26, 28, 30, 32, 34, 36, 38, 40];

resFile = fullfile(outDir, 'res_S41_fair_2stage.mat');
if exist(resFile, 'file'), load(resFile); end

fprintf('===== STRICTLY FAIR UNIFIED TWO-STAGE COMPARISON (1.0e-5 -> 3.0e-5, 0-40 s) =====\n');

% 1) Pure Water (0-20 s at 1e-5 -> 20-40 s at 3e-5)
if ~exist('out_wat2','var')
    P_wat2 = default_paper1_params('Water_only', 'RevBC_uniform');
    P_wat2.t_switch = tsw;  P_wat2.Q_co2 = Q1;  P_wat2.Q_water = Q2;
    P_wat2.injSchedule = @(t) deal(Q1*(t <= tsw+1e-12) + Q2*(t > tsw+1e-12), 0, P_wat2.T_water);
    P_wat2.tList = tList_2st;
    P_wat2.snapTimes = [20, 24, 30, 40];
    P_wat2.caseName = 'Fair2St_Water';
    out_wat2 = TH2M_solver_v2(P_wat2);
    save(resFile, 'P_wat2','out_wat2', '-v7.3');
end

% 2) Pure SC-CO2 (0-20 s at 1e-5 -> 20-40 s at 3e-5)
if ~exist('out_co22','var')
    P_co22 = default_paper1_params('CO2_only', 'DualCap_hyst');
    P_co22.t_switch = tsw;  P_co22.Q_co2 = Q1;  P_co22.Q_water = Q2;
    P_co22.injSchedule = @(t) deal(0, Q1*(t <= tsw+1e-12) + Q2*(t > tsw+1e-12), P_co22.T_co2);
    P_co22.tList = tList_2st;
    P_co22.snapTimes = [20, 24, 30, 40];
    P_co22.caseName = 'Fair2St_CO2';
    out_co22 = TH2M_solver_v2(P_co22);
    save(resFile, 'P_wat2','out_wat2','P_co22','out_co22', '-v7.3');
end

%% ---------------- Quantitative Summary Table ----------------------------
outs  = {out_wat2, out_co22, out_rev, out_drev, out_full};
names = {'Pure Water (2-stage)', 'Pure SC-CO2 (2-stage)', 'Pre-Pad: Rev BC', ...
         'Pre-Pad: DualRev', 'Pre-Pad: Dual+Hyst'};
fprintf('\n========================================================================================================\n');
fprintf('        STRICTLY FAIR 0-40 s SUMMARY (Stage 1: 1e-5 -> Stage 2: 3e-5, Equal V_tot = 8.0e-4 m^2)\n');
fprintf('========================================================================================================\n');
fprintf('%-22s | %6s | %6s | %6s | %7s | %7s | %7s | %6s | %7s\n', ...
    'Case','p_20s','p_pk','L_20s','L_40s','w_max','Vf_40s','SC_tip','M_trap');
fprintf('%-22s | %6s | %6s | %6s | %7s | %7s | %7s | %6s | %7s\n', ...
    '','[MPa]','[MPa]','[m]','[m]','[mm]','[mm^2]','[-]','[g/m]');
fprintf('--------------------------------------------------------------------------------------------------------\n');
for i = 1:5
    h = outs{i}.hist;
    i20 = find(abs(h.t - 20) < 1e-6, 1);
    fprintf('%-22s | %6.2f | %6.2f | %6.3f | %7.3f | %7.4f | %7.2f | %6.3f | %7.2f\n', ...
        names{i}, h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.L(i20), h.L(end), ...
        max(h.w_inj)*1e3, h.V_frac(end)*1e6, h.SC_tip(end), h.M_CO2_trap(end)*1e3);
end
fprintf('========================================================================================================\n');

%% ---------------- Plot 1: Unified 0-40 s 3-Process Comparison -----------
set(0,'DefaultFigureVisible','off');
figA = figure('Color','w','Position',[50 50 1240 740]);
cW = [0.15 0.35 0.75]; cC = [0.15 0.65 0.35]; cP = [0.85 0.15 0.15];

subplot(2,2,1); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.p_inj/1e6, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water (1\rightarrow3\times10^{-5})');
plot(out_co22.hist.t, out_co22.hist.p_inj/1e6, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2 (1\rightarrow3\times10^{-5})');
plot(out_full.hist.t, out_full.hist.p_inj/1e6, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water (Full)');
xline(20,'k:','Stage 1 \rightarrow Stage 2 (Q: 1\rightarrow3\times10^{-5})','LabelVerticalAlignment','bottom','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure (Unified 0-40 s)');
legend('Location','southeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.L, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co22.hist.t, out_co22.hist.L, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_full.hist.t, out_full.hist.L, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Fracture Length (Unified 0-40 s, Equal V_{tot})');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,3); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.w_inj*1e3, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co22.hist.t, out_co22.hist.w_inj*1e3, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_full.hist.t, out_full.hist.w_inj*1e3, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Net crack opening w_{inj} [mm]');
title('(c) Net Crack Opening (Unified 0-40 s)');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,4); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.V_frac*1e6, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co22.hist.t, out_co22.hist.V_frac*1e6, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_full.hist.t, out_full.hist.V_frac*1e6, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(d) Fracture Volume (Equal V_{tot} = 8.0\times10^{-4} m^2)');
legend('Location','northwest','FontSize',8.5);

exportgraphics(figA, fullfile(outDir, 'fig_41a_fair_2stage.png'), 'Resolution', 300);

%% ---------------- Plot 2: Unified 0-40 s Model Ablation -----------------
figB = figure('Color','w','Position',[50 50 1350 740]);
c0 = [0.25 0.25 0.25]; c1 = [0.15 0.45 0.85]; c2 = [0.90 0.55 0.10]; c3 = [0.85 0.15 0.15];
lblM = {'Pure Water (2-stage)','Rev BC (Liu 2025)','DualCap (Rev)','DualCap + Hyst (Proposed)'};

subplot(2,3,1); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.p_inj/1e6, '--', 'Color',c0, 'LineWidth',1.6);
plot(out_rev.hist.t,  out_rev.hist.p_inj/1e6,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.p_inj/1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.p_inj/1e6, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{inj} [MPa]'); title('(a) Injection Pressure');
legend(lblM,'Location','southeast','FontSize',8);

subplot(2,3,2); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.L, '--', 'Color',c0, 'LineWidth',1.6);
plot(out_rev.hist.t,  out_rev.hist.L,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.L, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.L, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('2L [m]'); title('(b) Fracture Length (0-40 s)');
legend(lblM,'Location','northwest','FontSize',8);

subplot(2,3,3); hold on; grid on;
plot(out_wat2.hist.t, out_wat2.hist.V_frac*1e6, '--', 'Color',c0, 'LineWidth',1.6);
plot(out_rev.hist.t,  out_rev.hist.V_frac*1e6,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.V_frac*1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.V_frac*1e6, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('V_{frac} [mm^2]'); title('(c) Fracture Volume (0-40 s)');
legend(lblM,'Location','northwest','FontSize',8);

subplot(2,3,4); hold on; grid on;
plot(out_rev.hist.t,  out_rev.hist.SC_tip,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.SC_tip, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.SC_tip, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture-tip S_{CO2} [-]'); title('(d) Crack-Tip CO_2 Cushion');
legend(lblM(2:4),'Location','best','FontSize',8);

subplot(2,3,5); hold on; grid on;
plot(out_rev.hist.t,  out_rev.hist.krL_wall,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.krL_wall, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.krL_wall, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Near-wall k_{rL} [-]'); title('(e) Matrix-Wall Water Rel-Perm');
legend(lblM(2:4),'Location','southwest','FontSize',8);

subplot(2,3,6); hold on; grid on;
dM_rev  = (out_rev.hist.M_CO2  - out_rev.hist.M_CO2(1))*1e3;
dM_full = (out_full.hist.M_CO2 - out_full.hist.M_CO2(1))*1e3;
plot(out_rev.hist.t,  dM_rev,                      '-', 'Color',c1, 'LineWidth',1.8);
plot(out_full.hist.t, dM_full,                     '-', 'Color',c3, 'LineWidth',2.2);
plot(out_full.hist.t, out_full.hist.M_CO2_trap*1e3,':', 'Color',c3, 'LineWidth',2.0);
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Net CO_2 mass [g/m]'); title('(f) Net Injected & Trapped CO_2');
legend({'Rev BC (Total)','Proposed (Total)','Proposed (Trapped)'},'Location','northwest','FontSize',8);

exportgraphics(figB, fullfile(outDir, 'fig_41b_fair_2stage.png'), 'Resolution', 300);

%% ---------------- Plot 3: 4-Column 2D Spatial Fields at t = 40 s --------
figC = figure('Color','w','Position',[30 30 1550 860]);
M = out_full.M; xc = P_full.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lmax = max([out_wat2.hist.L(end), out_rev.hist.L(end), out_drev.hist.L(end), out_full.hist.L(end)]);
hw   = max(0.52, 0.62*Lmax);
win  = [xc-hw, xc+hw, -0.15, 0.15];

modOuts = {out_wat2, out_rev, out_drev, out_full};
modTits = {'Pure Water (2-stage, t=40s)', 'Rev BC (Liu 2025, t=40s)', ...
           'DualCap Rev (t=40s)', 'DualCap + Hyst (Proposed, t=40s)'};
for j = 1:4
    o = modOuts{j};  Lf = o.hist.L(end);
    subplot(4,4,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-Lf/2, xc-Lf/2],[-0.15,0.15],'w--','LineWidth',0.9);
    plot([xc+Lf/2, xc+Lf/2],[-0.15,0.15],'w--','LineWidth',0.9);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nd (2L = %.3f m)', modTits{j}, Lf), 'FontSize', 9.5);
    if j==1, ylabel('y [m]'); end

    subplot(4,4,4+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 0.70]); colorbar;
    title(sprintf('S_{CO2} (tip = %.3f)', o.hist.SC_tip(end)), 'FontSize', 9.5);
    if j==1, ylabel('y [m]'); end

    subplot(4,4,8+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.krL,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar;
    title('Water Rel-Perm k_{rL}', 'FontSize', 9.5);
    if j==1, ylabel('y [m]'); end

    subplot(4,4,12+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(P_full.Tr - o.T,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize', 9.5);
    xlabel('x [m]'); if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('Strictly Fair 2D Field Comparison at t = 40 s (Q: 1\rightarrow3\times10^{-5} m^2/s; Equal V_{tot} = 8\times10^{-4} m^2)', ...
        'FontSize', 11, 'FontWeight', 'bold');
exportgraphics(figC, fullfile(outDir, 'fig_41c_fair_2stage.png'), 'Resolution', 300);
fprintf('Saved fig_41a/b/c_fair_2stage.png successfully!\n');
