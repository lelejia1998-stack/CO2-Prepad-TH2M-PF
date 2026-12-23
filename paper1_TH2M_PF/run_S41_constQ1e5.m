%% Fair Constant-Rate (Q = 1.0e-5 m^2/s, 0-40 s) Section 4.1 Comparison
% Strictly equal injection rate (1.0e-5 m^2/s), equal total time (0-40 s),
% equal total injected fluid volume (4.0e-4 m^2), and equal dT = 40 K across ALL 5 cases:
%   1) Water_Q1e5      : Pure cold water (0-40 s, Q = 1.0e-5)
%   2) CO2_Q1e5        : Pure cold SC-CO2 (0-40 s, Q = 1.0e-5)
%   3) Pre_RevBC_Q1e5  : 0-20 s CO2 -> 20-40 s Water (Q = 1.0e-5, Liu 2025 Rev BC)
%   4) Pre_DualRev_Q1e5: 0-20 s CO2 -> 20-40 s Water (Q = 1.0e-5, DualCap Rev)
%   5) Pre_Full_Q1e5   : 0-20 s CO2 -> 20-40 s Water (Q = 1.0e-5, DualCap + Land Hyst)

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

Q0 = 1.0e-5;   % uniform constant injection rate [m^2/s] over entire 0-40 s
tsw = 20.0;    % switch time CO2 -> Water [s]
tList_single = [0, 0.5, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 33, 36, 40];
tList_prepad = [0, 0.5, 1, 2, 4, 6, 8, 12, 16, 20, 20.5, 21, 22, 23, 24, 26, 28, 30, 33, 36, 40];

resFile = fullfile(outDir, 'res_S41_constQ1e5.mat');
if exist(resFile, 'file'), load(resFile); end

fprintf('========== FAIR CONSTANT-RATE COMPARISON (Q = %.1e m^2/s, 0-40 s) ==========\n', Q0);

% 1) Pure Water (0-40 s)
if ~exist('out_wat','var')
    P_wat = default_paper1_params('Water_only', 'RevBC_uniform');
    P_wat.Q_water = Q0;  P_wat.Q_co2 = Q0;
    P_wat.injSchedule = @(t) deal(Q0, 0, P_wat.T_water);
    P_wat.tList = tList_single;
    P_wat.snapTimes = [20, 30, 40];
    P_wat.caseName = 'Q1e5_Water';
    out_wat = TH2M_solver_v2(P_wat);
    save(resFile, 'P_wat','out_wat', '-v7.3');
end

% 2) Pure SC-CO2 (0-40 s)
if ~exist('out_co2','var')
    P_co2 = default_paper1_params('CO2_only', 'DualCap_hyst');
    P_co2.Q_water = Q0;  P_co2.Q_co2 = Q0;
    P_co2.injSchedule = @(t) deal(0, Q0, P_co2.T_co2);
    P_co2.tList = tList_single;
    P_co2.snapTimes = [20, 30, 40];
    P_co2.caseName = 'Q1e5_CO2';
    out_co2 = TH2M_solver_v2(P_co2);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2', '-v7.3');
end

% 3) CO2 Pre-Pad + Water: Rev BC (Liu 2025)
if ~exist('out_rev','var')
    P_rev = default_paper1_params('CO2_prepad', 'RevBC_uniform');
    P_rev.Q_water = Q0;  P_rev.Q_co2 = Q0;  P_rev.t_switch = tsw;
    P_rev.injSchedule = @(t) deal(Q0*(t > tsw+1e-12), Q0*(t <= tsw+1e-12), P_rev.Tr - P_rev.dT);
    P_rev.tList = tList_prepad;
    P_rev.snapTimes = [20, 30, 40];
    P_rev.caseName = 'Q1e5_Pre_RevBC';
    out_rev = TH2M_solver_v2(P_rev);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_rev','out_rev', '-v7.3');
end

% 4) CO2 Pre-Pad + Water: DualCap Rev
if ~exist('out_drev','var')
    P_drev = default_paper1_params('CO2_prepad', 'DualCap_rev');
    P_drev.Q_water = Q0;  P_drev.Q_co2 = Q0;  P_drev.t_switch = tsw;
    P_drev.injSchedule = @(t) deal(Q0*(t > tsw+1e-12), Q0*(t <= tsw+1e-12), P_drev.Tr - P_drev.dT);
    P_drev.tList = tList_prepad;
    P_drev.snapTimes = [20, 30, 40];
    P_drev.caseName = 'Q1e5_Pre_DualRev';
    out_drev = TH2M_solver_v2(P_drev);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_rev','out_rev','P_drev','out_drev', '-v7.3');
end

% 5) CO2 Pre-Pad + Water: Proposed DualCap + Land Hysteresis
if ~exist('out_full','var')
    P_full = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P_full.Q_water = Q0;  P_full.Q_co2 = Q0;  P_full.t_switch = tsw;
    P_full.injSchedule = @(t) deal(Q0*(t > tsw+1e-12), Q0*(t <= tsw+1e-12), P_full.Tr - P_full.dT);
    P_full.tList = tList_prepad;
    P_full.snapTimes = [20, 30, 40];
    P_full.caseName = 'Q1e5_Pre_Full';
    out_full = TH2M_solver_v2(P_full);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_rev','out_rev', ...
         'P_drev','out_drev','P_full','out_full', '-v7.3');
end

%% ---------------- Quantitative Summary Table ----------------------------
outs  = {out_wat, out_co2, out_rev, out_drev, out_full};
names = {'Pure Water (0-40s)', 'Pure SC-CO2 (0-40s)', 'Pre-Pad: Rev BC', ...
         'Pre-Pad: DualRev', 'Pre-Pad: Dual+Hyst'};
fprintf('\n========================================================================================================\n');
fprintf('%-20s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    'Case','p_pk','L(20s)','L(40s)','dL20-40','w_max','Vf_end','SC_tip','krL_w','M_trap');
fprintf('%-20s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    '','[MPa]','[m]','[m]','[m]','[mm]','[mm^2]','[-]','[-]','[g/m]');
fprintf('--------------------------------------------------------------------------------------------------------\n');
for i = 1:5
    h = outs{i}.hist;
    i20 = find(abs(h.t - 20) < 1e-6, 1);
    L20 = h.L(i20);  L40 = h.L(end);
    fprintf('%-20s | %7.2f | %7.3f | %7.3f | %7.3f | %7.4f | %7.2f | %7.3f | %7.3f | %7.2f\n', ...
        names{i}, max(h.p_inj)/1e6, L20, L40, L40-L20, max(h.w_inj)*1e3, ...
        h.V_frac(end)*1e6, h.SC_tip(end), h.krL_wall(end), h.M_CO2_trap(end)*1e3);
end
fprintf('========================================================================================================\n');

%% ---------------- Plot 1: Unified 0-40 s Process Comparison -------------
set(0,'DefaultFigureVisible','off');
figA = figure('Color','w','Position',[50 50 1240 740]);
cW = [0.15 0.35 0.75]; cC = [0.15 0.65 0.35]; cP = [0.85 0.15 0.15];

subplot(2,2,1); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.p_inj/1e6,  '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water (0-40 s)');
plot(out_co2.hist.t,  out_co2.hist.p_inj/1e6,  '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2 (0-40 s)');
plot(out_full.hist.t, out_full.hist.p_inj/1e6, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water (Full)');
xline(20,'k:','CO_2 \rightarrow Water','LabelVerticalAlignment','bottom','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]'); title('(a) Injection Pressure (Constant Q = 1.0\times10^{-5} m^2/s)');
legend('Location','southeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.L,  '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co2.hist.t,  out_co2.hist.L,  '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_full.hist.t, out_full.hist.L, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]'); title('(b) Fracture Length Evolution (0-40 s)');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,3); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.w_inj*1e3,  '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co2.hist.t,  out_co2.hist.w_inj*1e3,  '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_full.hist.t, out_full.hist.w_inj*1e3, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Net crack opening w_{inj} [mm]'); title('(c) Crack Opening Evolution (0-40 s)');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,4); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.V_frac*1e6,  '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co2.hist.t,  out_co2.hist.V_frac*1e6,  '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_full.hist.t, out_full.hist.V_frac*1e6, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture volume V_{frac} [mm^2]'); title('(d) Fracture Volume (Equal Total Vol = 4.0\times10^{-4} m^2)');
legend('Location','northwest','FontSize',8.5);

exportgraphics(figA, fullfile(outDir, 'fig_41a_constQ1e5.png'), 'Resolution', 300);

%% ---------------- Plot 2: Model Ablation (0-40 s) -----------------------
figB = figure('Color','w','Position',[50 50 1350 740]);
c0 = [0.25 0.25 0.25]; c1 = [0.15 0.45 0.85]; c2 = [0.90 0.55 0.10]; c3 = [0.85 0.15 0.15];
lblM = {'Pure Water (0-40s)','Rev BC (Liu 2025)','DualCap (Rev)','DualCap + Hyst (Proposed)'};

subplot(2,3,1); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.p_inj/1e6,  '--', 'Color',c0, 'LineWidth',1.6);
plot(out_rev.hist.t,  out_rev.hist.p_inj/1e6,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.p_inj/1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.p_inj/1e6, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('p_{inj} [MPa]'); title('(a) Injection Pressure');
legend(lblM,'Location','southeast','FontSize',8);

subplot(2,3,2); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.L,  '--', 'Color',c0, 'LineWidth',1.6);
plot(out_rev.hist.t,  out_rev.hist.L,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.L, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.L, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('2L [m]'); title('(b) Fracture Length (0-40 s)');
legend(lblM,'Location','northwest','FontSize',8);

subplot(2,3,3); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.V_frac*1e6,  '--', 'Color',c0, 'LineWidth',1.6);
plot(out_rev.hist.t,  out_rev.hist.V_frac*1e6,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.V_frac*1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.V_frac*1e6, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('V_{frac} [mm^2]'); title('(c) Fracture Volume (0-40 s)');
legend(lblM,'Location','northwest','FontSize',8);

subplot(2,3,4); hold on; grid on;
plot(out_rev.hist.t,  out_rev.hist.SC_tip,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.SC_tip, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.SC_tip, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('Fracture-tip S_{CO2} [-]'); title('(d) Crack-Tip CO_2 Cushion');
legend(lblM(2:4),'Location','best','FontSize',8);

subplot(2,3,5); hold on; grid on;
plot(out_rev.hist.t,  out_rev.hist.krL_wall,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.krL_wall, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.krL_wall, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('Near-wall k_{rL} [-]'); title('(e) Matrix-Wall Water Rel-Perm');
legend(lblM(2:4),'Location','southwest','FontSize',8);

subplot(2,3,6); hold on; grid on;
dM_rev  = (out_rev.hist.M_CO2  - out_rev.hist.M_CO2(1))*1e3;
dM_full = (out_full.hist.M_CO2 - out_full.hist.M_CO2(1))*1e3;
plot(out_rev.hist.t,  dM_rev,                      '-', 'Color',c1, 'LineWidth',1.8);
plot(out_full.hist.t, dM_full,                     '-', 'Color',c3, 'LineWidth',2.2);
plot(out_full.hist.t, out_full.hist.M_CO2_trap*1e3,':', 'Color',c3, 'LineWidth',2.0);
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('Net CO_2 mass [g/m]'); title('(f) Net Injected & Trapped CO_2');
legend({'Rev BC (Total)','Proposed (Total)','Proposed (Trapped)'},'Location','northwest','FontSize',8);

exportgraphics(figB, fullfile(outDir, 'fig_41b_constQ1e5.png'), 'Resolution', 300);

%% ---------------- Plot 3: 4-Column 2D Spatial Fields at t = 40 s --------
figC = figure('Color','w','Position',[30 30 1550 860]);
M = out_full.M; xc = P_full.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lmax = max([out_wat.hist.L(end), out_rev.hist.L(end), out_drev.hist.L(end), out_full.hist.L(end)]);
hw   = max(0.32, 0.65*Lmax);
win  = [xc-hw, xc+hw, -0.14, 0.14];

modOuts = {out_wat, out_rev, out_drev, out_full};
modTits = {'Pure Water (t=40s)', 'Rev BC (Liu 2025, t=40s)', ...
           'DualCap Rev (t=40s)', 'DualCap + Hyst (Proposed, t=40s)'};
for j = 1:4
    o = modOuts{j};  Lf = o.hist.L(end);
    subplot(4,4,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-Lf/2, xc-Lf/2],[-0.14,0.14],'w--','LineWidth',0.9);
    plot([xc+Lf/2, xc+Lf/2],[-0.14,0.14],'w--','LineWidth',0.9);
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
sgtitle('2D Field Comparison at t = 40 s (Constant Q = 1.0\times10^{-5} m^2/s; Dashed Lines = Crack Tips)', ...
        'FontSize', 11, 'FontWeight', 'bold');
exportgraphics(figC, fullfile(outDir, 'fig_41c_constQ1e5.png'), 'Resolution', 300);
fprintf('Saved fig_41a/b/c_constQ1e5.png successfully!\n');
