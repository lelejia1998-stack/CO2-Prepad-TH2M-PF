%% Optimization Scheme 1: Realistic Tight-Gas Initial Saturation (SL0 = 0.60)
% Strictly fair unified two-stage schedule (0-20s: 1.0e-5 -> 20-40s: 3.0e-5 m^2/s)
% Equal total time (0-40 s), equal total volume (8.0e-4 m^2), equal dT = 40 K.
% Runs ONLY 3 processes (no constitutive ablation):
%   1) Opt1_Water   : Pure cold water (1e-5 -> 3e-5)
%   2) Opt1_CO2     : Pure cold SC-CO2 (1e-5 -> 3e-5)
%   3) Opt1_PrePad  : 0-20 s CO2 (1e-5) -> 20-40 s Water (3e-5) [DualCap + Land Hyst]

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

Q1  = 1.0e-5;  Q2 = 3.0e-5;  tsw = 20.0;
SL0 = 0.60;    % realistic gas-bearing tight rock initial water saturation (Liu 2025 uses 0.50)

% Smooth time steps (dt = 1 s in 22-40 s to avoid large-step opening artifacts)
tList = [0, 0.5, 1, 2, 4, 6, 8, 12, 16, 20, 20.5, 21, 21.5, 22:1:40];

resFile = fullfile(outDir, 'res_S41_opt1_Sw060.mat');
if exist(resFile, 'file'), load(resFile); end

fprintf('===== OPT 1: SL0 = %.2f, TWO-STAGE (1.0e-5 -> 3.0e-5, 0-40 s), 3 PROCESSES =====\n', SL0);

makeP = @(mode, modType, cname) set_opt1_params(mode, modType, cname, SL0, Q1, Q2, tsw, tList);

% 1) Pure Water (2-stage)
if ~exist('out_wat','var')
    P_wat = makeP('Water_only', 'DualCap_hyst', 'Opt1_Water');
    P_wat.injSchedule = @(t) deal(Q1*(t <= tsw+1e-12) + Q2*(t > tsw+1e-12), 0, P_wat.T_water);
    out_wat = TH2M_solver_v2(P_wat);
    save(resFile, 'P_wat','out_wat', '-v7.3');
end

% 2) Pure SC-CO2 (2-stage)
if ~exist('out_co2','var')
    P_co2 = makeP('CO2_only', 'DualCap_hyst', 'Opt1_CO2');
    P_co2.injSchedule = @(t) deal(0, Q1*(t <= tsw+1e-12) + Q2*(t > tsw+1e-12), P_co2.T_co2);
    out_co2 = TH2M_solver_v2(P_co2);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2', '-v7.3');
end

% 3) CO2 Pre-Pad (0-20 s) + Water (20-40 s)
if ~exist('out_pre','var')
    P_pre = makeP('CO2_prepad', 'DualCap_hyst', 'Opt1_PrePad');
    P_pre.injSchedule = @(t) deal(Q2*(t > tsw+1e-12), Q1*(t <= tsw+1e-12), P_pre.Tr - P_pre.dT);
    out_pre = TH2M_solver_v2(P_pre);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_pre','out_pre', '-v7.3');
end

%% ---------------- Quantitative Summary Table ----------------------------
outs  = {out_wat, out_co2, out_pre};
names = {'Pure Water (2-stage)', 'Pure SC-CO2 (2-stage)', 'CO2 Pre-Pad + Water'};
fprintf('\n========================================================================================================\n');
fprintf('          OPT 1 SUMMARY (SL0 = %.2f, Stage 1: 1e-5 -> Stage 2: 3e-5, Equal V_tot = 8.0e-4 m^2)\n', SL0);
fprintf('========================================================================================================\n');
fprintf('%-22s | %6s | %6s | %6s | %7s | %7s | %7s | %6s | %7s\n', ...
    'Case','p_20s','p_pk','L_20s','L_40s','w_end','Vf_40s','SC_tip','M_trap');
fprintf('%-22s | %6s | %6s | %6s | %7s | %7s | %7s | %6s | %7s\n', ...
    '','[MPa]','[MPa]','[m]','[m]','[mm]','[mm^2]','[-]','[g/m]');
fprintf('--------------------------------------------------------------------------------------------------------\n');
for i = 1:3
    h = outs{i}.hist;
    i20 = find(abs(h.t - 20) < 1e-6, 1);
    fprintf('%-22s | %6.2f | %6.2f | %6.3f | %7.3f | %7.4f | %7.2f | %6.3f | %7.2f\n', ...
        names{i}, h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.L(i20), h.L(end), ...
        h.w_inj(end)*1e3, h.V_frac(end)*1e6, h.SC_tip(end), h.M_CO2_trap(end)*1e3);
end
fprintf('========================================================================================================\n');

%% ---------------- Plot 1: Unified 0-40 s 3-Process Curves ---------------
set(0,'DefaultFigureVisible','off');
figA = figure('Color','w','Position',[50 50 1240 740]);
cW = [0.15 0.35 0.75]; cC = [0.15 0.65 0.35]; cP = [0.85 0.15 0.15];

subplot(2,2,1); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.p_inj/1e6, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water (1\rightarrow3\times10^{-5})');
plot(out_co2.hist.t, out_co2.hist.p_inj/1e6, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2 (1\rightarrow3\times10^{-5})');
plot(out_pre.hist.t, out_pre.hist.p_inj/1e6, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','LineWidth',1.2,'HandleVisibility','off');
text(20.5, 16.0, 't_{sw}=20 s', 'FontSize', 8.5, 'Color', [0.3 0.3 0.3]);
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure (S_{L0}=0.60, Unified 0-40 s)');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.L, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co2.hist.t, out_co2.hist.L, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_pre.hist.t, out_pre.hist.L, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','LineWidth',1.2,'HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Fracture Length Evolution (0-40 s, Equal V_{tot})');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,3); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.w_inj*1e3, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co2.hist.t, out_co2.hist.w_inj*1e3, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_pre.hist.t, out_pre.hist.w_inj*1e3, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','LineWidth',1.2,'HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Net crack opening w_{inj} [mm]');
title('(c) Net Crack Opening (0-40 s)');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,4); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.V_frac*1e6, '--', 'Color',cW, 'LineWidth',1.9, 'DisplayName','Pure Water');
plot(out_co2.hist.t, out_co2.hist.V_frac*1e6, '-.', 'Color',cC, 'LineWidth',1.9, 'DisplayName','Pure SC-CO_2');
plot(out_pre.hist.t, out_pre.hist.V_frac*1e6, '-',  'Color',cP, 'LineWidth',2.2, 'DisplayName','CO_2 Pre-Pad + Water');
xline(20,'k:','LineWidth',1.2,'HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(d) Fracture Volume (Equal V_{tot} = 8.0\times10^{-4} m^2)');
legend('Location','northwest','FontSize',8.5);

exportgraphics(figA, fullfile(outDir, 'fig_41a_opt1_Sw060.png'), 'Resolution', 300);

%% ---------------- Plot 2: 3-Column 2D Spatial Fields at t = 40 s --------
figC = figure('Color','w','Position',[40 40 1380 860]);
M = out_pre.M; xc = P_pre.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lmax = max([out_wat.hist.L(end), out_co2.hist.L(end), out_pre.hist.L(end)]);
hw   = max(0.45, 0.62*Lmax);
win  = [xc-hw, xc+hw, -0.15, 0.15];

modOuts = {out_wat, out_co2, out_pre};
modTits = {'Pure Water (t=40s)', 'Pure SC-CO_2 (t=40s)', 'CO_2 Pre-Pad + Water (t=40s)'};
for j = 1:3
    o = modOuts{j};  Lf = o.hist.L(end);
    subplot(4,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-Lf/2, xc-Lf/2],[-0.15,0.15],'w--','LineWidth',0.9);
    plot([xc+Lf/2, xc+Lf/2],[-0.15,0.15],'w--','LineWidth',0.9);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nd (2L = %.3f m)', modTits{j}, Lf), 'FontSize', 10);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,3+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('S_{CO2} (tip = %.3f)', o.hist.SC_tip(end)), 'FontSize', 10);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.krL,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar;
    title('Water Rel-Perm k_{rL}', 'FontSize', 10);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,9+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(P_pre.Tr - o.T,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize', 10);
    xlabel('x [m]'); if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('3-Process 2D Fields at t = 40 s (S_{L0}=0.60, Two-Stage Q: 1\rightarrow3\times10^{-5} m^2/s)', ...
        'FontSize', 11, 'FontWeight', 'bold');
exportgraphics(figC, fullfile(outDir, 'fig_41c_opt1_Sw060.png'), 'Resolution', 300);
fprintf('Saved fig_41a_opt1_Sw060.png and fig_41c_opt1_Sw060.png successfully!\n');

%% ---------------- Local Helper ------------------------------------------
function P = set_opt1_params(mode, modType, cname, SL0, Q1, Q2, tsw, tList)
P = default_paper1_params(mode, modType);
P.SL0 = SL0;
P.BC.SL0_ref = SL0;
Se0   = (SL0 - P.BC.Sr) / (P.BC.Smax - P.BC.Sr);
P.pc0 = P.BC.pb_m * Se0^(-1/P.BC.lambda);
P.t_switch = tsw;
P.Q_co2    = Q1;
P.Q_water  = Q2;
P.tList    = tList;
P.snapTimes = [20, 30, 40];
P.caseName  = cname;
end
