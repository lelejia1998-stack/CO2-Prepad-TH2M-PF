%% Section 4.1: Fracturing Process Comparison & Two-Phase Constitutive Ablation
% Runs 5 core cases with upgraded TH2M_solver_v2:
%   1) S41_Water      : Conventional cold water fracturing (20 s, equal water vol)
%   2) S41_CO2        : Pure supercritical CO2 fracturing (40 s, Q = 3e-5 m^2/s)
%   3) S41_Pre_RevBC  : CO2 pre-pad -> Water, reversible uniform BC (Liu 2025)
%   4) S41_Pre_DualRev: CO2 pre-pad -> Water, dual matrix-fracture pb & kr (reversible)
%   5) S41_Pre_Full   : CO2 pre-pad -> Water, dual pb & kr + Land trapping hysteresis

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

fprintf('================ SECTION 4.1: PROCESS & MODEL COMPARISON ================\n');
resFile = fullfile(outDir, 'res_S41.mat');
if exist(resFile, 'file'), load(resFile); end

% 1) Conventional cold water baseline
if ~exist('out_wat','var')
    P_wat = default_paper1_params('Water_only', 'RevBC_uniform');
    P_wat.caseName = 'S41_Water';
    out_wat = TH2M_solver_v2(P_wat);
    save(resFile, 'P_wat','out_wat', '-v7.3');
end

% 2) Pure supercritical CO2 fracturing (same main injection rate 3e-5)
if ~exist('out_co2','var')
    P_co2 = default_paper1_params('CO2_only', 'DualCap_hyst');
    P_co2.caseName = 'S41_CO2';
    out_co2 = TH2M_solver_v2(P_co2);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2', '-v7.3');
end

% 3) CO2 pre-pad + Water (Liu 2025 uniform reversible BC)
if ~exist('out_rev','var')
    P_rev = default_paper1_params('CO2_prepad', 'RevBC_uniform');
    P_rev.caseName = 'S41_Pre_RevBC';
    out_rev = TH2M_solver_v2(P_rev);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_rev','out_rev', '-v7.3');
end

% 4) CO2 pre-pad + Water (Dual matrix-fracture pb & kr, still reversible)
if ~exist('out_drev','var')
    P_drev = default_paper1_params('CO2_prepad', 'DualCap_rev');
    P_drev.caseName = 'S41_Pre_DualRev';
    out_drev = TH2M_solver_v2(P_drev);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_rev','out_rev','P_drev','out_drev', '-v7.3');
end

% 5) CO2 pre-pad + Water (Full proposed model: Dual pb & kr + Land hysteresis)
if ~exist('out_full','var')
    P_full = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P_full.caseName = 'S41_Pre_Full';
    out_full = TH2M_solver_v2(P_full);
    save(resFile, 'P_wat','out_wat','P_co2','out_co2','P_rev','out_rev', ...
         'P_drev','out_drev','P_full','out_full', '-v7.3');
end

%% ---------------- Print Quantitative Summary Table ----------------------
outs  = {out_wat, out_co2, out_rev, out_drev, out_full};
names = {'Water Only (20s)', 'Pure SC-CO2 (20s)', 'Pre-Pad: Rev BC', ...
         'Pre-Pad: DualRev', 'Pre-Pad: Dual+Hyst'};
fprintf('\n=================================================================================================\n');
fprintf('%-20s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    'Case','p_pk','L_end','w_max','Vf_max','SC_tip','SC_wall','krL_w','M_trap');
fprintf('%-20s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    '','[MPa]','[m]','[mm]','[mm^2]','[-]','[-]','[-]','[g/m]');
fprintf('-------------------------------------------------------------------------------------------------\n');
for i = 1:5
    h = outs{i}.hist;
    fprintf('%-20s | %7.2f | %7.3f | %7.4f | %7.2f | %7.3f | %7.3f | %7.3f | %7.2f\n', ...
        names{i}, max(h.p_inj)/1e6, h.L(end), max(h.w_inj)*1e3, max(h.V_frac)*1e6, ...
        h.SC_tip(end), h.SC_wall(end), h.krL_wall(end), h.M_CO2_trap(end)*1e3);
end
fprintf('=================================================================================================\n');

%% ---------------- Figure 4.1a: Process Comparison -----------------------
set(0,'DefaultFigureVisible','off');
figA = figure('Color','w','Position',[50 50 1200 720]);
cW = [0.15 0.35 0.75]; cC = [0.15 0.65 0.35]; cP = [0.85 0.15 0.15];

tF = out_full.hist.t - 20; mF = tF >= 0;

subplot(2,2,1); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.p_inj/1e6,  '--', 'Color',cW, 'LineWidth',1.8);
plot(out_co2.hist.t,  out_co2.hist.p_inj/1e6,  '-.', 'Color',cC, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.p_inj/1e6, '-',  'Color',cP, 'LineWidth',2.2);
xline(20,'k:','CO_2 \rightarrow Water','LabelVerticalAlignment','bottom');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]'); title('(a) Injection Pressure');
legend('Pure Water','Pure SC-CO_2','CO_2 Pre-Pad + Water (Full)','Location','southeast');

subplot(2,2,2); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.L,     '--', 'Color',cW, 'LineWidth',1.8);
plot(out_co2.hist.t, out_co2.hist.L,     '-.', 'Color',cC, 'LineWidth',1.8);
plot(tF(mF),         out_full.hist.L(mF),'-',  'Color',cP, 'LineWidth',2.2);
xlim([0 20]);
xlabel('Main fracturing time t_m [s]'); ylabel('Full fracture length 2L [m]'); title('(b) Fracture Length (Equal Main-Frac Time)');
legend('Pure Water','Pure SC-CO_2','CO_2 Pre-Pad + Water','Location','northwest');

subplot(2,2,3); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.w_inj*1e3,     '--', 'Color',cW, 'LineWidth',1.8);
plot(out_co2.hist.t, out_co2.hist.w_inj*1e3,     '-.', 'Color',cC, 'LineWidth',1.8);
plot(tF(mF),         out_full.hist.w_inj(mF)*1e3,'-',  'Color',cP, 'LineWidth',2.2);
xlim([0 20]);
xlabel('Main fracturing time t_m [s]'); ylabel('Crack opening w_{inj} [mm]'); title('(c) Net Crack Opening');
legend('Pure Water','Pure SC-CO_2','CO_2 Pre-Pad + Water','Location','northwest');

subplot(2,2,4); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.V_frac*1e6,     '--', 'Color',cW, 'LineWidth',1.8);
plot(out_co2.hist.t, out_co2.hist.V_frac*1e6,     '-.', 'Color',cC, 'LineWidth',1.8);
plot(tF(mF),         out_full.hist.V_frac(mF)*1e6,'-',  'Color',cP, 'LineWidth',2.2);
xlim([0 20]);
xlabel('Main fracturing time t_m [s]'); ylabel('Fracture volume [mm^2]'); title('(d) Fracture Volume');
legend('Pure Water','Pure SC-CO_2','CO_2 Pre-Pad + Water','Location','northwest');

exportgraphics(figA, fullfile(outDir, 'fig_41a_process_compare.png'), 'Resolution', 300);

%% ---------------- Figure 4.1b: Model Ablation ---------------------------
figB = figure('Color','w','Position',[50 50 1350 740]);
c0 = [0.25 0.25 0.25]; c1 = [0.15 0.45 0.85]; c2 = [0.90 0.55 0.10]; c3 = [0.85 0.15 0.15];
tR = out_rev.hist.t - 20;  mR = tR >= 0;
tD = out_drev.hist.t - 20; mD = tD >= 0;
lblM = {'Water Only','Rev BC (Liu 2025)','DualCap (Rev)','DualCap + Hyst (Proposed)'};

subplot(2,3,1); hold on; grid on;
plot(out_wat.hist.t,  out_wat.hist.p_inj/1e6,  '--', 'Color',c0, 'LineWidth',1.5);
plot(out_rev.hist.t,  out_rev.hist.p_inj/1e6,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.p_inj/1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.p_inj/1e6, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:'); xlabel('t [s]'); ylabel('p_{inj} [MPa]'); title('(a) Injection Pressure');
legend(lblM,'Location','southeast','FontSize',8);

subplot(2,3,2); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.L,      '--', 'Color',c0, 'LineWidth',1.5);
plot(tR(mR),         out_rev.hist.L(mR),  '-',  'Color',c1, 'LineWidth',1.8);
plot(tD(mD),         out_drev.hist.L(mD), '-.', 'Color',c2, 'LineWidth',1.8);
plot(tF(mF),         out_full.hist.L(mF), '-',  'Color',c3, 'LineWidth',2.2);
xlabel('Water injection time t_w [s]'); ylabel('2L [m]'); title('(b) Fracture Length');
legend(lblM,'Location','northwest','FontSize',8);

subplot(2,3,3); hold on; grid on;
plot(out_wat.hist.t, out_wat.hist.V_frac*1e6,      '--', 'Color',c0, 'LineWidth',1.5);
plot(tR(mR),         out_rev.hist.V_frac(mR)*1e6,  '-',  'Color',c1, 'LineWidth',1.8);
plot(tD(mD),         out_drev.hist.V_frac(mD)*1e6, '-.', 'Color',c2, 'LineWidth',1.8);
plot(tF(mF),         out_full.hist.V_frac(mF)*1e6, '-',  'Color',c3, 'LineWidth',2.2);
xlabel('Water injection time t_w [s]'); ylabel('V_{frac} [mm^2]'); title('(c) Fracture Volume');
legend(lblM,'Location','northwest','FontSize',8);

subplot(2,3,4); hold on; grid on;
plot(out_rev.hist.t,  out_rev.hist.SC_tip,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.SC_tip, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.SC_tip, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:'); xlabel('t [s]'); ylabel('Fracture-tip S_{CO2} [-]'); title('(d) Crack-Tip CO_2 Cushion');
legend(lblM(2:4),'Location','best','FontSize',8);

subplot(2,3,5); hold on; grid on;
plot(out_rev.hist.t,  out_rev.hist.krL_wall,  '-',  'Color',c1, 'LineWidth',1.8);
plot(out_drev.hist.t, out_drev.hist.krL_wall, '-.', 'Color',c2, 'LineWidth',1.8);
plot(out_full.hist.t, out_full.hist.krL_wall, '-',  'Color',c3, 'LineWidth',2.2);
xline(20,'k:'); xlabel('t [s]'); ylabel('Near-wall k_{rL} [-]'); title('(e) Matrix-Wall Water Rel-Perm');
legend(lblM(2:4),'Location','southwest','FontSize',8);

subplot(2,3,6); hold on; grid on;
dM_rev  = (out_rev.hist.M_CO2  - out_rev.hist.M_CO2(1))*1e3;
dM_full = (out_full.hist.M_CO2 - out_full.hist.M_CO2(1))*1e3;
plot(out_rev.hist.t,  dM_rev,                      '-',  'Color',c1, 'LineWidth',1.8);
plot(out_full.hist.t, dM_full,                     '-',  'Color',c3, 'LineWidth',2.2);
plot(out_full.hist.t, out_full.hist.M_CO2_trap*1e3,':',  'Color',c3, 'LineWidth',2.0);
xline(20,'k:'); xlabel('t [s]'); ylabel('Net CO_2 mass [g/m]'); title('(f) Net Injected & Trapped CO_2');
legend({'Rev BC (Total)','Proposed (Total)','Proposed (Trapped)'},'Location','northwest','FontSize',8);

exportgraphics(figB, fullfile(outDir, 'fig_41b_model_ablation.png'), 'Resolution', 300);

%% ---------------- Figure 4.1c: 2D Spatial Fields Comparison -------------
figC = figure('Color','w','Position',[50 50 1350 860]);
M = out_full.M; xc = P_full.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
win  = [xc-0.30, xc+0.30, -0.10, 0.10];

modOuts = {out_rev, out_drev, out_full};
modTits = {'Rev BC (Liu 2025)', 'DualCap (Rev)', 'DualCap + Hyst (Proposed)'};
for j = 1:3
    o = modOuts{j};
    subplot(4,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar; title([modTits{j} ' | d (t=40s)']);

    subplot(4,3,3+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 0.75]); colorbar; title('CO_2 Saturation S_{CO2}');

    subplot(4,3,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.krL,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar; title('Water Rel-Perm k_{rL}');

    subplot(4,3,9+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(P_full.Tr - o.T,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 40]); colorbar; title('Cooling \DeltaT [K]');
end
colormap(jet);
exportgraphics(figC, fullfile(outDir, 'fig_41c_fields_compare.png'), 'Resolution', 300);
fprintf('Saved Section 4.1 figures.\n');
