%% Standalone Natural Fracture (NF) Demo: 1/4-Symmetric Longitudinal (Vertical) NF
% Geometry (1/4 domain [4,8]x[0,2], mirrored to [0,8]x[-2,2]):
%   - Main horizontal crack: [3.98, 4.02] x {0}
%   - Symmetric vertical natural fractures: x = 3.90 m & x = 4.10 m, y in [-0.14, +0.14] m
%   - Isotropic fine square mesh h = 5 mm over [4.00, 4.35] x [0, 0.18] (~5022 nodes)
%
% Compares 3 cases (NO carbon storage):
%   1) Water_NF_Multi  : Pure Water (20 s) + Multi-Attribute Vertical NF
%   2) PrePad_NF_LiuGc : CO2 Pre-Pad (20 s, 1e-5) + Water (20 s) + Liu-style Gc-only NF
%   3) PrePad_NF_Multi : CO2 Pre-Pad (20 s, 1e-5) + Water (20 s) + Proposed Multi-Attribute NF

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

resFile = fullfile(nfDir, 'res_NF_demo.mat');
if exist(resFile, 'file'), load(resFile); end

fprintf('========== 1/4-SYMMETRIC LONGITUDINAL NATURAL FRACTURE STUDY ==========\n');

%% Case 1: Pure Water + Multi-Attribute Vertical NF
if ~exist('out_w_nf','var')
    P_w_nf = default_NF_params('Water_only', 'DualCap_hyst', 'multi_attr');
    P_w_nf.caseName = 'NF_Water_Multi';
    out_w_nf = TH2M_solver_NF(P_w_nf);
    save(resFile, 'P_w_nf','out_w_nf', '-v7.3');
end

%% Case 2: CO2 Pre-Pad + Water + Liu-style Gc-only Vertical NF
if ~exist('out_pre_liu','var')
    P_pre_liu = default_NF_params('CO2_prepad', 'DualCap_hyst', 'Gc_only');
    P_pre_liu.caseName = 'NF_PrePad_LiuGc';
    out_pre_liu = TH2M_solver_NF(P_pre_liu);
    save(resFile, 'P_w_nf','out_w_nf','P_pre_liu','out_pre_liu', '-v7.3');
end

%% Case 3: CO2 Pre-Pad + Water + Proposed Multi-Attribute Vertical NF
if ~exist('out_pre_multi','var')
    P_pre_multi = default_NF_params('CO2_prepad', 'DualCap_hyst', 'multi_attr');
    P_pre_multi.caseName = 'NF_PrePad_Multi';
    out_pre_multi = TH2M_solver_NF(P_pre_multi);
    save(resFile, 'P_w_nf','out_w_nf','P_pre_liu','out_pre_liu','P_pre_multi','out_pre_multi', '-v7.3');
end

%% Summary Table
outs  = {out_w_nf, out_pre_liu, out_pre_multi};
names = {'Pure Water (Multi-Attr NF)', 'CO2 Pre-Pad + Water (Gc-only NF, Liu)', 'CO2 Pre-Pad + Water (Multi-Attr NF, Proposed)'};
fprintf('\n===================================================================================================\n');
fprintf('%-45s | %7s | %7s | %8s | %8s | %8s\n', 'Case','p_pk','L_x','L_y_NF','L_tot','Vf_max');
fprintf('%-45s | %7s | %7s | %8s | %8s | %8s\n', '','[MPa]','[m]','[m]','[m]','[mm^2]');
fprintf('---------------------------------------------------------------------------------------------------\n');
for i = 1:3
    h = outs{i}.hist;
    fprintf('%-45s | %7.2f | %7.3f | %8.3f | %8.3f | %8.2f\n', ...
        names{i}, max(h.p_inj)/1e6, h.L_x(end), h.L_y_NF(end), h.L_tot(end), max(h.V_frac)*1e6);
end
fprintf('===================================================================================================\n');

%% Plot 1: 4-Panel Quantitative Curves
set(0,'DefaultFigureVisible','off');
cols = {[0.15 0.45 0.85], [0.90 0.48 0.10], [0.85 0.15 0.15]};
ls   = {'--', '-.', '-'};
lw   = [1.9, 1.9, 2.3];
t_sw = [0, 20, 20];

fig1 = figure('Color','w','Position',[50 50 1240 720]);
subplot(2,2,1); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.p_inj/1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Injection pressure p_{FR,inj} [MPa]');
title('(a) Injection Pressure History'); legend('Location','southeast','FontSize',7.8);

subplot(2,2,2); hold on; grid on;
for i = 1:3
    h = outs{i}.hist; m = h.t >= t_sw(i) - 1e-9;
    plot(h.t(m)-t_sw(i), h.L_x(m), ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xlabel('Main-frac water time t_w [s]'); ylabel('Main fracture length 2L_x [m]');
title('(b) Horizontal Main Fracture Length (Equal Water Vol)'); legend('Location','northwest','FontSize',7.8);

subplot(2,2,3); hold on; grid on;
for i = 1:3
    h = outs{i}.hist; m = h.t >= t_sw(i) - 1e-9;
    plot(h.t(m)-t_sw(i), h.L_y_NF(m), ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xlabel('Main-frac water time t_w [s]'); ylabel('Activated vertical NF length 2L_{y,NF} [m]');
title('(c) Longitudinal Natural Fracture Activation Length'); legend('Location','northwest','FontSize',7.8);

subplot(2,2,4); hold on; grid on;
for i = 1:3
    h = outs{i}.hist; m = h.t >= t_sw(i) - 1e-9;
    plot(h.t(m)-t_sw(i), h.L_tot(m), ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xlabel('Main-frac water time t_w [s]'); ylabel('Total complex fracture length L_{tot} [m]');
title('(d) Total Variational Fracture Network Length'); legend('Location','northwest','FontSize',7.8);

exportgraphics(fig1, fullfile(nfDir, 'fig_NF_curves.png'), 'Resolution', 300);

%% Plot 2: 2D Mirrored Full-Domain Contours (Final State)
M  = out_pre_multi.M; xc = P_pre_multi.crack.xc; nn = size(M.xy,1); C = M.conn;
p0 = P_pre_multi.p0;  Tr = P_pre_multi.Tr;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
win  = [xc-0.45, xc+0.45, -0.20, 0.20];
xNF  = P_pre_multi.NF.segs(1,1); yNF = P_pre_multi.NF.segs(1,4);

fig2 = figure('Color','w','Position',[30 30 1420 900]);
shortNames = {'Pure Water (Multi-Attr NF, t=20s)', 'CO_2 Pre-Pad (Gc-only NF, t=40s)', 'CO_2 Pre-Pad (Multi-Attr NF, t=40s)'};
for j = 1:3
    o  = outs{j};
    dp = (o.pFR - p0)/1e6;
    dT = Tr - o.T;

    subplot(4,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',1.0);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',1.0);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nd (L_x=%.2f, L_{y,NF}=%.2f, L_{tot}=%.2f m)', ...
        shortNames{j}, o.hist.L_x(end), o.hist.L_y_NF(end), o.hist.L_tot(end)), 'FontSize',9.2);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,3+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 9.0]); colorbar;
    title(sprintf('\\Deltap = p_{FR}-p_0 [MPa] (max=%.2f)', max(dp)), 'FontSize',9.2);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 0.85]); colorbar;
    title(sprintf('CO_2 Saturation S_{CO2} (tip=%.2f)', o.hist.SC_tip(end)), 'FontSize',9.2);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,9+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dT,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize',9.2);
    xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('1/4-Symmetric Longitudinal Natural Fracture Interaction (White Dashed = Vertical NF)', 'FontSize',11.5,'FontWeight','bold');
exportgraphics(fig2, fullfile(nfDir, 'fig_NF_contours.png'), 'Resolution', 300);

%% Plot 3: Stage 1 End (t = 20 s, Before Water Switch) Pre-Activation Check
fig3 = figure('Color','w','Position',[50 50 1100 680]);
outsP = {out_pre_liu, out_pre_multi};
titP  = {'Stage 1 End (t=20s) | Gc-only NF (Liu)', 'Stage 1 End (t=20s) | Multi-Attr NF (Proposed)'};
for j = 1:2
    sn20 = pick_snap_NF(outsP{j}.snap, 20);
    dp20 = (sn20.pFR - p0)/1e6;

    subplot(3,2,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn20.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',1.0);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',1.0);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nPhase-field d (max on NF = %.2f)', titP{j}, max(sn20.d(outsP{j}.phiNF_nod > 0.5))), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    subplot(3,2,2+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp20,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 12.5]); colorbar;
    title(sprintf('\\Deltap [MPa] (max = %.2f)', max(dp20)), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    subplot(3,2,4+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn20.SC,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8);
    plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 1.0]); colorbar;
    title('CO_2 Saturation S_{CO2}', 'FontSize',9.5);
    xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('Stage 1 End (t = 20 s): Pre-Pad Pressurization & Remote NF Pre-Activation Check', 'FontSize',11,'FontWeight','bold');
exportgraphics(fig3, fullfile(nfDir, 'fig_NF_stage1_preact.png'), 'Resolution', 300);

fprintf('Saved fig_NF_curves.png, fig_NF_contours.png, fig_NF_stage1_preact.png in NF_model/!\n');

function sn = pick_snap_NF(snaps, tTarget)
ts = arrayfun(@(s) s.t, snaps);
[~, idx] = min(abs(ts - tTarget));
sn = snaps(idx);
end
