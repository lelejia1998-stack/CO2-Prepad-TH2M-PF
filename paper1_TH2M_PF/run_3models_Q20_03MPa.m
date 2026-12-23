%% Plan A: 3-Model Comparison under CO2 Pre-Pad Fracturing Regime
% Condition: Q_co2 = 2.0e-5 m^2/s (0..20 s, CO2 induces fracture propagation!)
%            -> Q_water = 3.0e-5 m^2/s (20..40 s), dT = 40 K
%            Realistic tight-rock capillary entry pressure: pb_m = 0.3 MPa, pb_f = 5 kPa
% Models:
%   1) M1_SinglePhase  : Traditional single-phase THM (no two-phase kr / pc)
%   2) M2_TradTwoPhase : Traditional two-phase uniform reversible BC (Liu 2025)
%   3) M3_Proposed     : Proposed dual-regime capillary/rel-perm + Land hysteresis
% Outputs:
%   - res_3models_Q20_03MPa.mat (with full 2D snapshots at t = 10, 20, 24, 40 s)
%   - fig_3m_curves.png         (6-panel evolution curves)
%   - fig_3m_contours_t20.png   (2D multi-field contours at end of CO2 pre-pad, t=20s)
%   - fig_3m_contours_t40.png   (2D multi-field contours at end of water main frac, t=40s)

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

resFile = fullfile(outDir, 'res_3models_Q20_03MPa.mat');
if exist(resFile, 'file'), load(resFile); end

fprintf('========== PLAN A: 3-MODEL CO2 PRE-PAD FRACTURING (Q_co2=2e-5, pb_m=0.3 MPa) ==========\n');

%% ---------------- Model 1: Traditional Single-Phase THM -----------------
if ~exist('out_sp','var')
    P_sp = make_planA_params('RevBC_uniform');
    P_sp.singlePhase       = true;
    P_sp.singlePhasePrepad = true;
    P_sp.mu_L_water   = P_sp.mu_L;   P_sp.c_L_water = P_sp.c_L;   P_sp.rho_L0_water = P_sp.rho_L0;
    P_sp.cp_L_water   = P_sp.cp_L;   P_sp.lam_L_water = P_sp.lam_L;
    P_sp.maxItS       = 3;
    P_sp.caseName     = 'PlanA_SinglePhase';
    out_sp = TH2M_solver_v2(P_sp);
    save(resFile, 'P_sp','out_sp', '-v7.3');
end

%% ---------------- Model 2: Traditional Two-Phase (Liu 2025 Rev BC) ------
if ~exist('out_trad','var')
    P_trad = make_planA_params('RevBC_uniform');
    P_trad.caseName = 'PlanA_TradTwoPhase';
    out_trad = TH2M_solver_v2(P_trad);
    save(resFile, 'P_sp','out_sp','P_trad','out_trad', '-v7.3');
end

%% ---------------- Model 3: Proposed Model (DualCap + Land Hysteresis) ---
if ~exist('out_prop','var')
    P_prop = make_planA_params('DualCap_hyst');
    P_prop.caseName = 'PlanA_Proposed';
    out_prop = TH2M_solver_v2(P_prop);
    save(resFile, 'P_sp','out_sp','P_trad','out_trad','P_prop','out_prop', '-v7.3');
end

%% ---------------- Quantitative Summary Table ----------------------------
outs  = {out_sp, out_trad, out_prop};
names = {'Traditional Single-Phase', 'Traditional Two-Phase (Rev BC)', 'Proposed (DualCap + Hyst)'};
fprintf('\n========================================================================================================\n');
fprintf('%-30s | %6s | %6s | %6s | %6s | %6s | %6s | %6s | %6s\n', ...
    'Model','p_20s','p_pk','L_20s','L_40s','w_max','Vf_max','SC_tip','M_trap');
fprintf('%-30s | %6s | %6s | %6s | %6s | %6s | %6s | %6s | %6s\n', ...
    '','[MPa]','[MPa]','[m]','[m]','[mm]','[mm^2]','[-]','[g/m]');
fprintf('--------------------------------------------------------------------------------------------------------\n');
for i = 1:3
    h = outs{i}.hist;
    i20 = find(h.t >= 20 - 1e-6, 1);
    fprintf('%-30s | %6.2f | %6.2f | %6.3f | %6.3f | %6.4f | %6.2f | %6.3f | %6.2f\n', ...
        names{i}, h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.L(i20), h.L(end), ...
        max(h.w_inj)*1e3, max(h.V_frac)*1e6, h.SC_tip(end), h.M_CO2_trap(end)*1e3);
end
fprintf('========================================================================================================\n');

%% ---------------- Plot 1: 6-Panel Evolution Curves ----------------------
set(0,'DefaultFigureVisible','off');
fig1 = figure('Color','w','Position',[40 40 1350 740]);
cols = {[0.45 0.25 0.72], [0.15 0.45 0.85], [0.85 0.15 0.15]};
ls   = {'--', '-.', '-'};
lw   = [1.9, 1.9, 2.3];

subplot(2,3,1); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.p_inj/1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure'); legend('Location','southeast','FontSize',8);

subplot(2,3,2); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.L, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Full-Timeline Fracture Length'); legend('Location','northwest','FontSize',8);

subplot(2,3,3); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.w_inj*1e3, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Net crack opening w_{inj} [mm]');
title('(c) Net Crack Opening'); legend('Location','northwest','FontSize',8);

subplot(2,3,4); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.V_frac*1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(d) Fracture Volume'); legend('Location','northwest','FontSize',8);

subplot(2,3,5); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.SC_tip, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture-tip S_{CO2} [-]');
title('(e) Crack-Tip CO_2 Cushion'); legend('Location','best','FontSize',8);

subplot(2,3,6); hold on; grid on;
for i = 1:3
    h = outs{i}.hist;
    plot(h.t, h.M_CO2_trap*1e3, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Trapped CO_2 mass M_{trap} [g/m]');
title('(f) Permanent Capillary CO_2 Storage'); legend('Location','northwest','FontSize',8);

exportgraphics(fig1, fullfile(outDir, 'fig_3m_curves.png'), 'Resolution', 300);

%% ---------------- Helper for 2D Mirrored Mesh ---------------------------
M  = out_prop.M; xc = P_prop.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lmax = max(cellfun(@(o) max(o.hist.L), outs));
halfW = max(0.42, Lmax/2 + 0.10);
win  = [xc-halfW, xc+halfW, -0.15, 0.15];

%% ---------------- Plot 2: 2D Contours at t = 20 s (End of CO2 Pre-Pad) --
fig20 = figure('Color','w','Position',[40 40 1400 840]);
for j = 1:3
    o  = outs{j};
    sn = pick_snap(o.snap, 20);
    i20 = find(o.hist.t >= 20 - 1e-6, 1);
    L20 = o.hist.L(i20);

    subplot(4,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-L20/2 xc-L20/2],[-0.15 0.15],'w--','LineWidth',0.9);
    plot([xc+L20/2 xc+L20/2],[-0.15 0.15],'w--','LineWidth',0.9);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nPhase-field d (2L = %.3f m)', names{j}, L20), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,3+j);
    if j == 1
        draw_na_panel(win, {'N/A (Single-Phase Model)', ...
            'Assumes 100% homogeneous CO_2;', ...
            'no gas-water interface or S_{CO2} tracking'});
        title('CO_2 Saturation S_{CO2} [-]', 'FontSize',9.5);
    else
        patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.SC,4,1),'FaceColor','interp','EdgeColor','none');
        axis equal; axis(win); caxis([0 1.0]); colorbar;
        title('CO_2 Saturation S_{CO2} [-]', 'FontSize',9.5);
    end
    if j==1, ylabel('y [m]'); end

    subplot(4,3,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.pFR/1e6,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([15 28]); colorbar;
    title('Equivalent Pore Pressure p_{FR} [MPa]', 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    subplot(4,3,9+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(P_prop.Tr - sn.T,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize',9.5); xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('End of CO_2 Pre-Pad Stage (t = 20 s): Traditional Single-Phase vs Traditional Two-Phase vs Proposed Model', ...
        'FontSize',11,'FontWeight','bold');
exportgraphics(fig20, fullfile(outDir, 'fig_3m_contours_t20.png'), 'Resolution', 300);

%% ---------------- Plot 3: 2D Contours at t = 40 s (End of Water Main Frac) --
fig40 = figure('Color','w','Position',[40 30 1400 980]);
for j = 1:3
    o  = outs{j};
    sn = pick_snap(o.snap, 40);
    L40 = o.hist.L(end);

    subplot(5,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-L40/2 xc-L40/2],[-0.15 0.15],'w--','LineWidth',0.9);
    plot([xc+L40/2 xc+L40/2],[-0.15 0.15],'w--','LineWidth',0.9);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nPhase-field d (2L = %.3f m)', names{j}, L40), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    subplot(5,3,3+j);
    if j == 1
        draw_na_panel(win, {'N/A (Single-Phase Model)', ...
            'Fluid switched to 100% water at t=20 s;', ...
            'CO_2 phase memory & tracking lost'});
        title('CO_2 Saturation S_{CO2} [-]', 'FontSize',9.5);
    else
        patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.SC,4,1),'FaceColor','interp','EdgeColor','none');
        axis equal; axis(win); caxis([0 0.85]); colorbar;
        title(sprintf('CO_2 Saturation S_{CO2} (tip = %.3f)', o.hist.SC_tip(end)), 'FontSize',9.5);
    end
    if j==1, ylabel('y [m]'); end

    subplot(5,3,6+j);
    if j == 1
        draw_na_panel(win, {'N/A (Single-Phase Model)', ...
            'k_r \equiv 1 everywhere (no two-phase', ...
            'relative permeability reduction)'});
        title('Water Rel-Perm k_{rL} [-]', 'FontSize',9.5);
    else
        patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.krL,4,1),'FaceColor','interp','EdgeColor','none');
        axis equal; axis(win); caxis([0 1]); colorbar;
        title('Water Rel-Perm k_{rL} [-]', 'FontSize',9.5);
    end
    if j==1, ylabel('y [m]'); end

    subplot(5,3,9+j);
    if j == 1
        draw_na_panel(win, {'N/A (Single-Phase Model)', ...
            'No capillary trapping or', ...
            'residual CO_2 sequestration'});
        title('Trapped CO_2 S_{C,t} [-]', 'FontSize',9.5);
    else
        patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.SCt,4,1),'FaceColor','interp','EdgeColor','none');
        axis equal; axis(win); caxis([0 0.50]); colorbar;
        title(sprintf('Trapped CO_2 S_{C,t} (M_{trap}=%.1f g/m)', o.hist.M_CO2_trap(end)*1e3), 'FontSize',9.5);
    end
    if j==1, ylabel('y [m]'); end

    subplot(5,3,12+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(P_prop.Tr - sn.T,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize',9.5); xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('End of Water Main Fracturing (t = 40 s): Traditional Single-Phase vs Traditional Two-Phase vs Proposed Model', ...
        'FontSize',11,'FontWeight','bold');
exportgraphics(fig40, fullfile(outDir, 'fig_3m_contours_t40.png'), 'Resolution', 300);
fprintf('Saved fig_3m_curves.png, fig_3m_contours_t20.png, fig_3m_contours_t40.png\n');

%% ========================================================================
function P = make_planA_params(twoPhaseModel)
P = default_paper1_params('CO2_prepad', twoPhaseModel);
% CO2 pre-pad fracturing regime: Q_co2 = 2.0e-5 m^2/s (fractures rock during 0..20 s!)
P.Q_co2   = 2.0e-5;
P.Q_water = 3.0e-5;
P.t_switch = 20.0;
P.injSchedule = @(t) deal(P.Q_water*(t > P.t_switch+1e-12), P.Q_co2*(t <= P.t_switch+1e-12), P.Tr - P.dT);

% Realistic tight-rock capillary entry pressure (pb_m = 0.3 MPa vs open fracture pb_f = 5 kPa)
P.BC.pb_m   = 300e3;
P.BC.pb_f   = 5e3;
P.BC.C_Land = 1.0;
P.pc0       = 5.2e3;

% Graded mesh covering full fracture length up to 2L = 0.90 m comfortably
P.mesh = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.45], 'fy',[0 0.05], 'h',0.005, 'r',1.22);
P.ell  = 2 * P.mesh.h;

P.tList = [0, 0.5, 1, 2, 3, 4, 6, 8, 10, 12, 16, 20, ...
           20.5, 21, 22, 24, 26, 28, 30, 33, 36, 40];
P.snapTimes = [10, 20, 24, 40];
end

function sn = pick_snap(snaps, t_target)
[~, idx] = min(abs(arrayfun(@(s) s.t, snaps) - t_target));
sn = snaps(idx);
end

function draw_na_panel(win, msgLines)
rectangle('Position',[win(1) win(3) win(2)-win(1) win(4)-win(3)], ...
          'FaceColor',[0.93 0.94 0.96], 'EdgeColor',[0.6 0.6 0.65], 'LineWidth',0.8);
axis equal; axis(win); box on;
text(0.5*(win(1)+win(2)), 0.5*(win(3)+win(4)), msgLines, ...
     'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
     'FontSize',8.5, 'Color',[0.30 0.32 0.38], 'FontWeight','bold');
end
