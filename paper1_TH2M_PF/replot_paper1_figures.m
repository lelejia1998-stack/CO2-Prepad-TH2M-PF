%% Replot all Section 4 figures with publication-grade layout:
%   - Fixes fig_41c viewing window so full fracture tips (up to 2L = 0.823 m) are clearly visible
%     and adds Pure Water as Column 1 for direct 4-column visual comparison.
%   - Generates dedicated, clean figures for each standalone subsection:
%       fig_41c_fields_compare.png  (Sec. 4.1: 4-column 2D fields, full tips visible)
%       fig_42_tsw.png              (Sec. 4.2: Pre-pad duration t_sw)
%       fig_43_Qco2.png             (Sec. 4.3: Pre-pad rate Q_co2 & non-monotonic mechanism)
%       fig_44_dT.png               (Sec. 4.4: Temperature difference dT dual enhancement)
%       fig_45_CL.png               (Sec. 4.5: Land trapping strength C_L)
%       fig_46_decoupling.png       (Sec. 4.6: Mechanism decoupling & contribution breakdown)
%   - Eliminates 'data1' legend artifacts from xline().

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
S41 = load(fullfile(outDir, 'res_S41.mat'));
S42 = load(fullfile(outDir, 'res_S42.mat'));
S43 = load(fullfile(outDir, 'res_S43.mat'));

set(0,'DefaultFigureVisible','off');

%% ---------------- 1) Fig 4.1c: 4-Column 2D Spatial Fields (Full Crack Tips Visible) ---
figC = figure('Color','w','Position',[30 30 1550 860]);
M = S41.out_full.M; xc = S41.P_full.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
% Window wide enough to show FULL fracture tips (2L up to 0.823 m -> x in [3.588, 4.412])
win  = [xc-0.52, xc+0.52, -0.15, 0.15];

modOuts = {S41.out_wat, S41.out_rev, S41.out_drev, S41.out_full};
modTits = {'Pure Water (t=20s)', 'Rev BC (Liu 2025, t=40s)', ...
           'DualCap Rev (t=40s)', 'DualCap + Hyst (Proposed, t=40s)'};
for j = 1:4
    o  = modOuts{j};
    Lf = o.hist.L(end);

    subplot(4,4,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,4,1), ...
          'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-Lf/2, xc-Lf/2], [-0.15, 0.15], 'w--', 'LineWidth', 0.9);
    plot([xc+Lf/2, xc+Lf/2], [-0.15, 0.15], 'w--', 'LineWidth', 0.9);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s\nd (2L = %.3f m)', modTits{j}, Lf), 'FontSize', 9.5);
    if j == 1, ylabel('y [m]'); end

    subplot(4,4,4+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,4,1), ...
          'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 0.70]); colorbar;
    title(sprintf('S_{CO2} (tip = %.3f)', o.hist.SC_tip(end)), 'FontSize', 9.5);
    if j == 1, ylabel('y [m]'); end

    subplot(4,4,8+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.krL,4,1), ...
          'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 1]); colorbar;
    title('Water Rel-Perm k_{rL}', 'FontSize', 9.5);
    if j == 1, ylabel('y [m]'); end

    subplot(4,4,12+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(S41.P_full.Tr - o.T,4,1), ...
          'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize', 9.5);
    xlabel('x [m]');
    if j == 1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('2D Field Comparison (Zoomed Window x\in[3.48, 4.52] m of Full 8 m\times4 m Domain; Dashed Lines = Crack Tips)', ...
        'FontSize', 11, 'FontWeight', 'bold');
exportgraphics(figC, fullfile(outDir, 'fig_41c_fields_compare.png'), 'Resolution', 300);

%% ---------------- 2) Fig 4.2: Pre-Pad Duration t_sw (Sec. 4.2) ----------
tsw_all = [0, 5, 10, 20, 30];
fnames  = {'t0','t5','t10','t20','t30'};
cols5   = {[0.25 0.25 0.25],[0.20 0.60 0.85],[0.15 0.65 0.35],[0.85 0.45 0.10],[0.85 0.15 0.15]};
p_pk = zeros(1,5); L_end = zeros(1,5); Vf_max = zeros(1,5); M_trap = zeros(1,5);

fig42 = figure('Color','w','Position',[50 50 1220 720]);
subplot(2,2,1); hold on; grid on;
for i = 1:5
    h = S42.res_tsw.(fnames{i}).hist;
    p_pk(i)   = max(h.p_inj)/1e6;
    L_end(i)  = h.L(end);
    Vf_max(i) = max(h.V_frac)*1e6;
    M_trap(i) = h.M_CO2_trap(end)*1e3;
    plot(h.t, h.p_inj/1e6, '-', 'Color',cols5{i}, 'LineWidth',1.8, ...
         'DisplayName', sprintf('t_{sw} = %d s', tsw_all(i)));
end
xlabel('Total time t [s]'); ylabel('Injection pressure p_{FR,inj} [MPa]');
title('(a) Injection Pressure History'); legend('Location','northeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
for i = 1:5
    h = S42.res_tsw.(fnames{i}).hist;
    tsw = tsw_all(i);
    m = h.t >= tsw - 1e-9;
    plot(h.t(m) - tsw, h.L(m), '-', 'Color',cols5{i}, 'LineWidth',1.8, ...
         'DisplayName', sprintf('t_{sw} = %d s', tsw));
end
xlabel('Main-frac water injection time t_w [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Fracture Length Evolution (Equal Water Vol)'); legend('Location','northwest','FontSize',8.5);

subplot(2,2,3);
yyaxis left;
plot(tsw_all, p_pk, 'bo-', 'LineWidth',2, 'MarkerFaceColor','b');
ylabel('Breakdown pressure p_{peak} [MPa]');
yyaxis right;
plot(tsw_all, L_end, 'rs-', 'LineWidth',2, 'MarkerFaceColor','r');
ylabel('Final fracture length 2L [m]');
grid on; xlabel('CO_2 pre-pad duration t_{sw} [s]');
title('(c) Breakdown Pressure & Fracture Length Elbow');
legend({'p_{peak}','2L_{end}'},'Location','east');

subplot(2,2,4);
yyaxis left;
plot(tsw_all, Vf_max, 'k^-', 'LineWidth',2, 'MarkerFaceColor','k');
ylabel('Peak fracture volume V_{f,max} [mm^2]');
yyaxis right;
plot(tsw_all, M_trap, 'g--d', 'LineWidth',2, 'MarkerFaceColor',[0.1 0.65 0.25], 'Color',[0.1 0.65 0.25]);
ylabel('Trapped CO_2 mass M_{trap} [g/m]');
grid on; xlabel('CO_2 pre-pad duration t_{sw} [s]');
title('(d) Fracture Volume & Capillary CO_2 Storage');
legend({'V_{f,max}','M_{trap}'},'Location','northwest');

exportgraphics(fig42, fullfile(outDir, 'fig_42_tsw.png'), 'Resolution', 300);

%% ---------------- 3) Fig 4.3: Pre-Pad Rate Q_co2 (Sec. 4.3) -------------
qKeys = {'Q05','Q10','Q20'};
qLbls = {'Q_{CO2} = 0.5\times10^{-5} m^2/s (Low)', ...
         'Q_{CO2} = 1.0\times10^{-5} m^2/s (Optimal)', ...
         'Q_{CO2} = 2.0\times10^{-5} m^2/s (Over-rate)'};
qCols = {[0.15 0.50 0.85], [0.85 0.15 0.15], [0.15 0.62 0.30]};

fig43 = figure('Color','w','Position',[50 50 1220 720]);
subplot(2,2,1); hold on; grid on;
for i = 1:3
    h = S42.res_Q.(qKeys{i}).hist;
    plot(h.t, h.p_inj/1e6, '-', 'Color',qCols{i}, 'LineWidth',1.9, 'DisplayName',qLbls{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure (Premature Breakdown at High Rate)');
legend('Location','southeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
for i = 1:3
    h = S42.res_Q.(qKeys{i}).hist;
    plot(h.t, h.L, '-', 'Color',qCols{i}, 'LineWidth',1.9, 'DisplayName',qLbls{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Full-Timeline Fracture Length (Non-Monotonic Final 2L)');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,3); hold on; grid on;
for i = 1:3
    h = S42.res_Q.(qKeys{i}).hist;
    plot(h.t, h.V_frac*1e6, '-', 'Color',qCols{i}, 'LineWidth',1.9, 'DisplayName',qLbls{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(c) Fracture Volume Evolution');
legend('Location','northwest','FontSize',8.5);

subplot(2,2,4); hold on; grid on;
for i = 1:3
    h = S42.res_Q.(qKeys{i}).hist;
    plot(h.t, h.SC_wall, '-', 'Color',qCols{i}, 'LineWidth',1.9, 'DisplayName',qLbls{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Near-wall matrix S_{CO2} [-]');
title('(d) Near-Wall CO_2 Shield (Diluted by Premature Cracking)');
legend('Location','northwest','FontSize',8.5);

exportgraphics(fig43, fullfile(outDir, 'fig_43_Qco2.png'), 'Resolution', 300);

%% ---------------- 4) Fig 4.4: Temperature Difference dT (Sec. 4.4) ------
dT_all = [0, 20, 40, 60];
dKeys  = {'dT0','dT20','dT40','dT60'};
dCols  = {[0.20 0.20 0.20],[0.15 0.50 0.85],[0.90 0.45 0.10],[0.85 0.15 0.15]};
p_dT = zeros(1,4); L_dT = zeros(1,4); Vf_dT = zeros(1,4); Mt_dT = zeros(1,4);

fig44 = figure('Color','w','Position',[50 50 1220 720]);
subplot(2,2,1); hold on; grid on;
for i = 1:4
    h = S42.res_dT.(dKeys{i}).hist;
    p_dT(i) = max(h.p_inj)/1e6; L_dT(i) = h.L(end);
    Vf_dT(i) = max(h.V_frac)*1e6; Mt_dT(i) = h.M_CO2_trap(end)*1e3;
    plot(h.t, h.p_inj/1e6, '-', 'Color',dCols{i}, 'LineWidth',1.9, ...
         'DisplayName', sprintf('\\DeltaT = %d K', dT_all(i)));
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure (Pre-Pad Energization & Breakdown)');
legend('Location','southeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
for i = 1:4
    h = S42.res_dT.(dKeys{i}).hist; m = h.t >= 20;
    plot(h.t(m)-20, h.L(m), '-', 'Color',dCols{i}, 'LineWidth',1.9, ...
         'DisplayName', sprintf('\\DeltaT = %d K', dT_all(i)));
end
xlabel('Water injection time t_w [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Fracture Length Evolution'); legend('Location','northwest','FontSize',8.5);

subplot(2,2,3); hold on; grid on;
for i = 1:4
    h = S42.res_dT.(dKeys{i}).hist; m = h.t >= 20;
    plot(h.t(m)-20, h.V_frac(m)*1e6, '-', 'Color',dCols{i}, 'LineWidth',1.9, ...
         'DisplayName', sprintf('\\DeltaT = %d K', dT_all(i)));
end
xlabel('Water injection time t_w [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(c) Fracture Volume Evolution'); legend('Location','northwest','FontSize',8.5);

subplot(2,2,4);
yyaxis left;
plot(dT_all, L_dT, 'rs-', 'LineWidth',2, 'MarkerFaceColor','r');
ylabel('Final fracture length 2L [m]');
yyaxis right;
plot(dT_all, Mt_dT, 'b^--', 'LineWidth',2, 'MarkerFaceColor','b');
ylabel('Trapped CO_2 mass M_{trap} [g/m]');
grid on; xlabel('Temperature difference \DeltaT = T_r - T_{inj} [K]');
title('(d) Dual Enhancement: Fracture Length & CO_2 Trapping');
legend({'2L_{end}','M_{trap}'},'Location','northwest');

exportgraphics(fig44, fullfile(outDir, 'fig_44_dT.png'), 'Resolution', 300);

%% ---------------- 5) Fig 4.5: Land Trapping C_L (Sec. 4.5) --------------
clKeys = {'CL08','CL15','CL35','CLinf'};
clLbls = {'Strong (C_L = 0.8)', 'Medium (C_L = 1.5)', 'Weak (C_L = 3.5)', 'No trapping (Rev)'};
clCols = {[0.15 0.15 0.15],[0.15 0.45 0.85],[0.90 0.50 0.10],[0.85 0.15 0.15]};

fig45 = figure('Color','w','Position',[50 50 1280 390]);
subplot(1,3,1); hold on; grid on;
for i = 1:4
    h = S42.res_CL.(clKeys{i}).hist; m = (h.t >= 20) & (h.t <= 28);
    plot(h.t(m)-20, h.L(m), '-', 'Color',clCols{i}, 'LineWidth',2.0, 'DisplayName',clLbls{i});
end
xlabel('Early water injection time t_w [s]'); ylabel('2L [m]');
title('(a) Early Post-Switch Initiation (t_w \in [0, 8] s)');
legend('Location','northwest','FontSize',8.5);

subplot(1,3,2); hold on; grid on;
for i = 1:4
    h = S42.res_CL.(clKeys{i}).hist; m = h.t >= 20;
    plot(h.t(m)-20, h.L(m), '-', 'Color',clCols{i}, 'LineWidth',1.9, 'DisplayName',clLbls{i});
end
xlabel('Water injection time t_w [s]'); ylabel('2L [m]');
title('(b) Full Main-Frac Length Evolution');
legend('Location','northwest','FontSize',8.5);

subplot(1,3,3); hold on; grid on;
for i = 1:4
    h = S42.res_CL.(clKeys{i}).hist;
    plot(h.t, h.M_CO2_trap*1e3, '-', 'Color',clCols{i}, 'LineWidth',2.0, 'DisplayName',clLbls{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Trapped CO_2 mass M_{trap} [g/m]');
title('(c) Permanent Capillary CO_2 Storage');
legend('Location','northwest','FontSize',8.5);

exportgraphics(fig45, fullfile(outDir, 'fig_45_CL.png'), 'Resolution', 300);

%% ---------------- 6) Fig 4.6: Mechanism Decoupling (Sec. 4.6) -----------
fig46 = figure('Color','w','Position',[50 50 1320 430]);
L6 = S43.L6;
subplot(1,3,1);
bar(categorical(L6, L6), S43.p_pk, 'FaceColor', [0.22 0.45 0.78]); grid on;
ylabel('Breakdown pressure p_{peak} [MPa]'); title('(a) Breakdown Pressure');
ylim([27.5 31.5]);

subplot(1,3,2);
bar(categorical(L6, L6), S43.L_e, 'FaceColor', [0.85 0.28 0.22]); grid on;
ylabel('Final fracture length 2L [m]'); title('(b) Final Fracture Length');
ylim([0 0.92]);

subplot(1,3,3);
bar(categorical(L6, L6), S43.Mt, 'FaceColor', [0.16 0.62 0.38]); grid on;
ylabel('Permanent trapped CO_2 [g/m]'); title('(c) Capillary Carbon Storage');
ylim([0 90]);

exportgraphics(fig46, fullfile(outDir, 'fig_46_decoupling.png'), 'Resolution', 300);
fprintf('All polished section-dedicated figures regenerated successfully!\n');
