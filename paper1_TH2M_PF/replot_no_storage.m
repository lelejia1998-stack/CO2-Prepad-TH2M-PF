%% Regenerate Section 4.1.2, 4.4, 4.5, 4.6 Figures WITHOUT Carbon Storage (M_trap)
% Focuses purely on hydraulic fracturing stimulation performance:
%   - fig_3m_curves.png     : replaces (f) M_trap with Near-Wall Water Rel-Perm k_rL (gas-blockage shield)
%   - fig_44_dT.png         : replaces (d) M_trap with Pre-Pad End Pressure p(20s) & Final Length 2L (dual enhancement)
%   - fig_45_CL.png         : replaces (c) M_trap with Near-Wall Water Rel-Perm k_rL (anti-leakoff shield)
%   - fig_46_decoupling.png : replaces (c) M_trap with Peak Fracture Volume V_{f,max} [mm^2]

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
S42 = load(fullfile(outDir, 'res_S42.mat'));
S43 = load(fullfile(outDir, 'res_S43.mat'));
M3  = load(fullfile(outDir, 'res_3models_Q20_03MPa.mat'));
set(0,'DefaultFigureVisible','off');

%% 1) fig_3m_curves.png (6-panel 3-model curves, NO M_trap)
outs  = {M3.out_sp, M3.out_trad, M3.out_prop};
names = {'Traditional Single-Phase', 'Traditional Two-Phase (Rev BC)', 'Proposed (DualCap + Hyst)'};
cols  = {[0.45 0.25 0.72], [0.15 0.45 0.85], [0.85 0.15 0.15]};
ls    = {'--', '-.', '-'};
lw    = [1.9, 1.9, 2.3];

fig1 = figure('Color','w','Position',[40 40 1350 740]);
subplot(2,3,1); hold on; grid on;
for i = 1:3, h = outs{i}.hist; plot(h.t, h.p_inj/1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i}); end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure'); legend('Location','southeast','FontSize',8);

subplot(2,3,2); hold on; grid on;
for i = 1:3, h = outs{i}.hist; plot(h.t, h.L, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i}); end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Full-Timeline Fracture Length'); legend('Location','northwest','FontSize',8);

subplot(2,3,3); hold on; grid on;
for i = 1:3, h = outs{i}.hist; plot(h.t, h.w_inj*1e3, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i}); end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Net crack opening w_{inj} [mm]');
title('(c) Net Crack Opening'); legend('Location','northwest','FontSize',8);

subplot(2,3,4); hold on; grid on;
for i = 1:3, h = outs{i}.hist; plot(h.t, h.V_frac*1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i}); end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(d) Fracture Volume'); legend('Location','northwest','FontSize',8);

subplot(2,3,5); hold on; grid on;
for i = 2:3, h = outs{i}.hist; plot(h.t, h.SC_tip, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i}); end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Fracture-tip S_{CO2} [-]');
title('(e) Crack-Tip CO_2 Cushion (Two-Phase Models)'); legend('Location','best','FontSize',8);

subplot(2,3,6); hold on; grid on;
for i = 2:3, h = outs{i}.hist; plot(h.t, h.SC_wall, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i}); end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Near-wall matrix S_{CO2} [-]');
title('(f) Near-Wall Matrix CO_2 Leakoff'); legend('Location','northwest','FontSize',8);
exportgraphics(fig1, fullfile(outDir, 'fig_3m_curves.png'), 'Resolution', 300);

%% 2) fig_44_dT.png (NO M_trap: Panel d shows Pre-Pad Energization p(20s) & Final Length 2L)
dT_all = [0, 20, 40, 60];
dKeys  = {'dT0','dT20','dT40','dT60'};
dCols  = {[0.20 0.20 0.20],[0.15 0.50 0.85],[0.90 0.45 0.10],[0.85 0.15 0.15]};
p20_dT = zeros(1,4); L_dT = zeros(1,4);

fig44 = figure('Color','w','Position',[50 50 1220 720]);
subplot(2,2,1); hold on; grid on;
for i = 1:4
    h = S42.res_dT.(dKeys{i}).hist;
    p20_dT(i) = h.p_inj(find(h.t >= 20 - 1e-6, 1))/1e6;
    L_dT(i)   = h.L(end);
    plot(h.t, h.p_inj/1e6, '-', 'Color',dCols{i}, 'LineWidth',1.9, 'DisplayName', sprintf('\\DeltaT = %d K', dT_all(i)));
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]');
title('(a) Injection Pressure (Pre-Pad Energization & Breakdown)');
legend('Location','southeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on;
for i = 1:4
    h = S42.res_dT.(dKeys{i}).hist; m = h.t >= 20;
    plot(h.t(m)-20, h.L(m), '-', 'Color',dCols{i}, 'LineWidth',1.9, 'DisplayName', sprintf('\\DeltaT = %d K', dT_all(i)));
end
xlabel('Stage 2 water injection time t_w [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Stage 2 Fracture Length Evolution'); legend('Location','northwest','FontSize',8.5);

subplot(2,2,3); hold on; grid on;
for i = 1:4
    h = S42.res_dT.(dKeys{i}).hist; m = h.t >= 20;
    plot(h.t(m)-20, h.V_frac(m)*1e6, '-', 'Color',dCols{i}, 'LineWidth',1.9, 'DisplayName', sprintf('\\DeltaT = %d K', dT_all(i)));
end
xlabel('Stage 2 water injection time t_w [s]'); ylabel('Fracture volume V_{frac} [mm^2]');
title('(c) Stage 2 Fracture Volume Evolution'); legend('Location','northwest','FontSize',8.5);

subplot(2,2,4);
yyaxis left;
plot(dT_all, p20_dT, 'bo--', 'LineWidth',2, 'MarkerFaceColor','b');
ylabel('Pre-pad end pressure p(20 s) [MPa]');
yyaxis right;
plot(dT_all, L_dT, 'rs-', 'LineWidth',2, 'MarkerFaceColor','r');
ylabel('Final fracture length 2L [m]');
grid on; xlabel('Temperature difference \DeltaT = T_r - T_{inj} [K]');
title('(d) Dual Enhancement: Pre-Pad Pressurization & Final Length');
legend({'p(20 s)','2L_{end}'},'Location','northwest');
exportgraphics(fig44, fullfile(outDir, 'fig_44_dT.png'), 'Resolution', 300);

%% 3) fig_45_CL.png (NO M_trap: Panel c shows Near-Wall Water Rel-Perm k_rL anti-leakoff shield)
clKeys = {'CL08','CL15','CL35','CLinf'};
clLbls = {'Strong (C_L = 0.8)', 'Medium (C_L = 1.5)', 'Weak (C_L = 3.5)', 'No hysteresis (Rev)'};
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
    plot(h.t, h.p_inj/1e6, '-', 'Color',clCols{i}, 'LineWidth',1.9, 'DisplayName',clLbls{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('Injection pressure p_{FR,inj} [MPa]');
title('(c) Pre-Pad Pressurization & Breakdown Pressure');
legend('Location','southeast','FontSize',8.5);
exportgraphics(fig45, fullfile(outDir, 'fig_45_CL.png'), 'Resolution', 300);

%% 4) fig_46_decoupling.png (NO M_trap: Panel c shows Peak Fracture Volume V_{f,max})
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
bar(categorical(L6, L6), S43.Vf_m, 'FaceColor', [0.16 0.62 0.38]); grid on;
ylabel('Peak fracture volume V_{f,max} [mm^2]'); title('(c) Peak Fracture Volume');
ylim([0 80]);
exportgraphics(fig46, fullfile(outDir, 'fig_46_decoupling.png'), 'Resolution', 300);

fprintf('Regenerated fig_3m_curves, fig_44_dT, fig_45_CL, fig_46_decoupling WITHOUT carbon storage!\n');
