%% Publication-Grade Plotting & Quantitative Analysis: 1/2-Sym 45-deg NF Process Comparison
% Compares 4 cases under identical 45-deg NF & dSigma = 1 MPa (Zero carbon storage!):
%   Case 1: Water-only  + Multi-Attr NF (16 s main frac)
%   Case 2: CO2-only    + Multi-Attr NF (16 s main frac)
%   Case 3: CO2 Pre-Pad + Proposed Multi-Attr NF (20 s CO2 + 16 s Water)
%   Case 4: CO2 Pre-Pad + Liu (2025) Gc-only NF  (20 s CO2 + 16 s Water)

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
A = load(fullfile(nfDir, 'res_NF_half45_A.mat'));
B = load(fullfile(nfDir, 'res_NF_half45_B.mat'));

Ps   = {A.P1, A.P2, B.P3, B.P4};
outs = {A.out1, A.out2, B.out3, B.out4};
names = {'Water-only (Multi-NF)', 'CO_2-only (Multi-NF)', ...
         'CO_2 Pre-Pad (Proposed Multi-NF)', 'CO_2 Pre-Pad (Liu G_c-only NF)'};
shortN = {'Water-only', 'CO2-only', 'CO2Prepad-MultiNF', 'CO2Prepad-LiuGc'};
tOff  = [0, 0, 20, 20];  % align main-frac time t_main = t - t_switch

save(fullfile(nfDir, 'res_NF_half45_all.mat'), 'Ps', 'outs', 'names', 'tOff', '-v7.3');

%% ---------------- Quantitative Summary Table ----------------------------
fprintf('\n====================================================================================================\n');
fprintf('%-22s | p_pk(MPa) | p_end(MPa) | Lx(m) | y_defl(m) | Ltot(m) | Vf(mm2) | w_inj(mm) | t_act(s)\n', 'Case');
fprintf('----------------------------------------------------------------------------------------------------\n');
for i = 1:4
    o = outs{i}; P = Ps{i}; M = o.M;
    nfMask = (o.phiNF_nod > 0.3) & (abs(M.xy(:,2)) > 0.015);
    actPts = nfMask & (o.d > 0.5);
    y_defl = 0; if any(actPts), y_defl = max(abs(M.xy(actPts, 2))); end
    % Time of NF activation (first main-frac time where L_y_NF > 0.01 m)
    idxAct = find(o.hist.L_y_NF > 0.01, 1, 'first');
    if isempty(idxAct), t_act = NaN; else, t_act = o.hist.t(idxAct) - tOff(i); end
    fprintf('%-22s |   %6.2f  |   %6.2f   | %.3f |   %.3f   |  %.3f  |  %6.2f |   %.4f  |  %5.1f\n', ...
        shortN{i}, max(o.hist.p_inj)/1e6, o.hist.p_inj(end)/1e6, ...
        o.hist.L_x(end), y_defl, o.hist.L_tot(end), ...
        o.hist.V_frac(end)*1e6, o.hist.w_inj(end)*1e3, t_act);
end
fprintf('====================================================================================================\n');

%% ---------------- Figure 1: 4-Panel Time-History Curves -----------------
set(0,'DefaultFigureVisible','off');
cols = {[0.12 0.45 0.78], [0.85 0.33 0.10], [0.00 0.58 0.35], [0.55 0.25 0.72]};
lss  = {'-', '--', '-', '-.'};
lws  = [1.9, 1.9, 2.2, 1.8];

fig1 = figure('Color','w','Position',[60 60 1120 760]);
% (a) Injection pressure vs main-frac time (pre-pad shown at t_main <= 0)
subplot(2,2,1); hold on; grid on; box on;
for i = 1:4
    tm = outs{i}.hist.t - tOff(i);
    plot(tm, outs{i}.hist.p_inj/1e6, lss{i}, 'Color',cols{i}, 'LineWidth',lws(i), 'DisplayName',names{i});
end
xline(0, 'k:', 'LineWidth',1.0, 'HandleVisibility','off');
xlabel('Main-Fracturing Time t - t_{sw} [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Injection Pressure & Breakdown Reduction'); xlim([-20 16]); ylim([15 32]);
legend('Location','southeast','FontSize',8.5);

% (b) Variational total complex fracture length L_tot
subplot(2,2,2); hold on; grid on; box on;
for i = 1:4
    tm = outs{i}.hist.t - tOff(i);
    plot(tm, outs{i}.hist.L_tot, lss{i}, 'Color',cols{i}, 'LineWidth',lws(i), 'DisplayName',names{i});
end
xline(0, 'k:', 'LineWidth',1.0, 'HandleVisibility','off');
xlabel('Main-Fracturing Time t - t_{sw} [s]'); ylabel('Total Complex Fracture Length L_{tot} [m]');
title('(b) Total Stimulated Fracture Length'); xlim([-5 16]);

% (c) Activated NF lateral deflection height y_deflect (L_y_NF)
subplot(2,2,3); hold on; grid on; box on;
for i = 1:4
    tm = outs{i}.hist.t - tOff(i);
    plot(tm, outs{i}.hist.L_y_NF*100, lss{i}, 'Color',cols{i}, 'LineWidth',lws(i), 'DisplayName',names{i});
end
xline(0, 'k:', 'LineWidth',1.0, 'HandleVisibility','off');
xlabel('Main-Fracturing Time t - t_{sw} [s]'); ylabel('NF Deflection Extent y_{NF} [cm]');
title('(c) Natural Fracture Activation & Deflection Kinetics'); xlim([0 16]); ylim([0 12]);

% (d) Total fracture opening volume V_frac
subplot(2,2,4); hold on; grid on; box on;
for i = 1:4
    tm = outs{i}.hist.t - tOff(i);
    plot(tm, outs{i}.hist.V_frac*1e6, lss{i}, 'Color',cols{i}, 'LineWidth',lws(i), 'DisplayName',names{i});
end
xline(0, 'k:', 'LineWidth',1.0, 'HandleVisibility','off');
xlabel('Main-Fracturing Time t - t_{sw} [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Total Fracture Opening Volume'); xlim([-5 16]);

sgtitle('45^\circ Natural Fracture Interaction: Process & Model Comparison (\Delta\sigma = 1 MPa, p_{b,m} = 0.3 MPa)', 'FontWeight','bold');
exportgraphics(fig1, fullfile(nfDir, 'fig_NF_half45_curves.png'), 'Resolution', 300);
fprintf('Saved fig_NF_half45_curves.png!\n');

%% ---------------- Figure 2: 4x3 Final Contour Comparison ----------------
M = outs{1}.M; xc = Ps{1}.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]];
Fall = [C; C+nn];
win  = [xc-0.45, xc+0.45, -0.11, 0.16];
s    = Ps{1}.NF.segs(1,:);

fig2 = figure('Color','w','Position',[40 30 1380 1040]);
rowTitles = {'(1) Water-only + Multi-NF', ...
             '(2) CO_2-only + Multi-NF', ...
             '(3) CO_2 Pre-Pad + Proposed Multi-NF', ...
             '(4) CO_2 Pre-Pad + Liu G_c-only NF'};

for r = 1:4
    o = outs{r}; P = Ps{r};
    % Col 1: Phase-field d
    subplot(4,3,(r-1)*3+1);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('%s (L_{tot}=%.2f m)', rowTitles{r}, o.hist.L_tot(end)), 'FontSize',8.5);
    ylabel('y [m]'); if r==4, xlabel('x [m]'); end

    % Col 2: Pore pressure increment dp
    subplot(4,3,(r-1)*3+2);
    dp = (o.pFR - P.p0)/1e6;
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    axis equal; axis(win); caxis([0 12]); colorbar;
    title(sprintf('\\Deltap [MPa] (max=%.2f)', max(dp)), 'FontSize',8.5);
    if r==4, xlabel('x [m]'); end

    % Col 3: CO2 saturation S_CO2
    subplot(4,3,(r-1)*3+3);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    axis equal; axis(win); caxis([0 0.95]); colorbar;
    title(sprintf('S_{CO2} (max=%.2f)', max(o.SC)), 'FontSize',8.5);
    if r==4, xlabel('x [m]'); end
end
colormap(turbo);
sgtitle('Final Coupled Fields (d, \Deltap, S_{CO2}) Across Fracturing Processes & NF Models (\Delta\sigma = 1 MPa)', 'FontWeight','bold');
exportgraphics(fig2, fullfile(nfDir, 'fig_NF_half45_contours.png'), 'Resolution', 300);
fprintf('Saved fig_NF_half45_contours.png!\n');
