%% Clean Publication Plotting for Plan A (Zero N/A Boxes!)
%   Fig 5a (fig_3m_pressure_and_d.png):
%     3-Model Comparison (Single-Phase vs Trad Two-Phase vs Proposed) on SHARED physical fields:
%       Row 1: Phase-field d at t=20 s (end of CO2 pre-pad)
%       Row 2: Pore pressure elevation dP = p_FR - p0 [MPa] at t=20 s (wider y-window & clear contrast!)
%       Row 3: Phase-field d at t=40 s (end of water main frac)
%       Row 4: Pore pressure elevation dP = p_FR - p0 [MPa] at t=40 s
%       Row 5: Quantitative 1D pore pressure profiles: (a) along crack x (y=0, t=20s),
%              (b) perpendicular to crack y (x=4, t=20s), (c) along crack x (y=0, t=40s)
%
%   Fig 5b (fig_2ph_saturation_contours.png):
%     2-Model Comparison (Trad Two-Phase Rev BC vs Proposed DualCap+Hyst) on TWO-PHASE fields:
%       Row 1: CO2 saturation S_CO2 at t=20 s (end of CO2 pre-pad)
%       Row 2: CO2 saturation S_CO2 at t=40 s (end of water main frac -> tip CO2 cushion!)
%       Row 3: Water relative permeability k_rL at t=40 s
%       Row 4: Permanent capillary trapped CO2 S_C,t at t=40 s

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
load(fullfile(outDir, 'res_3models_Q20_03MPa.mat'));

set(0,'DefaultFigureVisible','off');

outs  = {out_sp, out_trad, out_prop};
names = {'Traditional Single-Phase', 'Traditional Two-Phase (Rev BC)', 'Proposed (DualCap + Hyst)'};
M  = out_prop.M; xc = P_prop.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
winD = [xc-0.55, xc+0.55, -0.15, 0.15];
winP = [xc-0.55, xc+0.55, -0.24, 0.24];  % wider y-window to clearly show radial pressure diffusion halo!

%% ---------------- Figure 5a: 3-Model Shared Fields + 1D Pressure Profiles ---
fig5a = figure('Color','w','Position',[30 20 1420 1050]);

for j = 1:3
    o    = outs{j};
    sn20 = pick_snap(o.snap, 20);
    sn40 = pick_snap(o.snap, 40);
    i20  = find(o.hist.t >= 20 - 1e-6, 1);
    L20  = o.hist.L(i20);
    L40  = o.hist.L(end);

    % Row 1: d at t = 20 s
    subplot(5,3,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn20.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-L20/2 xc-L20/2],[-0.15 0.15],'w--','LineWidth',0.9);
    plot([xc+L20/2 xc+L20/2],[-0.15 0.15],'w--','LineWidth',0.9);
    axis equal; axis(winD); caxis([0 1]); colorbar;
    title(sprintf('%s\nt = 20 s | Phase-field d (2L = %.3f m)', names{j}, L20), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    % Row 2: Pore pressure elevation dP = pFR - p0 at t = 20 s
    dP20 = (sn20.pFR - P_prop.p0)/1e6;
    subplot(5,3,3+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dP20,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(winP); caxis([0 9]); colorbar;
    title(sprintf('t = 20 s | \\Deltap = p_{FR}-p_0 [MPa] (max = %.2f)', max(dP20)), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    % Row 3: d at t = 40 s
    subplot(5,3,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn40.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-L40/2 xc-L40/2],[-0.15 0.15],'w--','LineWidth',0.9);
    plot([xc+L40/2 xc+L40/2],[-0.15 0.15],'w--','LineWidth',0.9);
    axis equal; axis(winD); caxis([0 1]); colorbar;
    title(sprintf('t = 40 s | Phase-field d (2L = %.3f m)', L40), 'FontSize',9.5);
    if j==1, ylabel('y [m]'); end

    % Row 4: Pore pressure elevation dP = pFR - p0 at t = 40 s
    dP40 = (sn40.pFR - P_prop.p0)/1e6;
    subplot(5,3,9+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dP40,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(winP); caxis([0 9]); colorbar;
    title(sprintf('t = 40 s | \\Deltap = p_{FR}-p_0 [MPa] (max = %.2f)', max(dP40)), 'FontSize',9.5);
    xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);

% Row 5: Quantitative 1D Pore Pressure Profiles (directly linking contours & pressure curves!)
cols = {[0.45 0.25 0.72], [0.15 0.45 0.85], [0.85 0.15 0.15]};
ls   = {'--', '-.', '-'};
lw   = [1.9, 1.9, 2.2];
botIdx  = 1:(M.nx+1);
leftIdx = 1:(M.nx+1):nn;

subplot(5,3,13); hold on; grid on;
for j = 1:3
    sn20 = pick_snap(outs{j}.snap, 20);
    plot(M.xv - xc, sn20.pFR(botIdx)/1e6, ls{j}, 'Color',cols{j}, 'LineWidth',lw(j), 'DisplayName',names{j});
end
yline(20, 'k:', '|\sigma_{yy}| = 20 MPa', 'LabelHorizontalAlignment','right', 'LabelVerticalAlignment','bottom', 'FontSize',7.5, 'HandleVisibility','off');
xlim([0 0.6]); ylim([14.8 26.2]);
xlabel('Distance along crack x - x_c [m]'); ylabel('p_{FR} [MPa]');
title('(a) Axial Pore Pressure (y=0, t=20 s)');
legend('Location','northeast','FontSize',7.0);

subplot(5,3,14); hold on; grid on;
for j = 1:3
    sn20 = pick_snap(outs{j}.snap, 20);
    plot(M.yv, sn20.pFR(leftIdx)/1e6, ls{j}, 'Color',cols{j}, 'LineWidth',lw(j), 'DisplayName',names{j});
end
yline(20, 'k:', '|\sigma_{yy}| = 20 MPa', 'LabelHorizontalAlignment','right', 'LabelVerticalAlignment','bottom', 'FontSize',7.5, 'HandleVisibility','off');
xlim([0 0.6]); ylim([14.8 26.2]);
xlabel('Distance normal to crack y [m]'); ylabel('p_{FR} [MPa]');
title('(b) Normal Pore Pressure (x=x_c, t=20 s)');
legend('Location','northeast','FontSize',7.0);

subplot(5,3,15); hold on; grid on;
for j = 1:3
    sn40 = pick_snap(outs{j}.snap, 40);
    plot(M.xv - xc, sn40.pFR(botIdx)/1e6, ls{j}, 'Color',cols{j}, 'LineWidth',lw(j), 'DisplayName',names{j});
end
yline(20, 'k:', '|\sigma_{yy}| = 20 MPa', 'LabelHorizontalAlignment','left', 'LabelVerticalAlignment','bottom', 'FontSize',7.5, 'HandleVisibility','off');
xlim([0 0.6]); ylim([14.8 26.2]);
xlabel('Distance along crack x - x_c [m]'); ylabel('p_{FR} [MPa]');
title('(c) Axial Pore Pressure (y=0, t=40 s)');
legend('Location','southwest','FontSize',7.0);

sgtitle('3-Model Comparison of Fracture Geometry & Pore Pressure Field (CO_2 Pre-Pad Fracturing, p_{b,m} = 0.3 MPa)', ...
        'FontSize',11.5,'FontWeight','bold');
exportgraphics(fig5a, fullfile(outDir, 'fig_3m_pressure_and_d.png'), 'Resolution', 300);

%% ---------------- Figure 5b: 2-Model Two-Phase Fields (Rev BC vs Proposed) ---
fig5b = figure('Color','w','Position',[50 30 1120 880]);
outs2  = {out_trad, out_prop};
names2 = {'Traditional Two-Phase (Rev BC, Liu 2025)', 'Proposed Model (DualCap + Land Hysteresis)'};

for j = 1:2
    o    = outs2{j};
    sn20 = pick_snap(o.snap, 20);
    sn40 = pick_snap(o.snap, 40);

    % Row 1: S_CO2 at t = 20 s
    subplot(4,2,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn20.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(winD); caxis([0 1.0]); colorbar;
    title(sprintf('%s\nt = 20 s | CO_2 Saturation S_{CO2} (max = %.2f)', names2{j}, max(sn20.SC)), 'FontSize',10);
    if j==1, ylabel('y [m]'); end

    % Row 2: S_CO2 at t = 40 s
    subplot(4,2,2+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn40.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(winD); caxis([0 0.90]); colorbar;
    title(sprintf('t = 40 s | CO_2 Saturation S_{CO2} (tip = %.3f)', o.hist.SC_tip(end)), 'FontSize',10);
    if j==1, ylabel('y [m]'); end

    % Row 3: Water rel-perm krL at t = 40 s
    subplot(4,2,4+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn40.krL,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(winD); caxis([0 1.0]); colorbar;
    title('t = 40 s | Water Relative Permeability k_{rL} [-]', 'FontSize',10);
    if j==1, ylabel('y [m]'); end

    % Row 4: Trapped CO2 S_Ct at t = 40 s
    subplot(4,2,6+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn40.SCt,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(winD); caxis([0 0.50]); colorbar;
    title(sprintf('t = 40 s | Residual Trapped CO_2 S_{C,t} (max = %.2f)', max(sn40.SCt)), 'FontSize',10);
    xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('Two-Phase Field Evolution: Traditional Uniform Reversible BC vs. Proposed Dual-Regime Hysteresis Model', ...
        'FontSize',11,'FontWeight','bold');
exportgraphics(fig5b, fullfile(outDir, 'fig_2ph_saturation_contours.png'), 'Resolution', 300);

% Print key radial pressure profile values for manuscript accuracy
sn20_sp   = pick_snap(out_sp.snap, 20);
sn20_trad = pick_snap(out_trad.snap, 20);
sn20_prop = pick_snap(out_prop.snap, 20);
iy10 = find(M.yv >= 0.10, 1);
iy25 = find(M.yv >= 0.25, 1);
fprintf('Normal p_FR(x=4, y) at t=20s:\n');
fprintf('  y=0.00m: SP=%.2f, Trad=%.2f, Prop=%.2f MPa\n', sn20_sp.pFR(1)/1e6, sn20_trad.pFR(1)/1e6, sn20_prop.pFR(1)/1e6);
fprintf('  y=0.10m: SP=%.2f, Trad=%.2f, Prop=%.2f MPa\n', sn20_sp.pFR(leftIdx(iy10))/1e6, sn20_trad.pFR(leftIdx(iy10))/1e6, sn20_prop.pFR(leftIdx(iy10))/1e6);
fprintf('  y=0.25m: SP=%.2f, Trad=%.2f, Prop=%.2f MPa\n', sn20_sp.pFR(leftIdx(iy25))/1e6, sn20_trad.pFR(leftIdx(iy25))/1e6, sn20_prop.pFR(leftIdx(iy25))/1e6);
fprintf('Saved fig_3m_pressure_and_d.png and fig_2ph_saturation_contours.png!\n');

function sn = pick_snap(snaps, t_target)
[~, idx] = min(abs(arrayfun(@(s) s.t, snaps) - t_target));
sn = snaps(idx);
end
