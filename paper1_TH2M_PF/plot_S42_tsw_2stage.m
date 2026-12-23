%% Plot Two-Stage Analysis of CO2 Pre-Pad Volume (Sec. 4.2, NO carbon storage)
% Reuses cached res_S42.mat (Stage 1: t_sw = 0, 5, 10, 20, 30 s CO2;
%                            Stage 2: equal 20 s water main frac for all cases)
% Generates:
%   1) fig_42_tsw_curves.png          (4-panel curves: Stage 1+2 full timeline, no M_trap)
%   2) fig_42_tsw_stage1_contours.png (Stage 1 end t = t_sw: d, dP, S_CO2, dT)
%   3) fig_42_tsw_stage2_contours.png (Stage 2 end t = t_sw + 20 s: d, dP, S_CO2, dT)

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
S41 = load(fullfile(outDir, 'res_S41.mat'));
S42 = load(fullfile(outDir, 'res_S42.mat'));
set(0,'DefaultFigureVisible','off');

tsw_all = [0, 5, 10, 20, 30];
Vco2    = tsw_all * 1.0e-5 * 1e4;   % [10^-4 m^2]
fnames  = {'t0','t5','t10','t20','t30'};
cols5   = {[0.25 0.25 0.25],[0.15 0.55 0.85],[0.15 0.65 0.35],[0.90 0.45 0.10],[0.85 0.15 0.15]};

M  = S41.out_full.M; xc = S41.P_full.crack.xc; nn = size(M.xy,1); C = M.conn;
p0 = S41.P_full.p0;  Tr = S41.P_full.Tr;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];

%% ---------------- 1) 4-Panel Curves (Both Stages, NO Carbon Storage) ----
p_pk = zeros(1,5); p_pre = zeros(1,5); L_end = zeros(1,5); Vf_max = zeros(1,5); w_max = zeros(1,5);
figC = figure('Color','w','Position',[50 50 1240 720]);

% (a) Full-timeline injection pressure (Stage 1 + Stage 2, marked at t_sw)
subplot(2,2,1); hold on; grid on;
for i = 1:5
    h = S42.res_tsw.(fnames{i}).hist;
    tsw = tsw_all(i);
    p_pk(i)   = max(h.p_inj)/1e6;
    L_end(i)  = h.L(end);
    Vf_max(i) = max(h.V_frac)*1e6;
    w_max(i)  = max(h.w_inj)*1e3;
    lbl = sprintf('t_{sw}=%ds (V_{CO2}=%.1f\\times10^{-4} m^2)', tsw, Vco2(i));
    plot(h.t, h.p_inj/1e6, '-', 'Color',cols5{i}, 'LineWidth',1.9, 'DisplayName',lbl);
    if tsw > 0
        isw = find(h.t >= tsw - 1e-6, 1);
        p_pre(i) = h.p_inj(isw)/1e6;
        plot(h.t(isw), h.p_inj(isw)/1e6, 'o', 'Color',cols5{i}, 'MarkerFaceColor','w', ...
             'MarkerSize',6, 'LineWidth',1.5, 'HandleVisibility','off');
    else
        p_pre(i) = 15.0;
    end
end
xlabel('Total time t [s] (Stage 1: 0\rightarrowt_{sw} CO_2; Stage 2: +20 s Water)');
ylabel('Injection pressure p_{FR,inj} [MPa]');
title('(a) Full-Process Injection Pressure (Circles = Water Switch)');
legend('Location','southeast','FontSize',7.8);

% (b) Full-timeline fracture length (Stage 1 + Stage 2)
subplot(2,2,2); hold on; grid on;
for i = 1:5
    h = S42.res_tsw.(fnames{i}).hist;
    tsw = tsw_all(i);
    plot(h.t, h.L, '-', 'Color',cols5{i}, 'LineWidth',1.9, ...
         'DisplayName', sprintf('t_{sw} = %d s', tsw));
    if tsw > 0
        isw = find(h.t >= tsw - 1e-6, 1);
        plot(h.t(isw), h.L(isw), 'o', 'Color',cols5{i}, 'MarkerFaceColor','w', ...
             'MarkerSize',6, 'LineWidth',1.5, 'HandleVisibility','off');
    end
end
xlabel('Total time t [s]'); ylabel('Full fracture length 2L [m]');
title('(b) Full-Process Fracture Length (Stage 1 Pre-Pad \rightarrow Stage 2 Water)');
legend('Location','southeast','FontSize',8.2);

% (c) Aligned Stage 2 (Equal Water Injection 0..20 s) Fracture Length
subplot(2,2,3); hold on; grid on;
for i = 1:5
    h = S42.res_tsw.(fnames{i}).hist;
    tsw = tsw_all(i);
    m = h.t >= tsw - 1e-9;
    plot(h.t(m) - tsw, h.L(m), '-', 'Color',cols5{i}, 'LineWidth',1.9, ...
         'DisplayName', sprintf('t_{sw} = %d s (2L_{end} = %.3f m)', tsw, h.L(end)));
end
xlabel('Stage 2 water injection time t_w = t - t_{sw} [s]');
ylabel('Full fracture length 2L [m]');
title('(c) Stage 2 Fracture Growth Under Equal Water Volume');
legend('Location','northwest','FontSize',8.0);

% (d) Summary vs Pre-Pad CO2 Volume: Breakdown Pressure & Final Length / Volume (NO M_trap)
subplot(2,2,4);
yyaxis left;
plot(Vco2, p_pk, 'bo-', 'LineWidth',2.0, 'MarkerFaceColor','b', 'DisplayName','Breakdown pressure p_{peak}');
ylabel('Breakdown pressure p_{peak} [MPa]');
ylim([27.8 31.0]);
yyaxis right; hold on;
plot(Vco2, L_end, 'rs-', 'LineWidth',2.0, 'MarkerFaceColor','r', 'DisplayName','Final length 2L');
ylabel('Final fracture length 2L [m]');
ylim([0.58 0.88]);
grid on; xlabel('Pre-pad CO_2 volume V_{CO2} [10^{-4} m^2]');
title('(d) Breakdown Pressure & Final Fracture Length vs. Pre-Pad Volume');
legend('Location','east','FontSize',8.2);

exportgraphics(figC, fullfile(outDir, 'fig_42_tsw_curves.png'), 'Resolution', 300);

%% ---------------- 2) Stage 1 End Contours (t = t_sw, Before Water) ------
figS1 = figure('Color','w','Position',[30 30 1480 860]);
win1 = [xc-0.45, xc+0.45, -0.22, 0.22];
tsw_s1 = [5, 10, 20, 30];
fn_s1  = {'t5','t10','t20','t30'};

for j = 1:4
    o  = S42.res_tsw.(fn_s1{j});
    sn = pick_snap(o.snap, tsw_s1(j));
    i1 = find(o.hist.t >= tsw_s1(j) - 1e-6, 1);
    L1 = o.hist.L(i1);
    dp = (sn.pFR - p0)/1e6;
    dT = Tr - sn.T;

    subplot(4,4,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-L1/2 xc-L1/2],[-0.22 0.22],'w--','LineWidth',0.8);
    plot([xc+L1/2 xc+L1/2],[-0.22 0.22],'w--','LineWidth',0.8);
    axis equal; axis(win1); caxis([0 1]); colorbar;
    title(sprintf('t_{sw} = %d s (V_{CO2}=%.1f\\times10^{-4})\nd (2L = %.3f m)', tsw_s1(j), tsw_s1(j)*0.1, L1), 'FontSize',9.2);
    if j==1, ylabel('y [m]'); end

    subplot(4,4,4+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win1); caxis([0 13.5]); colorbar;
    title(sprintf('\\Deltap = p_{FR}-p_0 [MPa] (max=%.2f)', max(dp)), 'FontSize',9.2);
    if j==1, ylabel('y [m]'); end

    subplot(4,4,8+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win1); caxis([0 1.0]); colorbar;
    title(sprintf('S_{CO2} (max=%.2f)', max(sn.SC)), 'FontSize',9.2);
    if j==1, ylabel('y [m]'); end

    subplot(4,4,12+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dT,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win1); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize',9.2);
    xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('Stage 1 End (t = t_{sw}, End of CO_2 Pre-Pad Before Switching to Water)', 'FontSize',11.5,'FontWeight','bold');
exportgraphics(figS1, fullfile(outDir, 'fig_42_tsw_stage1_contours.png'), 'Resolution', 300);

%% ---------------- 3) Stage 2 End Contours (t = t_sw + 20 s, Equal Water) -
figS2 = figure('Color','w','Position',[30 30 1580 860]);
win2 = [xc-0.52, xc+0.52, -0.22, 0.22];

for j = 1:5
    o  = S42.res_tsw.(fnames{j});
    t2 = tsw_all(j) + 20;
    sn = pick_snap(o.snap, t2);
    L2 = o.hist.L(end);
    dp = (sn.pFR - p0)/1e6;
    dT = Tr - sn.T;

    subplot(4,5,j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([xc-L2/2 xc-L2/2],[-0.22 0.22],'w--','LineWidth',0.8);
    plot([xc+L2/2 xc+L2/2],[-0.22 0.22],'w--','LineWidth',0.8);
    axis equal; axis(win2); caxis([0 1]); colorbar;
    title(sprintf('t_{sw}=%ds + 20s Water\nd (2L=%.3f m)', tsw_all(j), L2), 'FontSize',8.8);
    if j==1, ylabel('y [m]'); end

    subplot(4,5,5+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win2); caxis([0 9.0]); colorbar;
    title(sprintf('\\Deltap [MPa] (max=%.2f)', max(dp)), 'FontSize',8.8);
    if j==1, ylabel('y [m]'); end

    subplot(4,5,10+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.SC,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win2); caxis([0 0.85]); colorbar;
    title(sprintf('S_{CO2} (tip=%.2f)', o.hist.SC_tip(end)), 'FontSize',8.8);
    if j==1, ylabel('y [m]'); end

    subplot(4,5,15+j);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dT,4,1),'FaceColor','interp','EdgeColor','none');
    axis equal; axis(win2); caxis([0 40]); colorbar;
    title('Cooling \DeltaT [K]', 'FontSize',8.8);
    xlabel('x [m]');
    if j==1, ylabel('y [m]'); end
end
colormap(jet);
sgtitle('Stage 2 End (t = t_{sw} + 20 s, After Equal-Volume Water Main Fracturing)', 'FontSize',11.5,'FontWeight','bold');
exportgraphics(figS2, fullfile(outDir, 'fig_42_tsw_stage2_contours.png'), 'Resolution', 300);

fprintf('Saved fig_42_tsw_curves.png, fig_42_tsw_stage1_contours.png, fig_42_tsw_stage2_contours.png!\n');

function sn = pick_snap(snaps, tTarget)
ts = arrayfun(@(s) s.t, snaps);
[~, idx] = min(abs(ts - tTarget));
sn = snaps(idx);
end
