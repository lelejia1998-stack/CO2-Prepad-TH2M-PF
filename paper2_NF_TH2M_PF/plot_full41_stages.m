%% Sec 4.1 Full-Domain Multi-Stage Comparison: Pure Water vs Pure CO2 vs CO2 Pre-Pad
% Reuses already-computed Full_CO2Prepad_Gc10_dS3 & Full_PureCO2_Gc10_dS3 from res_full_probe_B.mat!
% Runs ONLY the fast (~4 min) single-phase Pure Water (20 s) to capture matched snapshots [10, 16, 20] s.

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

B = load(fullfile(p2Dir, 'res_full_probe_B.mat'));
outP = B.outP;  Pp = B.Pp;   % CO2 Pre-Pad (20 s CO2 + 20 s Water), snaps at t = [20, 28, 40] -> t_main = [0, 8, 20]
outC = B.outC;  Pc = B.Pc;   % Pure CO2 (20 s), snaps at t = [10, 20] -> t_main = [10, 20]

% Fast (~4 min) matched 20 s Pure Water with snapshots at t = [10, 16, 20]
wFile = fullfile(p2Dir, 'res_full_W20_snaps.mat');
if exist(wFile, 'file')
    W20 = load(wFile); outW = W20.outW; Pw = W20.Pw;
else
    Pw = Pp;
    Pw.mode = 'Water_only'; Pw.fluid = 'Water'; Pw.singlePhase = true; Pw.t_switch = 0;
    Pw.injSchedule = @(t) deal(Pw.Q_water, 0, Pw.T_water);
    Pw.tList       = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20];
    Pw.snapTimes   = [10, 16, 20];
    Pw.printEvery  = true;
    Pw.caseName    = 'Full_Water_Gc10_20s';
    outW = TH2M_solver_NF(Pw);
    save(wFile, 'Pw', 'outW', '-v7.3');
end

%% ---------------- Quantitative Table at Equal 20 s Main Stage -----------
fprintf('\n========================================================================================================\n');
fprintf('   FULL-DOMAIN PARALLEL 45-DEG NF COMPARISON (Gc_NF = 10 N/m, dSigma = 3 MPa, Equal 20 s Main Stage)\n');
fprintf('========================================================================================================\n');
fprintf('%-26s | p_pk(MPa) | p_end(MPa) | t_act(s) | y_NF(m) | L_tot(m) | Vf(mm2) | w_inj(mm) | dL_last2s\n', 'Process');
fprintf('--------------------------------------------------------------------------------------------------------\n');
outs = {outW, outC, outP};
lbls = {'Pure Water (20 s)', 'Pure SC-CO2 (20 s)', 'CO2 Pre-Pad + Water (20+20s)'};
tOff = [0, 0, 20];
for i = 1:3
    h = outs{i}.hist;
    ia = find(h.L_y_NF > 0.01, 1);
    ta = NaN; if ~isempty(ia), ta = h.t(ia) - tOff(i); end
    dL_last = h.L_tot(end) - h.L_tot(end-1);
    fprintf('%-26s |   %5.2f   |    %5.2f   |   %4.1f   |  %.3f  |  %.3f   |  %5.2f  |   %.4f  |  %+6.3f m\n', ...
        lbls{i}, max(h.p_inj)/1e6, h.p_inj(end)/1e6, ta, max(h.L_y_NF), h.L_tot(end), ...
        h.V_frac(end)*1e6, h.w_inj(end)*1e3, dL_last);
end
fprintf('========================================================================================================\n');

%% ---------------- Figure 1: 4-Panel Time-History Curves -----------------
set(0, 'DefaultFigureVisible', 'off');
cW = [0.15 0.45 0.80]; cC = [0.85 0.35 0.10]; cP = [0.00 0.58 0.35];

fig1 = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
plot(outW.hist.t,    outW.hist.p_inj/1e6, '-',  'Color',cW, 'LineWidth',2.0, 'DisplayName','Pure Water (20 s)');
plot(outC.hist.t,    outC.hist.p_inj/1e6, '--', 'Color',cC, 'LineWidth',2.1, 'DisplayName','Pure SC-CO_2 (20 s)');
plot(outP.hist.t-20, outP.hist.p_inj/1e6, '-',  'Color',cP, 'LineWidth',2.3, 'DisplayName','CO_2 Pre-Pad + Water (20+20 s)');
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Breakdown Pressure & Pressure Maintenance'); xlim([-20 20]); ylim([15 29]);
legend('Location','southeast','FontSize',8.5);

subplot(2,2,2); hold on; grid on; box on;
plot(outW.hist.t,    outW.hist.L_tot, '-',  'Color',cW, 'LineWidth',2.0);
plot(outC.hist.t,    outC.hist.L_tot, '--', 'Color',cC, 'LineWidth',2.1);
plot(outP.hist.t-20, outP.hist.L_tot, '-',  'Color',cP, 'LineWidth',2.3);
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Total Fracture Length (Pure CO_2 Arrests at 18 s)'); xlim([-4 20]); ylim([0 1.6]);

subplot(2,2,3); hold on; grid on; box on;
plot(outW.hist.t,    outW.hist.w_inj*1e3, '-',  'Color',cW, 'LineWidth',2.0);
plot(outC.hist.t,    outC.hist.w_inj*1e3, '--', 'Color',cC, 'LineWidth',2.1);
plot(outP.hist.t-20, outP.hist.w_inj*1e3, '-',  'Color',cP, 'LineWidth',2.3);
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Wellbore Crack Opening w_{inj} [mm]');
title('(c) Crack Opening Evolution (CO_2 Pre-Pad Widest)'); xlim([-4 20]); ylim([0 0.11]);

subplot(2,2,4); hold on; grid on; box on;
plot(outW.hist.t,    outW.hist.V_frac*1e6, '-',  'Color',cW, 'LineWidth',2.0);
plot(outC.hist.t,    outC.hist.V_frac*1e6, '--', 'Color',cC, 'LineWidth',2.1);
plot(outP.hist.t-20, outP.hist.V_frac*1e6, '-',  'Color',cP, 'LineWidth',2.3);
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Total Fracture Opening Volume'); xlim([-4 20]); ylim([0 70]);

sgtitle('Full-Domain Parallel 45^\circ NF: Pure Water vs. Pure SC-CO_2 vs. CO_2 Pre-Pad (G_{c,NF}=10 N/m, \Delta\sigma=3 MPa)', 'FontWeight','bold');
exportgraphics(fig1, fullfile(p2Dir, 'fig_full41_curves.png'), 'Resolution', 300);

%% ---------------- Figure 2: Multi-Stage Phase-Field d & dp Contours -----
% Layout: 3 rows (Water | Pure CO2 | CO2 Pre-Pad) x 3 cols:
%   Col 1: Early/Pre-Pad (t_main=0 s for Pre-Pad; t_main=10 s for Water & CO2)
%   Col 2: Mid-Stage     (t_main=16 s for Water; t_main=10 s for CO2; t_main=8 s for Pre-Pad -> or uniform!)
% Even cleaner: 3x3 for Phase-field d (Stage I: Pre-pad/Early | Stage II: NF Interaction | Stage III: Final t_main=20 s)
M = outP.M; s = Pp.NF.segs;
win = [3.56 4.44 -0.14 0.14];

snW10 = outW.snap(1); snW16 = outW.snap(2); snW20 = outW.snap(3);
snC10 = outC.snap(1); snC20 = outC.snap(2);
snP0  = outP.snap(1); snP8  = outP.snap(2); snP20 = outP.snap(3); % t = 20, 28, 40 s

% --- Fig 2: Multi-stage Phase-Field d (3 rows x 3 cols) ---
fig2 = figure('Color','w','Position',[40 40 1380 860]);
gridD = {
    snW10, 'Water: t_{main}=10 s (No NF hit)',       snW16, 'Water: t_{main}=16 s (Reaches NF)',   snW20, 'Water: t_{main}=20 s (L=0.39 m, partial NF)';
    snC10, 'Pure CO_2: t_{main}=10 s (Reaches NF)',  snC20, 'Pure CO_2: t_{main}=20 s (Arrested)', snC20, 'Pure CO_2: t_{main}=20 s (p=22.7 MPa)';
    snP0,  'CO_2 Pre-Pad: t=20 s (Pre-pad end)',     snP8,  'CO_2 Pre-Pad: t_{main}=8 s (Hits NF)',snP20, 'CO_2 Pre-Pad: t_{main}=20 s (L=1.13 m, S-wings)'
};
% Wait: for Row 2 (Pure CO2), we have t=10 s and t=20 s; let's show 3 rows x 3 cols = (d at Mid | d at Final | dp at Final) AND a separate Fig 3 for (S_CO2 at Pre-pad/Mid | S_CO2 at Final | dp at Mid)!
close(fig2);

% --- Fig 2 (Cleaner, ZERO duplicate panels!): Multi-Stage Evolution of CO2 Pre-Pad (t=20, 28, 40 s) ---
fig2 = figure('Color','w','Position',[40 40 1380 840]);
pSnaps = {snP0, snP8, snP20};
pTags  = {'Stage I: Pre-Pad End (t = 20 s, t_{main} = 0 s)', ...
          'Stage II: NF Interaction (t = 28 s, t_{main} = 8 s)', ...
          'Stage III: Sustained Wing Extension (t = 40 s, t_{main} = 20 s)'};
for r = 1:3
    sn = pSnaps{r};
    subplot(3,3,(r-1)*3+1);
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',sn.d,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.85); end
    axis equal; axis(win); caxis([0 1]); colorbar;
    title([pTags{r} ' — d'], 'FontSize',8.2); ylabel('y [m]'); if r==3, xlabel('x [m]'); end

    subplot(3,3,(r-1)*3+2);
    dp = (sn.pFR - Pp.p0)/1e6;
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',dp,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.85); end
    axis equal; axis(win); caxis([0 11]); colorbar;
    title(sprintf('\\Deltap [MPa] (max=%.2f)', max(dp)), 'FontSize',8.5); if r==3, xlabel('x [m]'); end

    subplot(3,3,(r-1)*3+3);
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',sn.SC,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.85); end
    axis equal; axis(win); caxis([0 0.90]); colorbar;
    title(sprintf('S_{CO2} (max=%.2f)', max(sn.SC)), 'FontSize',8.5); if r==3, xlabel('x [m]'); end
end
colormap(turbo);
sgtitle('CO_2 Pre-Pad + Water Multi-Stage Evolution on Parallel 45^\circ NF (d, \Deltap, S_{CO2})', 'FontWeight','bold');
exportgraphics(fig2, fullfile(p2Dir, 'fig_full41_prepad_stages.png'), 'Resolution', 300);

% --- Fig 3: 3-Process Side-by-Side Stage Comparison (Mid t_main=8-10 s vs Final t_main=20 s) ---
fig3 = figure('Color','w','Position',[40 40 1380 860]);
procMid = {snW10, snC10, snP8};
procEnd = {snW20, snC20, snP20};
midLbl  = {'(1a) Water: Mid (t_{main}=10 s)', '(2a) Pure CO_2: Mid (t_{main}=10 s)', '(3a) CO_2 Pre-Pad: Mid (t_{main}=8 s)'};
endLbl  = {'(1b) Water: Final (t_{main}=20 s, L=0.39 m)', ...
           '(2b) Pure CO_2: Final (t_{main}=20 s, L=1.44 m, Arrested)', ...
           '(3b) CO_2 Pre-Pad: Final (t_{main}=20 s, L=1.13 m, Active)'};
for r = 1:3
    % Col 1: Mid d
    subplot(3,3,(r-1)*3+1);
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',procMid{r}.d,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.85); end
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(midLbl{r}, 'FontSize',8.5); ylabel('y [m]'); if r==3, xlabel('x [m]'); end

    % Col 2: Final d
    subplot(3,3,(r-1)*3+2);
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',procEnd{r}.d,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.85); end
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(endLbl{r}, 'FontSize',8.5); if r==3, xlabel('x [m]'); end

    % Col 3: Final dp (shows Pure CO2 pressure-maintenance fade vs CO2 Pre-Pad high sustained pressure!)
    subplot(3,3,(r-1)*3+3);
    dp = (procEnd{r}.pFR - Pp.p0)/1e6;
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',dp,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.85); end
    axis equal; axis(win); caxis([0 11]); colorbar;
    title(sprintf('Final \\Deltap (p_{inj}=%.2f MPa, w=%.3f mm)', outs{r}.hist.p_inj(end)/1e6, outs{r}.hist.w_inj(end)*1e3), 'FontSize',8.3);
    if r==3, xlabel('x [m]'); end
end
colormap(turbo);
sgtitle('3-Process Stage Comparison at Equal 20 s Main Stage: Mid d, Final d, and Final \Deltap', 'FontWeight','bold');
exportgraphics(fig3, fullfile(p2Dir, 'fig_full41_3proc_stages.png'), 'Resolution', 300);

fprintf('Saved fig_full41_curves.png, fig_full41_prepad_stages.png, fig_full41_3proc_stages.png!\n');
