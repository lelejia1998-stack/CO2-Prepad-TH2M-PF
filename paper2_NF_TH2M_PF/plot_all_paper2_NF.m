%% Master Publication-Grade Plotting & Table Generator for Paper 2 (Sec. 4.1 - 4.4)
% Generates 8 high-resolution (300 DPI) SCI figures and prints exact verified tables
% for all 4 sections (ZERO carbon storage / CO2 sequestration anywhere).

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
set(0, 'DefaultFigureVisible', 'off');
set(0, 'DefaultAxesFontName', 'Arial');
set(0, 'DefaultTextFontName', 'Arial');

A   = load(fullfile(p2Dir, 'res_S41_fair_A.mat'));
B   = load(fullfile(p2Dir, 'res_S41_fair_B.mat'));
E   = load(fullfile(p2Dir, 'res_S41_extra.mat'));
S42 = load(fullfile(p2Dir, 'res_S42_dT.mat'));
S43 = load(fullfile(p2Dir, 'res_S43_Qco2.mat'));
S44 = load(fullfile(p2Dir, 'res_S44_Qwater.mat'));

% Helper geometry for 1/2-symmetric mirroring across x = 4
M  = B.outP.M;  xc = B.Pp.crack.xc;  nn = size(M.xy,1);  C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]];
Fall = [C; C+nn];
sNF  = B.Pp.NF.segs(1,:);
win  = [xc-0.44, xc+0.44, -0.11, 0.16];

%% ========================================================================
%  SECTION 4.1: Fracturing Process Comparison on 45-deg NF Reservoir
% ========================================================================
% Extract exact 0-20 s single-stage Pure CO2 from S43 Q3p0 (t<=20 s, exact 3e-5)
oC1_full = S43.res.Q3p0.out;
hC1 = oC1_full.hist;
i20_C1 = find(abs(hC1.t - 20) < 1e-6, 1);
snC1_20 = oC1_full.snap(find(abs([oC1_full.snap.t] - 20) < 1e-6, 1));

fprintf('\n==================== TABLE 4.1: FRACTURING PROCESSES (45-deg NF) ====================\n');
fprintf('%-26s | p_pk  | p_end | t_act | L_tot |  Vf(mm2) | w_inj(mm)\n', 'Case');
fprintf('-------------------------------------------------------------------------------------\n');
print_row('Pure Water (1-st, 20s)',   E.outW1.hist, numel(E.outW1.hist.t), 0);
print_row('Pure Water (2-st, 40s)',   A.outW.hist,  numel(A.outW.hist.t),  20);
print_row('Pure SC-CO2 (1-st, 20s)',  hC1,          i20_C1,                0);
print_row('CO2 Pre-Pad + Water (NF)', B.outP.hist,  numel(B.outP.hist.t),  20);
print_row('CO2 Pre-Pad + Water (NoNF)',B.out0.hist, numel(B.out0.hist.t),  20);
fprintf('=====================================================================================\n');

% --- Fig 4.1a: 4-Panel Curves ---
cW1 = [0.15 0.45 0.80]; cW2 = [0.45 0.70 0.92];
cC1 = [0.85 0.35 0.10]; cP  = [0.00 0.58 0.35]; cN  = [0.45 0.45 0.45];

fig41a = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
plot(E.outW1.hist.t, E.outW1.hist.p_inj/1e6, '-',  'Color',cW1, 'LineWidth',1.9, 'DisplayName','Pure Water (1-stage, 20 s)');
plot(A.outW.hist.t-20, A.outW.hist.p_inj/1e6,':',  'Color',cW2, 'LineWidth',1.7, 'DisplayName','Pure Water (2-stage, equal V_{tot})');
plot(hC1.t(1:i20_C1), hC1.p_inj(1:i20_C1)/1e6,'--','Color',cC1, 'LineWidth',2.0, 'DisplayName','Pure SC-CO_2 (1-stage, 20 s)');
plot(B.outP.hist.t-20, B.outP.hist.p_inj/1e6,'-',  'Color',cP,  'LineWidth',2.3, 'DisplayName','CO_2 Pre-Pad + Water (with NF)');
plot(B.out0.hist.t-20, B.out0.hist.p_inj/1e6,'-.', 'Color',cN,  'LineWidth',1.7, 'DisplayName','CO_2 Pre-Pad + Water (No NF)');
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Injection Pressure & Pressure-Maintenance Comparison'); xlim([-20 20]); ylim([15 31]);
legend('Location','southeast','FontSize',8.0);

subplot(2,2,2); hold on; grid on; box on;
plot(E.outW1.hist.t, E.outW1.hist.L_tot, '-',  'Color',cW1, 'LineWidth',1.9);
plot(A.outW.hist.t-20, A.outW.hist.L_tot,':',  'Color',cW2, 'LineWidth',1.7);
plot(hC1.t(1:i20_C1), hC1.L_tot(1:i20_C1),'--','Color',cC1, 'LineWidth',2.0);
plot(B.outP.hist.t-20, B.outP.hist.L_tot,'-',  'Color',cP,  'LineWidth',2.3);
plot(B.out0.hist.t-20, B.out0.hist.L_tot,'-.', 'Color',cN,  'LineWidth',1.7);
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Total Complex Fracture Network Length'); xlim([-4 20]); ylim([0 1.9]);

subplot(2,2,3); hold on; grid on; box on;
plot(E.outW1.hist.t, E.outW1.hist.L_y_NF*100, '-',  'Color',cW1, 'LineWidth',1.9);
plot(A.outW.hist.t-20, A.outW.hist.L_y_NF*100,':',  'Color',cW2, 'LineWidth',1.7);
plot(hC1.t(1:i20_C1), hC1.L_y_NF(1:i20_C1)*100,'--','Color',cC1, 'LineWidth',2.0);
plot(B.outP.hist.t-20, B.outP.hist.L_y_NF*100,'-',  'Color',cP,  'LineWidth',2.3);
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('NF Activation Extent y_{NF} [cm]');
title('(c) 45^\circ Natural Fracture Activation Kinetics'); xlim([0 20]); ylim([0 12]);

subplot(2,2,4); hold on; grid on; box on;
plot(E.outW1.hist.t, E.outW1.hist.V_frac*1e6, '-',  'Color',cW1, 'LineWidth',1.9);
plot(A.outW.hist.t-20, A.outW.hist.V_frac*1e6,':',  'Color',cW2, 'LineWidth',1.7);
plot(hC1.t(1:i20_C1), hC1.V_frac(1:i20_C1)*1e6,'--','Color',cC1, 'LineWidth',2.0);
plot(B.outP.hist.t-20, B.outP.hist.V_frac*1e6,'-',  'Color',cP,  'LineWidth',2.3);
plot(B.out0.hist.t-20, B.out0.hist.V_frac*1e6,'-.', 'Color',cN,  'LineWidth',1.7);
xline(0,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Main-Fracturing Time t_{main} [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Fracture Opening Volume & Pure CO_2 Aperture Collapse'); xlim([-4 20]); ylim([0 85]);

sgtitle('Sec. 4.1: Fracturing Process Comparison on 45^\circ Naturally Fractured Reservoir', 'FontWeight','bold');
exportgraphics(fig41a, fullfile(p2Dir, 'fig_41_process_curves.png'), 'Resolution', 300);

% --- Fig 4.1b: 4x3 Coupled Field Contours ---
fig41b = figure('Color','w','Position',[40 30 1380 1020]);
rows41 = { struct('d',E.outW1.d,'pFR',E.outW1.pFR,'SC',E.outW1.SC,'showNF',true, 'ttl','(1) Pure Water (20 s, L_{tot}=0.89 m, V_f=26.6 mm^2)'), ...
           struct('d',snC1_20.d,'pFR',snC1_20.pFR,'SC',snC1_20.SC,'showNF',true, 'ttl','(2) Pure SC-CO_2 (20 s, Collapsed p_{inj}=20.8 MPa, V_f=8.9 mm^2)'), ...
           struct('d',B.outP.d, 'pFR',B.outP.pFR, 'SC',B.outP.SC, 'showNF',true, 'ttl','(3) CO_2 Pre-Pad + Water (NF, L_{tot}=1.17 m, V_f=43.4 mm^2)'), ...
           struct('d',B.out0.d, 'pFR',B.out0.pFR, 'SC',B.out0.SC, 'showNF',false,'ttl','(4) CO_2 Pre-Pad + Water (No NF, L_{tot}=0.81 m, V_f=20.2 mm^2)') };
plot_4x3_fields(fig41b, rows41, Vall, Fall, xc, sNF, win, B.Pp.p0, 'S_{CO2}', [0 0.95]);
sgtitle('Sec. 4.1: Final Coupled Fields (d, \Deltap, S_{CO2}) Across Fracturing Processes', 'FontWeight','bold');
exportgraphics(fig41b, fullfile(p2Dir, 'fig_41_process_contours.png'), 'Resolution', 300);

%% ========================================================================
%  SECTION 4.2: Effect of Pre-Pad CO2 Injection Temperature (dT_CO2)
% ========================================================================
o42 = {S42.res.dT0.out, S42.res.dT20.out, B.outP, S42.res.dT60.out};
dTvals = [0, 20, 40, 60];
lbl42 = {'\DeltaT_{CO2} = 0 K (Isothermal)', '\DeltaT_{CO2} = 20 K', ...
         '\DeltaT_{CO2} = 40 K (Baseline)',   '\DeltaT_{CO2} = 60 K (Cold CO_2)'};
col42 = {[0.80 0.25 0.20], [0.90 0.58 0.12], [0.00 0.58 0.35], [0.10 0.40 0.78]};

fprintf('\n==================== TABLE 4.2: PRE-PAD CO2 TEMPERATURE ====================\n');
fprintf('%-16s | p_20s | p_pk  | p_end | t_act | L_tot |  Vf(mm2) | w_inj(mm)\n', 'dT_CO2');
fprintf('----------------------------------------------------------------------------\n');
p20_42 = zeros(1,4); ppk_42 = p20_42; L42 = p20_42; Vf42 = p20_42; tact42 = p20_42;
for i = 1:4
    h = o42{i}.hist; i20 = find(abs(h.t-20)<1e-6,1); ia = find(h.L_y_NF>0.01,1);
    p20_42(i) = h.p_inj(i20)/1e6; ppk_42(i) = max(h.p_inj)/1e6;
    L42(i) = h.L_tot(end); Vf42(i) = h.V_frac(end)*1e6; tact42(i) = h.t(ia)-20;
    fprintf('dT = %2d K        | %5.2f | %5.2f | %5.2f | %4.1fs | %.3f |  %6.2f  |  %.4f\n', ...
        dTvals(i), p20_42(i), ppk_42(i), h.p_inj(end)/1e6, tact42(i), L42(i), Vf42(i), h.w_inj(end)*1e3);
end
fprintf('============================================================================\n');

fig42a = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
for i=1:4, plot(o42{i}.hist.t, o42{i}.hist.p_inj/1e6, '-', 'Color',col42{i}, 'LineWidth',2.0, 'DisplayName',lbl42{i}); end
xline(20,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Pre-Pad Energization & Breakdown Pressure'); xlim([0 40]); ylim([15 30.5]);
legend('Location','southeast','FontSize',8.2);

subplot(2,2,2); hold on; grid on; box on;
for i=1:4, plot(o42{i}.hist.t, o42{i}.hist.L_tot, '-', 'Color',col42{i}, 'LineWidth',2.0); end
xline(20,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Complex Fracture Length Evolution'); xlim([18 40]);

subplot(2,2,3); hold on; grid on; box on;
for i=1:4, plot(o42{i}.hist.t-20, o42{i}.hist.L_y_NF*100, '-', 'Color',col42{i}, 'LineWidth',2.0); end
xlabel('Main-Fracturing Time t - t_{sw} [s]'); ylabel('NF Activation Extent y_{NF} [cm]');
title('(c) Earlier 45^\circ NF Activation by Cold CO_2'); xlim([0 20]); ylim([0 12]);

subplot(2,2,4); hold on; grid on; box on;
yyaxis left;  plot(dTvals, Vf42, '-o', 'Color',[0.00 0.50 0.35], 'LineWidth',2.1, 'MarkerFaceColor',[0.00 0.50 0.35]);
ylabel('Final Fracture Volume V_f [mm^2]'); ylim([28 52]);
yyaxis right; plot(dTvals, ppk_42, '--s', 'Color',[0.82 0.22 0.18], 'LineWidth',2.0, 'MarkerFaceColor',[0.82 0.22 0.18]);
ylabel('Breakdown Pressure p_{peak} [MPa]'); ylim([28.0 29.6]);
xlabel('Pre-Pad CO_2 Temperature Difference \DeltaT_{CO2} [K]');
title('(d) Quantitative Scaling of V_f and p_{peak} vs. \DeltaT_{CO2}');
sgtitle('Sec. 4.2: Influence of Pre-Pad CO_2 Injection Temperature on 45^\circ NF Fracturing', 'FontWeight','bold');
exportgraphics(fig42a, fullfile(p2Dir, 'fig_42_dT_curves.png'), 'Resolution', 300);

% --- Fig 4.2b: 4x3 (d, T-Tr, S_CO2) ---
fig42b = figure('Color','w','Position',[40 30 1380 1020]);
for r = 1:4
    o = o42{r};
    subplot(4,3,(r-1)*3+1);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8); plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('(%d) \\DeltaT_{CO2}=%d K (L_{tot}=%.2f m, V_f=%.1f mm^2)', r, dTvals(r), o.hist.L_tot(end), o.hist.V_frac(end)*1e6), 'FontSize',8.5);
    ylabel('y [m]'); if r==4, xlabel('x [m]'); end

    subplot(4,3,(r-1)*3+2);
    sn20_r = o.snap(find(abs([o.snap.t] - 20) < 1e-6, 1));
    dTf = sn20_r.T - B.Pp.Tr;
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dTf,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8); plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([-60 0]); colorbar;
    title(sprintf('Stage 1 \\DeltaT (t=20 s, min=%.1f K)', min(dTf)), 'FontSize',8.5);
    if r==4, xlabel('x [m]'); end

    subplot(4,3,(r-1)*3+3);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.SC,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8); plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 0.95]); colorbar;
    title(sprintf('S_{CO2} (t=40 s, max=%.2f)', max(o.SC)), 'FontSize',8.5);
    if r==4, xlabel('x [m]'); end
end
colormap(turbo);
sgtitle('Sec. 4.2: Final Phase-Field d, Thermal Cooling Field \DeltaT, and S_{CO2} Across \DeltaT_{CO2}', 'FontWeight','bold');
exportgraphics(fig42b, fullfile(p2Dir, 'fig_42_dT_contours.png'), 'Resolution', 300);

%% ========================================================================
%  SECTION 4.3: Effect of Pre-Pad CO2 Rate Q_CO2 (Breakdown & Early NF Comm.)
% ========================================================================
o43 = {S43.res.Q0p5.out, B.outP, S43.res.Q2p0.out, S43.res.Q3p0.out};
Q43 = [0.5, 1.0, 2.0, 3.0];
lbl43 = {'Q_{CO2} = 0.5\times10^{-5} (Weak sub-breakdown)', ...
         'Q_{CO2} = 1.0\times10^{-5} (Near-breakdown energization)', ...
         'Q_{CO2} = 2.0\times10^{-5} (Optimal early NF activation)', ...
         'Q_{CO2} = 3.0\times10^{-5} (Over-fractured & collapsed)'};
col43 = {[0.45 0.55 0.72], [0.10 0.52 0.78], [0.00 0.60 0.35], [0.85 0.22 0.16]};

fprintf('\n==================== TABLE 4.3: PRE-PAD CO2 RATE Q_CO2 ====================\n');
fprintf('%-10s | p20   | p_pk  | L_20s | L_40s | dL_S2  | Vf20  | Vf40  | t_act_abs\n', 'Q_CO2');
fprintf('---------------------------------------------------------------------------\n');
L20_43 = zeros(1,4); L40_43 = L20_43; Vf40_43 = L20_43; ppk_43 = L20_43;
for i = 1:4
    h = o43{i}.hist; i20 = find(abs(h.t-20)<1e-6,1); ia = find(h.L_y_NF>0.01,1);
    L20_43(i) = h.L_tot(i20); L40_43(i) = h.L_tot(end); Vf40_43(i) = h.V_frac(end)*1e6; ppk_43(i) = max(h.p_inj)/1e6;
    fprintf('%4.1fe-5    | %5.2f | %5.2f | %.3f | %.3f | %+5.3f | %5.2f | %5.2f | %5.1fs\n', ...
        Q43(i), h.p_inj(i20)/1e6, ppk_43(i), L20_43(i), L40_43(i), L40_43(i)-L20_43(i), ...
        h.V_frac(i20)*1e6, Vf40_43(i), h.t(ia));
end
fprintf('===========================================================================\n');

fig43a = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
for i=1:4, plot(o43{i}.hist.t, o43{i}.hist.p_inj/1e6, '-', 'Color',col43{i}, 'LineWidth',2.0, 'DisplayName',lbl43{i}); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Pressure Evolution & Over-Prepad Collapse at Q_{CO2}=3.0'); xlim([0 40]); ylim([15 30.5]);
legend('Location','southeast','FontSize',7.8);

subplot(2,2,2); hold on; grid on; box on;
for i=1:4, plot(o43{i}.hist.t, o43{i}.hist.L_tot, '-', 'Color',col43{i}, 'LineWidth',2.0); end
xline(20,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Stage-1 Pre-Pad Fracturing vs. Stage-2 Water Extension'); xlim([0 40]); ylim([0 1.9]);

subplot(2,2,3); hold on; grid on; box on;
for i=1:4, plot(o43{i}.hist.t, o43{i}.hist.V_frac*1e6, '-', 'Color',col43{i}, 'LineWidth',2.0); end
xline(20,'k:','LineWidth',1.0,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(c) Non-Monotonic Opening Volume & Collapse Recovery'); xlim([0 40]); ylim([0 85]);

subplot(2,2,4); hold on; grid on; box on;
b = bar(1:4, [L20_43; L40_43-L20_43]', 'stacked', 'BarWidth',0.48);
b(1).FaceColor = [0.92 0.55 0.20]; b(2).FaceColor = [0.15 0.52 0.80];
ylabel('Fracture Length L_{tot} [m]'); ylim([0 2.1]);
yyaxis right;
plot(1:4, Vf40_43, '-o', 'Color',[0.72 0.12 0.15], 'LineWidth',2.1, 'MarkerFaceColor',[0.95 0.78 0.15], 'MarkerSize',7);
ax43 = gca; ax43.YAxis(2).Color = [0.72 0.12 0.15];
ylabel('Final Opening Volume V_f(40 s) [mm^2]'); ylim([0 60]);
set(gca, 'XTick',1:4, 'XTickLabel',{'0.5','1.0','2.0','3.0'});
xlabel('Pre-Pad CO_2 Rate Q_{CO2} [\times10^{-5} m^2/s]');
title('(d) Stage-1 vs. Stage-2 Contribution & Optimal V_f Peak');
legend({'Stage-1 Pre-Pad L','Stage-2 Water \DeltaL','Final V_f(40 s)'}, 'Location','northwest','FontSize',8.0);
sgtitle('Sec. 4.3: Pre-Pad CO_2 Rate Regimes — Sub-Breakdown vs. Optimal NF Activation vs. Collapse', 'FontWeight','bold');
exportgraphics(fig43a, fullfile(p2Dir, 'fig_43_Qco2_curves.png'), 'Resolution', 300);

% --- Fig 4.3b: 4x3 (Stage 1 t=20 s d | Stage 1 t=20 s S_CO2 | Stage 2 t=40 s d) ---
fig43b = figure('Color','w','Position',[40 30 1380 1020]);
for r = 1:4
    o = o43{r};
    sn20 = o.snap(find(abs([o.snap.t] - 20) < 1e-6, 1));
    subplot(4,3,(r-1)*3+1);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn20.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8); plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('(%d) Q_{CO2}=%.1fe-5: Stage 1 d (t=20 s, L=%.2f m)', r, Q43(r), L20_43(r)), 'FontSize',8.3);
    ylabel('y [m]'); if r==4, xlabel('x [m]'); end

    subplot(4,3,(r-1)*3+2);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn20.SC,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8); plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 0.95]); colorbar;
    title(sprintf('Stage 1 S_{CO2} (t=20 s, p=%.1f MPa)', o.hist.p_inj(abs(o.hist.t-20)<1e-6)/1e6), 'FontSize',8.3);
    if r==4, xlabel('x [m]'); end

    subplot(4,3,(r-1)*3+3);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(o.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8); plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('Stage 2 Final d (t=40 s, L=%.2f m, V_f=%.1f)', L40_43(r), Vf40_43(r)), 'FontSize',8.3);
    if r==4, xlabel('x [m]'); end
end
colormap(turbo);
sgtitle('Sec. 4.3: Two-Stage Fracture & CO_2 Evolution Across Pre-Pad Rate Q_{CO2}', 'FontWeight','bold');
exportgraphics(fig43b, fullfile(p2Dir, 'fig_43_Qco2_contours.png'), 'Resolution', 300);

%% ========================================================================
%  SECTION 4.4: Effect of Stage-2 Water Rate Q_water (Equal V_w = 6.0e-4)
% ========================================================================
o44 = {S44.res.Qw1p5.out, B.outP, S44.res.Qw4p5.out, S44.res.Qw6p0.out};
Qw44 = [1.5, 3.0, 4.5, 6.0];
dtw44 = [40.0, 20.0, 6.0e-4/4.5e-5, 10.0];
lbl44 = {'Q_w = 1.5\times10^{-5} (40.0 s)', 'Q_w = 3.0\times10^{-5} (20.0 s, Base)', ...
         'Q_w = 4.5\times10^{-5} (13.3 s)', 'Q_w = 6.0\times10^{-5} (10.0 s)'};
col44 = {[0.45 0.55 0.72], [0.00 0.58 0.35], [0.90 0.50 0.12], [0.80 0.16 0.22]};

fprintf('\n==================== TABLE 4.4: STAGE-2 WATER RATE (EQUAL V_w = 6.0e-4) ====================\n');
fprintf('%-10s | dt_w  | p_pk  | p_end | t_act | L_tot |  Vf(mm2) | w_inj(mm) | y_NF(m)\n', 'Q_water');
fprintf('--------------------------------------------------------------------------------------------\n');
ppk_44 = zeros(1,4); L44 = ppk_44; Vf44 = ppk_44; w44 = ppk_44;
for i = 1:4
    h = o44{i}.hist; ia = find(h.L_y_NF>0.01,1);
    ta = NaN; if ~isempty(ia), ta = h.t(ia)-20; end
    ppk_44(i) = max(h.p_inj)/1e6; L44(i) = h.L_tot(end); Vf44(i) = h.V_frac(end)*1e6; w44(i) = h.w_inj(end)*1e3;
    fprintf('%4.1fe-5    | %4.1fs | %5.2f | %5.2f | %4.1fs | %.3f |  %6.2f  |   %.4f  | %.3f\n', ...
        Qw44(i), dtw44(i), ppk_44(i), h.p_inj(end)/1e6, ta, L44(i), Vf44(i), w44(i), max(h.L_y_NF));
end
fprintf('============================================================================================\n');

fig44a = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
for i=1:4
    h = o44{i}.hist; m2 = h.t >= 20-1e-6;
    vNorm = (h.t(m2) - 20) / dtw44(i) * 100;
    plot(vNorm, h.p_inj(m2)/1e6, '-', 'Color',col44{i}, 'LineWidth',2.0, 'DisplayName',lbl44{i});
end
xlabel('Stage-2 Injected Water Volume V_w / V_{w,tot} [%]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Pressure Maintenance vs. Normalized Water Volume'); xlim([0 100]); ylim([22 31.5]);
legend('Location','northeast','FontSize',8.2);

subplot(2,2,2); hold on; grid on; box on;
for i=1:4
    h = o44{i}.hist; m2 = h.t >= 20-1e-6;
    vNorm = (h.t(m2) - 20) / dtw44(i) * 100;
    plot(vNorm, h.L_tot(m2), '-', 'Color',col44{i}, 'LineWidth',2.0);
end
xlabel('Stage-2 Injected Water Volume V_w / V_{w,tot} [%]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Complex Fracture Length at Equal Water Volume'); xlim([0 100]);

subplot(2,2,3); hold on; grid on; box on;
for i=1:4
    h = o44{i}.hist; m2 = h.t >= 20-1e-6;
    vNorm = (h.t(m2) - 20) / dtw44(i) * 100;
    plot(vNorm, h.V_frac(m2)*1e6, '-', 'Color',col44{i}, 'LineWidth',2.0);
end
xlabel('Stage-2 Injected Water Volume V_w / V_{w,tot} [%]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(c) Fracture Opening Volume Efficiency'); xlim([0 100]);

subplot(2,2,4); hold on; grid on; box on;
yyaxis left;  plot(Qw44, Vf44, '-o', 'Color',[0.00 0.50 0.35], 'LineWidth',2.1, 'MarkerFaceColor',[0.00 0.50 0.35]);
ylabel('Final Fracture Volume V_f [mm^2]');
yyaxis right; plot(Qw44, ppk_44, '--s', 'Color',[0.82 0.22 0.18], 'LineWidth',2.0, 'MarkerFaceColor',[0.82 0.22 0.18]);
ylabel('Peak Breakdown Pressure p_{peak} [MPa]');
xlabel('Stage-2 Water Injection Rate Q_w [\times10^{-5} m^2/s]');
title('(d) Trade-off: Higher V_f & Stimulation vs. Higher p_{peak}');
sgtitle('Sec. 4.4: Influence of Stage-2 Water Rate Q_w (Equal Stage-2 Water Volume V_w = 6.0\times10^{-4} m^2)', 'FontWeight','bold');
exportgraphics(fig44a, fullfile(p2Dir, 'fig_44_Qwater_curves.png'), 'Resolution', 300);

% --- Fig 4.4b: 4x3 Coupled Field Contours ---
fig44b = figure('Color','w','Position',[40 30 1380 1020]);
rows44 = cell(1,4);
for r = 1:4
    o = o44{r};
    rows44{r} = struct('d',o.d,'pFR',o.pFR,'SC',o.SC,'showNF',true, ...
        'ttl',sprintf('(%d) Q_w=%.1fe-5 (L_{tot}=%.2f m, V_f=%.1f mm^2)', r, Qw44(r), L44(r), Vf44(r)));
end
plot_4x3_fields(fig44b, rows44, Vall, Fall, xc, sNF, win, B.Pp.p0, 'S_{CO2}', [0 0.95]);
sgtitle('Sec. 4.4: Final Coupled Fields (d, \Deltap, S_{CO2}) Across Stage-2 Water Rate Q_w', 'FontWeight','bold');
exportgraphics(fig44b, fullfile(p2Dir, 'fig_44_Qwater_contours.png'), 'Resolution', 300);

fprintf('\nALL 8 PUBLICATION FIGURES GENERATED SUCCESSFULLY!\n');

%% ---------------- Local Helper Functions --------------------------------
function print_row(name, h, kEnd, tOff)
ia = find(h.L_y_NF(1:kEnd) > 0.01, 1);
ta = NaN; if ~isempty(ia), ta = h.t(ia) - tOff; end
fprintf('%-26s | %5.2f | %5.2f | %4.1fs | %.3f |  %6.2f  |  %.4f\n', ...
    name, max(h.p_inj(1:kEnd))/1e6, h.p_inj(kEnd)/1e6, ta, h.L_tot(kEnd), ...
    h.V_frac(kEnd)*1e6, h.w_inj(kEnd)*1e3);
end

function plot_4x3_fields(fig, rows, Vall, Fall, xc, sNF, win, p0, col3Lbl, c3lim)
figure(fig);
for r = 1:numel(rows)
    rw = rows{r};
    subplot(4,3,(r-1)*3+1);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(rw.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    if rw.showNF
        plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
        plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    end
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(rw.ttl, 'FontSize',8.2); ylabel('y [m]'); if r==4, xlabel('x [m]'); end

    subplot(4,3,(r-1)*3+2);
    dp = (rw.pFR - p0)/1e6;
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    if rw.showNF
        plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
        plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    end
    axis equal; axis(win); caxis([0 11]); colorbar;
    title(sprintf('\\Deltap [MPa] (max=%.2f)', max(dp)), 'FontSize',8.3);
    if r==4, xlabel('x [m]'); end

    subplot(4,3,(r-1)*3+3);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(rw.SC,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    if rw.showNF
        plot([sNF(1) sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
        plot([2*xc-sNF(1) 2*xc-sNF(3)],[sNF(2) sNF(4)],'w--','LineWidth',0.8);
    end
    axis equal; axis(win); caxis(c3lim); colorbar;
    title(sprintf('%s (max=%.2f)', col3Lbl, max(rw.SC)), 'FontSize',8.3);
    if r==4, xlabel('x [m]'); end
end
colormap(turbo);
end
