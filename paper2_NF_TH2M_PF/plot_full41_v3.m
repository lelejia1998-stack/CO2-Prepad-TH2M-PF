%% Plotter for V3 Equal-Volume & Equal-Temperature (dT=40 K) 0-40 s Comparison
% Exports:
%   1) fig_full41_v3_curves.png       : 0-40 s p_inj, L_tot, w_inj, V_f
%   2) fig_full41_v3_stages_d.png     : 3 processes x 4 stages (t=20, 28, 34, 40 s) Phase-field d
%   3) fig_full41_v3_stages_dp_SC.png : Stage 1 (t=20 s) & Final (t=40 s) dp & S_CO2

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
A = load(fullfile(p2Dir, 'res_full41_v3_A.mat'));
B = load(fullfile(p2Dir, 'res_full41_v3_B.mat'));

outW = A.outW; outC = A.outC; outP = B.outP;
Pp   = B.Pp;   M    = outP.M; s    = Pp.NF.segs;
outs = {outW, outC, outP};
names = {'Pure Water (0-40 s)', 'Pure SC-CO2 (0-40 s)', 'CO2 Pre-Pad + Water (0-40 s)'};

i20 = find(abs(outP.hist.t - 20) < 1e-6, 1);
dp_pre = max(abs(outC.hist.p_inj(1:i20) - outP.hist.p_inj(1:i20)));
fprintf('Max |p_CO2 - p_Prepad| on shared 0-20 s pre-pad: %.3e Pa\n', dp_pre);

fprintf('\n==========================================================================================================\n');
fprintf('  V3 EQUAL-VOLUME & EQUAL-TEMP (dT=40K) 0-40 s COMPARISON (V_tot = 1.36e-3 m^2, Gc_NF0=20, eta_NF=0.55)\n');
fprintf('==========================================================================================================\n');
fprintf('%-28s | p20(MPa) | p_pk(MPa) | p40(MPa) | t_act | y_NF(m) | L40(m) | Vf40(mm2) | w40(mm)\n', 'Process');
fprintf('----------------------------------------------------------------------------------------------------------\n');
for i = 1:3
    h = outs{i}.hist;
    ia = find(h.L_y_NF > 0.01, 1);
    ta = NaN; if ~isempty(ia), ta = h.t(ia); end
    fprintf('%-28s |   %5.2f  |   %5.2f   |   %5.2f  | %4.1fs |  %.3f  | %.3f  |   %6.2f  | %.4f\n', ...
        names{i}, h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.p_inj(end)/1e6, ta, ...
        max(h.L_y_NF), h.L_tot(end), h.V_frac(end)*1e6, h.w_inj(end)*1e3);
end
fprintf('==========================================================================================================\n');

set(0, 'DefaultFigureVisible', 'off');
cW = [0.15 0.45 0.80]; cC = [0.85 0.35 0.10]; cP = [0.00 0.58 0.35];

%% Fig 1: 4-Panel Curves
fig1 = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
plot(outW.hist.t, outW.hist.p_inj/1e6, '-',  'Color',cW, 'LineWidth',2.0, 'DisplayName','Pure Water (\DeltaT=40 K, V_{tot}=1.36\times10^{-3})');
plot(outC.hist.t, outC.hist.p_inj/1e6, '--', 'Color',cC, 'LineWidth',2.1, 'DisplayName','Pure SC-CO_2 (\DeltaT=40 K, V_{tot}=1.36\times10^{-3})');
plot(outP.hist.t, outP.hist.p_inj/1e6, '-',  'Color',cP, 'LineWidth',2.3, 'DisplayName','CO_2 Pre-Pad + Water (\DeltaT=40 K, V_{tot}=1.36\times10^{-3})');
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Injection Pressure (Unified 0-40 s Schedule)'); xlim([0 40]); ylim([15 29.5]);
legend('Location','southeast','FontSize',7.8);

subplot(2,2,2); hold on; grid on; box on;
plot(outW.hist.t, outW.hist.L_tot, '-',  'Color',cW, 'LineWidth',2.0);
plot(outC.hist.t, outC.hist.L_tot, '--', 'Color',cC, 'LineWidth',2.1);
plot(outP.hist.t, outP.hist.L_tot, '-',  'Color',cP, 'LineWidth',2.3);
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Total Complex Fracture Length'); xlim([16 40]);

subplot(2,2,3); hold on; grid on; box on;
plot(outW.hist.t, outW.hist.w_inj*1e3, '-',  'Color',cW, 'LineWidth',2.0);
plot(outC.hist.t, outC.hist.w_inj*1e3, '--', 'Color',cC, 'LineWidth',2.1);
plot(outP.hist.t, outP.hist.w_inj*1e3, '-',  'Color',cP, 'LineWidth',2.3);
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Wellbore Crack Opening w_{inj} [mm]');
title('(c) Net Crack Opening Evolution'); xlim([16 40]);

subplot(2,2,4); hold on; grid on; box on;
plot(outW.hist.t, outW.hist.V_frac*1e6, '-',  'Color',cW, 'LineWidth',2.0);
plot(outC.hist.t, outC.hist.V_frac*1e6, '--', 'Color',cC, 'LineWidth',2.1);
plot(outP.hist.t, outP.hist.V_frac*1e6, '-',  'Color',cP, 'LineWidth',2.3);
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Fracture Opening Volume (Equal V_{tot} & Equal \DeltaT=40 K)'); xlim([16 40]);

sgtitle('V3 Equal-Volume & Equal-Temperature (\DeltaT=40 K) 0-40 s Comparison on Parallel 45^\circ NF', 'FontWeight','bold');
exportgraphics(fig1, fullfile(p2Dir, 'fig_full41_v3_curves.png'), 'Resolution', 300);

%% Fig 2: 3 Processes x 4 Stages Phase-Field d
win = [3.25 4.75 -0.14 0.14];
stageT = [20, 28, 34, 40];
stageLbl = {'t = 20 s (Stage 1 End)', 't = 28 s (Initiation / NF Contact)', ...
            't = 34 s (NF Interaction)', 't = 40 s (Final Fracture Network)'};
rowLbl = {'Pure Water', 'Pure SC-CO_2', 'CO_2 Pre-Pad'};

fig2 = figure('Color','w','Position',[30 30 1560 820]);
for r = 1:3
    o = outs{r};
    for c = 1:4
        sn = o.snap(find(abs([o.snap.t] - stageT(c)) < 1e-6, 1));
        subplot(3,4,(r-1)*4+c);
        patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',sn.d,'FaceColor','interp','EdgeColor','none'); hold on;
        for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
        axis equal; axis(win); caxis([0 1]);
        if c==4, colorbar; end
        if r==1, title(stageLbl{c}, 'FontSize',9.0); end
        if c==1, ylabel({rowLbl{r}, 'y [m]'}, 'FontWeight','bold'); end
        if r==3, xlabel('x [m]'); end
    end
end
colormap(turbo);
sgtitle('V3 Four-Stage Phase-Field Evolution d(x,y): Pure Water Crossing vs. Pure CO_2 Collapse vs. CO_2 Pre-Pad Complex Extension', 'FontWeight','bold');
exportgraphics(fig2, fullfile(p2Dir, 'fig_full41_v3_stages_d.png'), 'Resolution', 300);

%% Fig 3: Stage 1 (t=20 s) & Final (t=40 s) dp & S_CO2
fig3 = figure('Color','w','Position',[30 30 1560 820]);
colT = {'Stage 1 \Deltap (t=20 s)', 'Stage 1 S_{CO2} (t=20 s)', 'Final \Deltap (t=40 s)', 'Final S_{CO2} (t=40 s)'};
for r = 1:3
    o = outs{r};
    sn20 = o.snap(find(abs([o.snap.t] - 20) < 1e-6, 1));
    sn40 = o.snap(find(abs([o.snap.t] - 40) < 1e-6, 1));
    fields = {(sn20.pFR-Pp.p0)/1e6, sn20.SC, (sn40.pFR-Pp.p0)/1e6, sn40.SC};
    clims  = {[0 11], [0 0.95], [0 11], [0 0.95]};
    for c = 1:4
        subplot(3,4,(r-1)*4+c);
        patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',fields{c},'FaceColor','interp','EdgeColor','none'); hold on;
        for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
        axis equal; axis(win); caxis(clims{c}); colorbar;
        if r==1, title(sprintf('%s (max=%.2f)', colT{c}, max(fields{c})), 'FontSize',8.5);
        else,    title(sprintf('max = %.2f', max(fields{c})), 'FontSize',8.2); end
        if c==1, ylabel({rowLbl{r}, 'y [m]'}, 'FontWeight','bold'); end
        if r==3, xlabel('x [m]'); end
    end
end
colormap(turbo);
sgtitle('V3 Stage-1 (t=20 s) & Final (t=40 s) Pore-Pressure Increment \Deltap and CO_2 Saturation S_{CO2}', 'FontWeight','bold');
exportgraphics(fig3, fullfile(p2Dir, 'fig_full41_v3_stages_dp_SC.png'), 'Resolution', 300);

fprintf('Saved fig_full41_v3_curves.png, fig_full41_v3_stages_d.png, fig_full41_v3_stages_dp_SC.png!\n');
