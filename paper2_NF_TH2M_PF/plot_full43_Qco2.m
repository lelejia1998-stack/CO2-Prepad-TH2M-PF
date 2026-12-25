%% Full-Domain Sec. 4.3 Plotter: Pre-Pad CO2 Injection Rate (Q_CO2 = 0.8, 1.8, 3.5, 5.0e-5 m^2/s)
% Reuses Q_CO2 = 1.8e-5 baseline from res_full41_v3_B.mat!
% Exports: fig_full43_Qco2_curves.png & fig_full43_Qco2_contours.png

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
D08 = load(fullfile(p2Dir, 'res_full43_Qco2_08.mat'));
D18 = load(fullfile(p2Dir, 'res_full41_v3_B.mat'));
D35 = load(fullfile(p2Dir, 'res_full43_Qco2_35.mat'));
D50 = load(fullfile(p2Dir, 'res_full43_Qco2_50.mat'));

outs = {D08.out, D18.outP, D35.out, D50.out};
Qs   = [0.8, 1.8, 3.5, 5.0];
lbls = {'Q_{CO2} = 0.8\times10^{-5} (Weak Sub-Frac)', 'Q_{CO2} = 1.8\times10^{-5} (Base Sub-Frac)', ...
        'Q_{CO2} = 3.5\times10^{-5} (Mod. Pre-Frac)', 'Q_{CO2} = 5.0\times10^{-5} (Strong Pre-Frac)'};
Pp = D18.Pp; M = D18.outP.M; s = Pp.NF.segs;

fprintf('\n====================================================================================================================\n');
fprintf('  SEC 4.3 FULL-DOMAIN PRE-PAD CO2 RATE SENSITIVITY (Stage 2 fixed: 20-40 s @ Q_w=5.0e-5 m^2/s, dT=40 K)\n');
fprintf('====================================================================================================================\n');
fprintf('Q_CO2(e-5) | p20(MPa) | p_pk(MPa) | p40(MPa) | L20(m) | L40(m) | dL_S2(m) | Vf20(mm2) | Vf40(mm2) | w40(mm) | yNF(m)\n');
fprintf('--------------------------------------------------------------------------------------------------------------------\n');
for i = 1:4
    h = outs{i}.hist;
    i20 = find(abs(h.t - 20) < 1e-6, 1);
    fprintf('   %4.1f    |   %5.2f  |   %5.2f   |   %5.2f  | %.3f  | %.3f  |  +%.3f  |   %6.2f  |   %6.2f  | %.4f  | %.3f\n', ...
        Qs(i), h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.p_inj(end)/1e6, ...
        h.L_tot(i20), h.L_tot(end), h.L_tot(end)-h.L_tot(i20), ...
        h.V_frac(i20)*1e6, h.V_frac(end)*1e6, h.w_inj(end)*1e3, max(h.L_y_NF));
end
fprintf('====================================================================================================================\n');

set(0, 'DefaultFigureVisible', 'off');
cols = [0.20 0.55 0.85; 0.00 0.58 0.35; 0.90 0.55 0.05; 0.82 0.18 0.18];

%% Fig 1: 4-Panel Curves
fig1 = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.p_inj/1e6, '-', 'Color',cols(i,:), 'LineWidth',2.1, 'DisplayName',lbls{i}); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Injection Pressure Evolution (0-40 s)'); xlim([0 40]); ylim([15 29.5]);
legend('Location','southeast','FontSize',7.5);

subplot(2,2,2); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.L_tot, '-', 'Color',cols(i,:), 'LineWidth',2.1); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Two-Stage Total Fracture Length'); xlim([0 40]);

subplot(2,2,3); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.w_inj*1e3, '-', 'Color',cols(i,:), 'LineWidth',2.1); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Wellbore Crack Opening w_{inj} [mm]');
title('(c) Net Crack Opening Evolution'); xlim([0 40]);

subplot(2,2,4); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.V_frac*1e6, '-', 'Color',cols(i,:), 'LineWidth',2.1); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Fracture Opening Volume Evolution'); xlim([0 40]);

sgtitle('Effect of Pre-Pad CO_2 Injection Rate Q_{CO2} on Two-Stage Fracturing in Parallel 45^\circ NF', 'FontWeight','bold');
exportgraphics(fig1, fullfile(p2Dir, 'fig_full43_Qco2_curves.png'), 'Resolution', 300);

%% Fig 2: 4 Rates x 3 Fields (Stage-1 d, Stage-1 S_CO2, Final d)
win = [3.25 4.75 -0.14 0.14];
fig2 = figure('Color','w','Position',[30 30 1420 960]);
colT = {'Stage-1 End Phase Field d (t=20 s)', 'Stage-1 End S_{CO2} (t=20 s)', 'Final Phase Field d (t=40 s)'};
for r = 1:4
    o = outs{r};
    sn20 = o.snap(find(abs([o.snap.t] - 20) < 1e-6, 1));
    sn40 = o.snap(find(abs([o.snap.t] - 40) < 1e-6, 1));
    flds = {sn20.d, sn20.SC, sn40.d};
    clms = {[0 1], [0 0.95], [0 1]};
    for c = 1:3
        subplot(4,3,(r-1)*3+c);
        patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',flds{c},'FaceColor','interp','EdgeColor','none'); hold on;
        for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
        axis equal; axis(win); caxis(clms{c}); colorbar;
        if r==1, title(colT{c}, 'FontSize',9.2); end
        if c==1, ylabel({sprintf('Q_{CO2}=%.1f\\times10^{-5}', Qs(r)), 'y [m]'}, 'FontWeight','bold'); end
        if r==4, xlabel('x [m]'); end
    end
end
colormap(turbo);
sgtitle('Two-Stage Fracture Evolution & Pre-Pad CO_2 Infiltration Across Q_{CO2} Regimes', 'FontWeight','bold');
exportgraphics(fig2, fullfile(p2Dir, 'fig_full43_Qco2_contours.png'), 'Resolution', 300);

fprintf('Saved fig_full43_Qco2_curves.png and fig_full43_Qco2_contours.png!\n');
