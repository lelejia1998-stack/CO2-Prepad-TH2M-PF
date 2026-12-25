%% Full-Domain Sec. 4.2 Plotter: Pre-Pad CO2 Temperature Sensitivity (dT_CO2 = 0, 20, 40, 60 K)
% Reuses dT_CO2 = 40 K baseline directly from res_full41_v3_B.mat!
% Exports:
%   1) fig_full42_dT_curves.png   : 4-panel 0-40 s curves (p_inj, L_tot, w_inj, V_f)
%   2) fig_full42_dT_contours.png : 4 temperatures x 3 fields (final d, Stage-1 T, final dp)

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
D0  = load(fullfile(p2Dir, 'res_full42_dT0.mat'));
D20 = load(fullfile(p2Dir, 'res_full42_dT20.mat'));
D40 = load(fullfile(p2Dir, 'res_full41_v3_B.mat'));
D60 = load(fullfile(p2Dir, 'res_full42_dT60.mat'));

outs = {D0.out, D20.out, D40.outP, D60.out};
dTs  = [0, 20, 40, 60];
lbls = {'\DeltaT_{CO2} = 0 K (353.15 K)', '\DeltaT_{CO2} = 20 K (333.15 K)', ...
        '\DeltaT_{CO2} = 40 K (313.15 K, Base)', '\DeltaT_{CO2} = 60 K (293.15 K)'};
Pp = D40.Pp; M = D40.outP.M; s = Pp.NF.segs;

fprintf('\n========================================================================================================\n');
fprintf('  SEC 4.2 FULL-DOMAIN PRE-PAD CO2 TEMPERATURE SENSITIVITY (T_r=353.15 K, T_water=313.15 K fixed)\n');
fprintf('========================================================================================================\n');
fprintf('dT_CO2(K) | T_CO2(K) | p20(MPa) | p_pk(MPa) | p40(MPa) | t_act | y_NF(m) | L40(m) | Vf40(mm2) | w40(mm)\n');
fprintf('--------------------------------------------------------------------------------------------------------\n');
for i = 1:4
    h = outs{i}.hist;
    i20 = find(abs(h.t - 20) < 1e-6, 1);
    ia  = find(h.L_y_NF > 0.01, 1);
    ta  = NaN; if ~isempty(ia), ta = h.t(ia); end
    fprintf('   %2d     |  %6.2f  |   %5.2f  |   %5.2f   |   %5.2f  | %4.1fs |  %.3f  | %.3f  |   %6.2f  | %.4f\n', ...
        dTs(i), Pp.Tr - dTs(i), h.p_inj(i20)/1e6, max(h.p_inj)/1e6, h.p_inj(end)/1e6, ...
        ta, max(h.L_y_NF), h.L_tot(end), h.V_frac(end)*1e6, h.w_inj(end)*1e3);
end
fprintf('========================================================================================================\n');

set(0, 'DefaultFigureVisible', 'off');
cols = [0.85 0.30 0.15; 0.90 0.62 0.00; 0.00 0.58 0.35; 0.10 0.38 0.78];

%% Fig 1: 4-Panel Curves
fig1 = figure('Color','w','Position',[50 50 1160 760]);
subplot(2,2,1); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.p_inj/1e6, '-', 'Color',cols(i,:), 'LineWidth',2.1, 'DisplayName',lbls{i}); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Injection Pressure Evolution'); xlim([0 40]); ylim([15 29.5]);
legend('Location','southeast','FontSize',7.8);

subplot(2,2,2); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.L_tot, '-', 'Color',cols(i,:), 'LineWidth',2.1); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Total Complex Fracture Length'); xlim([18 40]);

subplot(2,2,3); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.w_inj*1e3, '-', 'Color',cols(i,:), 'LineWidth',2.1); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Wellbore Crack Opening w_{inj} [mm]');
title('(c) Wellbore Net Crack Opening'); xlim([18 40]);

subplot(2,2,4); hold on; grid on; box on;
for i=1:4, plot(outs{i}.hist.t, outs{i}.hist.V_frac*1e6, '-', 'Color',cols(i,:), 'LineWidth',2.1); end
xline(20,'k:','LineWidth',1.1,'HandleVisibility','off');
xlabel('Total Time t [s]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Fracture Opening Volume'); xlim([18 40]);

sgtitle('Effect of Pre-Pad CO_2 Injection Temperature \DeltaT_{CO2} on Full-Domain Parallel 45^\circ NF Fracturing', 'FontWeight','bold');
exportgraphics(fig1, fullfile(p2Dir, 'fig_full42_dT_curves.png'), 'Resolution', 300);

%% Fig 2: 4 Temperatures x 3 Fields (Final d, Stage-1 T, Final dp)
win = [3.25 4.75 -0.14 0.14];
fig2 = figure('Color','w','Position',[30 30 1420 960]);
colT = {'Final Phase Field d (t=40 s)', 'Stage-1 End Temperature T [K] (t=20 s)', 'Final Pore-Pressure \Deltap [MPa] (t=40 s)'};
for r = 1:4
    o = outs{r};
    sn20 = o.snap(find(abs([o.snap.t] - 20) < 1e-6, 1));
    sn40 = o.snap(find(abs([o.snap.t] - 40) < 1e-6, 1));
    flds = {sn40.d, sn20.T, (sn40.pFR - Pp.p0)/1e6};
    clms = {[0 1], [293 354], [0 10]};
    for c = 1:3
        subplot(4,3,(r-1)*3+c);
        patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',flds{c},'FaceColor','interp','EdgeColor','none'); hold on;
        for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
        axis equal; axis(win); caxis(clms{c}); colorbar;
        if r==1, title(colT{c}, 'FontSize',9.2); end
        if c==1, ylabel({sprintf('\\DeltaT = %d K', dTs(r)), 'y [m]'}, 'FontWeight','bold'); end
        if r==4, xlabel('x [m]'); end
    end
end
colormap(turbo);
sgtitle('Pre-Pad CO_2 Temperature Effect on Fracture Morphology, Stage-1 Cooling Zone, and Final Overpressure', 'FontWeight','bold');
exportgraphics(fig2, fullfile(p2Dir, 'fig_full42_dT_contours.png'), 'Resolution', 300);

fprintf('Saved fig_full42_dT_curves.png and fig_full42_dT_contours.png!\n');
