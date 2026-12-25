%% Full-Domain Sec. 4.4 Plotter: Stage-2 Water Injection Rate (Q_w = 2.5, 5.0, 7.5, 10.0e-5 m^2/s)
% Strictly equal Stage-2 water volume V_w = 1.00e-3 m^2 across all 4 cases!
% Reuses Q_w = 5.0e-5 baseline from res_full41_v3_B.mat!
% Exports: fig_full44_Qwater_curves.png & fig_full44_Qwater_contours.png

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
D25  = load(fullfile(p2Dir, 'res_full44_Qw_25.mat'));
D50  = load(fullfile(p2Dir, 'res_full41_v3_B.mat'));
D75  = load(fullfile(p2Dir, 'res_full44_Qw_75.mat'));
D100 = load(fullfile(p2Dir, 'res_full44_Qw_100.mat'));

outs = {D25.out, D50.outP, D75.out, D100.out};
Qws  = [2.5, 5.0, 7.5, 10.0];
dts  = [40.0, 20.0, 13.33, 10.0];
lbls = {'Q_w = 2.5\times10^{-5} (\Deltat_w=40.0 s)', 'Q_w = 5.0\times10^{-5} (\Deltat_w=20.0 s, Base)', ...
        'Q_w = 7.5\times10^{-5} (\Deltat_w=13.3 s)', 'Q_w = 10.0\times10^{-5} (\Deltat_w=10.0 s)'};
Pp = D50.Pp; M = D50.outP.M; s = Pp.NF.segs;

fprintf('\n==================================================================================================================\n');
fprintf('  SEC 4.4 FULL-DOMAIN STAGE-2 WATER RATE SENSITIVITY (Equal Stage-2 V_w = 1.00e-3 m^2, Pre-pad Q_CO2=1.8e-5)\n');
fprintf('==================================================================================================================\n');
fprintf('Q_w(e-5) | dt_w(s) | p_pk(MPa) | p_end(MPa) | t_act_S2 | y_NF(m) | L_end(m) | Vf_end(mm2) | w_end(mm)\n');
fprintf('------------------------------------------------------------------------------------------------------------------\n');
for i = 1:4
    h = outs{i}.hist;
    ia = find(h.L_y_NF > 0.01, 1);
    ta = NaN; if ~isempty(ia), ta = h.t(ia) - 20.0; end
    fprintf('  %4.1f   |  %5.2f  |   %5.2f   |   %5.2f    |  %5.1fs  |  %.3f  |  %.3f   |   %6.2f    |  %.4f\n', ...
        Qws(i), dts(i), max(h.p_inj)/1e6, h.p_inj(end)/1e6, ta, ...
        max(h.L_y_NF), h.L_tot(end), h.V_frac(end)*1e6, h.w_inj(end)*1e3);
end
fprintf('==================================================================================================================\n');

set(0, 'DefaultFigureVisible', 'off');
cols = [0.20 0.55 0.85; 0.00 0.58 0.35; 0.90 0.55 0.05; 0.82 0.18 0.18];

%% Fig 1: 4-Panel Curves vs Stage-2 Water Volume Fraction V_w / V_w,tot (%)
fig1 = figure('Color','w','Position',[50 50 1160 760]);
for i = 1:4
    h = outs{i}.hist;
    idx2 = h.t >= 20 - 1e-6;
    vPct = 100 * h.V_w_inj(idx2) / max(h.V_w_inj(end), 1e-12);
    subplot(2,2,1); hold on; grid on; box on;
    plot(vPct, h.p_inj(idx2)/1e6, '-', 'Color',cols(i,:), 'LineWidth',2.1, 'DisplayName',lbls{i});
    subplot(2,2,2); hold on; grid on; box on;
    plot(vPct, h.L_tot(idx2), '-', 'Color',cols(i,:), 'LineWidth',2.1);
    subplot(2,2,3); hold on; grid on; box on;
    plot(vPct, h.w_inj(idx2)*1e3, '-', 'Color',cols(i,:), 'LineWidth',2.1);
    subplot(2,2,4); hold on; grid on; box on;
    plot(vPct, h.V_frac(idx2)*1e6, '-', 'Color',cols(i,:), 'LineWidth',2.1);
end
subplot(2,2,1); xlabel('Stage-2 Water Volume Fraction V_w / V_{w,tot} [%]'); ylabel('Injection Pressure p_{inj} [MPa]');
title('(a) Pressure Evolution at Equal Water Volume'); xlim([0 100]); ylim([21 31]); legend('Location','northeast','FontSize',7.5);
subplot(2,2,2); xlabel('Stage-2 Water Volume Fraction V_w / V_{w,tot} [%]'); ylabel('Total Fracture Length L_{tot} [m]');
title('(b) Complex Fracture Length Growth'); xlim([0 100]);
subplot(2,2,3); xlabel('Stage-2 Water Volume Fraction V_w / V_{w,tot} [%]'); ylabel('Wellbore Crack Opening w_{inj} [mm]');
title('(c) Net Crack Opening Evolution'); xlim([0 100]);
subplot(2,2,4); xlabel('Stage-2 Water Volume Fraction V_w / V_{w,tot} [%]'); ylabel('Fracture Opening Volume V_f [mm^2]');
title('(d) Fracture Opening Volume (Equal V_w = 1.0\times10^{-3} m^2)'); xlim([0 100]);

sgtitle('Effect of Subsequent Water Injection Rate Q_w at Equal Water Volume (V_w = 1.0\times10^{-3} m^2)', 'FontWeight','bold');
exportgraphics(fig1, fullfile(p2Dir, 'fig_full44_Qwater_curves.png'), 'Resolution', 300);

%% Fig 2: 4 Rates x 3 Final Fields (d, dp, S_CO2)
win = [3.25 4.75 -0.14 0.14];
fig2 = figure('Color','w','Position',[30 30 1420 960]);
colT = {'Final Phase Field d (100% V_w)', 'Final Pore-Pressure \Deltap [MPa] (100% V_w)', 'Final CO_2 Saturation S_{CO2} (100% V_w)'};
for r = 1:4
    o = outs{r};
    snE = o.snap(end);
    flds = {snE.d, (snE.pFR - Pp.p0)/1e6, snE.SC};
    clms = {[0 1], [0 11], [0 0.85]};
    for c = 1:3
        subplot(4,3,(r-1)*3+c);
        patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',flds{c},'FaceColor','interp','EdgeColor','none'); hold on;
        for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
        axis equal; axis(win); caxis(clms{c}); colorbar;
        if r==1, title(colT{c}, 'FontSize',9.2); end
        if c==1, ylabel({sprintf('Q_w=%.1f\\times10^{-5}', Qws(r)), 'y [m]'}, 'FontWeight','bold'); end
        if r==4, xlabel('x [m]'); end
    end
end
colormap(turbo);
sgtitle('Final Fracture Network, Overpressure, and CO_2 Distribution Across Stage-2 Water Rates Q_w', 'FontWeight','bold');
exportgraphics(fig2, fullfile(p2Dir, 'fig_full44_Qwater_contours.png'), 'Resolution', 300);

fprintf('Saved fig_full44_Qwater_curves.png and fig_full44_Qwater_contours.png!\n');
