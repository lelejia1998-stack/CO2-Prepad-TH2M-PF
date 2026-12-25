%% Quick visual inspection of Probe 2 (and Probe 1 if ready)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
set(0,'DefaultFigureVisible','off');

for pid = [2, 1]
    f = fullfile(p2Dir, sprintf('res_probe_regime_%d.mat', pid));
    if ~exist(f, 'file'), continue; end
    D = load(f);
    outs = {D.outW, D.outC, D.outP};
    nms  = {'Pure Water', 'Pure SC-CO_2', 'CO_2 Pre-Pad'};
    M = D.outP.M; s = D.Pp.NF.segs;
    cW=[0.15 0.45 0.80]; cC=[0.85 0.35 0.10]; cP=[0.00 0.58 0.35];

    fig = figure('Color','w','Position',[40 40 1420 820]);
    subplot(2,4,1); hold on; grid on; box on;
    plot(D.outW.hist.t, D.outW.hist.p_inj/1e6, '-','Color',cW,'LineWidth',2);
    plot(D.outC.hist.t, D.outC.hist.p_inj/1e6, '--','Color',cC,'LineWidth',2);
    plot(D.outP.hist.t, D.outP.hist.p_inj/1e6, '-','Color',cP,'LineWidth',2.2);
    xline(20,'k:'); title('p_{inj} [MPa]'); legend(nms,'Location','southwest','FontSize',7);

    subplot(2,4,2); hold on; grid on; box on;
    plot(D.outW.hist.t, D.outW.hist.L_tot, '-','Color',cW,'LineWidth',2);
    plot(D.outC.hist.t, D.outC.hist.L_tot, '--','Color',cC,'LineWidth',2);
    plot(D.outP.hist.t, D.outP.hist.L_tot, '-','Color',cP,'LineWidth',2.2);
    xline(20,'k:'); title('L_{tot} [m]');

    subplot(2,4,3); hold on; grid on; box on;
    plot(D.outW.hist.t, D.outW.hist.w_inj*1e3, '-','Color',cW,'LineWidth',2);
    plot(D.outC.hist.t, D.outC.hist.w_inj*1e3, '--','Color',cC,'LineWidth',2);
    plot(D.outP.hist.t, D.outP.hist.w_inj*1e3, '-','Color',cP,'LineWidth',2.2);
    xline(20,'k:'); title('w_{inj} [mm]');

    subplot(2,4,4); hold on; grid on; box on;
    plot(D.outW.hist.t, D.outW.hist.V_frac*1e6, '-','Color',cW,'LineWidth',2);
    plot(D.outC.hist.t, D.outC.hist.V_frac*1e6, '--','Color',cC,'LineWidth',2);
    plot(D.outP.hist.t, D.outP.hist.V_frac*1e6, '-','Color',cP,'LineWidth',2.2);
    xline(20,'k:'); title('V_f [mm^2]');

    win = [3.45 4.55 -0.15 0.15];
    for i=1:3
        subplot(2,4,4+i);
        patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',outs{i}.d,'FaceColor','interp','EdgeColor','none'); hold on;
        for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
        axis equal; axis(win); caxis([0 1]); title(sprintf('%s d (t=40s)', nms{i}));
    end
    subplot(2,4,8);
    sn20 = D.outP.snap(1);
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',sn20.SC,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.8); end
    axis equal; axis(win); caxis([0 1]); colorbar; title(sprintf('Pre-Pad S_{CO2} (t=20s, max=%.2f)', max(sn20.SC)));
    colormap(turbo);
    sgtitle(sprintf('Physics Probe %d (km=%.1e, mu_w=%.1f mPa.s, Gc_{NF}=%.0f, dT=40K both)', ...
        pid, D.Pp.km, D.Pp.mu_L*1e3, D.Pp.NF.Gc_NF), 'FontWeight','bold');
    exportgraphics(fig, fullfile(p2Dir, sprintf('fig_probe_regime_%d.png', pid)), 'Resolution', 250);
    fprintf('Exported fig_probe_regime_%d.png\n', pid);
end
