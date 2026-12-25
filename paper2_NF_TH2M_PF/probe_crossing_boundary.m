%% Fast Crossing-vs-Deflection Boundary Probe (Pure Water, ~3 min per case)
% Maps exact (dSigma, Gc_NF, angle) threshold where Pure Water CROSSES the NF
% instead of deflecting, so we can immediately test CO2 Pre-Pad right at the
% bifurcation boundary where Water crosses while CO2 activates/deflects!

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

configs = {
    struct('tag','W_45deg_dS3_Gc5',  'Sxx',-23e6, 'Gc', 5.0, 'seg',[4.03,-0.04, 4.17, 0.10]), ...
    struct('tag','W_45deg_dS3_Gc10', 'Sxx',-23e6, 'Gc',10.0, 'seg',[4.03,-0.04, 4.17, 0.10]), ...
    struct('tag','W_45deg_dS3_Gc15', 'Sxx',-23e6, 'Gc',15.0, 'seg',[4.03,-0.04, 4.17, 0.10]), ...
    struct('tag','W_60deg_dS3_Gc10', 'Sxx',-23e6, 'Gc',10.0, 'seg',[4.047,-0.04, 4.128, 0.10])
};

set(0,'DefaultFigureVisible','off');
fig = figure('Color','w','Position',[60 60 1320 640]);
res = struct();

fprintf('\n=== PURE WATER CROSSING-VS-DEFLECTION PROBE (dSigma = 3 MPa, 16 s @ 3e-5) ===\n');
for i = 1:numel(configs)
    cfg = configs{i};
    P = default_paper2_NF_params('Water_only', 'multi_attr');
    P.t_switch    = 0;
    P.injSchedule = @(t) deal(P.Q_water, 0, P.T_water);
    P.tList       = [0, 0.5, 1, 2, 3, 4, 6, 8, 10, 12, 14, 16];
    P.snapTimes   = [16];
    P.Sxx         = cfg.Sxx;
    P.NF.segs     = cfg.seg;
    P.NF.Gc_NF    = cfg.Gc;
    P.NF.k_NF     = 50 * P.km;
    P.printEvery  = false;
    P.caseName    = cfg.tag;

    out = TH2M_solver_NF(P);
    M = out.M;
    % Classify morphology: check max x along |y|<=0.025 (crossing) vs max y on NF (deflection)
    mCross = (out.d > 0.5) & (abs(M.xy(:,2)) <= 0.025);
    x_cross = max(M.xy(mCross, 1));
    mNF    = (out.phiNF_nod > 0.3) & (abs(M.xy(:,2)) > 0.020) & (out.d > 0.5);
    y_defl = 0; if any(mNF), y_defl = max(abs(M.xy(mNF, 2))); end
    if x_cross > 4.12 && y_defl < 0.03
        modeStr = 'CROSSING';
    elseif x_cross > 4.12 && y_defl >= 0.03
        modeStr = 'CROSS+DEFLECT';
    elseif y_defl >= 0.05
        modeStr = 'DEFLECTION';
    else
        modeStr = 'OFFSET/ARREST';
    end
    fprintf('%-18s | p_pk=%.2f MPa | x_cross=%.3f m | y_defl=%.3f m | Ltot=%.3f m | MODE = %s\n', ...
        cfg.tag, max(out.hist.p_inj)/1e6, x_cross, y_defl, out.hist.L_tot(end), modeStr);

    res.(cfg.tag) = struct('P',P,'out',out,'mode',modeStr,'x_cross',x_cross,'y_defl',y_defl);

    % Plot mirrored d
    xc = P.crack.xc; nn = size(M.xy,1); C = M.conn;
    Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]]; Fall = [C; C+nn];
    s = cfg.seg;
    subplot(2,2,i);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)],[s(2) s(4)],'w--','LineWidth',0.9);
    plot([2*xc-s(1) 2*xc-s(3)],[s(2) s(4)],'w--','LineWidth',0.9);
    axis equal; axis([xc-0.36, xc+0.36, -0.11, 0.14]); caxis([0 1]); colorbar;
    title(sprintf('%s -> %s (x_{cr}=%.2f, y_{nf}=%.2f)', strrep(cfg.tag,'_',' '), modeStr, x_cross, y_defl), 'FontSize',9.5);
    xlabel('x [m]'); ylabel('y [m]');
end
colormap(turbo);
sgtitle('Pure Water Crossing vs. Deflection Boundary Probe (\Delta\sigma = 3 MPa)', 'FontWeight','bold');
exportgraphics(fig, fullfile(p2Dir, 'fig_probe_water_boundary.png'), 'Resolution', 250);
save(fullfile(p2Dir, 'res_probe_water_boundary.mat'), 'res', '-v7.3');
fprintf('Saved fig_probe_water_boundary.png!\n');
