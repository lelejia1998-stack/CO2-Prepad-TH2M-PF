%% Ultra-fast (~5 min) Pure Water crossing check on publication h=8mm full-domain mesh
% Tests Gc_NF0 = 18 N/m vs 22 N/m (km=1.3e-15, mu_w=1.0mPa.s, k_NF=100*km, dT=40K)
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q1 = 1.5e-5; Q2 = 4.2e-5; tsw = 20.0;
tL = [0, 2, 5, 10, 15, 20, 21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];

P0 = default_paper2_NF_params('Water_only', 'multi_attr');
P0.fullDomain  = true;  P0.halfSym = false;  P0.symFactor = 1;
P0.mesh        = struct('x',[0 8], 'y',[-2 2], 'fx',[3.40 4.60], 'fy',[-0.12 0.12], 'h',0.008, 'r',1.38);
P0.ell         = 2 * P0.mesh.h;  % 0.016 m
P0.crack       = struct('xc',4.0, 'a0',0.024);
P0.inj         = [4.0, 0.0];
P0.Sxx         = -23e6; P0.Syy = -20e6;
P0.km          = 1.3e-15;
P0.mu_L        = 1.0e-3;
P0.T_co2       = P0.Tr - 40;
P0.T_water     = P0.Tr - 40;
P0.NF.segs     = [4.03, -0.04, 4.17,  0.10; ...
                  3.97,  0.04, 3.83, -0.10];
P0.NF.flatW_Gc = 1.1 * P0.ell;
P0.NF.halfW_Gc = 1.6 * P0.ell;
P0.NF.k_NF     = 100 * P0.km;
P0.NF.flatW    = 0.5 * P0.ell;
P0.NF.halfW    = 1.5 * P0.ell;
P0.t_switch    = tsw; P0.Q_co2 = Q1; P0.Q_water = Q2;
P0.tList       = tL;  P0.snapTimes = [20, 40]; P0.printEvery = false;
P0.singlePhase = true;
P0.injSchedule = @(t) deal(Q1*(t<=tsw+1e-12)+Q2*(t>tsw+1e-12), 0, P0.T_water);

P18 = P0; P18.NF.Gc_NF = 18.0; P18.caseName = 'Water_GcNF18'; out18 = TH2M_solver_NF(P18);
P22 = P0; P22.NF.Gc_NF = 22.0; P22.caseName = 'Water_GcNF22'; out22 = TH2M_solver_NF(P22);

save(fullfile(p2Dir, 'res_water_crossing_check.mat'), 'P18','out18','P22','out22','-v7.3');

set(0,'DefaultFigureVisible','off');
fig = figure('Color','w','Position',[50 50 1100 380]);
M = out18.M; s = P18.NF.segs; win = [3.40 4.60 -0.13 0.13];
outs = {out18, out22}; gcs = [18, 22];
for i=1:2
    h = outs{i}.hist;
    fprintf('Water Gc_NF=%2d | p20=%5.2f | ppk=%5.2f | p40=%5.2f | Lx=%.3f | yNF=%.3f | L40=%.3f | Vf=%5.2f | w=%.4f\n', ...
        gcs(i), h.p_inj(6)/1e6, max(h.p_inj)/1e6, h.p_inj(end)/1e6, h.L_x(end), max(h.L_y_NF), h.L_tot(end), h.V_frac(end)*1e6, h.w_inj(end)*1e3);
    subplot(1,2,i);
    patch('Faces',M.conn,'Vertices',M.xy,'FaceVertexCData',outs{i}.d,'FaceColor','interp','EdgeColor','none'); hold on;
    for j=1:2, plot([s(j,1) s(j,3)],[s(j,2) s(j,4)],'w--','LineWidth',0.9); end
    axis equal; axis(win); caxis([0 1]); colorbar;
    title(sprintf('Pure Water G_{c,NF}=%d N/m (y_{NF}=%.3f, L=%.2f)', gcs(i), max(h.L_y_NF), h.L_tot(end)));
end
colormap(turbo);
exportgraphics(fig, fullfile(p2Dir, 'fig_water_crossing_check.png'), 'Resolution', 250);
fprintf('Done!\n');
