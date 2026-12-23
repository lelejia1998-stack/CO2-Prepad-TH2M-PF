%% Verification Probe: Mass-Lumped Smooth S_CO2 on 1/2-Symmetric 45-deg NF
% Verifies that CVFE nodal mass lumping + artDiff=1.0 + dt_prepad=2s +
% smooth NF flow band + tight-rock pb_m=0.3 MPa eliminates S_CO2 checkerboard spots
% while preserving full 45-deg NF capture & activation under dSigma = 1 MPa.

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

P = default_NF_params('CO2_prepad', 'DualCap_hyst', 'multi_attr');
P.halfSym   = true;
P.symFactor = 2;
P.Sxx = -21e6;  P.Syy = -20e6;

% Tight-rock capillary contrast (Young-Laplace consistent with Paper 1 Sec. 4.1.2)
P.BC.pb_m   = 0.3e6;         % 0.3 MPa intact tight rock matrix
P.BC.pb_f   = 1.0e3;         % 1 kPa open hydraulic fracture
P.artDiff   = 1.0;           % Full upwind Peclet stabilization
P.lumpMass  = true;          % CVFE nodal mass lumping (eliminates pc checkerboard)

% 45-deg multi-attribute NF crossing y=0 at x=4.07 m
P.NF.segs     = [4.03, -0.04, 4.17, 0.10];
P.NF.Gc_NF    = 3.0;         % Nominal Gc_NF -> AT2 flat-top Gc_eff = 5.6 N/m (~11% of 50 N/m)
P.NF.flatW_Gc = 1.2 * P.ell;
P.NF.halfW_Gc = 1.7 * P.ell;
P.NF.k_NF     = 20 * P.km;   % Cubic-law smeared b0 ~ 12.5 um
P.NF.flatW    = 0.5 * P.ell; % Smooth 45-deg flow band (eliminates Q4 staircase aliasing)
P.NF.halfW    = 1.5 * P.ell;
P.NF.pb_NF    = 2.0e3;       % 2 kPa unpropped natural micro-fracture
P.NF.use_alp  = false;

% 1/2-symmetric graded mesh: 5 mm isotropic square box [4.00, 4.28] x [-0.12, +0.12]
P.mesh = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.28], 'fy',[-0.12 0.12], 'h',0.005, 'r',1.32);
P.ell  = 2 * P.mesh.h;

% Refined pre-pad time steps (dt = 2 s) + main frac up to t = 34 s (capture tip re-initiation)
P.tList      = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
                21, 22, 23, 24, 25, 26, 28, 30, 32, 34];
P.snapTimes  = [20, 26, 34];
P.maxItG     = 20;
P.printEvery = true;
P.caseName   = 'Probe_Half45_Smooth_pb03MPa';

out = TH2M_solver_NF(P);
save(fullfile(nfDir, 'res_probe_half45_smooth.mat'), 'P', 'out', '-v7.3');

% Check smoothness along 45-deg NF centerline at t=20s and t=34s
M = out.M;
diag_s = 0:0.005:0.10;
sc20 = zeros(size(diag_s)); scEnd = sc20;
s20 = out.snap(1);
for k = 1:numel(diag_s)
    [~, id] = min((M.xy(:,1)-(4.07+diag_s(k))).^2 + (M.xy(:,2)-diag_s(k)).^2);
    sc20(k)  = s20.SC(id);
    scEnd(k) = out.SC(id);
end
fprintf('\n=== SMOOTHNESS CHECK ALONG 45-DEG NF (5 mm step) ===\n');
fprintf('SC(t=20s): '); fprintf('%.2f ', sc20);  fprintf('\n');
fprintf('SC(t=34s): '); fprintf('%.2f ', scEnd); fprintf('\n');

nfMask  = (out.phiNF_nod > 0.3) & (abs(M.xy(:,2)) > 0.015);
actPts  = nfMask & (out.d > 0.5);
y_defl  = 0; if any(actPts), y_defl = max(abs(M.xy(actPts, 2))); end
fprintf('p_pk=%.2f MPa | Lx=%.3f m | y_deflect=%.3f m | Ltot=%.3f m | Vf=%.2f mm2\n', ...
    max(out.hist.p_inj)/1e6, out.hist.L_x(end), y_defl, out.hist.L_tot(end), out.hist.V_frac(end)*1e6);

% 2x3 Plot: Row 1 = t=20 s (end of CO2 pre-pad), Row 2 = t=34 s (end of water main frac)
set(0,'DefaultFigureVisible','off');
xc = P.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]];
Fall = [C; C+nn];
win  = [xc-0.30, xc+0.30, -0.14, 0.14];
s = P.NF.segs(1,:);

fig = figure('Color','w','Position',[60 60 1320 680]);
snaps = {s20, out};
tags  = {'Stage 1 End (t = 20 s, CO_2 Pre-Pad)', sprintf('Stage 2 End (t = 34 s, Water Main Frac, L_{tot}=%.2f m)', out.hist.L_tot(end))};
for r = 1:2
    sn = snaps{r};
    % (1) d
    subplot(2,3,(r-1)*3+1);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.85);
    plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.85);
    axis equal; axis(win); caxis([0 1]); colorbar;
    title([tags{r} ' — d'], 'FontSize',9.5); ylabel('y [m]');
    if r==2, xlabel('x [m]'); end
    % (2) dp
    subplot(2,3,(r-1)*3+2);
    dp = (sn.pFR - P.p0)/1e6;
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    axis equal; axis(win); caxis([0 12]); colorbar;
    title(sprintf('\\Deltap [MPa] (max=%.2f)', max(dp)), 'FontSize',9.5);
    if r==2, xlabel('x [m]'); end
    % (3) S_CO2
    subplot(2,3,(r-1)*3+3);
    patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(sn.SC,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
    plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
    axis equal; axis(win); caxis([0 0.95]); colorbar;
    title(sprintf('S_{CO2} (max=%.2f)', max(sn.SC)), 'FontSize',9.5);
    if r==2, xlabel('x [m]'); end
end
colormap(turbo);
sgtitle('Stabilized Mass-Lumped 1/2-Sym 45^\circ NF Probe (p_{b,m}=0.3 MPa, \Delta\sigma=1 MPa)', 'FontWeight','bold');
exportgraphics(fig, fullfile(nfDir, 'fig_probe_half45_smooth.png'), 'Resolution', 300);
fprintf('Saved fig_probe_half45_smooth.png!\n');
