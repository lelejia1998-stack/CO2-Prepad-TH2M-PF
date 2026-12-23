%% Quick Single-Case Probe: 1/2-Symmetric 45-deg Natural Fracture (dSigma = 1 MPa)
% Domain: x in [4, 8], y in [-2, +2] (left-right mirror across x = 4 ONLY; NO y=0 symmetry lock!)
% Full mirrored domain has symmetric chevron pair (\ --- /) at 45 deg.
% Parameters:
%   - dSigma = 1 MPa (Sxx = -21 MPa, Syy = -20 MPa) unchanged
%   - 45-deg weak interface: (4.03, -0.04) -> (4.17, +0.10) crossing y=0 at x=4.07 m
%   - Gc_NF = 5.0 N/m (Liu Fig. 18b), k_NF = 20*km, pb_NF = 2 kPa, alpha_m = 0.6

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

P = default_NF_params('CO2_prepad', 'DualCap_hyst', 'multi_attr');
P.halfSym   = true;
P.symFactor = 2;
P.Sxx = -21e6;  P.Syy = -20e6;
P.NF.segs     = [4.03, -0.04, 4.17, 0.10];
P.NF.Gc_NF    = 3.0;          % Nominal Gc_NF; with flat-top [0,1.2*ell]->1.7*ell, AT2 Gc_eff = 5.6 N/m (~11% of 50 N/m)
P.NF.flatW_Gc = 1.2 * P.ell;  % Phase-field support compensation (Hansen-Doerr et al. 2019)
P.NF.halfW_Gc = 1.7 * P.ell;
P.NF.k_NF     = 20 * P.km;
P.NF.pb_NF    = 2e3;
P.NF.use_alp  = false;

% Compact 1/2-symmetric mesh: fine 5 mm square box [4.00, 4.22] x [-0.11, +0.11] (~5000 nodes, y-symmetric)
P.mesh = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.22], 'fy',[-0.11 0.11], 'h',0.005, 'r',1.32);
P.ell  = 2 * P.mesh.h;

P.tList      = [0, 1, 5, 10, 15, 20, 21, 22, 23, 24, 25, 26, 28];
P.snapTimes  = [20, 24, 28];
P.maxItG     = 20;
P.printEvery = true;
P.caseName   = 'Probe_Half45_FT_GcEff5p6_dSig1';

out = TH2M_solver_NF(P);
save(fullfile(nfDir, 'res_probe_half45_ft.mat'), 'P', 'out', '-v7.3');

nfMask  = (out.phiNF_nod > 0.3) & (abs(out.M.xy(:,2)) > 0.015);
dNF_max = max(out.d(nfMask));
actPts  = nfMask & (out.d > 0.5);
if any(actPts)
    y_deflect = max(abs(out.M.xy(actPts, 2)));
else
    y_deflect = 0;
end
fprintf('\n=== 1/2-SYMMETRIC 45-DEG FLAT-TOP PROBE RESULT (dSigma=1 MPa, Gc_eff=5.6 N/m) ===\n');
fprintf('p_pk=%.2f MPa | Lx=%.3f m | y_deflect=%.3f m | Ltot=%.3f m | max(d on NF |y|>0.015)=%.3f\n', ...
    max(out.hist.p_inj)/1e6, out.hist.L_x(end), y_deflect, out.hist.L_tot(end), dNF_max);

% 2D Mirrored Full-Domain Plot (mirror ONLY across x = 4!)
set(0,'DefaultFigureVisible','off');
M = out.M; xc = P.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]];
Fall = [C; C+nn];
win  = [xc-0.30, xc+0.30, -0.14, 0.14];
s = P.NF.segs(1,:);

fig = figure('Color','w','Position',[60 60 1320 420]);
subplot(1,3,1);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.d,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.9);
plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.9);
axis equal; axis(win); caxis([0 1]); colorbar;
title(sprintf('Phase-field d (t=28 s)\ny_{deflect}=%.3f m, L_{tot}=%.3f m', y_deflect, out.hist.L_tot(end)));
xlabel('x [m]'); ylabel('y [m]');

subplot(1,3,2);
dp = (out.pFR - P.p0)/1e6;
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
axis equal; axis(win); caxis([0 11]); colorbar;
title(sprintf('\\Deltap = p_{FR}-p_0 [MPa] (max=%.2f)', max(dp)));
xlabel('x [m]');

subplot(1,3,3);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.SC,2,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot([s(1) s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
plot([2*xc-s(1) 2*xc-s(3)], [s(2) s(4)], 'w--', 'LineWidth',0.8);
axis equal; axis(win); caxis([0 0.85]); colorbar;
title('CO_2 Saturation S_{CO2}');
xlabel('x [m]');
colormap(jet);
sgtitle('1/2-Symmetric 45^\circ Natural Fracture Probe (d\sigma = 1 MPa, Flat-Top G_{c,eff} = 5.6 N/m)', 'FontWeight','bold');
exportgraphics(fig, fullfile(nfDir, 'fig_probe_half45_ft.png'), 'Resolution', 300);
fprintf('Saved fig_probe_half45_ft.png!\n');
