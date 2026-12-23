%% Quick Single-Case Probe: 1/4-Symmetric 45-deg Conjugate Natural Fracture (dSigma = 1 MPa)
% Geometry (1/4 domain [4,8]x[0,2], mirrored to [0,8]x[-2,2] as symmetric conjugate >---< NFs):
%   - Main horizontal crack: [4.00, 4.02] x {0}
%   - 45-deg NF segment in 1/4 domain: (4.06, 0.00) -> (4.18, 0.12) (length 0.170 m per wing)
% Parameters:
%   - Keeps dSigma = 1 MPa (Sxx = -21 MPa, Syy = -20 MPa) unchanged
%   - Gc_NF = 5.0 N/m (Liu 2025 Fig. 18b), k_NF = 20*km, pb_NF = 2 kPa, alpha_m = 0.6 (full hyd driving)

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

P = default_NF_params('CO2_prepad', 'DualCap_hyst', 'multi_attr');
P.Sxx = -21e6;  P.Syy = -20e6;               % KEEP dSigma = 1 MPa unchanged
P.NF.segs    = [4.06, 0.00, 4.18, 0.12];     % 45-deg inclined conjugate NF
P.NF.Gc_NF   = 5.0;                          % weak interface toughness (Liu Fig. 18b)
P.NF.k_NF    = 20 * P.km;                    % tangential NF permeability enhancement
P.NF.pb_NF   = 2e3;                          % reduced NF capillary threshold
P.NF.use_alp = false;                        % keep alpha_m=0.6 so (1-alpha_m)*p*trE stays full!

% Compact isotropic 5 mm square mesh over [4.00, 4.25] x [0, 0.16] (~3975 nodes)
P.mesh = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.25], 'fy',[0 0.16], 'h',0.005, 'r',1.24);
P.ell  = 2 * P.mesh.h;

P.tList     = [0, 0.5, 1, 2, 5, 10, 15, 20, 20.5, 21, 22, 24, 26, 28, 30, 32];
P.snapTimes = [20, 24, 32];
P.caseName  = 'Probe_NF45_Gc5_dSig1';

out = TH2M_solver_NF(P);
save(fullfile(nfDir, 'res_probe_NF45.mat'), 'P', 'out', '-v7.3');

nfMask = (out.phiNF_nod > 0.5) & (out.M.xy(:,2) > 0.025);
dNF_max = max(out.d(nfMask));
actPts  = nfMask & (out.d > 0.5);
if any(actPts)
    L_branch = max(sqrt((out.M.xy(actPts,1)-4.06).^2 + out.M.xy(actPts,2).^2));
else
    L_branch = 0;
end
fprintf('\n=== 45-DEG PROBE RESULT (dSigma=1 MPa, Gc_NF=5 N/m, k_NF=20*km) ===\n');
fprintf('p_pk=%.2f MPa | Lx=%.3f m | BranchLen(1 wing)=%.3f m | Ltot=%.3f m | max(d on NF y>0.025)=%.3f\n', ...
    max(out.hist.p_inj)/1e6, out.hist.L_x(end), L_branch, out.hist.L_tot(end), dNF_max);

% 2D Mirrored Full-Domain Plot
set(0,'DefaultFigureVisible','off');
M = out.M; xc = P.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
win  = [xc-0.30, xc+0.30, -0.17, 0.17];
s = P.NF.segs(1,:);

fig = figure('Color','w','Position',[60 60 1320 420]);
subplot(1,3,1);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot_nf_mirrors(s, xc, 'w--', 0.9);
axis equal; axis(win); caxis([0 1]); colorbar;
title(sprintf('Phase-field d (t=32 s)\nL_{branch}=%.3f m, L_{tot}=%.3f m', L_branch, out.hist.L_tot(end)));
xlabel('x [m]'); ylabel('y [m]');

subplot(1,3,2);
dp = (out.pFR - P.p0)/1e6;
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot_nf_mirrors(s, xc, 'w--', 0.8);
axis equal; axis(win); caxis([0 11]); colorbar;
title(sprintf('\\Deltap = p_{FR}-p_0 [MPa] (max=%.2f)', max(dp)));
xlabel('x [m]');

subplot(1,3,3);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.SC,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot_nf_mirrors(s, xc, 'w--', 0.8);
axis equal; axis(win); caxis([0 0.85]); colorbar;
title('CO_2 Saturation S_{CO2}');
xlabel('x [m]');
colormap(jet);
sgtitle('1/4-Symmetric 45^\circ Conjugate Natural Fracture Probe (d\sigma = 1 MPa, G_{c,NF} = 5 N/m)', 'FontWeight','bold');
exportgraphics(fig, fullfile(nfDir, 'fig_probe_NF45.png'), 'Resolution', 300);
fprintf('Saved fig_probe_NF45.png!\n');

function plot_nf_mirrors(s, xc, fmt, lw)
x1=s(1); y1=s(2); x2=s(3); y2=s(4);
plot([x1 x2], [y1 y2], fmt, 'LineWidth',lw);
plot([x1 x2], [-y1 -y2], fmt, 'LineWidth',lw);
plot([2*xc-x1 2*xc-x2], [y1 y2], fmt, 'LineWidth',lw);
plot([2*xc-x1 2*xc-x2], [-y1 -y2], fmt, 'LineWidth',lw);
end
