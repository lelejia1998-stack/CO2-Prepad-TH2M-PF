%% Quick Single-Case Probe: Test Vertical NF Mechanical Activation under dSigma = 1 MPa
% Keeps original stress contrast Sxx = -21 MPa, Syy = -20 MPa (NO stress change!).
% Lowers NF toughness Gc_NF = 3.0 N/m (threshold Gc/(2*ell)=150 J/m^3 < tensile energy ~400 J/m^3)
% and uses moderate NF perm k_NF = 20*km at x_NF = 4.08 m so NF pressurizes & cracks mechanically!

clear; close all; clc;
nfDir = fileparts(mfilename('fullpath'));
addpath(nfDir);

P = default_NF_params('CO2_prepad', 'DualCap_hyst', 'multi_attr');
P.Sxx = -21e6;  P.Syy = -20e6;            % KEEP dSigma = 1 MPa unchanged!
P.NF.segs   = [4.08, 0.00, 4.08, 0.14];   % vertical NF at x = 4.08 m (0.06 m ahead of initial tip)
P.NF.Gc_NF  = 3.0;                        % weak cemented NF toughness (6% of rock)
P.NF.k_NF   = 20 * P.km;                  % moderate NF perm (channels CO2 without total bleed-off)
P.NF.alp_NF = 0.98;                       % high Biot coeff on weak plane
P.NF.pb_NF  = 2e3;

% Compact isotropic fine box covering [4.00, 4.25] x [0, 0.16] (~4100 nodes, fast!)
P.mesh = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.25], 'fy',[0 0.16], 'h',0.005, 'r',1.24);
P.ell  = 2 * P.mesh.h;

% Run through Stage 1 (0..20 s) + first 12 s of Stage 2 water (20..32 s) to verify branching fast
P.tList     = [0, 0.5, 1, 2, 5, 10, 15, 20, 20.5, 21, 22, 24, 26, 28, 30, 32];
P.snapTimes = [20, 24, 32];
P.caseName  = 'Probe_NF_Gc3_dSig1';

out = TH2M_solver_NF(P);
save(fullfile(nfDir, 'res_probe_NF.mat'), 'P', 'out', '-v7.3');

fprintf('\n=== PROBE RESULT (dSigma=1 MPa, Gc_NF=3 N/m, k_NF=20*km) ===\n');
fprintf('p_pk=%.2f MPa | Lx=%.3f m | Ly_NF=%.3f m | Ltot=%.3f m | max(d on NF y>0.03)=%.3f\n', ...
    max(out.hist.p_inj)/1e6, out.hist.L_x(end), out.hist.L_y_NF(end), out.hist.L_tot(end), ...
    max(out.d((out.phiNF_nod > 0.5) & (out.M.xy(:,2) > 0.03))));

% Quick 2D plot
set(0,'DefaultFigureVisible','off');
M = out.M; xc = P.crack.xc; nn = size(M.xy,1); C = M.conn;
Vall = [M.xy; [2*xc-M.xy(:,1), M.xy(:,2)]; [M.xy(:,1), -M.xy(:,2)]; [2*xc-M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];
win  = [xc-0.30, xc+0.30, -0.18, 0.18];
xNF  = P.NF.segs(1,1); yNF = P.NF.segs(1,4);

fig = figure('Color','w','Position',[60 60 1280 420]);
subplot(1,3,1);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.d,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.9); plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.9);
axis equal; axis(win); caxis([0 1]); colorbar;
title(sprintf('Phase-field d (t=32s)\nL_x=%.2f, L_{y,NF}=%.2f m', out.hist.L_x(end), out.hist.L_y_NF(end)));
xlabel('x [m]'); ylabel('y [m]');

subplot(1,3,2);
dp = (out.pFR - P.p0)/1e6;
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dp,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8); plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
axis equal; axis(win); caxis([0 11]); colorbar;
title(sprintf('\\Deltap [MPa] (max=%.2f)', max(dp)));
xlabel('x [m]');

subplot(1,3,3);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.SC,4,1),'FaceColor','interp','EdgeColor','none'); hold on;
plot([xNF xNF],[-yNF yNF],'w--','LineWidth',0.8); plot([2*xc-xNF 2*xc-xNF],[-yNF yNF],'w--','LineWidth',0.8);
axis equal; axis(win); caxis([0 0.85]); colorbar;
title('CO_2 Saturation S_{CO2}');
xlabel('x [m]');
colormap(jet);
exportgraphics(fig, fullfile(nfDir, 'fig_probe_NF.png'), 'Resolution', 300);
fprintf('Saved fig_probe_NF.png!\n');
