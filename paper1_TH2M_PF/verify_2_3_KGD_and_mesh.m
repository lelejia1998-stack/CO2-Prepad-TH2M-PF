%% Verification 2 & 3: KGD Benchmark (using TH2M_solver_v2) + Mesh Convergence
% Ref: Liu et al. (2025) Sec. 4.2 (KGD) & Mesh independence for CO2 Pre-Pad
clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);
addpath(fullfile(outDir, '..', 'stage1'));
addpath(fullfile(outDir, '..', 'stage3'));

%% ---------------- Verification 2: KGD Toughness-Dominated Benchmark -----
kgdFile = fullfile(outDir, 'res_V2_KGD.mat');
if exist(kgdFile, 'file')
    fprintf('Loading cached KGD result: %s\n', kgdFile);
    load(kgdFile, 'P_kgd', 'out_kgd');
else
    fprintf('=== Verification 2: KGD via TH2M_solver_v2 (singlePhase=true) ===\n');
    P_kgd = stage1_params('KGD');
    P_kgd.singlePhase   = true;
    P_kgd.twoPhaseModel = 'RevBC_uniform';
    P_kgd.varMuC        = false;
    P_kgd.anisoPerm     = true;
    P_kgd.spectralU     = true;
    P_kgd.mu_L          = P_kgd.mu_f;
    P_kgd.mu_C          = P_kgd.mu_f;
    P_kgd.c_L           = P_kgd.cf;
    P_kgd.rho_L0        = 1000;
    P_kgd.Tr            = 300;  P_kgd.dT = 0;  P_kgd.beta_s = 0;
    P_kgd.rho_s = 2600; P_kgd.cp_s = 900; P_kgd.cp_L = 4200; P_kgd.cp_C = 2200;
    P_kgd.lam_s = 3;    P_kgd.lam_L = 0.5; P_kgd.lam_C = 0.03;
    P_kgd.pc0   = 0;
    P_kgd.BC    = struct('pb_m',1e3,'pb_f',1e3,'lambda',2,'Smax',1,'Sr',0,'kr_min',1e-6,'C_Land',0,'SL0_ref',1);
    P_kgd.injSchedule = @(t) deal(P_kgd.Q, 0, P_kgd.Tr);
    P_kgd.tList  = [0:0.05:0.1, 0.2:0.2:4.0];
    P_kgd.maxItG = 55;  P_kgd.maxItS = 2;
    P_kgd.tol_d  = 1e-3; P_kgd.tol_u = 1e-3; P_kgd.tol_p = 1e-3; P_kgd.tol_pc = 1e-3; P_kgd.tol_T = 1e-3;

    out_kgd = TH2M_solver_v2(P_kgd);
    save(kgdFile, 'P_kgd', 'out_kgd', '-v7.3');
end

Ep    = P_kgd.E / (1 - P_kgd.nu^2);
t_ana = linspace(0.05, P_kgd.tList(end), 200);
[L_ana, p_ana, w_ana] = kgd_toughness(t_ana, P_kgd.Q, Ep, P_kgd.Gc, P_kgd.crack.a0);
fprintf('KGD t=%.1fs: Num 2L=%.2f m (Ana %.2f m) | Num p=%.3f MPa (Ana %.3f MPa) | Num w=%.3f mm (Ana %.3f mm)\n', ...
    P_kgd.tList(end), out_kgd.hist.L(end), 2*L_ana(end), out_kgd.hist.p_inj(end)/1e6, p_ana(end)/1e6, ...
    out_kgd.hist.w_inj(end)*1e3, w_ana(end)*1e3);

set(0,'DefaultFigureVisible','off');
fig2 = figure('Color','w','Position',[60 60 1250 370]);
subplot(1,3,1); hold on; grid on;
plot(t_ana, p_ana/1e6, 'k-', 'LineWidth', 1.8);
plot(out_kgd.hist.t, out_kgd.hist.p_inj/1e6, 'r--', 'LineWidth', 1.8);
xlabel('t [s]'); ylabel('p_{inj} [MPa]'); title('(a) Injection Pressure');
legend('Analytical (Garagash, 2006)', 'TH^2M-PF v2', 'Location','northeast');

subplot(1,3,2); hold on; grid on;
plot(t_ana, 2*L_ana, 'k-', 'LineWidth', 1.8);
plot(out_kgd.hist.t, out_kgd.hist.L, 'r--', 'LineWidth', 1.8);
xlabel('t [s]'); ylabel('Full Fracture Length 2L [m]'); title('(b) Fracture Length');
legend('Analytical', 'TH^2M-PF v2', 'Location','northwest');

subplot(1,3,3); hold on; grid on;
plot(t_ana, w_ana*1e3, 'k-', 'LineWidth', 1.8);
plot(out_kgd.hist.t, out_kgd.hist.w_inj*1e3, 'r--', 'LineWidth', 1.8);
xlabel('t [s]'); ylabel('Crack Opening w_{inj} [mm]'); title('(c) Crack Opening');
legend('Analytical', 'TH^2M-PF v2', 'Location','southeast');
exportgraphics(fig2, fullfile(outDir, 'fig_V2_KGD.png'), 'Resolution', 300);

%% ---------------- Verification 3: Mesh Convergence Study ----------------
fprintf('\n=== Verification 3: Mesh Independence Study (h = 6, 5, 4 mm) ===\n');
meshFile = fullfile(outDir, 'res_V3_mesh.mat');
h_list = [0.006, 0.005, 0.004];
out_mesh = cell(1,3);
if exist(meshFile, 'file')
    load(meshFile, 'out_mesh');
end
for i = 1:3
    if ~isempty(out_mesh{i}), continue; end
    Pm = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    Pm.mesh.h = h_list(i);
    Pm.ell    = 2 * h_list(i);
    Pm.tList  = [0, 0.5, 1, 2, 4, 8, 12, 16, 20, 21, 22, 24, 26, 28, 30, 35, 40];
    Pm.caseName = sprintf('Mesh_h%.0fmm', h_list(i)*1e3);
    out_mesh{i} = TH2M_solver_v2(Pm);
    save(meshFile, 'h_list', 'out_mesh', '-v7.3');
end

fprintf('\n--- Mesh Convergence Summary (t = 40 s) ---\n');
for i = 1:3
    h = out_mesh{i}.hist;
    fprintf('h=%d mm | nodes=%4d | p_peak=%.2f MPa | L_end=%.3f m | w_max=%.4f mm | Vf_max=%.2f mm^2\n', ...
        round(h_list(i)*1e3), size(out_mesh{i}.M.xy,1), max(h.p_inj)/1e6, h.L(end), ...
        max(h.w_inj)*1e3, max(h.V_frac)*1e6);
end

fig3 = figure('Color','w','Position',[60 60 1150 380]);
cols = {[0.2 0.5 0.85], [0.85 0.2 0.2], [0.1 0.65 0.35]};
lstyles = {'-.', '-', '--'};
lbls = {'Coarse (h = 6 mm, l = 12 mm)', 'Medium (h = 5 mm, l = 10 mm)', 'Fine (h = 4 mm, l = 8 mm)'};

subplot(1,3,1); hold on; grid on;
for i=1:3, plot(out_mesh{i}.hist.t, out_mesh{i}.hist.p_inj/1e6, lstyles{i}, 'Color',cols{i}, 'LineWidth',1.8); end
xline(20,'k:'); xlabel('t [s]'); ylabel('p_{inj} [MPa]'); title('(a) Injection Pressure'); legend(lbls,'Location','southeast','FontSize',8);

subplot(1,3,2); hold on; grid on;
for i=1:3, plot(out_mesh{i}.hist.t, out_mesh{i}.hist.L, lstyles{i}, 'Color',cols{i}, 'LineWidth',1.8); end
xline(20,'k:'); xlabel('t [s]'); ylabel('Full Fracture Length 2L [m]'); title('(b) Fracture Length'); legend(lbls,'Location','northwest','FontSize',8);

subplot(1,3,3); hold on; grid on;
for i=1:3, plot(out_mesh{i}.hist.t, out_mesh{i}.hist.w_inj*1e3, lstyles{i}, 'Color',cols{i}, 'LineWidth',1.8); end
xline(20,'k:'); xlabel('t [s]'); ylabel('Net Crack Opening w_{inj} [mm]'); title('(c) Crack Opening'); legend(lbls,'Location','northwest','FontSize',8);

exportgraphics(fig3, fullfile(outDir, 'fig_V3_MeshConvergence.png'), 'Resolution', 300);
fprintf('Saved fig_V2_KGD.png and fig_V3_MeshConvergence.png\n');
