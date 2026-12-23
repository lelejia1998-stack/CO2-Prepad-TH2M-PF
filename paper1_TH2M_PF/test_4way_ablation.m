%% Fast 4-Way Ablation Test:
%   M0: Single-Phase THM Pre-Pad (Gap 1: no two-phase rel-perm / capillary effects)
%   M1: Uniform Reversible BC (Gap 2: Liu 2025, realistic tight-rock pb_m = 0.3 MPa)
%   M2: Dual-Regime Matrix-Fracture Capillary/Rel-Perm (pb_m = 0.3 MPa, pb_f = 5 kPa, rev)
%   M3: Dual-Regime + Land Drainage-Imbibition Hysteresis (pb_m = 0.3 MPa, pb_f = 5 kPa, C_L = 1.0)
% Also compares against Pure Water baseline (M_W) for full reference.

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

resFile = fullfile(outDir, 'res_4way_ablation.mat');
if exist(resFile, 'file'), load(resFile); end

% Realistic tight-rock capillary entry pressure (pb_m = 0.3 MPa vs open fracture pb_f = 5 kPa)
makeP = @(mode, modType) set_tight_cap(default_paper1_params(mode, modType));

fprintf('================ 4-WAY ABLATION TEST (pb_m = 0.3 MPa, pb_f = 5 kPa) ================\n');

% M_W: Pure Water baseline (20 s)
if ~exist('out_W','var')
    PW = makeP('Water_only', 'RevBC_uniform');
    PW.caseName = 'Abl_Water';
    out_W = TH2M_solver_v2(PW);
    save(resFile, 'PW','out_W', '-v7.3');
end

% M0: Single-Phase THM Pre-Pad (0-20s single-phase CO2 -> 20-40s single-phase Water)
if ~exist('out_M0','var')
    P0 = makeP('CO2_prepad', 'RevBC_uniform');
    P0.singlePhase       = true;
    P0.singlePhasePrepad = true;
    P0.mu_L_water   = P0.mu_L;   P0.c_L_water = P0.c_L;   P0.rho_L0_water = P0.rho_L0;
    P0.cp_L_water   = P0.cp_L;   P0.lam_L_water = P0.lam_L;
    P0.maxItS       = 3;
    P0.caseName     = 'Abl_M0_SinglePhase';
    out_M0 = TH2M_solver_v2(P0);
    save(resFile, 'PW','out_W','P0','out_M0', '-v7.3');
end

% M1: Uniform Reversible BC (Liu 2025, pb = 0.3 MPa everywhere)
if ~exist('out_M1','var')
    P1 = makeP('CO2_prepad', 'RevBC_uniform');
    P1.caseName = 'Abl_M1_RevBC';
    out_M1 = TH2M_solver_v2(P1);
    save(resFile, 'PW','out_W','P0','out_M0','P1','out_M1', '-v7.3');
end

% M2: Dual-Regime Capillary/Rel-Perm (pb_m = 0.3 MPa, pb_f = 5 kPa, reversible)
if ~exist('out_M2','var')
    P2 = makeP('CO2_prepad', 'DualCap_rev');
    P2.caseName = 'Abl_M2_DualRev';
    out_M2 = TH2M_solver_v2(P2);
    save(resFile, 'PW','out_W','P0','out_M0','P1','out_M1','P2','out_M2', '-v7.3');
end

% M3: Dual-Regime + Land Drainage-Imbibition Hysteresis (C_L = 1.0)
if ~exist('out_M3','var')
    P3 = makeP('CO2_prepad', 'DualCap_hyst');
    P3.caseName = 'Abl_M3_DualHyst';
    out_M3 = TH2M_solver_v2(P3);
    save(resFile, 'PW','out_W','P0','out_M0','P1','out_M1','P2','out_M2','P3','out_M3', '-v7.3');
end

%% ---------------- Summary Table -----------------------------------------
outs  = {out_W, out_M0, out_M1, out_M2, out_M3};
names = {'Pure Water (20s)', 'M0: Single-Phase Pre', 'M1: Rev BC (0.3MPa)', ...
         'M2: DualCap (Rev)', 'M3: DualCap + Hyst'};
fprintf('\n=================================================================================================\n');
fprintf('%-22s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    'Model','p_20s','p_pk','L_end','w_max','Vf_max','SC_tip','krL_w','M_trap');
fprintf('%-22s | %7s | %7s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    '','[MPa]','[MPa]','[m]','[mm]','[mm^2]','[-]','[-]','[g/m]');
fprintf('-------------------------------------------------------------------------------------------------\n');
for i = 1:5
    h = outs{i}.hist;
    idx20 = find(h.t >= 20 - 1e-6, 1);
    p20 = h.p_inj(idx20)/1e6;
    if i == 1, p20 = NaN; end
    fprintf('%-22s | %7.2f | %7.2f | %7.3f | %7.4f | %7.2f | %7.3f | %7.3f | %7.2f\n', ...
        names{i}, p20, max(h.p_inj)/1e6, h.L(end), max(h.w_inj)*1e3, max(h.V_frac)*1e6, ...
        h.SC_tip(end), h.krL_wall(end), h.M_CO2_trap(end)*1e3);
end
fprintf('=================================================================================================\n');

%% ---------------- Plot Comparison ---------------------------------------
set(0,'DefaultFigureVisible','off');
fig = figure('Color','w','Position',[40 40 1350 740]);
cols = {[0.3 0.3 0.3], [0.55 0.25 0.75], [0.15 0.45 0.85], [0.90 0.55 0.10], [0.85 0.15 0.15]};
ls   = {'--', ':', '-', '-.', '-'};
lw   = [1.6, 2.0, 1.8, 1.8, 2.3];

subplot(2,3,1); hold on; grid on;
for i = 1:5
    h = outs{i}.hist;
    plot(h.t, h.p_inj/1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('Total time t [s]'); ylabel('p_{FR,inj} [MPa]'); title('(a) Injection Pressure');
legend('Location','southeast','FontSize',7.5);

subplot(2,3,2); hold on; grid on;
for i = 1:5
    h = outs{i}.hist;
    tsw = 20*(i>1); m = h.t >= tsw - 1e-6;
    plot(h.t(m)-tsw, h.L(m), ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xlabel('Water injection time t_w [s]'); ylabel('Full fracture length 2L [m]'); title('(b) Fracture Length');
legend('Location','northwest','FontSize',7.5);

subplot(2,3,3); hold on; grid on;
for i = 1:5
    h = outs{i}.hist;
    tsw = 20*(i>1); m = h.t >= tsw - 1e-6;
    plot(h.t(m)-tsw, h.V_frac(m)*1e6, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xlabel('Water injection time t_w [s]'); ylabel('V_{frac} [mm^2]'); title('(c) Fracture Volume');
legend('Location','northwest','FontSize',7.5);

subplot(2,3,4); hold on; grid on;
for i = 3:5
    h = outs{i}.hist;
    plot(h.t, h.SC_tip, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('Fracture-tip S_{CO2} [-]'); title('(d) Crack-Tip CO_2 Cushion');
legend('Location','best','FontSize',8);

subplot(2,3,5); hold on; grid on;
for i = 3:5
    h = outs{i}.hist;
    plot(h.t, h.krL_wall, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('Near-wall k_{rL} [-]'); title('(e) Matrix-Wall Water Rel-Perm');
legend('Location','southwest','FontSize',8);

subplot(2,3,6); hold on; grid on;
for i = 3:5
    h = outs{i}.hist;
    plot(h.t, h.M_CO2_trap*1e3, ls{i}, 'Color',cols{i}, 'LineWidth',lw(i), 'DisplayName',names{i});
end
xline(20,'k:','HandleVisibility','off');
xlabel('t [s]'); ylabel('Trapped CO_2 [g/m]'); title('(f) Permanent Capillary CO_2 Storage');
legend('Location','northwest','FontSize',8);

exportgraphics(fig, fullfile(outDir, 'fig_4way_ablation_03MPa.png'), 'Resolution', 300);
fprintf('Saved fig_4way_ablation_03MPa.png\n');

function P = set_tight_cap(P)
% Realistic tight sandstone capillary entry pressure (0.3 MPa) vs open fracture (5 kPa)
P.BC.pb_m   = 300e3;   % 0.3 MPa matrix capillary entry pressure
P.BC.pb_f   = 5e3;     % 5 kPa open-fracture capillary entry pressure (60x contrast)
P.BC.C_Land = 1.0;     % sandstone Land trapping coefficient (max S_Ct = 0.50)
P.pc0       = 5.2e3;   % initial uniform pc -> matrix SL=0.999, initial crack SL~0.93
% Slightly more compact fine zone for faster 4-way test (~5 min/case)
P.mesh      = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.35], 'fy',[0 0.05], 'h',0.005, 'r',1.22);
P.ell       = 2 * P.mesh.h;
end
