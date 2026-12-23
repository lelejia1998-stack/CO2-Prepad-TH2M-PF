%% Section 4.3: Quantitative Mechanism Decoupling Analysis
% 6-case factorial matrix isolating:
%   1) Thermal contraction (dT = 0 vs 40 K)
%   2) Pre-pad pressurization (Water vs Reversible CO2 Pre-Pad)
%   3) Dual-regime capillary cushion + Land hysteresis gas-blocking (RevBC vs DualCap+Hyst)
% Only runs 2 NEW cases (Iso_Water & Iso_Pre_RevBC); reuses the other 4 from S41 & S42!

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

S41 = load(fullfile(outDir, 'res_S41.mat'));
S42 = load(fullfile(outDir, 'res_S42.mat'));

fprintf('================ SECTION 4.3: MECHANISM DECOUPLING ================\n');

% New Case 1: Isothermal Pure Water (dT = 0 K) -> absolute baseline
P_iw = default_paper1_params('Water_only', 'RevBC_uniform');
P_iw.dT = 0; P_iw.T_water = P_iw.Tr; P_iw.T_co2 = P_iw.Tr;
P_iw.injSchedule = @(t) deal(P_iw.Q_water, 0, P_iw.Tr);
P_iw.caseName = 'S43_Iso_Water';
out_iw = TH2M_solver_v2(P_iw);

% New Case 2: Isothermal Reversible CO2 Pre-Pad (dT = 0 K, RevBC_uniform)
P_ir = default_paper1_params('CO2_prepad', 'RevBC_uniform');
P_ir.dT = 0; P_ir.T_water = P_ir.Tr; P_ir.T_co2 = P_ir.Tr;
P_ir.injSchedule = @(t) deal(P_ir.Q_water*(t > P_ir.t_switch+1e-12), P_ir.Q_co2*(t <= P_ir.t_switch+1e-12), P_ir.Tr);
P_ir.caseName = 'S43_Iso_Pre_RevBC';
out_ir = TH2M_solver_v2(P_ir);

% Assemble 6-case matrix
M6 = {out_iw, S41.out_wat, out_ir, S42.res_dT.dT0, S41.out_rev, S41.out_full};
L6 = {'Iso Water', 'Cold Water', 'Iso Pre (RevBC)', 'Iso Pre (Full)', 'Cold Pre (RevBC)', 'Cold Pre (Full)'};

p_pk = zeros(1,6); L_e = zeros(1,6); Vf_m = zeros(1,6); Mt = zeros(1,6);
fprintf('\n================================================================================\n');
fprintf('%-18s | %8s | %7s | %8s | %8s\n','Case','p_pk[MPa]','2L[m]','Vf_max','M_trap');
fprintf('--------------------------------------------------------------------------------\n');
for i = 1:6
    h = M6{i}.hist;
    p_pk(i) = max(h.p_inj)/1e6;
    L_e(i)  = h.L(end);
    Vf_m(i) = max(h.V_frac)*1e6;
    Mt(i)   = h.M_CO2_trap(end)*1e3;
    fprintf('%-18s | %8.2f | %7.3f | %8.2f | %8.2f\n', L6{i}, p_pk(i), L_e(i), Vf_m(i), Mt(i));
end
fprintf('================================================================================\n');

% Quantitative incremental decomposition from Iso Water (1) -> Cold Pre Full (6)
% Path: Iso Water (1) -> [+Thermal] Cold Water (2) -> [+Rev Pre-Pad] Cold Pre RevBC (5) -> [+DualCap & Hyst] Cold Pre Full (6)
dL_therm = L_e(2) - L_e(1);
dL_pre   = L_e(5) - L_e(2);
dL_hyst  = L_e(6) - L_e(5);
dL_tot   = L_e(6) - L_e(1);

dp_therm = p_pk(1) - p_pk(2);
dp_pre   = p_pk(2) - p_pk(5);
dp_hyst  = p_pk(5) - p_pk(6);
dp_tot   = p_pk(1) - p_pk(6);

fprintf('\n--- Mechanism Decoupling (Iso Water -> Cold Pre-Pad Full) ---\n');
fprintf('Total Length Gain dL = %+.3f m: Thermal=%+.3f (%.1f%%), Pre-Pad Pressurization=%+.3f (%.1f%%), DualCap+Hyst=%+.3f (%.1f%%)\n', ...
    dL_tot, dL_therm, 100*dL_therm/max(abs(dL_tot),1e-9), ...
    dL_pre, 100*dL_pre/max(abs(dL_tot),1e-9), dL_hyst, 100*dL_hyst/max(abs(dL_tot),1e-9));
fprintf('Total Breakdown Pressure Drop dp = %+.2f MPa: Thermal=%+.2f, Pre-Pad=%+.2f, DualCap+Hyst=%+.2f\n', ...
    dp_tot, dp_therm, dp_pre, dp_hyst);

save(fullfile(outDir, 'res_S43.mat'), 'P_iw','out_iw','P_ir','out_ir', ...
     'L6','p_pk','L_e','Vf_m','Mt','dL_therm','dL_pre','dL_hyst','dL_tot', ...
     'dp_therm','dp_pre','dp_hyst','dp_tot', '-v7.3');

%% ---------------- Plot Mechanism Decoupling Figure ----------------------
set(0,'DefaultFigureVisible','off');
fig = figure('Color','w','Position',[60 60 1280 420]);

subplot(1,3,1);
bar(categorical(L6, L6), p_pk, 'FaceColor', [0.25 0.45 0.78]); grid on;
ylabel('Breakdown pressure p_{peak} [MPa]'); title('(a) Breakdown Pressure Across 6 Cases');
ylim([min(p_pk)-2, max(p_pk)+1.5]);

subplot(1,3,2);
bar(categorical(L6, L6), L_e, 'FaceColor', [0.85 0.30 0.25]); grid on;
ylabel('Final fracture length 2L [m]'); title('(b) Final Fracture Length');

subplot(1,3,3);
bar(categorical(L6, L6), Vf_m, 'FaceColor', [0.18 0.62 0.40]); grid on;
ylabel('Peak fracture volume [mm^2]'); title('(c) Peak Fracture Volume');

exportgraphics(fig, fullfile(outDir, 'fig_43_decoupling.png'), 'Resolution', 300);
fprintf('Saved fig_43_decoupling.png\n');
