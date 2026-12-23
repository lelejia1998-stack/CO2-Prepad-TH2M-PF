%% Section 4.2: Parametric Sensitivity & Critical Pre-Pad Window
% Reuses S41_Water (tsw=0) and S41_Pre_Full (tsw=20, Qco2=1e-5, dT=40, CL=1.5)
% Sweeps:
%   A) Pre-pad duration t_sw = [0, 5, 10, 20, 30] s (all followed by 20 s water main frac)
%   B) Temperature difference dT = [0, 20, 40, 60] K
%   C) Pre-pad CO2 rate Q_co2 = [0.5e-5, 1.0e-5, 2.0e-5] m^2/s
%   D) Land trapping coefficient C_Land = [0.8, 1.5, 3.5] (+ reversible limit from S41)

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

S41 = load(fullfile(outDir, 'res_S41.mat'));
resFile = fullfile(outDir, 'res_S42.mat');
res_tsw = struct('t0', S41.out_wat, 't20', S41.out_full);
res_dT  = struct('dT40', S41.out_full);
res_Q   = struct('Q10', S41.out_full);
res_CL  = struct('CL15', S41.out_full, 'CLinf', S41.out_drev);
if exist(resFile, 'file'), load(resFile); end

%% ---------------- Sweep A: Pre-pad duration t_sw ------------------------
fprintf('=== Sweep A: Pre-pad duration t_sw (equal 20s water main frac) ===\n');
tsw_vals = [5, 10, 30];
for k = 1:numel(tsw_vals)
    tsw = tsw_vals(k);
    fn  = sprintf('t%d', tsw);
    if isfield(res_tsw, fn), continue; end
    P = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P.t_switch = tsw;
    P.injSchedule = @(t) deal(P.Q_water*(t > tsw+1e-12), P.Q_co2*(t <= tsw+1e-12), P.Tr - P.dT);
    t_pre = unique([0, 0.5, 1, 2, linspace(2, tsw, max(3, round(tsw/3)))]);
    t_wat = tsw + [0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 13, 16, 20];
    P.tList = [t_pre, t_wat];
    P.snapTimes = [tsw, tsw + 20];
    P.caseName = sprintf('S42_tsw%ds', tsw);
    res_tsw.(fn) = TH2M_solver_v2(P);
    save(resFile, 'res_tsw','res_dT','res_Q','res_CL', '-v7.3');
end

%% ---------------- Sweep B: Temperature difference dT --------------------
fprintf('\n=== Sweep B: Injection temperature difference dT ===\n');
dT_vals = [0, 20, 60];
for k = 1:numel(dT_vals)
    dT = dT_vals(k);
    fn = sprintf('dT%d', dT);
    if isfield(res_dT, fn), continue; end
    P = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P.dT = dT;  P.T_co2 = P.Tr - dT;  P.T_water = P.Tr - dT;
    P.injSchedule = @(t) deal(P.Q_water*(t > P.t_switch+1e-12), P.Q_co2*(t <= P.t_switch+1e-12), P.Tr - dT);
    P.caseName = sprintf('S42_dT%dK', dT);
    res_dT.(fn) = TH2M_solver_v2(P);
    save(resFile, 'res_tsw','res_dT','res_Q','res_CL', '-v7.3');
end

%% ---------------- Sweep C: Pre-pad CO2 injection rate Q_co2 -------------
fprintf('\n=== Sweep C: Pre-pad CO2 injection rate Q_co2 ===\n');
Q_vals = [0.5e-5, 2.0e-5];
qNames = {'Q05', 'Q20'};
for k = 1:numel(Q_vals)
    fn = qNames{k};
    if isfield(res_Q, fn), continue; end
    Qc = Q_vals(k);
    P = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P.Q_co2 = Qc;
    P.injSchedule = @(t) deal(P.Q_water*(t > P.t_switch+1e-12), Qc*(t <= P.t_switch+1e-12), P.Tr - P.dT);
    P.caseName = sprintf('S42_%s', fn);
    res_Q.(fn) = TH2M_solver_v2(P);
    save(resFile, 'res_tsw','res_dT','res_Q','res_CL', '-v7.3');
end

%% ---------------- Sweep D: Land trapping coefficient C_Land -------------
fprintf('\n=== Sweep D: Land capillary trapping strength C_Land ===\n');
CL_vals = [0.8, 3.5];
clNames = {'CL08', 'CL35'};
for k = 1:numel(CL_vals)
    fn = clNames{k};
    if isfield(res_CL, fn), continue; end
    P = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P.BC.C_Land = CL_vals(k);
    P.caseName = sprintf('S42_%s', fn);
    res_CL.(fn) = TH2M_solver_v2(P);
    save(resFile, 'res_tsw','res_dT','res_Q','res_CL', '-v7.3');
end

%% ---------------- Print Summary Tables & Export Figures -----------------
set(0,'DefaultFigureVisible','off');

% Fig 4.2a: Critical Pre-Pad Window (t_sw)
tsw_all = [0, 5, 10, 20, 30];
fnames  = {'t0','t5','t10','t20','t30'};
p_pk = zeros(1,5); L_end = zeros(1,5); Vf_max = zeros(1,5); M_trap = zeros(1,5);
fprintf('\n--- Sweep A (t_sw) Summary ---\n');
for i = 1:5
    h = res_tsw.(fnames{i}).hist;
    p_pk(i)   = max(h.p_inj)/1e6;
    L_end(i)  = h.L(end);
    Vf_max(i) = max(h.V_frac)*1e6;
    M_trap(i) = h.M_CO2_trap(end)*1e3;
    fprintf('t_sw=%2ds | p_pk=%5.2f MPa | L_end=%.3f m | Vf_max=%5.2f mm^2 | M_trap=%5.2f g/m\n', ...
        tsw_all(i), p_pk(i), L_end(i), Vf_max(i), M_trap(i));
end

figA = figure('Color','w','Position',[60 60 1200 420]);
subplot(1,3,1); plot(tsw_all, p_pk, 'bo-', 'LineWidth',2, 'MarkerFaceColor','b'); grid on;
xlabel('CO_2 pre-pad duration t_{sw} [s]'); ylabel('Breakdown pressure p_{peak} [MPa]'); title('(a) Breakdown Pressure');
subplot(1,3,2); plot(tsw_all, L_end, 'rs-', 'LineWidth',2, 'MarkerFaceColor','r'); grid on;
xlabel('CO_2 pre-pad duration t_{sw} [s]'); ylabel('Final fracture length 2L [m]'); title('(b) Final Fracture Length');
subplot(1,3,3); yyaxis left; plot(tsw_all, Vf_max, 'k^-', 'LineWidth',2, 'MarkerFaceColor','k'); ylabel('Peak fracture volume [mm^2]');
yyaxis right; plot(tsw_all, M_trap, 'g--d', 'LineWidth',1.8, 'MarkerFaceColor','g'); ylabel('Trapped CO_2 mass [g/m]');
grid on; xlabel('CO_2 pre-pad duration t_{sw} [s]'); title('(c) Volume & CO_2 Trapping');
exportgraphics(figA, fullfile(outDir, 'fig_42a_tsw_window.png'), 'Resolution', 300);

% Fig 4.2b: dT & Q_co2
dT_all = [0, 20, 40, 60];
dNames = {'dT0','dT20','dT40','dT60'};
fprintf('\n--- Sweep B (dT) Summary ---\n');
figB = figure('Color','w','Position',[60 60 1250 420]);
cols = {[0.2 0.2 0.2],[0.15 0.5 0.85],[0.85 0.45 0.1],[0.85 0.15 0.15]};
subplot(1,3,1); hold on; grid on;
for i = 1:4
    h = res_dT.(dNames{i}).hist;
    fprintf('dT=%2dK | p_pk=%5.2f MPa | L_end=%.3f m | Vf_max=%5.2f mm^2\n', ...
        dT_all(i), max(h.p_inj)/1e6, h.L(end), max(h.V_frac)*1e6);
    plot(h.t, h.p_inj/1e6, '-', 'Color',cols{i}, 'LineWidth',1.8, 'DisplayName',sprintf('\\DeltaT = %d K',dT_all(i)));
end
xline(20,'k:'); xlabel('t [s]'); ylabel('p_{inj} [MPa]'); title('(a) Effect of \DeltaT on Pressure'); legend('Location','southeast');

subplot(1,3,2); hold on; grid on;
for i = 1:4
    h = res_dT.(dNames{i}).hist; m = h.t >= 20;
    plot(h.t(m)-20, h.L(m), '-', 'Color',cols{i}, 'LineWidth',1.8, 'DisplayName',sprintf('\\DeltaT = %d K',dT_all(i)));
end
xlabel('Water injection time t_w [s]'); ylabel('2L [m]'); title('(b) Effect of \DeltaT on Fracture Length'); legend('Location','northwest');

subplot(1,3,3); hold on; grid on;
qAll = {'Q05','Q10','Q20'}; qLbl = {'Q_{CO2}=0.5e-5','Q_{CO2}=1.0e-5','Q_{CO2}=2.0e-5'};
fprintf('\n--- Sweep C (Q_co2) Summary ---\n');
for i = 1:3
    h = res_Q.(qAll{i}).hist; m = h.t >= 20;
    fprintf('%s | p_pk=%5.2f MPa | L_end=%.3f m | Vf_max=%5.2f mm^2\n', ...
        qLbl{i}, max(h.p_inj)/1e6, h.L(end), max(h.V_frac)*1e6);
    plot(h.t(m)-20, h.L(m), '-', 'Color',cols{i+1}, 'LineWidth',1.8, 'DisplayName',qLbl{i});
end
xlabel('Water injection time t_w [s]'); ylabel('2L [m]'); title('(c) Effect of Pre-Pad Rate Q_{CO2}'); legend('Location','northwest');
exportgraphics(figB, fullfile(outDir, 'fig_42b_dT_Qco2.png'), 'Resolution', 300);

% Fig 4.2c: Land Trapping C_Land
figC = figure('Color','w','Position',[60 60 1150 400]);
clAll = {'CL08','CL15','CL35','CLinf'};
clLbl = {'Strong (C_L=0.8)','Medium (C_L=1.5)','Weak (C_L=3.5)','No trapping (Rev)'};
fprintf('\n--- Sweep D (C_Land) Summary ---\n');
subplot(1,2,1); hold on; grid on;
for i = 1:4
    h = res_CL.(clAll{i}).hist; m = h.t >= 20;
    fprintf('%-18s | p_pk=%5.2f MPa | L_end=%.3f m | Vf_max=%5.2f mm^2 | M_trap=%5.2f g/m\n', ...
        clLbl{i}, max(h.p_inj)/1e6, h.L(end), max(h.V_frac)*1e6, h.M_CO2_trap(end)*1e3);
    plot(h.t(m)-20, h.L(m), '-', 'Color',cols{i}, 'LineWidth',1.8, 'DisplayName',clLbl{i});
end
xlabel('Water injection time t_w [s]'); ylabel('2L [m]'); title('(a) Fracture Length vs. Trapping Strength'); legend('Location','northwest');

subplot(1,2,2); hold on; grid on;
for i = 1:4
    h = res_CL.(clAll{i}).hist;
    plot(h.t, h.M_CO2_trap*1e3, '-', 'Color',cols{i}, 'LineWidth',1.8, 'DisplayName',clLbl{i});
end
xline(20,'k:'); xlabel('t [s]'); ylabel('Trapped CO_2 mass [g/m]'); title('(b) Residual Capillary CO_2 Sequestration'); legend('Location','northwest');
exportgraphics(figC, fullfile(outDir, 'fig_42c_CL_trapping.png'), 'Resolution', 300);
fprintf('Saved Section 4.2 figures.\n');
