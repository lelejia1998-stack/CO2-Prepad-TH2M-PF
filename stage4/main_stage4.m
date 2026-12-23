%% Stage 4 : CO2 Pre-Pad Fracturing (TH2M + Phase-Field)
% Automatically saves each case into its own condition-named folder under stage4/results/
clear; close all; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'stage3'));

% Set true to reuse existing Water_only result.mat when sweeping CO2 pre-pad parameters
reuseWaterRef = false;

%% ---------------- Case 1: CO2 Pre-Pad + Water Main Frac -----------------
P_pre   = stage4_params('CO2_prepad');
[dir_pre, tag_pre] = make_case_dir(P_pre);
fprintf('>>> Case 1 output folder: %s\n', dir_pre);

out_pre = TH2M_solver(P_pre);
make_case_dir(P_pre, out_pre);   % append final metrics to params_summary.txt
save(fullfile(dir_pre, 'result.mat'), 'out_pre', 'P_pre', '-v7.3');

%% ---------------- Case 2: Conventional Water-Only Reference -------------
P_wat   = stage4_params('Water_only');
[dir_wat, tag_wat] = make_case_dir(P_wat);
fprintf('>>> Case 2 output folder: %s\n', dir_wat);

watFile = fullfile(dir_wat, 'result.mat');
if reuseWaterRef && exist(watFile, 'file')
    fprintf('Reusing existing Water_only result: %s\n', watFile);
    S = load(watFile, 'out_wat');
    out_wat = S.out_wat;
else
    out_wat = TH2M_solver(P_wat);
    make_case_dir(P_wat, out_wat);
    save(watFile, 'out_wat', 'P_wat', '-v7.3');
end

%% ---------------- Save Figures into Each Case Folder --------------------
set(0,'DefaultFigureVisible','off');

% Comparison figure saved in the CO2 pre-pad case folder
stage4_plot(out_pre, P_pre, out_wat, P_wat);
exportgraphics(gcf, fullfile(dir_pre, 'fig_compare_prepad_vs_water.png'), 'Resolution', 150);

% Multi-time 5-field evolution contours saved in each case's own folder
plot_snapshots(out_pre, P_pre, fullfile(dir_pre, 'fig_snaps'));
plot_snapshots(out_wat, P_wat, fullfile(dir_wat, 'fig_snaps'));

fprintf('\n================ Stage 4 Summary ================\n');
fprintf('[%s]\n  p_peak = %.2f MPa, L_end = %.3f m, w_end = %.3f mm\n', ...
    tag_wat, max(out_wat.hist.p_inj)/1e6, out_wat.hist.L(end), out_wat.hist.w_inj(end)*1e3);
fprintf('[%s]\n  p_peak = %.2f MPa, L_end = %.3f m, w_end = %.3f mm\n', ...
    tag_pre, max(out_pre.hist.p_inj)/1e6, out_pre.hist.L(end), out_pre.hist.w_inj(end)*1e3);
