%% Re-run Section 4.2 (Pre-Pad Volume t_sw = 5, 10, 20, 30 s) with EXACT Shared Pre-Pad Time Grid
% Guarantees bit-for-bit identical pressure/state curves across all t_sw during shared CO2 pre-pad!
% Regime: Sub-breakdown CO2 pre-pad energization (Q_co2 = 1.0e-5 m^2/s) + equal 20 s water main frac.
% Also generates clean two-stage curves & Stage 1 / Stage 2 2D contours (NO carbon storage analysis).

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

S41 = load(fullfile(outDir, 'res_S41.mat'));
resFile = fullfile(outDir, 'res_S42.mat');
S42 = load(resFile);

% Exact master pre-pad time grid (shared prefix for all t_sw!)
t_pre_master = [0, 0.5, 1, 2, 4, 5, 6, 8, 10, 12, 16, 20, 25, 30];
t_wat_rel    = [0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 13, 16, 20];

res_tsw_new = struct('t0', S41.out_wat);
tsw_vals = [5, 10, 20, 30];

fprintf('=== Re-running Sweep A (t_sw = 5, 10, 20, 30 s) with EXACT shared pre-pad dt ===\n');
for k = 1:numel(tsw_vals)
    tsw = tsw_vals(k);
    fn  = sprintf('t%d', tsw);
    P   = default_paper1_params('CO2_prepad', 'DualCap_hyst');
    P.t_switch = tsw;
    P.injSchedule = @(t) deal(P.Q_water*(t > tsw+1e-12), P.Q_co2*(t <= tsw+1e-12), P.Tr - P.dT);
    t_pre = t_pre_master(t_pre_master <= tsw + 1e-12);
    P.tList = [t_pre, tsw + t_wat_rel];
    P.snapTimes = [tsw, tsw + 20];
    P.caseName = sprintf('S42_aligned_tsw%ds', tsw);
    fprintf('\n--- Running %s (nt = %d) ---\n', P.caseName, numel(P.tList));
    res_tsw_new.(fn) = TH2M_solver_v2(P);
end

% Verify bit-for-bit pre-pad pressure identity on shared timestamps
fprintf('\n=== Verification of Pre-Pad Overlap (Max |dp| on shared t <= 5 s) ===\n');
p5_5  = res_tsw_new.t5.hist.p_inj(1:6);
p10_5 = res_tsw_new.t10.hist.p_inj(1:6);
p20_5 = res_tsw_new.t20.hist.p_inj(1:6);
p30_5 = res_tsw_new.t30.hist.p_inj(1:6);
fprintf('max|p(t5)-p(t10)|=%.3e Pa, max|p(t5)-p(t20)|=%.3e Pa, max|p(t5)-p(t30)|=%.3e Pa\n', ...
    max(abs(p5_5-p10_5)), max(abs(p5_5-p20_5)), max(abs(p5_5-p30_5)));

% Update res_S42.mat (keeping res_dT, res_Q, res_CL untouched)
res_tsw = res_tsw_new;
res_dT  = S42.res_dT;
res_Q   = S42.res_Q;
res_CL  = S42.res_CL;
save(resFile, 'res_tsw','res_dT','res_Q','res_CL', '-v7.3');

% Print quantitative summary (NO carbon storage)
tsw_all = [0, 5, 10, 20, 30];
fnames  = {'t0','t5','t10','t20','t30'};
fprintf('\n=== Updated Sweep A Summary (Sub-Breakdown Pre-Pad + Equal 20 s Water) ===\n');
fprintf('%-6s | %-8s | %-9s | %-9s | %-8s | %-9s | %-9s\n', ...
    't_sw','V_CO2','p(t_sw)','p_peak','2L_end','w_max','Vf_max');
for i = 1:5
    h = res_tsw.(fnames{i}).hist;
    tsw = tsw_all(i);
    if tsw > 0
        p_sw = h.p_inj(find(h.t >= tsw - 1e-6, 1))/1e6;
    else
        p_sw = 15.0;
    end
    fprintf('%3d s  | %4.1fe-4 | %6.2f MPa| %6.2f MPa| %6.3f m | %6.4f mm| %6.2f mm2\n', ...
        tsw, tsw*0.1, p_sw, max(h.p_inj)/1e6, h.L(end), max(h.w_inj)*1e3, max(h.V_frac)*1e6);
end

% Regenerate all 3 two-stage figures (NO carbon storage)
run(fullfile(outDir, 'plot_S42_tsw_2stage.m'));
