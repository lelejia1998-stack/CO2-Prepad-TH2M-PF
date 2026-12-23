%% Stage 3 : Full TH2M phase-field modeling of supercritical CO2 fracturing
% Ref: Liu et al. (2025) Sec. 5.1 & 5.2 (isothermal vs cold CO2, dT = 40 K)
clear; close all; clc;

% Quick verification of PR-EOS table
eos = co2_eos_table();
fprintf('PR-EOS check: rho(15MPa,353.15K)=%.1f kg/m3, rho(25MPa,313.15K)=%.1f kg/m3\n', ...
    eos.rho(15e6, 353.15), eos.rho(25e6, 313.15));

P_iso   = stage3_params('CO2', 0);
out_iso = TH2M_solver(P_iso);

P_cold   = stage3_params('CO2', 40);
out_cold = TH2M_solver(P_cold);

set(0,'DefaultFigureVisible','off');
stage3_plot(out_iso, P_iso, out_cold, P_cold);
exportgraphics(gcf, 'fig_stage3_CO2_TH2M.png', 'Resolution', 110);
save('result_stage3_CO2_TH2M.mat', 'out_iso', 'P_iso', 'out_cold', 'P_cold', '-v7.3');

fprintf('\n=== Stage 3 Summary ===\n');
fprintf('CO2 isothermal (dT=0K) : p_max = %.2f MPa, L_end = %.3f m, w_end = %.3f mm, SC_inj = %.3f\n', ...
    max(out_iso.hist.p_inj)/1e6, out_iso.hist.L(end), out_iso.hist.w_inj(end)*1e3, out_iso.hist.SC_inj(end));
fprintf('CO2 cold       (dT=40K): p_max = %.2f MPa, L_end = %.3f m, w_end = %.3f mm, SC_inj = %.3f\n', ...
    max(out_cold.hist.p_inj)/1e6, out_cold.hist.L(end), out_cold.hist.w_inj(end)*1e3, out_cold.hist.SC_inj(end));
