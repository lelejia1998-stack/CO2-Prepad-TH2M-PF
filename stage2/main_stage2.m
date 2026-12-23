%% Stage 2 : Non-isothermal THM phase-field hydraulic fracturing (Sec. 5.1)
% Compares isothermal (dT = 0 K) vs cold water injection (dT = 40 K)
clear; close all; clc;

P_iso  = stage2_params(0);
out_iso = THM_solver(P_iso);

P_cold = stage2_params(40);
out_cold = THM_solver(P_cold);

set(0,'DefaultFigureVisible','off');
stage2_plot(out_iso, P_iso, out_cold, P_cold);
exportgraphics(gcf, 'fig_stage2_THM.png', 'Resolution', 110);
save('result_stage2_THM.mat', 'out_iso', 'P_iso', 'out_cold', 'P_cold', '-v7.3');
fprintf('\n=== Stage 2 Summary ===\n');
fprintf('Isothermal (dT=0K) : p_peak = %.2f MPa, L_end = %.3f m, w_end = %.3f mm\n', ...
    max(out_iso.hist.p_inj)/1e6, out_iso.hist.L(end), out_iso.hist.w_inj(end)*1e3);
fprintf('Cold water (dT=40K): p_peak = %.2f MPa, L_end = %.3f m, w_end = %.3f mm\n', ...
    max(out_cold.hist.p_inj)/1e6, out_cold.hist.L(end), out_cold.hist.w_inj(end)*1e3);
