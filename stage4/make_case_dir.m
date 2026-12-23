function [outDir, tag] = make_case_dir(P, out)
% MAKE_CASE_DIR  Create a dedicated output folder named by simulation conditions.
%   [outDir, tag] = make_case_dir(P)       -> creates folder & writes input params
%   [outDir, tag] = make_case_dir(P, out)  -> also writes final result metrics

baseDir = fullfile(fileparts(mfilename('fullpath')), 'results');

% Format key simulation conditions into a clean, Windows-safe folder name
dTc = round(P.Tr - P.T_co2);
dTw = round(P.Tr - P.T_water);
hmm = P.mesh.h * 1e3;

if strcmpi(P.mode, 'CO2_prepad')
    tag = sprintf('CO2prepad_tsw%gs_Qc%.1e_Qw%.1e_dTc%dK_dTw%dK_Sw%.2f_lam%.1f_h%.1fmm', ...
        P.t_switch, P.Q_co2, P.Q_water, dTc, dTw, P.SL0, P.BC.lambda, hmm);
else
    tag = sprintf('WaterOnly_Qw%.1e_dTw%dK_Sw%.2f_lam%.1f_h%.1fmm', ...
        P.Q_water, dTw, P.SL0, P.BC.lambda, hmm);
end
% Compact scientific notation (e.g. 1.0e-05 -> 1.0e-5)
tag = regexprep(tag, 'e([+-])0(\d)', 'e$1$2');

outDir = fullfile(baseDir, tag);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

% Write human-readable parameter & result summary
fid = fopen(fullfile(outDir, 'params_summary.txt'), 'w');
if fid > 0
    fprintf(fid, '=== Case: %s ===\n', tag);
    fprintf(fid, 'Timestamp        : %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    fprintf(fid, 'Mode / Fluid     : %s (%s)\n', P.mode, P.fluid);
    fprintf(fid, 't_end [s]        : %.2f\n', P.tList(end));
    if strcmpi(P.mode, 'CO2_prepad')
        fprintf(fid, 't_switch [s]     : %.2f\n', P.t_switch);
        fprintf(fid, 'Q_co2 [m^2/s]    : %.3e\n', P.Q_co2);
        fprintf(fid, 'T_co2 [K] (dT)   : %.2f (dT = %.1f K)\n', P.T_co2, P.Tr - P.T_co2);
    end
    fprintf(fid, 'Q_water [m^2/s]  : %.3e\n', P.Q_water);
    fprintf(fid, 'T_water [K] (dT) : %.2f (dT = %.1f K)\n', P.T_water, P.Tr - P.T_water);
    fprintf(fid, 'Tr [K]           : %.2f\n', P.Tr);
    fprintf(fid, 'In-situ stress   : Sxx = %.1f MPa, Syy = %.1f MPa, p0 = %.1f MPa\n', ...
        P.Sxx/1e6, P.Syy/1e6, P.p0/1e6);
    fprintf(fid, 'Rock             : E = %.1f GPa, nu = %.2f, alpha = %.2f, phi = %.2f, km = %.1e m^2, Gc = %.1f N/m\n', ...
        P.E/1e9, P.nu, P.alpha_m, P.phi_m, P.km, P.Gc);
    fprintf(fid, 'Two-phase        : Sw0 = %.3f (SCO2_0 = %.3f), pb = %.0f Pa, lambda = %.2f, kr_min = %.1e, artDiff = %.2f\n', ...
        P.SL0, 1-P.SL0, P.BC.pb, P.BC.lambda, P.BC.kr_min, P.artDiff);
    fprintf(fid, 'Mesh             : fx = [%.2f, %.2f], fy = [%.2f, %.2f], h = %.4f m, ell = %.4f m, r = %.2f\n', ...
        P.mesh.fx(1), P.mesh.fx(2), P.mesh.fy(1), P.mesh.fy(2), P.mesh.h, P.ell, P.mesh.r);
    if nargin >= 2 && ~isempty(out)
        fprintf(fid, '\n--- Results ---\n');
        fprintf(fid, 'p_peak [MPa]     : %.3f\n', max(out.hist.p_inj)/1e6);
        fprintf(fid, 'L_end  [m]       : %.4f\n', out.hist.L(end));
        fprintf(fid, 'w_end  [mm]      : %.4f\n', out.hist.w_inj(end)*1e3);
        fprintf(fid, 'SC_inj_end [-]   : %.4f\n', out.hist.SC_inj(end));
    end
    fclose(fid);
end
end
