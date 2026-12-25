%% Sec 4.4: Effect of Stage-2 Water Injection Rate Q_water (Equal Stage-2 Volume V_w = 6.0e-4 m^2)
% Starts from identical Stage-1 CO2 pre-pad (0-20 s @ 1.0e-5 m^2/s, dT=40 K).
% Varies Stage-2 water rate Q_water = 1.5, (3.0 from S41), 4.5, 6.0 x 10^-5 m^2/s
% with matched Stage-2 duration dt_w = V_w / Q_water = 40, (20), 13.33, 10 s.

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Vw_target = 6.0e-4;  % Equal Stage-2 water volume (3.0e-5 * 20 s)
Qw_list   = [1.5e-5, 4.5e-5, 6.0e-5];  % 3.0e-5 is exact S41_CO2Prepad_MultiNF baseline
tags      = {'Qw1p5', 'Qw4p5', 'Qw6p0'};
tPre      = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20];
res = struct();

for k = 1:numel(Qw_list)
    Qw  = Qw_list(k);
    dtw = Vw_target / Qw;
    P   = default_paper2_NF_params('CO2_prepad', 'multi_attr');
    P.Q_water     = Qw;
    P.injSchedule = @(t) deal(P.Q_water*(t>P.t_switch+1e-12), P.Q_co2*(t<=P.t_switch+1e-12), ...
                              P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
    % 14 Stage-2 steps scaled to exact equal injected water volume
    frac = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00];
    P.tList     = [tPre, 20 + frac * dtw];
    P.snapTimes = [20, 20 + 0.30*dtw, 20 + dtw];
    P.caseName  = sprintf('S44_%s_EqVol', tags{k});
    out = TH2M_solver_NF(P);
    res.(tags{k}) = struct('P', P, 'out', out);
    save(fullfile(p2Dir, 'res_S44_Qwater.mat'), 'res', '-v7.3');
end
fprintf('=== Sec 4.4 (Stage-2 Water Rate, Equal Volume) Complete ===\n');
