%% Sec 4.3: Effect of Pre-Pad CO2 Injection Rate Q_co2 on 45-deg NF Fracturing
% Core scientific question:
%   Should pre-pad CO2 initiate rock breakdown during Stage 1, and does early
%   communication with the 45-deg natural fracture benefit subsequent water fracturing?
% Cases: Q_co2 = 0.5, (1.0 from S41), 2.0, 3.0 x 10^-5 m^2/s (t_sw=20 s, then 20 s water @ 3e-5).

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Q_list = [0.5e-5, 2.0e-5, 3.0e-5];  % 1.0e-5 is exact S41_CO2Prepad_MultiNF baseline
tags   = {'Q0p5', 'Q2p0', 'Q3p0'};
res = struct();

for k = 1:numel(Q_list)
    Qc = Q_list(k);
    P = default_paper2_NF_params('CO2_prepad', 'multi_attr');
    P.Q_co2       = Qc;
    P.injSchedule = @(t) deal(P.Q_water*(t>P.t_switch+1e-12), P.Q_co2*(t<=P.t_switch+1e-12), ...
                              P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
    % Finer Stage-1 steps when Qc >= 2e-5 to capture pre-pad breakdown & early NF activation accurately
    if Qc >= 1.5e-5
        P.tList = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, ...
                   21, 22, 23, 24, 26, 28, 30, 32, 34, 36, 38, 40];
    end
    P.snapTimes = [10, 20, 28, 40];
    P.caseName  = sprintf('S43_Qco2_%s', tags{k});
    out = TH2M_solver_NF(P);
    res.(tags{k}) = struct('P', P, 'out', out);
    save(fullfile(p2Dir, 'res_S43_Qco2.mat'), 'res', '-v7.3');
end
fprintf('=== Sec 4.3 (Pre-Pad CO2 Rate) Complete ===\n');
