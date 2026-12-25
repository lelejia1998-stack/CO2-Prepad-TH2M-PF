%% Sec 4.2: Effect of Pre-Pad CO2 Injection Temperature on 45-deg NF Fracturing
% Isolates pre-pad CO2 temperature dT_CO2 = Tr - T_co2 = 0, 20, (40 from S41), 60 K
% while keeping reservoir Tr = 353.15 K and Stage 2 water T_water = 313.15 K fixed.

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

dT_list = [0, 20, 60];  % 40 K is exact S41_CO2Prepad_MultiNF baseline
res = struct();

for k = 1:numel(dT_list)
    dTc = dT_list(k);
    P = default_paper2_NF_params('CO2_prepad', 'multi_attr');
    P.T_co2       = P.Tr - dTc;
    P.T_water     = P.Tr - 40;  % Fixed Stage-2 water temperature to strictly isolate pre-pad CO2 temperature
    P.dT          = max(dTc, 40);
    P.injSchedule = @(t) deal(P.Q_water*(t>P.t_switch+1e-12), P.Q_co2*(t<=P.t_switch+1e-12), ...
                              P.T_co2*(t<=P.t_switch+1e-12) + P.T_water*(t>P.t_switch+1e-12));
    P.caseName    = sprintf('S42_dTco2_%dK', dTc);
    out = TH2M_solver_NF(P);
    res.(sprintf('dT%d', dTc)) = struct('P', P, 'out', out);
    save(fullfile(p2Dir, 'res_S42_dT.mat'), 'res', '-v7.3');
end
fprintf('=== Sec 4.2 (Pre-Pad CO2 Temperature) Complete ===\n');
