%% Bifurcation Probe A: Pure Water (28 s) at 45-deg, dSigma=3 MPa, Gc_NF = 10 & 12 N/m
clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Gcs = [10.0, 12.0];
resW = struct();
for k = 1:numel(Gcs)
    P = default_paper2_NF_params('Water_only', 'multi_attr');
    P.t_switch    = 0;
    P.injSchedule = @(t) deal(P.Q_water, 0, P.T_water);
    P.tList       = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28];
    P.snapTimes   = [16, 22, 28];
    P.Sxx         = -23e6;
    P.NF.Gc_NF    = Gcs(k);
    P.NF.k_NF     = 50 * P.km;
    P.printEvery  = true;
    P.caseName    = sprintf('Bif_Water_Gc%d', Gcs(k));
    out = TH2M_solver_NF(P);
    resW.(sprintf('Gc%d', Gcs(k))) = struct('P',P,'out',out);
end
save(fullfile(p2Dir, 'res_bif_W.mat'), 'resW', '-v7.3');
fprintf('=== Bifurcation Probe A (Water) Complete ===\n');
