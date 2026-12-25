%% Full-Domain Parallel 45-deg NF Probe A (Liu et al. 2025 Fig. 14 layout)
% Exact 8 m x 4 m full domain, bottom roller u_y=0, top Syy=-20 MPa, left/right Sxx=-23 MPa.
% Two centrosymmetric parallel 45-deg NFs:
%   Right NF: (4.03, -0.04) -> (4.17, +0.10)  (crosses y=0 at x=4.07)
%   Left  NF: (3.97, +0.04) -> (3.83, -0.10)  (crosses y=0 at x=3.93)
% Tests Pure Water at Gc_NF = 10 N/m and 15 N/m to showcase crossing & partial deflection.

clear; close all; clc;
p2Dir = fileparts(mfilename('fullpath'));
addpath(p2Dir);

Gcs = [10.0, 15.0];
resW = struct();

for k = 1:numel(Gcs)
    P = default_paper2_NF_params('Water_only', 'multi_attr');
    P.fullDomain  = true;
    P.halfSym     = false;
    P.symFactor   = 1;
    P.mesh        = struct('x',[0 8], 'y',[-2 2], 'fx',[3.60 4.40], 'fy',[-0.12 0.12], 'h',0.008, 'r',1.38);
    P.ell         = 2 * P.mesh.h;  % 0.016 m
    P.crack       = struct('xc',4.0, 'a0',0.024);
    P.inj         = [4.0, 0.0];
    P.Sxx         = -23e6;
    P.Syy         = -20e6;
    P.NF.segs     = [4.03, -0.04, 4.17,  0.10; ...
                     3.97,  0.04, 3.83, -0.10];
    P.NF.Gc_NF    = Gcs(k);
    P.NF.flatW_Gc = 1.1 * P.ell;
    P.NF.halfW_Gc = 1.6 * P.ell;
    P.NF.k_NF     = 50 * P.km;
    P.NF.flatW    = 0.5 * P.ell;
    P.NF.halfW    = 1.5 * P.ell;
    P.t_switch    = 0;
    P.injSchedule = @(t) deal(P.Q_water, 0, P.T_water);
    P.tList       = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24];
    P.snapTimes   = [12, 24];
    P.printEvery  = true;
    P.caseName    = sprintf('Full_Water_Gc%d_dS3', Gcs(k));

    out = TH2M_solver_NF(P);
    resW.(sprintf('Gc%d', Gcs(k))) = struct('P',P,'out',out);
end
save(fullfile(p2Dir, 'res_full_probe_A.mat'), 'resW', '-v7.3');
fprintf('=== Full-Domain Probe A Complete ===\n');
