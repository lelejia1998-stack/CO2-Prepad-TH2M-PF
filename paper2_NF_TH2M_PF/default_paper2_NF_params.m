function P = default_paper2_NF_params(mode, nfMode)
% DEFAULT_PAPER2_NF_PARAMS  Centralized, physically self-consistent parameters
%                           for Paper 2 (CO2 Pre-Pad Fracturing in Naturally
%                           Fractured Tight Reservoir, 1/2-Symmetric 45-deg NF).
%
% 100% Consistent with Paper 1 Sec. 1-3 Base Rock:
%   E=25 GPa, nu=0.2, alpha_m=0.6, phi_m=0.1, km=4e-16 m^2, Gc=50 N/m,
%   pb_m=10 kPa, pb_NF=2 kPa, pb_f=1 kPa, k_NF=20*km, flat-top Gc_NF=3 N/m
%   (AT2 Gc_eff=5.6 N/m), dSigma=1 MPa (Sxx=-21 MPa, Syy=-20 MPa),
%   Tr=353.15 K, dT=40 K.
%   Unified 1/2-sym mesh: h=6 mm, ell=12 mm, fx=[4, 4.42], fy=[-0.12, +0.12]
%   (6248 nodes, keeps all crack tips strictly inside uniform fine box).

if nargin < 1, mode   = 'CO2_prepad'; end
if nargin < 2, nfMode = 'multi_attr'; end

P = default_NF_params(mode, 'DualCap_hyst', nfMode);

P.halfSym   = true;
P.symFactor = 2;
P.mesh      = struct('x',[4 8], 'y',[-2 2], 'fx',[4 4.42], 'fy',[-0.12 0.12], 'h',0.006, 'r',1.35);
P.ell       = 2 * P.mesh.h;  % 0.012 m

P.km  = 4.0e-16;
P.Sxx = -21e6;
P.Syy = -20e6;

P.BC.pb_m  = 10e3;
P.BC.pb_f  = 1.0e3;
P.artDiff  = 1.0;
P.lumpMass = true;

% 45-deg multi-attribute Natural Fracture crossing y=0 at x=4.07 m
P.NF.segs     = [4.03, -0.04, 4.17, 0.10];
P.NF.Gc_NF    = 3.0;
P.NF.flatW_Gc = 1.2 * P.ell;
P.NF.halfW_Gc = 1.7 * P.ell;
P.NF.k_NF     = 20 * P.km;
P.NF.flatW    = 0.5 * P.ell;
P.NF.halfW    = 1.5 * P.ell;
P.NF.pb_NF    = 2.0e3;
P.NF.use_alp  = false;

% Unified two-stage schedule: 0-20 s @ 1.0e-5 -> 20-40 s @ 3.0e-5 (equal V_tot = 8.0e-4 m^2)
P.t_switch = 20.0;
P.Q_co2    = 1.0e-5;
P.Q_water  = 3.0e-5;
P.maxItG   = 20;
P.printEvery = true;

tUnified = [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, ...
            21, 22, 23, 24, 25, 26, 28, 30, 32, 34, 36, 38, 40];

switch mode
    case 'CO2_prepad'
        P.singlePhase = false;
        P.injSchedule = @(t) prepad_sched_p2(t, P.t_switch, P.Q_co2, P.Q_water, P.T_co2, P.T_water);
        P.tList       = tUnified;
        P.snapTimes   = [20, 26, 32, 40];
    case 'Water_only'
        P.singlePhase = true;
        P.injSchedule = @(t) deal(P.Q_co2*(t<=P.t_switch+1e-12) + P.Q_water*(t>P.t_switch+1e-12), 0, P.T_water);
        P.tList       = tUnified;
        P.snapTimes   = [20, 26, 32, 40];
    case 'CO2_only'
        P.singlePhase = false;
        P.injSchedule = @(t) deal(0, P.Q_co2*(t<=P.t_switch+1e-12) + P.Q_water*(t>P.t_switch+1e-12), P.T_co2);
        P.tList       = tUnified;
        P.snapTimes   = [20, 26, 32, 40];
    otherwise
        error('Unknown mode: %s', mode);
end
end

function [QL, QC, Tinj] = prepad_sched_p2(t, t_sw, Q_co2, Q_water, T_co2, T_water)
if t <= t_sw + 1e-12
    QL = 0;  QC = Q_co2;  Tinj = T_co2;
else
    QL = Q_water;  QC = 0;  Tinj = T_water;
end
end
