function P = default_NF_params(mode, twoPhaseModel, nfMode)
% DEFAULT_NF_PARAMS  Parameter generator for 1/4-symmetric TH2M-PF model
%                    with orthogonal (vertical/longitudinal) Natural Fracture (NF).
%
% Inputs:
%   mode          : 'CO2_prepad' | 'Water_only' | 'CO2_only'
%   twoPhaseModel : 'RevBC_uniform' | 'DualCap_rev' | 'DualCap_hyst'
%   nfMode        : 'none'       (no natural fracture)
%                   'Gc_only'    (Liu et al. 2025 style: reduced Gc only)
%                   'multi_attr' (Proposed: reduced Gc + enhanced k_NF + low pb_NF + high alpha_NF)

if nargin < 1, mode = 'CO2_prepad'; end
if nargin < 2, twoPhaseModel = 'DualCap_hyst'; end
if nargin < 3, nfMode = 'multi_attr'; end

% Rock mechanical & hydraulic properties (same base rock as Paper 1)
P.E       = 25e9;    P.nu = 0.2;
P.alpha_m = 0.6;
P.phi_m   = 0.1;
P.km      = 4e-16;
P.mu_L    = 5e-4;
P.mu_C    = 5e-5;
P.c_L     = 4.5e-10;
P.rho_L0  = 1000;
P.Gc      = 50;

% In-situ stresses: low stress anisotropy dSigma = 1 MPa to showcase HF-NF T-branching vs crossing
P.p0  = 15e6;  P.pBC = 15e6;
P.Sxx = -21e6; P.Syy = -20e6;

% Thermal properties
P.Tr      = 353.15;
P.dT      = 40;
P.T_co2   = P.Tr - P.dT;
P.T_water = P.Tr - P.dT;
P.beta_s  = 8e-6;
P.lam_s   = 3.0;   P.lam_L = 0.5;   P.lam_C = 0.03;
P.rho_s   = 2600;  P.cp_s  = 900;
P.cp_L    = 4200;  P.cp_C  = 2200;

% Two-phase capillary & Land hysteresis parameters
P.BC = struct('pb_m',10e3, 'pb_f',1e3, 'lambda',1.8, ...
              'Smax',0.999, 'Sr',0.02, 'kr_min',5e-4, ...
              'C_Land',1.5, 'SL0_ref',0.999);
P.SL0     = 0.999;
P.pc0     = 1.05e3;
P.artDiff = 0.5;

% Model flags
P.singlePhase       = false;
P.singlePhasePrepad = false;
P.twoPhaseModel     = twoPhaseModel;
P.varMuC            = true;
P.anisoPerm         = true;
P.spectralU         = true;

% 1/4-symmetric mesh with vertical (longitudinal) fine zone covering BOTH:
%   - Horizontal main fracture path: x in [4.00, 4.35], y = 0
%   - Vertical natural fracture path: x = x_NF (4.10 m), y in [0, 0.16 m]
% Isotropic square fine elements h = 5 mm across [4.00, 4.35] x [0, 0.18] (~5000 nodes)
P.mesh      = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.35], 'fy',[0 0.18], ...
                     'h',0.005, 'r',1.22);
P.crack     = struct('xc',4, 'a0',0.02);
P.symFactor = 4;
P.inj       = [P.crack.xc, 0];
P.ell       = 2 * P.mesh.h;   % 0.010 m
P.kres      = 1e-6;
P.xi        = 2;

% Natural Fracture (NF) definition (1/4-symmetric longitudinal/vertical weak plane)
% Full mirrored domain has symmetric vertical NFs at x = 4 +/- 0.10 m, y in [-0.14, +0.14 m]
P.NF.mode   = nfMode;
P.NF.segs   = [4.10, 0.00, 4.10, 0.14];  % each row: [x1, y1, x2, y2] in 1/4 domain
P.NF.halfW  = 1.0 * P.ell;               % smooth indicator half-width (10 mm)
P.NF.Gc_NF  = 10.0;                      % reduced NF fracture toughness (20% of rock, Liu Fig. 18a)
P.NF.k_NF   = 50 * P.km;                 % tangential NF intrinsic permeability enhancement
P.NF.alp_NF = 0.95;                      % elevated NF Biot coefficient (You & Yoshioka 2025)
P.NF.pb_NF  = 2e3;                       % reduced NF capillary entry pressure [Pa]

switch lower(nfMode)
    case 'none'
        P.NF.segs = zeros(0,4);
        P.NF.use_Gc = false; P.NF.use_k = false; P.NF.use_alp = false; P.NF.use_pb = false;
    case 'gc_only'
        % Liu et al. (2025) Sec. 5.4: ONLY reduced fracture toughness Gc
        P.NF.use_Gc = true;  P.NF.use_k = false; P.NF.use_alp = false; P.NF.use_pb = false;
    case 'multi_attr'
        % Proposed multi-attribute coupled NF (Gc + k_NF + alpha_NF + pb_NF)
        P.NF.use_Gc = true;  P.NF.use_k = true;  P.NF.use_alp = true;  P.NF.use_pb = true;
    otherwise
        error('Unknown nfMode: %s', nfMode);
end

% Injection schedule (sub-breakdown CO2 pre-pad -> equal 20 s water main frac)
P.t_switch = 20.0;
P.Q_co2    = 1.0e-5;
P.Q_water  = 3.0e-5;
P.mode     = mode;

switch mode
    case 'CO2_prepad'
        P.fluid = 'CO2->Water';
        P.injSchedule = @(t) prepad_sched_NF(t, P.t_switch, P.Q_co2, P.Q_water, P.T_co2, P.T_water);
        P.tList = [0, 0.5, 1, 2, 4, 6, 8, 12, 16, 20, ...
                   20.5, 21, 21.5, 22, 23, 24, 26, 28, 30, 33, 36, 40];
        P.snapTimes = [20, 24, 30, 40];
    case 'Water_only'
        P.fluid = 'Water';
        P.t_switch = 0;
        P.injSchedule = @(t) deal(P.Q_water, 0, P.T_water);
        P.tList = [0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 15, 20];
        P.snapTimes = [4, 10, 20];
    case 'CO2_only'
        P.fluid = 'CO2';
        P.t_switch = 0;
        P.injSchedule = @(t) deal(0, P.Q_water, P.T_co2);
        P.tList = [0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 15, 20];
        P.snapTimes = [4, 10, 20];
    otherwise
        error('Unknown mode: %s', mode);
end

P.maxItG = 25;
P.maxItS = 10;
P.tol_d  = 1e-3;
P.tol_u  = 1e-3;
P.tol_p  = 1e-3;
P.tol_pc = 2e-3;
P.tol_T  = 5e-4;
P.caseName = sprintf('%s_%s_%s', mode, twoPhaseModel, nfMode);
end

function [QL, QC, Tinj] = prepad_sched_NF(t, t_sw, Q_co2, Q_water, T_co2, T_water)
if t <= t_sw + 1e-12
    QL = 0;  QC = Q_co2;  Tinj = T_co2;
else
    QL = Q_water;  QC = 0;  Tinj = T_water;
end
end
