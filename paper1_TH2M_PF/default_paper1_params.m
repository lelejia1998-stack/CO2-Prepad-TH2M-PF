function P = default_paper1_params(mode, twoPhaseModel)
% DEFAULT_PAPER1_PARAMS  Unified base parameter generator for Paper 1
%   mode          : 'CO2_prepad' | 'Water_only' | 'CO2_only'
%   twoPhaseModel : 'RevBC_uniform' | 'DualCap_rev' | 'DualCap_hyst'

if nargin < 1, mode = 'CO2_prepad'; end
if nargin < 2, twoPhaseModel = 'DualCap_hyst'; end

% Rock mechanical & hydraulic properties (Liu et al. 2025 Table 3)
P.E       = 25e9;    P.nu = 0.2;
P.alpha_m = 0.6;
P.phi_m   = 0.1;
P.km      = 4e-16;
P.mu_L    = 5e-4;    % water dynamic viscosity [Pa s]
P.mu_C    = 5e-5;    % fallback constant CO2 viscosity [Pa s] (when varMuC=false)
P.c_L     = 4.5e-10; % water compressibility [1/Pa]
P.rho_L0  = 1000;    % reference water density [kg/m^3]
P.Gc      = 50;      % critical energy release rate [N/m]

% Initial & boundary stresses / pressures
P.p0  = 15e6;  P.pBC = 15e6;
P.Sxx = -22e6; P.Syy = -20e6;

% Thermal properties (Liu et al. 2025 Table 3)
P.Tr     = 353.15;
P.dT     = 40;
P.T_co2  = P.Tr - P.dT;
P.T_water= P.Tr - P.dT;
P.beta_s = 8e-6;
P.lam_s  = 3.0;   P.lam_L = 0.5;   P.lam_C = 0.03;
P.rho_s  = 2600;  P.cp_s  = 900;
P.cp_L   = 4200;  P.cp_C  = 2200;

% Two-phase capillary & Land hysteresis parameters
% Tight rock matrix entry pressure pb_m = 10 kPa; open fracture pb_f = 1 kPa
P.BC = struct('pb_m',10e3, 'pb_f',1e3, 'lambda',1.8, ...
              'Smax',0.999, 'Sr',0.02, 'kr_min',5e-4, ...
              'C_Land',1.5, 'SL0_ref',0.999);
P.SL0 = 0.999;
P.pc0 = 1.05e3;
P.artDiff = 0.5;

% Model flags (all upgraded physics enabled by default)
P.singlePhase   = false;
P.twoPhaseModel = twoPhaseModel;
P.varMuC        = true;
P.anisoPerm     = true;
P.spectralU     = true;

% Quarter-domain graded mesh (fine zone covers full fracture length up to 2L = 0.8 m)
P.mesh      = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.40], 'fy',[0 0.05], ...
                     'h',0.005, 'r',1.2);
P.crack     = struct('xc',4, 'a0',0.02);
P.symFactor = 4;
P.inj       = [P.crack.xc, 0];
P.ell       = 2 * P.mesh.h;
P.kres      = 1e-6;
P.xi        = 2;

% Standard injection schedule (equal 20 s main water fracturing window)
P.t_switch = 20.0;
P.Q_co2    = 1.0e-5;
P.Q_water  = 3.0e-5;
P.mode     = mode;

switch mode
    case 'CO2_prepad'
        P.fluid = 'CO2->Water';
        P.injSchedule = @(t) prepad_sched(t, P.t_switch, P.Q_co2, P.Q_water, P.T_co2, P.T_water);
        P.tList = [0, 0.5, 1, 2, 4, 6, 8, 12, 16, 20, 20.5, 21, 21.5, 22, 23, 24, 26, 28, 30, 33, 36, 40];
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
        P.injSchedule = @(t) deal(0, P.Q_water, P.T_co2);  % equal rate & 20 s duration as Water_only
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
P.caseName = [mode '_' twoPhaseModel];
end

function [QL, QC, Tinj] = prepad_sched(t, t_sw, Q_co2, Q_water, T_co2, T_water)
if t <= t_sw + 1e-12
    QL = 0;  QC = Q_co2;  Tinj = T_co2;
else
    QL = Q_water;  QC = 0;  Tinj = T_water;
end
end
