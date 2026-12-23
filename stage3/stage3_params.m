function P = stage3_params(fluid, dT)
% STAGE3_PARAMS  Parameters for Stage 3 (TH2M + phase field, CO2-water two-phase)
%   Ref: Liu et al. (2025) Sec. 5.1 & 5.2 / Table 1 & Table 3
%   fluid : 'CO2' or 'water'
%   dT    : temperature difference Tr - Tinj [K] (e.g. 0 or 40)

if nargin < 1, fluid = 'CO2'; end
if nargin < 2, dT = 40; end

% Mechanical & hydraulic (Table 3)
P.E       = 25e9;   P.nu = 0.2;
P.alpha_m = 0.6;
P.phi_m   = 0.1;
P.km      = 4e-16;
P.mu_L    = 5e-4;   % water dynamic viscosity [Pa s]
P.mu_C    = 5e-5;   % CO2 dynamic viscosity [Pa s]
P.c_L     = 4.5e-10;% water compressibility [1/Pa]
P.rho_L0  = 1000;   % reference water density [kg/m^3]
P.Gc      = 50;
P.Q       = 2e-5;   % total volumetric injection rate [m^2/s]

% Initial & boundary stresses / pressures (Sec. 5.1)
P.p0  = 15e6;  P.pBC = 15e6;
P.Sxx = -22e6; P.Syy = -20e6;

% Brooks-Corey two-phase parameters (Table 1)
P.BC = struct('pb',5000, 'lambda',3, 'Smax',0.999, 'Sr',0.02, 'kr_min',1e-4);
% Initial reservoir saturation: SL0 = 0.50 (matches paper Fig. 9c, 11, 19: s_CO2=0.5)
P.SL0 = 0.50;
Se0   = (P.SL0 - P.BC.Sr) / (P.BC.Smax - P.BC.Sr);
P.pc0 = P.BC.pb * Se0^(-1/P.BC.lambda);

% Thermal (Table 3 + standard rock/water/SC-CO2 properties)
P.Tr      = 353.15;
P.Tinj    = P.Tr - dT;
P.dT      = dT;
P.beta_s  = 8e-6;
P.lam_s   = 3.0;    P.lam_L = 0.5;    P.lam_C = 0.03;
P.rho_s   = 2600;   P.cp_s  = 900;
P.cp_L    = 4200;   P.cp_C  = 2200;

% Injection schedule function: returns [QL_vol, QC_vol, Tinj] (total rates)
P.fluid = fluid;
if strcmpi(fluid, 'CO2')
    P.injSchedule = @(t) deal(0, P.Q, P.Tinj);
else
    P.injSchedule = @(t) deal(P.Q, 0, P.Tinj);
end

% Domain [0,8] x [-2,2] -> quarter model [4,8] x [0,2], crack [3.98,4.02] x {0}
P.mesh    = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.25], 'fy',[0 0.03], ...
                   'h',0.005, 'r',1.2);
P.crack   = struct('xc',4, 'a0',0.02);
P.symFactor = 4;
P.inj     = [P.crack.xc, 0];
P.ell     = 2*P.mesh.h;
P.kres    = 1e-6;
P.xi      = 2;

% Time stepping: smaller initial steps to capture rapid two-phase saturation front
P.tList   = [0:0.5:5, 6:1:10, 12:2:30, 35:5:110];
P.tol_d   = 1e-3;
P.tol_u   = 1e-3;
P.tol_p   = 1e-3;
P.tol_pc  = 2e-3;
P.tol_T   = 5e-4;
P.maxItG  = 25;     % outer (phase-field) loop
P.maxItS  = 20;     % inner (TH2M) fixed-stress split loop
P.caseName = sprintf('S51_%s_dT%d', fluid, round(dT));
end
