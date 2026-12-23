function P = stage2_params(dT)
% STAGE2_PARAMS  Parameters for Stage 2 (THM + phase field, single-phase water)
%   Ref: Liu et al. (2025) Sec. 5.1 / Table 3
%   dT : temperature difference Tr - Tinj [K] (0 = isothermal, 40 = cold water)

if nargin < 1, dT = 40; end

% Mechanical & hydraulic (Table 3)
P.E       = 25e9;   P.nu = 0.2;
P.alpha_m = 0.6;
P.phi_m   = 0.1;    % assumed (not listed in Table 3)
P.km      = 4e-16;  P.mu_f = 5e-4;
P.cf      = 4.5e-10;% water compressibility [1/Pa]
P.Gc      = 50;
P.Q       = 2e-5;   % total injection rate [m^2/s]
P.p0  = 15e6;  P.pBC = 15e6;
P.Sxx = -22e6; P.Syy = -20e6;

% Thermal (Table 3 + standard rock/water densities & specific heats)
P.Tr      = 353.15;             % initial & boundary temperature [K]
P.Tinj    = P.Tr - dT;          % injection temperature [K]
P.dT      = dT;
P.beta_s  = 8e-6;               % linear thermal expansion coeff [1/K]
P.lam_s   = 3.0;                % solid thermal conductivity [W/(m K)]
P.lam_f   = 0.5;                % water thermal conductivity [W/(m K)]
P.rho_s   = 2600;  P.cp_s = 900;    % solid density & heat capacity
P.rho_f   = 1000;  P.cp_f = 4200;   % water density & heat capacity

% Domain [0,8] x [-2,2] -> quarter model [4,8] x [0,2], crack [3.98,4.02] x {0}
P.mesh    = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.25], 'fy',[0 0.03], ...
                   'h',0.005, 'r',1.2);
P.crack   = struct('xc',4, 'a0',0.02);
P.symFactor = 4;
P.inj     = [P.crack.xc, 0];
P.ell     = 2*P.mesh.h;
P.kres    = 1e-6;
P.xi      = 2;

P.tList   = 0:0.5:45;
P.tol_d = 1e-3;  P.tol_u = 5e-4;  P.tol_p = 5e-4;  P.tol_T = 1e-4;
P.maxIt = 60;
P.caseName = sprintf('S51_water_dT%d', round(dT));
end
