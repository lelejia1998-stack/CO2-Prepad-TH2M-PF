function P = stage1_params(caseName)
% STAGE1_PARAMS  Parameters for Stage 1 (HM + phase field, single-phase, isothermal)
%   'KGD'       : Section 4.2 / Table 2 of Liu et al. (2025), quarter model
%   'S51_water' : Section 5.1 / Table 3, water injection, isothermal, quarter model
% Units: SI (Pa, m, s). Compression negative.

switch caseName
    case 'KGD'
        P.E       = 17e9;   P.nu = 0.2;
        P.alpha_m = 0;      P.phi_m = 0;        % impermeable, non-porous medium
        P.km      = 1e-18;  P.mu_f = 1e-8;  P.cf = 0;   % incompressible fluid
        P.Gc      = 300;
        P.Q       = 2e-3;   % total injection rate [m^2/s] (both wings, full height)
        P.p0 = 0;  P.pBC = 0;  P.Sxx = 0;  P.Syy = 0;
        P.mesh    = struct('x',[0 45], 'y',[0 60], 'fx',[0 10], 'fy',[0 0.3], ...
                           'h',0.05, 'r',1.2);
        P.crack   = struct('xc',0, 'a0',2.0);   % centre & initial half-length
        P.tList   = [0:0.01:0.1, 0.2:0.1:5.0];
        P.snapTimes = [1 3 5];

    case 'S51_water'
        P.E       = 25e9;   P.nu = 0.2;
        P.alpha_m = 0.6;
        P.phi_m   = 0.1;    % NOT given in Table 3 -> assumed
        P.km      = 4e-16;  P.mu_f = 5e-4;
        P.cf      = 4.5e-10;% water compressibility [1/Pa] (assumed)
        P.Gc      = 50;
        P.Q       = 2e-5;   % total injection rate [m^2/s]
        P.p0  = 15e6;  P.pBC = 15e6;            % initial & drained boundary pressure
        P.Sxx = -22e6; P.Syy = -20e6;           % in-situ total stresses
        P.mesh    = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.25], 'fy',[0 0.03], ...
                           'h',0.005, 'r',1.2);
        P.crack   = struct('xc',4, 'a0',0.02);  % crack [3.98,4.02] x {0}
        P.tList   = 0:0.5:45;
        P.snapTimes = [15 30 45];

    otherwise
        error('Unknown case %s', caseName);
end

P.caseName  = caseName;
P.symFactor = 4;              % quarter model: x=xc and y=0 are symmetry lines
P.inj       = [P.crack.xc, 0];
P.ell       = 2*P.mesh.h;     % l/he = 2 (as in the paper)
P.kres      = 1e-6;           % residual stiffness
P.xi        = 2;              % weighting exponent of fracture permeability
P.tol_d = 1e-3;  P.tol_u = 5e-4;  P.tol_p = 5e-4;  P.maxIt = 60;
end
