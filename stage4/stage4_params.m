function P = stage4_params(mode)
% STAGE4_PARAMS  Parameters for Stage 4: CO2 pre-pad fracturing (TH2M + PF)
%   mode = 'CO2_prepad' : 0..20 s cold SC-CO2 (dT=40 K) -> 20..40 s cold water (dT=40 K)
%   mode = 'Water_only' : 0..40 s cold water-based fracturing (dT=40 K, reference)

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'stage3'));

P = stage3_params('CO2', 40);   % inherit verified rock, fluid & BC parameters
P.mode     = mode;

% 1) Initial reservoir saturation & milder Brooks-Corey (avoid extreme water-blocking)
%    Sw0 = 0.95 (SCO2_0 = 0.05 -> clean dark-blue background, non-singular BC)
P.BC.lambda = 1.8;              % tight-rock/micro-fractured pore index (milder than 3)
P.BC.kr_min = 5e-4;             % smooth minimum relative permeability
P.SL0 = 0.95;
Se0   = (P.SL0 - P.BC.Sr) / (P.BC.Smax - P.BC.Sr);
P.pc0 = P.BC.pb * Se0^(-1/P.BC.lambda);
P.artDiff = 0.8;                % conservative upwind saturation diffusion (eliminates ripples)

% 2) Refined mesh: finer h = 4 mm and wider y-refinement fy = [0, 0.06] m
P.mesh = struct('x',[4 8], 'y',[0 2], 'fx',[4 4.30], 'fy',[0 0.06], ...
                'h',0.004, 'r',1.18);
P.ell  = 2 * P.mesh.h;          % keep l/h = 2

% 3) Field-realistic pre-pad schedule: low-rate CO2 pre-pad -> higher-rate water main frac
%    Both fluids injected at the same temperature difference (dT = 40 K)
P.t_switch = 20.0;              % switch time from CO2 pre-pad to water [s]
P.Q_co2    = 1.0e-5;            % low-rate CO2 pre-pad: energize & cool without runaway growth
P.Q_water  = 3.0e-5;            % higher-rate water main fracturing fluid
P.T_co2    = P.Tr - 40;         % cold supercritical CO2 pre-pad (313.15 K)
P.T_water  = P.Tr - 40;         % cold water main fracturing fluid (313.15 K, dT = 40 K)

if strcmpi(mode, 'CO2_prepad')
    P.fluid       = 'CO2->Water';
    P.dT          = 40;
    P.injSchedule = @(t) prepad_schedule(t, P.t_switch, P.Q_co2, P.Q_water, P.T_co2, P.T_water);
    % Smooth stepping during CO2 pre-pad & finer steps during water propagation
    P.tList = [0, 0.25, 0.5, 1:4, 6:2:20, 20.5:0.5:24, 25:1:40];
elseif strcmpi(mode, 'Water_only')
    P.fluid       = 'Water';
    P.dT          = 40;
    P.Tinj        = P.T_water;
    P.injSchedule = @(t) deal(P.Q_water, 0, P.T_water);
    P.tList       = [0, 0.25, 0.5, 1:4, 5:1:20, 22:2:40];
else
    error('Unknown Stage 4 mode: %s', mode);
end

P.maxItG    = 25;
P.maxItS    = 10;
P.snapTimes = [10, 20, 24, 30, 40];   % snapshot times for multi-field contours [s]
P.caseName  = ['Stage4_' mode];
end

function [QL, QC, Tinj] = prepad_schedule(t, t_sw, Q_co2, Q_water, T_co2, T_water)
if t <= t_sw + 1e-12
    QL = 0;  QC = Q_co2;  Tinj = T_co2;
else
    QL = Q_water;  QC = 0;  Tinj = T_water;
end
end
