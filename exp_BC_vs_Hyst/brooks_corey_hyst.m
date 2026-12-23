function [SL, dSLdpc, krL, krC, SCt] = brooks_corey_hyst(pc, dg, SC_max, BC, modelType)
% BROOKS_COREY_HYST  Two-phase capillary pressure & relative permeability models
%   modelType:
%     'RevBC_uniform' : Reversible uniform Brooks-Corey in matrix & fracture (Liu 2025)
%     'DualCap_rev'   : Matrix-fracture differentiated pb(d) & kr(d), reversible
%     'DualCap_hyst'  : Dual-regime pb(d) & kr(d) + Drainage-Imbibition Land trapping
%
% Inputs:
%   pc     : capillary pressure [Pa] (scalar, vector, or ne x 4 matrix)
%   dg     : phase-field damage d in [0,1] (same size as pc)
%   SC_max : historical maximum CO2 saturation at each point (same size as pc)
%   BC     : struct with pb_m, pb_f, lambda, Smax, Sr, kr_min, C_Land
%
% Outputs:
%   SL     : wetting (water) saturation [-]
%   dSLdpc : analytical derivative dSL/dpc [1/Pa] (<= 0)
%   krL    : water relative permeability [-]
%   krC    : CO2 relative permeability [-]
%   SCt    : trapped (residual) CO2 saturation [-]

lam  = BC.lambda;
Smax = BC.Smax;
Sr   = BC.Sr;
kmin = BC.kr_min;
dS   = Smax - Sr;

% 1) Fracture indicator weight wF in [0, 1]
if strcmpi(modelType, 'RevBC_uniform')
    wF = zeros(size(pc));
else
    wF = dg.^2;
end

% 2) Effective capillary entry pressure pb(d): matrix pb_m -> fracture pb_f
%    (Reflects Young-Laplace / Leverett J-function reduction in open fractures)
pb = (1 - wF) .* BC.pb_m + wF .* BC.pb_f;

% 3) Primary drainage Brooks-Corey curve (smoothly regularized near pc <= pb)
eps_p   = 0.03 .* pb;
diff_p  = pc - pb;
sq_p    = sqrt(diff_p.^2 + eps_p.^2);
pc_eff  = pb + 0.5 .* (diff_p + sq_p);
dpc_eff = 0.5 .* (1 + diff_p ./ sq_p);

Se_dr   = (pb ./ pc_eff).^lam;
Se_dr   = min(max(Se_dr, 1e-6), 1 - 1e-6);
SL_dr   = Sr + dS .* Se_dr;
dSL_dr  = -dS .* lam .* (pb.^lam) ./ (pc_eff.^(lam + 1)) .* dpc_eff;

% 4) Drainage-Imbibition Hysteresis & Land Trapping (in matrix only)
SCt = zeros(size(pc));
if strcmpi(modelType, 'DualCap_hyst')
    SC0 = 1 - BC.SL0_ref;  % baseline initial CO2 saturation
    SC_excess = max(SC_max - SC0, 0);
    % Land (1968) trapping in porous matrix; open fracture (wF -> 1) has zero trapping
    SCt = (1 - wF) .* (SC_excess ./ (1 + BC.C_Land .* SC_excess));

    SL_turn = min(max(1 - SC_max, Sr + 1e-5), Smax - 1e-5);
    denom   = max(Smax - SL_turn, 1e-6);
    % Fraction of imbibition capacity lost to capillary trapping: alpha_t in [0, 1)
    alpha_t = min(SCt ./ denom, 0.92);

    % Smooth scanning curve:
    %   Drainage  (SL_dr <= SL_turn): SL = SL_dr
    %   Imbibition (SL_dr > SL_turn): SL = SL_dr - alpha_t * (SL_dr - SL_turn)
    x_imb  = SL_dr - SL_turn;
    eps_s  = 2e-3;
    sq_s   = sqrt(x_imb.^2 + eps_s^2);
    pos_x  = 0.5 .* (x_imb + sq_s);
    dpos_x = 0.5 .* (1 + x_imb ./ sq_s);

    SL     = SL_dr - alpha_t .* pos_x;
    dSLdpc = dSL_dr .* (1 - alpha_t .* dpos_x);
else
    SL     = SL_dr;
    dSLdpc = dSL_dr;
end

SL = min(max(SL, Sr), Smax);
SC = 1 - SL;

% 5) Relative permeabilities
Se = min(max((SL - Sr) ./ dS, 1e-6), 1 - 1e-6);

% Matrix water rel-perm: naturally reduced during imbibition because trapped CO2
% caps SL <= Smax - SCt, reducing Se and causing gas-blocking (Jamin effect)
krL_mat = max(Se.^((2 + 3*lam)/lam), kmin);

% Matrix CO2 rel-perm: under hysteresis, only mobile (free) CO2 contributes to flow
if strcmpi(modelType, 'DualCap_hyst')
    % Free CO2 saturation (smoothly zero as SC -> SCt)
    x_f   = SC - SCt;
    eps_f = 5e-3;
    SC_f  = 0.5 .* (x_f + sqrt(x_f.^2 + eps_f^2));
    % Effective mobile gas saturation relative to pore space above Sr
    Sf_norm = min(max(SC_f ./ dS, 0), 1);
    Se_gas  = 1 - Sf_norm;
    krC_mat = max((1 - Se_gas).^2 .* (1 - Se_gas.^((2 + lam)/lam)), kmin);
else
    krC_mat = max((1 - Se).^2 .* (1 - Se.^((2 + lam)/lam)), kmin);
end

% Blend matrix rel-perm with fracture linear (X-curve) rel-perm
if strcmpi(modelType, 'RevBC_uniform')
    krL = krL_mat;
    krC = krC_mat;
else
    krL = (1 - wF) .* krL_mat + wF .* max(SL, kmin);
    krC = (1 - wF) .* krC_mat + wF .* max(SC, kmin);
end
end
