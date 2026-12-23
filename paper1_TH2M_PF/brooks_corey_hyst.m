function [SL, dSLdpc, krL, krC, SCt] = brooks_corey_hyst(pc, dg, SC_max, BC, modelType)
% BROOKS_COREY_HYST  Two-phase capillary pressure & relative permeability models
%   modelType:
%     'RevBC_uniform' : Reversible uniform Brooks-Corey in matrix & fracture (Liu 2025)
%     'DualCap_rev'   : Matrix-fracture differentiated pb(d) & kr(d), reversible
%     'DualCap_hyst'  : Dual-regime pb(d) & kr(d) + Drainage-Imbibition Land trapping
%
% Exact zero-drift C^1 hinge guarantees strict mass conservation in untouched zones
% and during primary drainage (h(x) = 0 identically for x <= 0).

lam  = BC.lambda;
Smax = BC.Smax;
Sr   = BC.Sr;
kmin = BC.kr_min;
dS   = Smax - Sr;

if strcmpi(modelType, 'RevBC_uniform')
    wF = zeros(size(pc));
else
    wF = dg.^2;
end

% Effective capillary entry pressure pb(d): matrix pb_m -> open fracture pb_f
pb = (1 - wF) .* BC.pb_m + wF .* BC.pb_f;

% Primary drainage Brooks-Corey curve (smoothly regularized near pc <= pb)
eps_p   = 0.03 .* pb;
diff_p  = pc - pb;
sq_p    = sqrt(diff_p.^2 + eps_p.^2);
pc_eff  = pb + 0.5 .* (diff_p + sq_p);
dpc_eff = 0.5 .* (1 + diff_p ./ sq_p);

Se_dr   = (pb ./ pc_eff).^lam;
Se_dr   = min(max(Se_dr, 1e-6), 1 - 1e-6);
SL_dr   = Sr + dS .* Se_dr;
dSL_dr  = -dS .* lam .* (pb.^lam) ./ (pc_eff.^(lam + 1)) .* dpc_eff;

% Drainage-Imbibition Hysteresis & Land Trapping (in porous matrix)
SCt = zeros(size(pc));
if strcmpi(modelType, 'DualCap_hyst')
    % Only activate trapping where CO2 has actually invaded above baseline (1 - Smax + 1e-3)
    SC0 = 1 - BC.SL0_ref + 2e-3;
    SC_excess = max(SC_max - SC0, 0);
    SCt = (1 - wF) .* (SC_excess ./ (1 + BC.C_Land .* SC_excess));

    SL_turn = min(max(1 - SC_max, Sr + 1e-5), Smax - 1e-5);
    denom   = max(Smax - SL_turn, 1e-6);
    alpha_t = min(SCt ./ denom, 0.92);

    % Exact C^1-smooth hinge h(x): strictly 0 for x <= 0 (ZERO drift during drainage/far-field!)
    x_imb = SL_dr - SL_turn;
    eps_s = 2e-3;
    pos_x  = zeros(size(x_imb));
    dpos_x = zeros(size(x_imb));
    m_mid  = (x_imb > 0) & (x_imb < eps_s);
    m_hi   = (x_imb >= eps_s);
    pos_x(m_mid)  = 0.5 .* (x_imb(m_mid).^2) ./ eps_s;
    dpos_x(m_mid) = x_imb(m_mid) ./ eps_s;
    pos_x(m_hi)   = x_imb(m_hi) - 0.5 * eps_s;
    dpos_x(m_hi)  = 1.0;

    SL     = SL_dr - alpha_t .* pos_x;
    dSLdpc = dSL_dr .* (1 - alpha_t .* dpos_x);
else
    SL     = SL_dr;
    dSLdpc = dSL_dr;
end

SL = min(max(SL, Sr), Smax);
SC = 1 - SL;

% Relative permeabilities
Se      = min(max((SL - Sr) ./ dS, 1e-6), 1 - 1e-6);
krL_mat = max(Se.^((2 + 3*lam)/lam), kmin);

if strcmpi(modelType, 'DualCap_hyst')
    % Exact C^1 hinge for mobile (free) CO2 saturation SC_f = max(SC - SCt, 0)
    x_f   = SC - SCt;
    eps_f = 5e-3;
    SC_f  = zeros(size(x_f));
    fm    = (x_f > 0) & (x_f < eps_f);
    fh    = (x_f >= eps_f);
    SC_f(fm) = 0.5 .* (x_f(fm).^2) ./ eps_f;
    SC_f(fh) = x_f(fh) - 0.5 * eps_f;

    Sf_norm = min(max(SC_f ./ dS, 0), 1);
    Se_gas  = 1 - Sf_norm;
    krC_mat = max((1 - Se_gas).^2 .* (1 - Se_gas.^((2 + lam)/lam)), kmin);
else
    krC_mat = max((1 - Se).^2 .* (1 - Se.^((2 + lam)/lam)), kmin);
end

if strcmpi(modelType, 'RevBC_uniform')
    krL = krL_mat;
    krC = krC_mat;
else
    krL = (1 - wF) .* krL_mat + wF .* max(SL, kmin);
    krC = (1 - wF) .* krC_mat + wF .* max(SC, kmin);
end
end
