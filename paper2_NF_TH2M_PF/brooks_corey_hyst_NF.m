function [SL, dSLdpc, krL, krC, SCt] = brooks_corey_hyst_NF(pc, dg, SC_max, BC, modelType, pb_m_local)
% BROOKS_COREY_HYST_NF  Two-phase capillary & relative permeability model
%                       with spatially varying matrix entry pressure pb_m(x)
%                       (supports natural fractures with reduced entry pressure).
%
% Inputs:
%   pc, dg, SC_max : field arrays of identical size (GP or nodal)
%   BC             : struct (pb_m, pb_f, lambda, Smax, Sr, kr_min, C_Land, SL0_ref)
%   modelType      : 'RevBC_uniform' | 'DualCap_rev' | 'DualCap_hyst'
%   pb_m_local     : optional array (same size as pc) giving local matrix/NF entry pressure

lam  = BC.lambda;
Smax = BC.Smax;
Sr   = BC.Sr;
kmin = BC.kr_min;
dS   = Smax - Sr;

if nargin < 6 || isempty(pb_m_local)
    pb_m_eff = BC.pb_m;
else
    pb_m_eff = pb_m_local;
end

if strcmpi(modelType, 'RevBC_uniform')
    wF = zeros(size(pc));
else
    wF = dg.^2;
end

% Effective capillary entry pressure pb(x, d): local matrix/NF pb_m(x) -> open fracture pb_f
pb = (1 - wF) .* pb_m_eff + wF .* BC.pb_f;

% Primary drainage Brooks-Corey curve (C^inf regularized near pc <= pb)
eps_p   = 0.03 .* pb;
diff_p  = pc - pb;
sq_p    = sqrt(diff_p.^2 + eps_p.^2);
pc_eff  = pb + 0.5 .* (diff_p + sq_p);
dpc_eff = 0.5 .* (1 + diff_p ./ sq_p);

Se_dr   = (pb ./ pc_eff).^lam;
Se_dr   = min(max(Se_dr, 1e-6), 1 - 1e-6);
SL_dr   = Sr + dS .* Se_dr;
dSL_dr  = -dS .* lam .* (pb.^lam) ./ (pc_eff.^(lam + 1)) .* dpc_eff;

% Drainage-Imbibition Hysteresis & Land Trapping (in porous matrix; zero in open fracture)
SCt = zeros(size(pc));
if strcmpi(modelType, 'DualCap_hyst')
    SC0 = 1 - BC.SL0_ref + 2e-3;
    SC_excess = max(SC_max - SC0, 0);
    SCt = (1 - wF) .* (SC_excess ./ (1 + BC.C_Land .* SC_excess));

    SL_turn = min(max(1 - SC_max, Sr + 1e-5), Smax - 1e-5);
    denom   = max(Smax - SL_turn, 1e-6);
    alpha_t = min(SCt ./ denom, 0.92);

    % Exact zero-drift C^1 hinge h(x): strictly 0 for x <= 0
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
