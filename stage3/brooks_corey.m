function [SL, dSLdpc, krL, krC] = brooks_corey(pc, BC)
% BROOKS_COREY  Water saturation, derivative dSL/dpc, and relative permeabilities
%   Ref: Liu et al. (2025) Eqs. (35)-(37)
%   Smoothly regularized near pc <= pb to keep derivatives non-singular.

pb   = BC.pb;
lam  = BC.lambda;
Smax = BC.Smax;
Sr   = BC.Sr;
kmin = BC.kr_min;

% Smooth clamping of pc above pb using softplus-like transition
eps_p = 0.02 * pb;
pc_eff = pb + 0.5*((pc - pb) + sqrt((pc - pb).^2 + eps_p^2));
dpc_eff = 0.5*(1 + (pc - pb)./sqrt((pc - pb).^2 + eps_p^2));

Se = (pb ./ pc_eff).^lam;
Se = min(max(Se, 1e-6), 1 - 1e-6);

SL     = Sr + (Smax - Sr) * Se;
dSLdpc = -(Smax - Sr) * lam * (pb^lam) ./ (pc_eff.^(lam + 1)) .* dpc_eff;

krL = max(Se.^((2 + 3*lam)/lam), kmin);
krC = max((1 - Se).^2 .* (1 - Se.^((2 + lam)/lam)), kmin);
end
