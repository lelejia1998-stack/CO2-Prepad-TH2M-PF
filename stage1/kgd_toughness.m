function [L, p, w0] = kgd_toughness(t, Q, Ep, Gc, L0)
% KGD_TOUGHNESS  Toughness-dominated KGD (zero viscosity, no leak-off,
% incompressible fluid) with a pre-existing crack of half-length L0.
%   Uniform net pressure p, Sneddon opening w = 4p/E' sqrt(L^2-x^2)
%   Volume  V = Q t = 2*pi*p*L^2/E'
%   Propagation K_I = p sqrt(pi L) = K_Ic = sqrt(E' Gc)
% Returns half-length L, net pressure p, opening at injection point w0.
V   = Q*t;
Kic = sqrt(Ep*Gc);
Lp  = (Ep*V/(2*sqrt(pi)*Kic)).^(2/3);
L   = max(L0, Lp);
p   = Ep*V./(2*pi*L.^2);
w0  = 4*p.*L/Ep;
end
