function eos = co2_eos_table()
% CO2_EOS_TABLE  Precomputed Peng-Robinson EOS lookup table for CO2 density
%   Ref: Peng & Robinson (1976); Liu et al. (2025) Appendix A
%   Returns struct with griddedInterpolant functions:
%     eos.rho(p, T)   [kg/m^3]
%     eos.drdp(p, T)  [kg/(m^3 Pa)]
%     eos.drdT(p, T)  [kg/(m^3 K)]
%   Valid for p in [5, 50] MPa, T in [280, 420] K (clamped outside).

Tc = 304.1282;    % critical temperature [K]
Pc = 7.3773e6;    % critical pressure [Pa]
om = 0.22394;     % acentric factor [-]
M  = 0.04401;     % molar mass [kg/mol]
R  = 8.3144626;   % universal gas constant [J/(mol K)]

a0    = 0.457235 * (R*Tc)^2 / Pc;
b     = 0.077796 * R*Tc / Pc;
kappa = 0.37464 + 1.54226*om - 0.26992*om^2;

pGrid = linspace(5e6, 50e6, 91);
TGrid = linspace(280, 420, 71);
[PP, TT] = ndgrid(pGrid, TGrid);
RHO = zeros(size(PP));

for i = 1:numel(pGrid)
    for j = 1:numel(TGrid)
        p = PP(i,j);  T = TT(i,j);
        alp = (1 + kappa*(1 - sqrt(T/Tc)))^2;
        a   = a0 * alp;
        A   = a*p / (R*T)^2;
        B   = b*p / (R*T);
        % Z^3 - (1-B)Z^2 + (A - 3B^2 - 2B)Z - (AB - B^2 - B^3) = 0
        c = [1, -(1-B), (A - 3*B^2 - 2*B), -(A*B - B^2 - B^3)];
        r = roots(c);
        r = real(r(abs(imag(r)) < 1e-8));
        r = r(r > B);
        % In supercritical/liquid region pick minimum Gibbs energy root
        if numel(r) == 1
            Z = r;
        else
            Z = min(r); % dense (liquid/supercritical) phase at high pressure
        end
        RHO(i,j) = M * p / (Z * R * T);
    end
end

dp = pGrid(2) - pGrid(1);
dT = TGrid(2) - TGrid(1);
% RHO is ndgrid(p, T): dim 1 = p, dim 2 = T -> gradient returns [d/d(dim2), d/d(dim1)]
[dRdT, dRdP] = gradient(RHO, dT, dp);

F_rho  = griddedInterpolant(PP, TT, RHO,  'linear', 'nearest');
F_drdp = griddedInterpolant(PP, TT, dRdP, 'linear', 'nearest');
F_drdT = griddedInterpolant(PP, TT, dRdT, 'linear', 'nearest');

eos.rho  = @(p,T) F_rho( min(max(p,5e6),50e6), min(max(T,280),420) );
eos.drdp = @(p,T) F_drdp(min(max(p,5e6),50e6), min(max(T,280),420) );
eos.drdT = @(p,T) F_drdT(min(max(p,5e6),50e6), min(max(T,280),420) );
end
