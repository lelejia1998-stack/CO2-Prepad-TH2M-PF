function eos = co2_props_table()
% CO2_PROPS_TABLE  Precomputed real-fluid CO2 thermophysical property tables
%   - Density rho(p,T) & derivatives: Peng-Robinson EOS (Peng & Robinson 1976)
%   - Dynamic viscosity mu(p,T)     : Fenghour-Wakeham-Vesovic (1998) correlation
%                                     J. Phys. Chem. Ref. Data 27(1), 31-44
%   Valid range: p in [0.1, 60] MPa, T in [280, 420] K (clamped outside).

Tc = 304.1282;    % critical temperature [K]
Pc = 7.3773e6;    % critical pressure [Pa]
om = 0.22394;     % acentric factor [-]
M  = 0.04401;     % molar mass [kg/mol]
R  = 8.3144626;   % universal gas constant [J/(mol K)]

a0    = 0.457235 * (R*Tc)^2 / Pc;
b     = 0.077796 * R*Tc / Pc;
kappa = 0.37464 + 1.54226*om - 0.26992*om^2;

% Fenghour-Wakeham-Vesovic (1998) viscosity constants
ekB = 251.196;    % epsilon/k_B [K]
av  = [0.235156, -0.491266, 5.211155e-2, 5.347906e-2, -1.537102e-2];
d11 =  0.4071119e-2;
d21 =  0.7198037e-4;
d64 =  0.2411697e-16;
d81 =  0.2971072e-22;
d82 = -0.1627888e-22;

pGrid = linspace(0.5e6, 60e6, 120);
TGrid = linspace(280, 420, 71);
[PP, TT] = ndgrid(pGrid, TGrid);
RHO = zeros(size(PP));
MU  = zeros(size(PP));

for i = 1:numel(pGrid)
    for j = 1:numel(TGrid)
        p = PP(i,j);  T = TT(i,j);
        alp = (1 + kappa*(1 - sqrt(T/Tc)))^2;
        a   = a0 * alp;
        A   = a*p / (R*T)^2;
        B   = b*p / (R*T);
        c   = [1, -(1-B), (A - 3*B^2 - 2*B), -(A*B - B^2 - B^3)];
        r   = roots(c);
        r   = real(r(abs(imag(r)) < 1e-8));
        r   = r(r > B);
        if numel(r) == 1
            Z = r;
        else
            % Minimum Gibbs free energy root selection via fugacity coefficient
            lnphi = zeros(size(r));
            for m = 1:numel(r)
                Zm = r(m);
                lnphi(m) = (Zm - 1) - log(Zm - B) ...
                    - A/(2*sqrt(2)*B)*log((Zm + (1+sqrt(2))*B)/(Zm + (1-sqrt(2))*B));
            end
            [~, idx] = min(lnphi);
            Z = r(idx);
        end
        rho = M * p / (Z * R * T);
        RHO(i,j) = rho;

        % Fenghour-Wakeham-Vesovic (1998) viscosity [Pa s]
        Ts   = T / ekB;
        lnTs = log(Ts);
        Sstar = exp(av(1) + av(2)*lnTs + av(3)*lnTs^2 + av(4)*lnTs^3 + av(5)*lnTs^4);
        eta0 = 1.00697 * sqrt(T) / Sstar; % uPa s
        deta = d11*rho + d21*rho^2 + d64*rho^6/(Ts^3) + d81*rho^8 + d82*rho^8/Ts;
        MU(i,j) = (eta0 + deta) * 1e-6;   % Pa s
    end
end

dp = pGrid(2) - pGrid(1);
dT = TGrid(2) - TGrid(1);
[dRdT, dRdP] = gradient(RHO, dT, dp);

F_rho  = griddedInterpolant(PP, TT, RHO,  'linear', 'nearest');
F_drdp = griddedInterpolant(PP, TT, dRdP, 'linear', 'nearest');
F_drdT = griddedInterpolant(PP, TT, dRdT, 'linear', 'nearest');
F_mu   = griddedInterpolant(PP, TT, MU,   'linear', 'nearest');

clampP = @(p) min(max(p, pGrid(1)), pGrid(end));
clampT = @(T) min(max(T, TGrid(1)), TGrid(end));

eos.rho  = @(p,T) F_rho( clampP(p), clampT(T));
eos.drdp = @(p,T) F_drdp(clampP(p), clampT(T));
eos.drdT = @(p,T) F_drdT(clampP(p), clampT(T));
eos.mu   = @(p,T) F_mu(  clampP(p), clampT(T));
end
