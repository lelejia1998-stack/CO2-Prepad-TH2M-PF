function out = THM_solver(P)
% THM_SOLVER  Stage 2: non-isothermal thermo-hydro-mechanical phase-field solver
%   - Q4 equal-order FEM for u, p, T, d
%   - AT2 phase field + history field H (spectral split of elastic strain eps_e = eps - beta*dT*I)
%   - Thermal stress: -3*beta_s*Keff(d)*(T - Tr)*I,  Keff(d) = g(d)*Kdr
%   - Energy balance: conduction + Darcy advection with SUPG stabilization
%   - Staggered scheme per time step: T -> [u,p] monolithic -> d

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'stage1'));

%% ---------------- mesh & FE data ----------------------------------------
M   = mesh_graded(P.mesh);
nn  = size(M.xy,1);  ne = size(M.conn,1);  ndu = 2*nn;
fprintf('[%s] Mesh: %d x %d elems, %d nodes | dT = %.1f K\n', ...
    P.caseName, M.nx, M.ny, nn, P.dT);

E = P.E; nu = P.nu;
lam = E*nu/((1+nu)*(1-2*nu));  mu = E/(2*(1+nu));
Kdr = lam + 2*mu/3;
Ks  = Kdr/(1 - P.alpha_m);
Gc  = P.Gc / (1 + min(M.he)/(2*P.ell));     % AT2 discrete correction
ell = P.ell;
FE  = fe_precompute_thm(M, lam+2*mu, lam, mu);

%% ---------------- boundary conditions -----------------------------------
x = M.xy(:,1); y = M.xy(:,2); tol = 1e-9;
xmin = P.mesh.x(1); xmax = P.mesh.x(2); ymin = P.mesh.y(1); ymax = P.mesh.y(2);
bot = find(abs(y-ymin)<tol);  lef = find(abs(x-xmin)<tol);
rig = find(abs(x-xmax)<tol);  top = find(abs(y-ymax)<tol);

fixU = false(ndu,1);  fixU(2*bot) = true;  fixU(2*lef-1) = true;
fext = zeros(ndu,1);
fext = edge_load(M, fext, rig, [P.Sxx 0]);
fext = edge_load(M, fext, top, [0 P.Syy]);

fixP = false(nn,1);  fixP([rig; top]) = true;
fixHM = [fixU; fixP];

crackN = bot(x(bot) <= P.crack.xc + P.crack.a0 + tol);
fixD = false(nn,1);  fixD(crackN) = true;

[~, injN] = min((x-P.inj(1)).^2 + (y-P.inj(2)).^2);
Qn = P.Q / P.symFactor;

% Thermal BCs: outer drained boundaries at Tr, injection node at Tinj
fixT = false(nn,1);  fixT([rig; top; injN]) = true;
Tbc  = P.Tr*ones(nn,1);  Tbc(injN) = P.Tinj;

%% ---------------- initial state -----------------------------------------
Hn  = zeros(ne,4);
d   = zeros(nn,1);  d(fixD) = 1;
d   = solve_pf(FE, M, Hn, d, fixD, Gc, ell);
p   = P.p0*ones(nn,1);  p(fixP) = P.pBC;
T   = P.Tr*ones(nn,1);
[gd, alp] = degrade(FE, M, d, P);
[Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
u = zeros(ndu,1);
u(~fixU) = Kuu(~fixU,~fixU) \ (fext(~fixU) + Qup(~fixU,:)*p);

%% ---------------- time loop ---------------------------------------------
tL = P.tList(:);  nst = numel(tL);
hist = struct('t',tL, 'p_inj',nan(nst,1), 'L',nan(nst,1), 'w_inj',nan(nst,1), ...
              'T_tip',nan(nst,1), 'iter',zeros(nst,1));
hist = record(hist, 1, M, P, u, p, d, T, injN);
un = u; pn = p; dn = d; Tn = T;
tic;
for n = 2:nst
    dt = tL(n) - tL(n-1);
    u = un; p = pn; d = dn; T = Tn;
    conv = false;
    for it = 1:P.maxIt
        [gd, alp, dg] = degrade(FE, M, d, P);
        Tg  = gp_value(FE, M, T);
        [~, e1] = strain_gp_thm(FE, M, u, Tg - P.Tr, P.beta_s, lam, mu);
        mob  = zeros(ne,4);  invM = zeros(ne,4);  phiG = zeros(ne,4);
        for g = 1:4
            w         = M.he .* max(e1(:,g), 0);
            mob(:,g)  = (P.km + dg(:,g).^P.xi .* w.^2/12) / P.mu_f;
            phiG(:,g) = min(max(P.phi_m + e1(:,g), 0), 1);
            invM(:,g) = phiG(:,g)*P.cf + max(alp(:,g)-phiG(:,g), 0)/Ks;
        end

        % --- 1. Temperature solve (conduction + Darcy advection + SUPG) ---
        if P.dT ~= 0
            TN = solve_T(FE, M, P, Tn, p, phiG, mob, dt, fixT, Tbc);
        else
            TN = Tn;
        end
        dTg = gp_value(FE, M, TN - P.Tr);

        % --- 2. Monolithic thermo-poro-elastic [u; p] solve ---
        [Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
        [Spp, Hpp] = assemble_SH(FE, invM, mob, nn);
        fth = assemble_fth(FE, gd, dTg, 3*P.beta_s*Kdr, ndu);
        Spt = assemble_Spt(FE, alp, phiG, 3*P.beta_s, nn);
        A   = [Kuu, -Qup; -Qup', -(Spp + dt*Hpp)];
        fQ  = zeros(nn,1);  fQ(injN) = Qn;
        b   = [fext + fth; -(Qup'*un + Spp*pn + Spt*(TN - Tn) + dt*fQ)];
        X   = [u; p];  X(fixHM) = [zeros(nnz(fixU),1); P.pBC*ones(nnz(fixP),1)];
        X   = solve_scaled(A, b, ~fixHM, X);
        uN  = X(1:ndu);  pN = X(ndu+1:end);

        % --- 3. Phase-field solve ---
        [psi, ~, trEe] = strain_gp_thm(FE, M, uN, dTg, P.beta_s, lam, mu);
        pg  = gp_value(FE, M, pN);
        H   = max(Hn, psi + (1-P.alpha_m)*pg.*max(trEe,0));
        dN  = solve_pf(FE, M, H, d, fixD, Gc, ell);
        dN  = min(max(dN, dn), 1);

        % --- 4. Convergence ---
        eu = norm(uN-u,inf)/max(norm(uN,inf),eps);
        ep = norm(pN-p,inf)/max(norm(pN-P.p0,inf),1);
        ed = norm(dN-d,inf);
        eT = norm(TN-T,inf)/max(abs(P.dT), 1);
        u = uN; p = pN; d = dN; T = TN;
        if it > 1 && eu < P.tol_u && ep < P.tol_p && ed < P.tol_d && eT < P.tol_T
            conv = true; break;
        end
    end
    Hn = H; un = u; pn = p; dn = d; Tn = T;
    hist = record(hist, n, M, P, u, p, d, T, injN);  hist.iter(n) = it;
    if ~conv && mod(n,5)==0
        fprintf('  ! step %d not fully converged (eu=%.1e ep=%.1e ed=%.1e eT=%.1e)\n', n, eu, ep, ed, eT);
    end
    if mod(n-1, 5) == 0 || n == nst
        fprintf('t=%5.1f s | it=%2d | p_inj=%6.2f MPa | L=%5.3f m | w_inj=%.2e m | %.0f s\n', ...
            tL(n), it, hist.p_inj(n)/1e6, hist.L(n), hist.w_inj(n), toc);
    end
end
out = struct('M',M,'u',u,'p',p,'d',d,'T',T,'H',Hn,'hist',hist, ...
             'wprof',crack_width(M,u,d),'Gc_eff',Gc);
end

%% ========================================================================
function FE = fe_precompute_thm(M, c11, c12, c33)
conn = M.conn;  ne = size(conn,1);
a  = 1/sqrt(3);  gpt = [-a -a; a -a; a a; -a a];
xe = reshape(M.xy(conn,1), ne, 4);  ye = reshape(M.xy(conn,2), ne, 4);
FE.conn  = conn;
FE.edofU = zeros(ne,8);  FE.edofU(:,1:2:end) = 2*conn-1;  FE.edofU(:,2:2:end) = 2*conn;
[ia8, ib8] = ndgrid(1:8,1:8);  ia8 = ia8(:)';  ib8 = ib8(:)';
[ia4, ib4] = ndgrid(1:4,1:4);  ia4 = ia4(:)';  ib4 = ib4(:)';
[iqa, iqb] = ndgrid(1:8,1:4);  iqa = iqa(:)';  iqb = iqb(:)';
FE.ia4 = ia4;  FE.ib4 = ib4;
for g = 1:4
    xi = gpt(g,1);  eta = gpt(g,2);
    N    = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
    dNxi = 0.25*[-(1-eta), (1-eta), (1+eta), -(1+eta)];
    dNet = 0.25*[-(1-xi), -(1+xi), (1+xi), (1-xi)];
    J11 = xe*dNxi';  J12 = ye*dNxi';  J21 = xe*dNet';  J22 = ye*dNet';
    dJ  = J11.*J22 - J12.*J21;
    dNdx = ( J22.*dNxi - J12.*dNet)./dJ;
    dNdy = (-J21.*dNxi + J11.*dNet)./dJ;
    B1 = zeros(ne,8);  B2 = B1;  B3 = B1;
    B1(:,1:2:end) = dNdx;  B2(:,2:2:end) = dNdy;
    B3(:,1:2:end) = dNdy;  B3(:,2:2:end) = dNdx;
    FE.N{g} = N;  FE.dJ(:,g) = dJ;
    FE.dNdx{g} = dNdx;  FE.dNdy{g} = dNdy;
    FE.B1{g} = B1;  FE.B2{g} = B2;  FE.B3{g} = B3;
    FE.KB{g} = c11*(B1(:,ia8).*B1(:,ib8) + B2(:,ia8).*B2(:,ib8)) ...
             + c12*(B1(:,ia8).*B2(:,ib8) + B2(:,ia8).*B1(:,ib8)) ...
             + c33*(B3(:,ia8).*B3(:,ib8));
    FE.QB{g} = (B1(:,iqa) + B2(:,iqa)) .* N(iqb);
    FE.DD{g} = dNdx(:,ia4).*dNdx(:,ib4) + dNdy(:,ia4).*dNdy(:,ib4);
    FE.NN{g} = N(ia4).*N(ib4);
end
FE.Iuu = FE.edofU(:,ia8);  FE.Juu = FE.edofU(:,ib8);
FE.Iq  = FE.edofU(:,iqa);  FE.Jq  = conn(:,iqb);
FE.Ip  = conn(:,ia4);      FE.Jp  = conn(:,ib4);
end

function T = solve_T(FE, M, P, Tn, p, phiG, mob, dt, fixT, Tbc)
% Implicit Euler for (rho*c)_m dT/dt + rho_f*cp_f*q.grad(T) - div(lam_eff grad(T)) = 0
% with streamline-upwind (SUPG) diffusion for high-Peclet fracture advection
nn = numel(Tn);  pe = p(M.conn);  ia = FE.ia4;  ib = FE.ib4;
Mt = 0;  Kt = 0;
for g = 1:4
    phi   = phiG(:,g);
    rhoc  = (1-phi)*P.rho_s*P.cp_s + phi*P.rho_f*P.cp_f;
    leff  = (1-phi)*P.lam_s        + phi*P.lam_f;
    % Darcy flux q = -mob * grad(p), advection coeff a = rho_f*cp_f*q
    qx = -mob(:,g) .* sum(FE.dNdx{g}.*pe, 2);
    qy = -mob(:,g) .* sum(FE.dNdy{g}.*pe, 2);
    ax = P.rho_f*P.cp_f * qx;
    ay = P.rho_f*P.cp_f * qy;
    an = sqrt(ax.^2 + ay.^2);
    Pe = an .* M.he ./ (2*leff);
    xi_s = Pe ./ (3 + Pe);                   % smooth upwind factor in [0,1)
    tau  = zeros(size(an));
    nz   = an > 1e-12;
    tau(nz) = 0.5 * M.he(nz) .* xi_s(nz) ./ an(nz);

    adv_i = ax.*FE.dNdx{g} + ay.*FE.dNdy{g}; % ne x 4
    wJ    = FE.dJ(:,g);
    Mt = Mt + (wJ .* rhoc) .* FE.NN{g};
    Kt = Kt + (wJ .* leff) .* FE.DD{g} ...
            + wJ .* (FE.N{g}(ia) .* adv_i(:,ib)) ...
            + (wJ .* tau) .* (adv_i(:,ia) .* adv_i(:,ib));   % streamline diffusion
end
Mmat = sparse(FE.Ip(:), FE.Jp(:), Mt(:), nn, nn);
Kmat = sparse(FE.Ip(:), FE.Jp(:), Kt(:), nn, nn);
At   = Mmat/dt + Kmat;
bt   = (Mmat/dt)*Tn;
T    = Tbc;  fr = ~fixT;
T(fr) = At(fr,fr) \ (bt(fr) - At(fr,fixT)*T(fixT));
end

function fth = assemble_fth(FE, gd, dTg, c3bK, ndu)
% f_th = int B_u^T [ 3*beta_s*Keff(d)*dT * m ] dV
fe = 0;
for g = 1:4
    s  = FE.dJ(:,g) .* gd(:,g) .* dTg(:,g) * c3bK;
    fe = fe + s .* (FE.B1{g} + FE.B2{g});
end
fth = accumarray(FE.edofU(:), fe(:), [ndu 1]);
end

function Spt = assemble_Spt(FE, alp, phiG, c3b, nn)
% S_pT = int 3*beta_s*(alpha - phi) N_p^T N_T dV
Vs = 0;
for g = 1:4
    Vs = Vs + (FE.dJ(:,g) .* c3b .* max(alp(:,g)-phiG(:,g), 0)) .* FE.NN{g};
end
Spt = sparse(FE.Ip(:), FE.Jp(:), Vs(:), nn, nn);
end

function [gd, alp, dg] = degrade(FE, M, d, P)
de = d(M.conn);  ne = size(de,1);
gd = zeros(ne,4);  alp = gd;  dg = gd;
for g = 1:4
    dg(:,g)  = de*FE.N{g}';
    gd(:,g)  = (1-P.kres)*(1-dg(:,g)).^2 + P.kres;
    alp(:,g) = 1 - gd(:,g)*(1-P.alpha_m);
end
end

function v = gp_value(FE, M, f)
fe = f(M.conn);  v = zeros(size(fe,1),4);
for g = 1:4, v(:,g) = fe*FE.N{g}'; end
end

function [psi, e1, trEe] = strain_gp_thm(FE, M, u, dTg, beta_s, lam, mu)
% Plane-strain elastic strain: eps_e = eps(u) - beta_s*dT*I (incl. eps_e,zz = -beta_s*dT)
Ue = u(FE.edofU);  ne = size(Ue,1);
psi = zeros(ne,4);  e1 = psi;  trEe = psi;
for g = 1:4
    eth = beta_s * dTg(:,g);
    exx = sum(FE.B1{g}.*Ue,2);  eyy = sum(FE.B2{g}.*Ue,2);  gxy = sum(FE.B3{g}.*Ue,2);
    c   = 0.5*(exx+eyy);  r = sqrt((0.5*(exx-eyy)).^2 + (0.5*gxy).^2);
    a1  = (c + r) - eth;  a2 = (c - r) - eth;  a3 = -eth;
    tr  = exx + eyy - 3*eth;
    psi(:,g)  = 0.5*lam*max(tr,0).^2 + mu*(max(a1,0).^2 + max(a2,0).^2 + max(a3,0).^2);
    e1(:,g)   = c + r;       % total max principal strain for crack aperture
    trEe(:,g) = tr;
end
end

function [Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn)
Vk = 0;  Vq = 0;
for g = 1:4
    Vk = Vk + (FE.dJ(:,g).*gd(:,g)) .* FE.KB{g};
    Vq = Vq + (FE.dJ(:,g).*alp(:,g)).* FE.QB{g};
end
Kuu = sparse(FE.Iuu(:), FE.Juu(:), Vk(:), ndu, ndu);
Qup = sparse(FE.Iq(:),  FE.Jq(:),  Vq(:), ndu, nn);
end

function [Spp, Hpp] = assemble_SH(FE, invM, mob, nn)
Vs = 0;  Vh = 0;
for g = 1:4
    Vs = Vs + (FE.dJ(:,g).*invM(:,g)) .* FE.NN{g};
    Vh = Vh + (FE.dJ(:,g).*mob(:,g))  .* FE.DD{g};
end
Spp = sparse(FE.Ip(:), FE.Jp(:), Vs(:), nn, nn);
Hpp = sparse(FE.Ip(:), FE.Jp(:), Vh(:), nn, nn);
end

function d = solve_pf(FE, M, H, d, fixD, Gc, ell)
nn = numel(d);  Vd = 0;  Vb = 0;
for g = 1:4
    Vd = Vd + (FE.dJ(:,g).*(Gc/ell + 2*H(:,g))) .* FE.NN{g} + (FE.dJ(:,g)*Gc*ell) .* FE.DD{g};
    Vb = Vb + (FE.dJ(:,g).*2.*H(:,g)) .* FE.N{g};
end
Ad = sparse(FE.Ip(:), FE.Jp(:), Vd(:), nn, nn);
bd = accumarray(M.conn(:), Vb(:), [nn 1]);
fr = ~fixD;  d(fixD) = 1;
d(fr) = Ad(fr,fr) \ (bd(fr) - Ad(fr,fixD)*d(fixD));
end

function x = solve_scaled(A, b, fr, x)
rhs = b(fr) - A(fr,~fr)*x(~fr);
Af  = A(fr,fr);
dg  = abs(diag(Af));  dg(dg==0) = 1;  s = 1./sqrt(dg);
S   = spdiags(s, 0, numel(s), numel(s));
x(fr) = s .* ((S*Af*S) \ (s.*rhs));
end

function f = edge_load(M, f, nodes, t)
[~, o] = sort(M.xy(nodes,1) + M.xy(nodes,2));  nodes = nodes(o);
L  = sqrt(sum(diff(M.xy(nodes,:)).^2, 2));
fn = accumarray([(1:numel(L))'; (2:numel(L)+1)'], [L/2; L/2]);
f(2*nodes-1) = f(2*nodes-1) + t(1)*fn;
f(2*nodes)   = f(2*nodes)   + t(2)*fn;
end

function w = crack_width(M, u, d)
Uy = reshape(u(2:2:end), M.nx+1, M.ny+1);
D  = reshape(d,          M.nx+1, M.ny+1);
w  = 2*sum(0.5*(Uy(:,1:end-1)+Uy(:,2:end)) .* (D(:,1:end-1)-D(:,2:end)), 2);
end

function hist = record(hist, n, M, P, u, p, d, T, injN)
hist.p_inj(n) = p(injN);
dB = d(1:M.nx+1);
xc = M.xv(dB > 0.9);
if isempty(xc), hist.L(n) = 0; else, hist.L(n) = 2*(max(xc) - P.crack.xc); end
w = crack_width(M, u, d);
[~, i0] = min(abs(M.xv - P.inj(1)));
hist.w_inj(n) = w(i0);
hist.T_tip(n) = min(T);
end
