function out = HF_solver(P)
% HF_SOLVER  Stage 1: hydro-mechanical phase-field hydraulic fracturing
%   - Q4 bilinear elements for u, p, d (equal order)
%   - AT2 phase field + history field H (spectral split of strain energy)
%   - Hybrid formulation: isotropic degradation g(d) in the stress
%   - Effective Biot coefficient  alpha(d) = 1 - g(d)(1 - alpha_m)
%   - Fracture permeability  k = km + d^xi * w^2/12,  w = he*<eps1>
%   - Staggered scheme: [u,p] monolithic (Picard on k, M)  <->  d
% Unknown ordering in the HM block: [ux1 uy1 ux2 uy2 ... | p1 p2 ...]

%% ---------------- mesh & FE data ----------------------------------------
M   = mesh_graded(P.mesh);
nn  = size(M.xy,1);  ne = size(M.conn,1);  ndu = 2*nn;
fprintf('Mesh: %d x %d elements, %d nodes, %d HM dofs\n', M.nx, M.ny, nn, 3*nn);

E = P.E; nu = P.nu;
lam = E*nu/((1+nu)*(1-2*nu));  mu = E/(2*(1+nu));
Kdr = lam + 2*mu/3;                         % drained bulk modulus
Ks  = Kdr/(1 - P.alpha_m);                  % solid grain bulk modulus
Gc  = P.Gc / (1 + min(M.he)/(2*P.ell));     % AT2 effective Gc (c_n = 1/2)
ell = P.ell;
FE  = fe_precompute(M, lam+2*mu, lam, mu);

%% ---------------- boundary conditions -----------------------------------
x = M.xy(:,1); y = M.xy(:,2); tol = 1e-9;
xmin = P.mesh.x(1); xmax = P.mesh.x(2); ymin = P.mesh.y(1); ymax = P.mesh.y(2);
bot = find(abs(y-ymin)<tol);  lef = find(abs(x-xmin)<tol);
rig = find(abs(x-xmax)<tol);  top = find(abs(y-ymax)<tol);

fixU = false(ndu,1);  fixU(2*bot) = true;  fixU(2*lef-1) = true;   % symmetry
fext = zeros(ndu,1);
fext = edge_load(M, fext, rig, [P.Sxx 0]);  % t = sigma0 * n
fext = edge_load(M, fext, top, [0 P.Syy]);

fixP = false(nn,1);  fixP([rig; top]) = true;                       % drained
fixHM = [fixU; fixP];

crackN = bot(x(bot) <= P.crack.xc + P.crack.a0 + tol);              % d = 1
fixD = false(nn,1);  fixD(crackN) = true;

[~, injN] = min((x-P.inj(1)).^2 + (y-P.inj(2)).^2);
Qn = P.Q / P.symFactor;

%% ---------------- initial state -----------------------------------------
Hn  = zeros(ne,4);
d   = zeros(nn,1);  d(fixD) = 1;
d   = solve_pf(FE, M, Hn, d, fixD, Gc, ell);
p   = P.p0*ones(nn,1);  p(fixP) = P.pBC;
[gd, alp] = degrade(FE, M, d, P);
[Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
u = zeros(ndu,1);
u(~fixU) = Kuu(~fixU,~fixU) \ (fext(~fixU) + Qup(~fixU,:)*p);
u0 = u;

%% ---------------- time loop ---------------------------------------------
tL = P.tList(:);  nst = numel(tL);
hist = struct('t',tL, 'p_inj',nan(nst,1), 'L',nan(nst,1), 'w_inj',nan(nst,1), 'iter',zeros(nst,1));
hist = record(hist, 1, M, P, u, p, d, injN);
snap = struct('t',{},'d',{},'p',{},'u',{});
un = u; pn = p; dn = d;
tic;
for n = 2:nst
    dt = tL(n) - tL(n-1);
    u = un; p = pn; d = dn;
    conv = false;
    for it = 1:P.maxIt
        % --- hydraulic/mechanical properties at Gauss points (Picard) ---
        [gd, alp, dg] = degrade(FE, M, d, P);
        [~, e1] = strain_gp(FE, M, u, lam, mu);
        mob  = zeros(ne,4);  invM = zeros(ne,4);
        for g = 1:4
            w      = M.he .* max(e1(:,g),0);                    % aperture
            mob(:,g)  = (P.km + dg(:,g).^P.xi .* w.^2/12) / P.mu_f;
            phi    = min(max(P.phi_m + e1(:,g), 0), 1);
            invM(:,g) = phi*P.cf + max(alp(:,g)-phi, 0)/Ks;
        end
        % --- monolithic poroelastic solve [u;p] ---
        [Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
        [Spp, Hpp] = assemble_SH(FE, invM, mob, nn);
        A  = [Kuu, -Qup; -Qup', -(Spp + dt*Hpp)];
        fQ = zeros(nn,1);  fQ(injN) = Qn;
        b  = [fext; -(Qup'*un + Spp*pn + dt*fQ)];
        X  = [u; p];  X(fixHM) = [zeros(nnz(fixU),1); P.pBC*ones(nnz(fixP),1)];
        X  = solve_scaled(A, b, ~fixHM, X);
        uN = X(1:ndu);  pN = X(ndu+1:end);
        % --- phase field ---
        [psi, ~, trE] = strain_gp(FE, M, uN, lam, mu);
        pg  = gp_value(FE, M, pN);
        H   = max(Hn, psi + (1-P.alpha_m)*pg.*max(trE,0));   % elastic + pore-pressure work
        dN  = solve_pf(FE, M, H, d, fixD, Gc, ell);
        dN  = min(max(dN, dn), 1);                              % irreversibility
        % --- convergence ---
        eu = norm(uN-u,inf)/max(norm(uN,inf),eps);
        ep = norm(pN-p,inf)/max(norm(pN-P.p0,inf),1);
        ed = norm(dN-d,inf);
        u = uN; p = pN; d = dN;
        if it > 1 && eu < P.tol_u && ep < P.tol_p && ed < P.tol_d
            conv = true; break;
        end
    end
    Hn = H; un = u; pn = p; dn = d;
    hist = record(hist, n, M, P, u, p, d, injN);  hist.iter(n) = it;
    if ~conv, fprintf('  ! step %d not converged (eu=%.1e ep=%.1e ed=%.1e)\n', n, eu, ep, ed); end
    fprintf('t=%7.3f s | it=%2d | p_inj=%7.3f MPa | L=%6.3f m | w_inj=%.3e m | %.0f s\n', ...
        tL(n), it, hist.p_inj(n)/1e6, hist.L(n), hist.w_inj(n), toc);
    if any(abs(P.snapTimes - tL(n)) < 1e-9)
        snap(end+1) = struct('t',tL(n),'d',d,'p',p,'u',u); %#ok<AGROW>
    end
end
out = struct('M',M,'u',u,'u0',u0,'p',p,'d',d,'H',Hn,'hist',hist,'snap',snap, ...
             'wprof',crack_width(M,u,d),'Gc_eff',Gc);
end

%% ========================================================================
function FE = fe_precompute(M, c11, c12, c33)
conn = M.conn;  ne = size(conn,1);
a  = 1/sqrt(3);  gpt = [-a -a; a -a; a a; -a a];
xe = reshape(M.xy(conn,1), ne, 4);  ye = reshape(M.xy(conn,2), ne, 4);
FE.conn  = conn;
FE.edofU = zeros(ne,8);  FE.edofU(:,1:2:end) = 2*conn-1;  FE.edofU(:,2:2:end) = 2*conn;
[ia8, ib8] = ndgrid(1:8,1:8);  ia8 = ia8(:)';  ib8 = ib8(:)';
[ia4, ib4] = ndgrid(1:4,1:4);  ia4 = ia4(:)';  ib4 = ib4(:)';
[iqa, iqb] = ndgrid(1:8,1:4);  iqa = iqa(:)';  iqb = iqb(:)';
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

function [psi, e1, trE] = strain_gp(FE, M, u, lam, mu)
Ue = u(FE.edofU);  ne = size(Ue,1);
psi = zeros(ne,4);  e1 = psi;  trE = psi;
for g = 1:4
    exx = sum(FE.B1{g}.*Ue,2);  eyy = sum(FE.B2{g}.*Ue,2);  gxy = sum(FE.B3{g}.*Ue,2);
    c = 0.5*(exx+eyy);  r = sqrt((0.5*(exx-eyy)).^2 + (0.5*gxy).^2);
    a1 = c + r;  a2 = c - r;
    psi(:,g) = 0.5*lam*max(exx+eyy,0).^2 + mu*(max(a1,0).^2 + max(a2,0).^2);
    e1(:,g)  = a1;  trE(:,g) = exx + eyy;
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
% (Gc/l + 2H) d - Gc*l*lap(d) = 2H   (AT2)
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
% w(x) = 2 * int_0^inf u_y (-dd/dy) dy  along each grid column (half model)
Uy = reshape(u(2:2:end), M.nx+1, M.ny+1);
D  = reshape(d,          M.nx+1, M.ny+1);
w  = 2*sum(0.5*(Uy(:,1:end-1)+Uy(:,2:end)) .* (D(:,1:end-1)-D(:,2:end)), 2);
end

function hist = record(hist, n, M, P, u, p, d, injN)
hist.p_inj(n) = p(injN);
dB = d(1:M.nx+1);                          % bottom row (y = 0)
xc = M.xv(dB > 0.9);
if isempty(xc), hist.L(n) = 0; else, hist.L(n) = 2*(max(xc) - P.crack.xc); end
w = crack_width(M, u, d);
[~, i0] = min(abs(M.xv - P.inj(1)));
hist.w_inj(n) = w(i0);
end
