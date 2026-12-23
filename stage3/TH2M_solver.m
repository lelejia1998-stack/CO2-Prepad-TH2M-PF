function out = TH2M_solver(P)
% TH2M_SOLVER  Stage 3 & 4: Fully coupled non-isothermal CO2-water two-phase
%              flow + mechanics + AT2 phase-field hydraulic fracturing solver.
%   Ref: Liu et al. (2025) Computers and Geotechnics 188, 107596
%   Primary variables: u (displacement), d (phase field, d=1 broken),
%                      T (temperature), pCR (CO2 pressure), pc (capillary pressure)
%   Solution scheme (Algorithm 1):
%     Outer loop: alternate minimization between d and TH2M subloop
%     Inner loop: Step T (SUPG) -> Step [pCR,pc] (exact-residual Newton +
%                 fixed-stress split) -> Step u (thermo-poro-elasticity)

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'stage1'));

%% ---------------- EOS, mesh & FE precompute -----------------------------
eos = co2_eos_table();
M   = mesh_graded(P.mesh);
nn  = size(M.xy,1);  ne = size(M.conn,1);  ndu = 2*nn;
fprintf('[%s] Mesh: %d x %d elems, %d nodes | dT = %.1f K | fluid = %s\n', ...
    P.caseName, M.nx, M.ny, nn, P.dT, P.fluid);

E = P.E; nu = P.nu;
lam = E*nu/((1+nu)*(1-2*nu));  mu = E/(2*(1+nu));
Kdr = lam + 2*mu/3;
Ks  = Kdr/(1 - P.alpha_m);
ell = P.ell;
% Support spatially varying Gc (for Stage 4 weak interfaces) or scalar Gc
if isfield(P, 'Gc_elem') && ~isempty(P.Gc_elem)
    Gc_el = P.Gc_elem(:) / (1 + min(M.he)/(2*ell));
else
    Gc_el = (P.Gc / (1 + min(M.he)/(2*ell))) * ones(ne,1);
end
FE  = fe_precompute_th2m(M, lam+2*mu, lam, mu);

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
fix2P = [fixP; fixP];

crackN = bot(x(bot) <= P.crack.xc + P.crack.a0 + tol);
fixD = false(nn,1);  fixD(crackN) = true;

[~, injN] = min((x-P.inj(1)).^2 + (y-P.inj(2)).^2);
fixT = false(nn,1);  fixT([rig; top; injN]) = true;

%% ---------------- initial state -----------------------------------------
Hn  = zeros(ne,4);
d   = zeros(nn,1);  d(fixD) = 1;
d   = solve_pf(FE, M, Hn, d, fixD, Gc_el, ell);
pCR = P.p0 * ones(nn,1);   pCR(fixP) = P.pBC;
pc  = P.pc0 * ones(nn,1);  pc(fixP)  = P.pc0;
T   = P.Tr * ones(nn,1);

SL_init = brooks_corey(pc, P.BC);
pFR     = pCR - SL_init.*pc;
[gd, alp] = degrade(FE, M, d, P);
[Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
u = zeros(ndu,1);
u(~fixU) = Kuu(~fixU,~fixU) \ (fext(~fixU) + Qup(~fixU,:)*pFR);

%% ---------------- time loop ---------------------------------------------
tL = P.tList(:);  nst = numel(tL);
hist = struct('t',tL, 'p_inj',nan(nst,1), 'pc_inj',nan(nst,1), ...
              'SC_inj',nan(nst,1), 'L',nan(nst,1), 'w_inj',nan(nst,1), ...
              'T_min',nan(nst,1), 'iterG',zeros(nst,1));
hist = record_th2m(hist, 1, M, P, u, pCR, pc, d, T, injN);
un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
snap = struct('t',{},'d',{},'T',{},'pFR',{},'SC',{},'syy',{});
hasSnaps = isfield(P, 'snapTimes') && ~isempty(P.snapTimes);
tic;

for k = 2:nst
    dt = tL(k) - tL(k-1);
    [QL_tot, QC_tot, Tinj_k] = P.injSchedule(tL(k));
    Tbc = P.Tr*ones(nn,1);  Tbc(injN) = Tinj_k;

    u = un; pCR = pCRn; pc = pcn; d = dn; T = Tn;
    ev_n = vol_strain_gp(FE, un);

    % --- Outer loop: alternate minimization between d and TH2M ---
    for itG = 1:P.maxItG
        d_prev = d;
        [gd, alp, dg] = degrade(FE, M, d, P);

        % --- Inner loop: fixed-stress split TH2M coupling ---
        for itS = 1:P.maxItS
            T_prev = T;  pCR_prev = pCR;  pc_prev = pc;  u_prev = u;

            % Aperture, permeability & porosity from current u, d
            [~, e1] = strain_gp_th2m(FE, M, u, gp_value(FE,M,T-P.Tr), P.beta_s, lam, mu);
            k_abs = zeros(ne,4);  phiG = zeros(ne,4);
            for g = 1:4
                w          = M.he .* max(e1(:,g), 0);
                k_abs(:,g) = P.km + dg(:,g).^P.xi .* w.^2 / 12;
                phiG(:,g)  = min(max(P.phi_m + e1(:,g), 1e-4), 0.99);
            end

            % 1) Step T: Energy conservation with two-phase Darcy advection + SUPG
            if abs(Tinj_k - P.Tr) > 1e-9 || max(abs(Tn - P.Tr)) > 1e-6
                T = solve_T_2ph(FE, M, P, eos, Tn, pCR, pc, dg, phiG, k_abs, dt, fixT, Tbc);
            else
                T = Tn;
            end

            % 2) Step [pCR, pc]: Monolithic two-phase mass balance (Newton + fixed-stress)
            ev_cur = vol_strain_gp(FE, u);
            [pCR, pc] = solve_p_2ph(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
                T, Tn, ev_cur, ev_n, alp, dg, phiG, k_abs, Ks, Kdr, dt, ...
                fix2P, injN, QL_tot/P.symFactor, QC_tot/P.symFactor, Tinj_k);

            % 3) Step u: Thermo-poro-elastic mechanics with equivalent pFR
            SL_n  = brooks_corey(pc, P.BC);
            pFR   = pCR - SL_n.*pc;
            dTg   = gp_value(FE, M, T - P.Tr);
            [Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
            fth   = assemble_fth(FE, gd, dTg, 3*P.beta_s*Kdr, ndu);
            u     = zeros(ndu,1);
            u(~fixU) = Kuu(~fixU,~fixU) \ (fext(~fixU) + fth(~fixU) + Qup(~fixU,:)*pFR);

            % Inner convergence check
            eT  = norm(T - T_prev, inf) / max(abs(P.dT), 1);
            epC = norm(pCR - pCR_prev, inf) / max(norm(pCR - P.p0, inf), 1e4);
            epc = norm(pc - pc_prev, inf) / max(norm(pc, inf), P.BC.pb);
            eu  = norm(u - u_prev, inf) / max(norm(u, inf), eps);
            if itS >= 2 && eT < P.tol_T && epC < P.tol_p && epc < P.tol_pc && eu < P.tol_u
                break;
            end
        end

        % 4) Step d: AT2 phase field with thermo-poro-elastic driving force
        dTg = gp_value(FE, M, T - P.Tr);
        [psi, ~, trEe] = strain_gp_th2m(FE, M, u, dTg, P.beta_s, lam, mu);
        pFRg = gp_value(FE, M, pFR);
        H    = max(Hn, psi + (1-P.alpha_m)*pFRg.*max(trEe,0));
        d    = solve_pf(FE, M, H, d, fixD, Gc_el, ell);
        d    = min(max(d, dn), 1);

        ed = norm(d - d_prev, inf);
        if ed < P.tol_d
            break;
        end
    end

    Hn = H; un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
    hist = record_th2m(hist, k, M, P, u, pCR, pc, d, T, injN);
    hist.iterG(k) = itG;
    if mod(k-1, 5) == 0 || k == nst || k <= 5
        fprintf('t=%6.2f s | itG=%2d | p_inj=%6.2f MPa | SC=%.3f | L=%5.3f m | w=%.2e m | %.0f s\n', ...
            tL(k), itG, hist.p_inj(k)/1e6, hist.SC_inj(k), hist.L(k), hist.w_inj(k), toc);
    end
    if hasSnaps && any(abs(P.snapTimes - tL(k)) < 1e-6)
        SL_k  = brooks_corey(pc, P.BC);
        pFR_k = pCR - SL_k.*pc;
        syy_k = nodal_stress_yy(FE, M, P, u, d, pFR_k, T, lam, mu, Kdr);
        snap(end+1) = struct('t',tL(k),'d',d,'T',T,'pFR',pFR_k,'SC',1-SL_k,'syy',syy_k); %#ok<AGROW>
    end
end

SL_end = brooks_corey(pc, P.BC);
pFR_end = pCR - SL_end.*pc;
syy_end = nodal_stress_yy(FE, M, P, u, d, pFR_end, T, lam, mu, Kdr);
out = struct('M',M,'u',u,'pCR',pCR,'pc',pc,'pFR',pFR_end,'SC',1-SL_end, ...
             'd',d,'T',T,'syy',syy_end,'H',Hn,'hist',hist,'snap',snap, ...
             'wprof',crack_width(M,u,d));
end

%% ========================================================================
function [pCR, pc] = solve_p_2ph(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
    T, Tn, ev_cur, ev_n, alp, dg, phiG, k_abs, Ks, Kdr, dt, fix2P, injN, QL_vol, QC_vol, Tinj)
% Exact-residual Modified-Newton + Fixed-Stress Split for [pCR; pc]
% Includes:
%   - Smooth fracture rel-perm transition (Brooks-Corey in matrix -> linear in crack)
%   - Conservative upwind/artificial capillary diffusion (P.artDiff) to suppress
%     advection-dominated saturation ripples
nn = numel(pCR);  ia = FE.ia4;  ib = FE.ib4;
artDiff = 0.0;
if isfield(P, 'artDiff') && ~isempty(P.artDiff), artDiff = P.artDiff; end
pCR_nG = gp_value(FE, M, pCRn);  pc_nG = gp_value(FE, M, pcn);
T_G    = gp_value(FE, M, T);     T_nG  = gp_value(FE, M, Tn);
[SL_nG, ~, ~, ~] = brooks_corey(pc_nG, P.BC);
SC_nG  = 1 - SL_nG;
pFR_nG = pCR_nG - SL_nG.*pc_nG;
rhoC_nG = eos.rho(pCR_nG, T_nG);
rhoL_nG = P.rho_L0*(1 + P.c_L*(pCR_nG - pc_nG - P.p0));

% Mass injection rates at injection node
rhoC_inj = eos.rho(pCR(injN), Tinj);
rhoL_inj = P.rho_L0*(1 + P.c_L*(pCR(injN) - pc(injN) - P.p0));
fQC = zeros(nn,1);  fQC(injN) = rhoC_inj * QC_vol;
fQL = zeros(nn,1);  fQL(injN) = rhoL_inj * QL_vol;

for nit = 1:3
    pCR_G = gp_value(FE, M, pCR);  pc_G = gp_value(FE, M, pc);
    pCRe  = pCR(M.conn);           pce  = pc(M.conn);
    [SL_G, dSL_G, krL_BC, krC_BC] = brooks_corey(pc_G, P.BC);
    SC_G   = 1 - SL_G;
    % Smoothly transition from Brooks-Corey (matrix) to linear rel-perm (open fracture)
    wF     = dg.^2;
    krL_G  = (1 - wF).*krL_BC + wF.*max(SL_G, P.BC.kr_min);
    krC_G  = (1 - wF).*krC_BC + wF.*max(SC_G, P.BC.kr_min);
    pFR_G  = pCR_G - SL_G.*pc_G;
    rhoC_G = eos.rho(pCR_G, T_G);
    drCdp  = eos.drdp(pCR_G, T_G);
    rhoL_G = P.rho_L0*(1 + P.c_L*(pCR_G - pc_G - P.p0));

    % Lumped storage terms (ne x 4) for Discrete Maximum Principle + diffusion (ne x 16)
    mCC = 0; mCc = 0; mWC = 0; mWc = 0;
    dCC = 0; dCc = 0; dWC = 0; dWc = 0;
    rCe = 0; rWe = 0;
    for g = 1:4
        wJ   = FE.dJ(:,g);
        phi  = phiG(:,g);  al = alp(:,g);  invM = max(al - phi, 0)/Ks;
        SL   = SL_G(:,g);  SC = SC_G(:,g); dSL  = dSL_G(:,g);
        rC   = rhoC_G(:,g); rL = rhoL_G(:,g);
        gamC = SL + pc_G(:,g).*dSL;

        dEv  = (ev_cur(:,g) - ev_n(:,g))/dt;
        dTd  = (T_G(:,g)    - T_nG(:,g))/dt;
        dpFR = (pFR_G(:,g)  - pFR_nG(:,g))/dt;
        mech_term = al.*dEv - 3*P.beta_s*(al - phi).*dTd + invM.*dpFR;

        % Nodal mass-balance residuals (exact time differences)
        sC = phi.*(SC.*rC - SC_nG(:,g).*rhoC_nG(:,g))/dt + SC.*rC.*mech_term;
        sL = phi.*(SL.*rL - SL_nG(:,g).*rhoL_nG(:,g))/dt + SL.*rL.*mech_term;

        mC = rC .* krC_G(:,g) .* k_abs(:,g) / P.mu_C;
        mL = rL .* krL_G(:,g) .* k_abs(:,g) / P.mu_L;

        gpCRx = sum(FE.dNdx{g}.*pCRe, 2);  gpCRy = sum(FE.dNdy{g}.*pCRe, 2);
        gpcx  = sum(FE.dNdx{g}.*pce,  2);  gpcy  = sum(FE.dNdy{g}.*pce,  2);
        gpLRx = gpCRx - gpcx;              gpLRy = gpCRy - gpcy;

        % Conservative artificial saturation diffusion: D_art = 0.5*artDiff*he*|q_tot|
        if artDiff > 0
            qtx = -(krC_G(:,g).*k_abs(:,g)/P.mu_C).*gpCRx - (krL_G(:,g).*k_abs(:,g)/P.mu_L).*gpLRx;
            qty = -(krC_G(:,g).*k_abs(:,g)/P.mu_C).*gpCRy - (krL_G(:,g).*k_abs(:,g)/P.mu_L).*gpLRy;
            Dart  = 0.5 * artDiff * M.he .* sqrt(qtx.^2 + qty.^2);
            mArtC = rC .* Dart .* (-dSL);
            mArtL = rL .* Dart .* (-dSL);
        else
            mArtC = 0;  mArtL = 0;
        end

        rCe = rCe + (wJ.*sC).*FE.N{g} ...
                  + (wJ.*mC).*(FE.dNdx{g}.*gpCRx + FE.dNdy{g}.*gpCRy) ...
                  + (wJ.*mArtC).*(FE.dNdx{g}.*gpcx + FE.dNdy{g}.*gpcy);
        rWe = rWe + (wJ.*sL).*FE.N{g} ...
                  + (wJ.*mL).*(FE.dNdx{g}.*gpLRx + FE.dNdy{g}.*gpLRy) ...
                  - (wJ.*mArtL).*(FE.dNdx{g}.*gpcx + FE.dNdy{g}.*gpcy);

        % Lumped Jacobian storage + Fixed-Stress Split stabilization (al^2/Kdr)
        fs  = (al.^2 / Kdr);
        cCC = (phi.*SC.*drCdp(:,g) + SC.*rC.*(invM + fs))/dt;
        cCc = (-phi.*rC.*dSL       - SC.*rC.*(invM.*gamC + fs.*SL))/dt;
        cWC = (phi.*SL.*rL*P.c_L   + SL.*rL.*(invM + fs))/dt;
        cWc = (-phi.*SL.*rL*P.c_L + phi.*rL.*dSL - SL.*rL.*(invM.*gamC + fs.*SL))/dt;

        mCC = mCC + (wJ.*cCC).*FE.N{g};
        mCc = mCc + (wJ.*cCc).*FE.N{g};
        mWC = mWC + (wJ.*cWC).*FE.N{g};
        mWc = mWc + (wJ.*cWc).*FE.N{g};
        dCC = dCC + (wJ.*mC).*FE.DD{g};
        dCc = dCc + (wJ.*mArtC).*FE.DD{g};
        dWC = dWC + (wJ.*mL).*FE.DD{g};
        dWc = dWc - (wJ.*(mL + mArtL)).*FE.DD{g};
    end

    RC = accumarray(M.conn(:), rCe(:), [nn 1]) - fQC;
    RW = accumarray(M.conn(:), rWe(:), [nn 1]) - fQL;
    R  = [RC; RW];  R(fix2P) = 0;

    KCC = spdiags(accumarray(M.conn(:), mCC(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dCC(:), nn, nn);
    KCc = spdiags(accumarray(M.conn(:), mCc(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dCc(:), nn, nn);
    KWC = spdiags(accumarray(M.conn(:), mWC(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dWC(:), nn, nn);
    KWc = spdiags(accumarray(M.conn(:), mWc(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dWc(:), nn, nn);
    J   = [KCC, KCc; KWC, KWc];

    dx = zeros(2*nn,1);
    dx = solve_scaled(J, -R, ~fix2P, dx);
    dpCR = dx(1:nn);  dpc = dx(nn+1:end);

    % Damping on pc if jump is large relative to capillary scale
    max_ratio = max(abs(dpc) ./ max(pc, P.BC.pb));
    omega = min(1.0, 0.5 / max(max_ratio, 0.5));
    pCR = pCR + omega*dpCR;
    pc  = max(pc + omega*dpc, 0.5*P.BC.pb);
    pCR(fix2P(1:nn))  = P.pBC;
    pc(fix2P(nn+1:end)) = P.pc0;

    if norm(dpCR,inf)/max(norm(pCR-P.p0,inf),1e4) < 1e-4 && ...
       norm(dpc,inf)/max(norm(pc,inf),P.BC.pb)   < 5e-4
        break;
    end
end
end

function T = solve_T_2ph(FE, M, P, eos, Tn, pCR, pc, dg, phiG, k_abs, dt, fixT, Tbc)
% Two-phase energy conservation with conduction + Darcy advection + SUPG
nn = numel(Tn);  ia = FE.ia4;  ib = FE.ib4;
pCRe = pCR(M.conn);  pce = pc(M.conn);
pCR_G = gp_value(FE, M, pCR);  pc_G = gp_value(FE, M, pc);  T_G = gp_value(FE, M, Tn);
[SL_G, ~, krL_BC, krC_BC] = brooks_corey(pc_G, P.BC);
SC_G   = 1 - SL_G;
wF     = dg.^2;
krL_G  = (1 - wF).*krL_BC + wF.*max(SL_G, P.BC.kr_min);
krC_G  = (1 - wF).*krC_BC + wF.*max(SC_G, P.BC.kr_min);
rhoC_G = eos.rho(pCR_G, T_G);
rhoL_G = P.rho_L0*(1 + P.c_L*(pCR_G - pc_G - P.p0));

Mt = 0;  Kt = 0;
for g = 1:4
    phi  = phiG(:,g);  SL = SL_G(:,g);  SC = SC_G(:,g);
    rC   = rhoC_G(:,g); rL = rhoL_G(:,g);
    rhoc = (1-phi)*P.rho_s*P.cp_s + phi.*(SL.*rL*P.cp_L + SC.*rC*P.cp_C);
    leff = (1-phi)*P.lam_s        + phi.*(SL*P.lam_L    + SC*P.lam_C);

    gpCRx = sum(FE.dNdx{g}.*pCRe, 2);  gpCRy = sum(FE.dNdy{g}.*pCRe, 2);
    gpLRx = gpCRx - sum(FE.dNdx{g}.*pce, 2);
    gpLRy = gpCRy - sum(FE.dNdy{g}.*pce, 2);

    qCx = -(krC_G(:,g).*k_abs(:,g)/P.mu_C).*gpCRx;
    qCy = -(krC_G(:,g).*k_abs(:,g)/P.mu_C).*gpCRy;
    qLx = -(krL_G(:,g).*k_abs(:,g)/P.mu_L).*gpLRx;
    qLy = -(krL_G(:,g).*k_abs(:,g)/P.mu_L).*gpLRy;

    ax = rL*P.cp_L.*qLx + rC*P.cp_C.*qCx;
    ay = rL*P.cp_L.*qLy + rC*P.cp_C.*qCy;
    an = sqrt(ax.^2 + ay.^2);
    Pe = an .* M.he ./ (2*leff);
    xi_s = Pe ./ (3 + Pe);
    tau  = zeros(size(an));  nz = an > 1e-12;
    tau(nz) = 0.5 * M.he(nz) .* xi_s(nz) ./ an(nz);

    adv_i = ax.*FE.dNdx{g} + ay.*FE.dNdy{g};
    wJ    = FE.dJ(:,g);
    Mt = Mt + (wJ .* rhoc) .* FE.NN{g};
    Kt = Kt + (wJ .* leff) .* FE.DD{g} ...
            + wJ .* (FE.N{g}(ia) .* adv_i(:,ib)) ...
            + (wJ .* tau) .* (adv_i(:,ia) .* adv_i(:,ib));
end
Mmat = sparse(FE.Ip(:), FE.Jp(:), Mt(:), nn, nn);
Kmat = sparse(FE.Ip(:), FE.Jp(:), Kt(:), nn, nn);
At   = Mmat/dt + Kmat;
bt   = (Mmat/dt)*Tn;
T    = Tbc;  fr = ~fixT;
T(fr) = At(fr,fr) \ (bt(fr) - At(fr,fixT)*T(fixT));
end

function FE = fe_precompute_th2m(M, c11, c12, c33)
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

function ev = vol_strain_gp(FE, u)
Ue = u(FE.edofU);  ev = zeros(size(Ue,1),4);
for g = 1:4
    ev(:,g) = sum((FE.B1{g} + FE.B2{g}).*Ue, 2);
end
end

function fth = assemble_fth(FE, gd, dTg, c3bK, ndu)
fe = 0;
for g = 1:4
    s  = FE.dJ(:,g) .* gd(:,g) .* dTg(:,g) * c3bK;
    fe = fe + s .* (FE.B1{g} + FE.B2{g});
end
fth = accumarray(FE.edofU(:), fe(:), [ndu 1]);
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

function [psi, e1, trEe] = strain_gp_th2m(FE, M, u, dTg, beta_s, lam, mu)
Ue = u(FE.edofU);  ne = size(Ue,1);
psi = zeros(ne,4);  e1 = psi;  trEe = psi;
for g = 1:4
    eth = beta_s * dTg(:,g);
    exx = sum(FE.B1{g}.*Ue,2);  eyy = sum(FE.B2{g}.*Ue,2);  gxy = sum(FE.B3{g}.*Ue,2);
    c   = 0.5*(exx+eyy);  r = sqrt((0.5*(exx-eyy)).^2 + (0.5*gxy).^2);
    a1  = (c + r) - eth;  a2 = (c - r) - eth;  a3 = -eth;
    tr  = exx + eyy - 3*eth;
    psi(:,g)  = 0.5*lam*max(tr,0).^2 + mu*(max(a1,0).^2 + max(a2,0).^2 + max(a3,0).^2);
    e1(:,g)   = c + r;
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

function d = solve_pf(FE, M, H, d, fixD, Gc_el, ell)
nn = numel(d);  Vd = 0;  Vb = 0;
for g = 1:4
    Vd = Vd + (FE.dJ(:,g).*(Gc_el/ell + 2*H(:,g))) .* FE.NN{g} + (FE.dJ(:,g).*Gc_el*ell) .* FE.DD{g};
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

function syy = nodal_stress_yy(FE, M, P, u, d, pFR, T, lam, mu, Kdr)
% Area-weighted nodal average of total vertical stress sigma_yy [Pa]
nn = size(M.xy,1);  Ue = u(FE.edofU);
[gd, alp] = degrade(FE, M, d, P);
pFRg = gp_value(FE, M, pFR);
dTg  = gp_value(FE, M, T - P.Tr);
num = zeros(nn,1);  den = zeros(nn,1);
for g = 1:4
    exx = sum(FE.B1{g}.*Ue, 2);  eyy = sum(FE.B2{g}.*Ue, 2);
    sig = gd(:,g).*(lam*exx + (lam+2*mu)*eyy) - alp(:,g).*pFRg(:,g) ...
        - 3*P.beta_s*(gd(:,g)*Kdr).*dTg(:,g);
    wN  = FE.dJ(:,g) .* FE.N{g};
    num = num + accumarray(M.conn(:), reshape(wN.*sig,[],1), [nn 1]);
    den = den + accumarray(M.conn(:), reshape(wN,[],1),      [nn 1]);
end
syy = num ./ max(den, eps);
end

function hist = record_th2m(hist, k, M, P, u, pCR, pc, d, T, injN)
SL = brooks_corey(pc(injN), P.BC);
hist.p_inj(k)  = pCR(injN) - SL*pc(injN);
hist.pc_inj(k) = pc(injN);
hist.SC_inj(k) = 1 - SL;
dB = d(1:M.nx+1);
xc = M.xv(dB > 0.9);
if isempty(xc), hist.L(k) = 0; else, hist.L(k) = 2*(max(xc) - P.crack.xc); end
w = crack_width(M, u, d);
[~, i0] = min(abs(M.xv - P.inj(1)));
hist.w_inj(k) = w(i0);
hist.T_min(k) = min(T);
end
