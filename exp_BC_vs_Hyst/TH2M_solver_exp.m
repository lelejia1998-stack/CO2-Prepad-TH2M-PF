function out = TH2M_solver_exp(P)
% TH2M_SOLVER_EXP  Comparative experiment solver based directly on Stage 3/4
%   TH2M_solver.m, switching ONLY the two-phase constitutive model:
%     P.twoPhaseModel = 'RevBC_uniform' | 'DualCap_rev' | 'DualCap_hyst'
%   Records detailed diagnostic metrics to quantify CO2 pre-pad effects:
%     p_inj, L, w_inj, SC_inj, SC_wall, krL_wall, V_frac, V_w_inj, M_CO2_tot

baseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(baseDir, '..', 'stage1'));
addpath(fullfile(baseDir, '..', 'stage3'));

%% ---------------- EOS, mesh & FE precompute -----------------------------
eos = co2_eos_table();
M   = mesh_graded(P.mesh);
nn  = size(M.xy,1);  ne = size(M.conn,1);  ndu = 2*nn;
fprintf('[%s | %s] Mesh: %d x %d elems, %d nodes\n', ...
    P.caseName, P.twoPhaseModel, M.nx, M.ny, nn);

E = P.E; nu = P.nu;
lam = E*nu/((1+nu)*(1-2*nu));  mu = E/(2*(1+nu));
Kdr = lam + 2*mu/3;
Ks  = Kdr/(1 - P.alpha_m);
ell = P.ell;
Gc_el = (P.Gc / (1 + min(M.he)/(2*ell))) * ones(ne,1);
FE  = fe_precompute_exp(M, lam+2*mu, lam, mu);

%% ---------------- boundary conditions -----------------------------------
x = M.xy(:,1); y = M.xy(:,2); tol = 1e-9;
xmin = P.mesh.x(1); xmax = P.mesh.x(2); ymin = P.mesh.y(1); ymax = P.mesh.y(2);
bot = find(abs(y-ymin)<tol);  lef = find(abs(x-xmin)<tol);
rig = find(abs(x-xmax)<tol);  top = find(abs(y-ymax)<tol);

fixU = false(ndu,1);  fixU(2*bot) = true;  fixU(2*lef-1) = true;
fext = zeros(ndu,1);
fext = edge_load(M, fext, rig, [P.Sxx 0]);
fext = edge_load(M, fext, top, [0 P.Syy]);

fixP  = false(nn,1);  fixP([rig; top]) = true;
fix2P = [fixP; fixP];

crackN = bot(x(bot) <= P.crack.xc + P.crack.a0 + tol);
fixD = false(nn,1);  fixD(crackN) = true;

[~, injN] = min((x-P.inj(1)).^2 + (y-P.inj(2)).^2);
fixT = false(nn,1);  fixT([rig; top; injN]) = true;

% Identify matrix-wall probe region adjacent to initial/propagating crack
% (y in [2*ell, 6*ell], x in [xc, xc + 0.06] -> outside crack core d~0, inside leak-off zone)
ec = zeros(ne,2);
for kdim = 1:2
    ec(:,kdim) = mean(reshape(M.xy(M.conn,kdim), ne, 4), 2);
end
wallMask = (ec(:,1) >= P.crack.xc) & (ec(:,1) <= P.crack.xc + 0.06) & ...
           (ec(:,2) >= 2.0*ell)    & (ec(:,2) <= 6.0*ell);

%% ---------------- initial state -----------------------------------------
Hn  = zeros(ne,4);
d   = zeros(nn,1);  d(fixD) = 1;
d   = solve_pf(FE, M, Hn, d, fixD, Gc_el, ell);
pCR = P.p0 * ones(nn,1);   pCR(fixP) = P.pBC;
pc  = P.pc0 * ones(nn,1);  pc(fixP)  = P.pc0;
T   = P.Tr * ones(nn,1);

[gd, alp, dg] = degrade(FE, M, d, P);
% Initialize historical maximum CO2 saturation at Gauss points & nodes
SC_max_G = zeros(ne,4);
SL_initG = brooks_corey_hyst(gp_value(FE,M,pc), dg, SC_max_G, P.BC, P.twoPhaseModel);
SC_max_G = 1 - SL_initG;

SL_nG = SL_initG;
SC_nG = 1 - SL_nG;
SL_nod = brooks_corey_hyst(pc, d, 1 - P.SL0*ones(nn,1), P.BC, P.twoPhaseModel);
pFR    = pCR - SL_nod.*pc;

[Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
u = zeros(ndu,1);
u(~fixU) = Kuu(~fixU,~fixU) \ (fext(~fixU) + Qup(~fixU,:)*pFR);

%% ---------------- time loop ---------------------------------------------
tL = P.tList(:);  nst = numel(tL);
hist = struct('t',tL, 'p_inj',nan(nst,1), 'pc_inj',nan(nst,1), ...
              'SC_inj',nan(nst,1), 'L',nan(nst,1), 'w_inj',nan(nst,1), ...
              'T_min',nan(nst,1), 'V_frac',nan(nst,1), 'V_w_inj',zeros(nst,1), ...
              'M_CO2',nan(nst,1), 'SC_wall',nan(nst,1), 'krL_wall',nan(nst,1), ...
              'SCt_wall',nan(nst,1), 'iterG',zeros(nst,1));

SC_max_nod = 1 - SL_nod;
hist = record_exp(hist, 1, FE, M, P, eos, u, pCR, pc, d, T, ...
                  SL_nG, SC_max_G, SC_max_nod, dg, wallMask, injN, 0);

un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
Vw_cum = 0;
snap = struct('t',{},'d',{},'T',{},'pFR',{},'SC',{},'SCt',{},'krL',{});
hasSnaps = isfield(P, 'snapTimes') && ~isempty(P.snapTimes);
tic;

for k = 2:nst
    dt = tL(k) - tL(k-1);
    [QL_tot, QC_tot, Tinj_k] = P.injSchedule(tL(k));
    Vw_cum = Vw_cum + QL_tot * dt;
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

            [~, e1] = strain_gp_exp(FE, M, u, gp_value(FE,M,T-P.Tr), P.beta_s, lam, mu);
            k_abs = zeros(ne,4);  phiG = zeros(ne,4);
            for g = 1:4
                w          = M.he .* max(e1(:,g), 0);
                k_abs(:,g) = P.km + dg(:,g).^P.xi .* w.^2 / 12;
                phiG(:,g)  = min(max(P.phi_m + e1(:,g), 1e-4), 0.99);
            end

            % 1) Step T
            if abs(Tinj_k - P.Tr) > 1e-9 || max(abs(Tn - P.Tr)) > 1e-6
                T = solve_T_exp(FE, M, P, eos, Tn, pCR, pc, dg, SC_max_G, phiG, k_abs, dt, fixT, Tbc);
            else
                T = Tn;
            end

            % 2) Step [pCR, pc] (with frozen SC_max_G & exact SL_nG from step k-1)
            ev_cur = vol_strain_gp(FE, u);
            [pCR, pc, SL_curG] = solve_p_exp(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
                SL_nG, SC_nG, SC_max_G, T, Tn, ev_cur, ev_n, alp, dg, phiG, k_abs, Ks, Kdr, dt, ...
                fix2P, injN, QL_tot/P.symFactor, QC_tot/P.symFactor, Tinj_k);

            % 3) Step u
            SL_nod = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
            pFR    = pCR - SL_nod.*pc;
            dTg    = gp_value(FE, M, T - P.Tr);
            [Kuu, Qup] = assemble_uQ(FE, gd, alp, ndu, nn);
            fth   = assemble_fth(FE, gd, dTg, 3*P.beta_s*Kdr, ndu);
            u     = zeros(ndu,1);
            u(~fixU) = Kuu(~fixU,~fixU) \ (fext(~fixU) + fth(~fixU) + Qup(~fixU,:)*pFR);

            eT  = norm(T - T_prev, inf) / max(abs(P.dT), 1);
            epC = norm(pCR - pCR_prev, inf) / max(norm(pCR - P.p0, inf), 1e4);
            epc = norm(pc - pc_prev, inf) / max(norm(pc, inf), P.BC.pb_m);
            eu  = norm(u - u_prev, inf) / max(norm(u, inf), eps);
            if itS >= 2 && eT < P.tol_T && epC < P.tol_p && epc < P.tol_pc && eu < P.tol_u
                break;
            end
        end

        % 4) Step d
        dTg = gp_value(FE, M, T - P.Tr);
        [psi, ~, trEe] = strain_gp_exp(FE, M, u, dTg, P.beta_s, lam, mu);
        pFRg = gp_value(FE, M, pFR);
        H    = max(Hn, psi + (1-P.alpha_m)*pFRg.*max(trEe,0));
        d    = solve_pf(FE, M, H, d, fixD, Gc_el, ell);
        d    = min(max(d, dn), 1);

        if norm(d - d_prev, inf) < P.tol_d
            break;
        end
    end

    % Commit converged state & update historical maximum CO2 saturation
    [~, ~, dg_end] = degrade(FE, M, d, P);
    SL_nG    = brooks_corey_hyst(gp_value(FE,M,pc), dg_end, SC_max_G, P.BC, P.twoPhaseModel);
    SC_nG    = 1 - SL_nG;
    SC_max_G = max(SC_max_G, SC_nG);

    SL_nod     = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
    SC_max_nod = max(SC_max_nod, 1 - SL_nod);

    Hn = H; un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
    hist = record_exp(hist, k, FE, M, P, eos, u, pCR, pc, d, T, ...
                      SL_nG, SC_max_G, SC_max_nod, dg_end, wallMask, injN, Vw_cum);
    hist.iterG(k) = itG;

    if mod(k-1, 4) == 0 || k == nst || abs(tL(k)-P.t_switch) < 1e-6
        fprintf('t=%5.1f s | itG=%2d | p_inj=%5.2f MPa | L=%5.3f m | w=%.2e m | SC_w=%.3f | krL_w=%.3f | %.0fs\n', ...
            tL(k), itG, hist.p_inj(k)/1e6, hist.L(k), hist.w_inj(k), ...
            hist.SC_wall(k), hist.krL_wall(k), toc);
    end

    if hasSnaps && any(abs(P.snapTimes - tL(k)) < 1e-6)
        [SL_k, ~, krL_k, ~, SCt_k] = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
        pFR_k = pCR - SL_k.*pc;
        snap(end+1) = struct('t',tL(k),'d',d,'T',T,'pFR',pFR_k, ...
                             'SC',1-SL_k,'SCt',SCt_k,'krL',krL_k); %#ok<AGROW>
    end
end

[SL_end, ~, krL_end, ~, SCt_end] = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
pFR_end = pCR - SL_end.*pc;
out = struct('M',M,'u',u,'pCR',pCR,'pc',pc,'pFR',pFR_end,'SC',1-SL_end, ...
             'SCt',SCt_end,'krL',krL_end,'d',d,'T',T,'hist',hist,'snap',snap, ...
             'wprof',crack_width(M,u,d));
end

%% ========================================================================
function [pCR, pc, SL_G] = solve_p_exp(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
    SL_nG, SC_nG, SC_max_G, T, Tn, ev_cur, ev_n, alp, dg, phiG, k_abs, Ks, Kdr, dt, ...
    fix2P, injN, QL_vol, QC_vol, Tinj)
nn = numel(pCR);
artDiff = 0.0;
if isfield(P, 'artDiff') && ~isempty(P.artDiff), artDiff = P.artDiff; end

pCR_nG  = gp_value(FE, M, pCRn);  pc_nG = gp_value(FE, M, pcn);
T_G     = gp_value(FE, M, T);     T_nG  = gp_value(FE, M, Tn);
pFR_nG  = pCR_nG - SL_nG.*pc_nG;
rhoC_nG = eos.rho(pCR_nG, T_nG);
rhoL_nG = P.rho_L0*(1 + P.c_L*(pCR_nG - pc_nG - P.p0));

rhoC_inj = eos.rho(pCR(injN), Tinj);
rhoL_inj = P.rho_L0*(1 + P.c_L*(pCR(injN) - pc(injN) - P.p0));
fQC = zeros(nn,1);  fQC(injN) = rhoC_inj * QC_vol;
fQL = zeros(nn,1);  fQL(injN) = rhoL_inj * QL_vol;

for nit = 1:10
    pCR_G = gp_value(FE, M, pCR);  pc_G = gp_value(FE, M, pc);
    pCRe  = pCR(M.conn);           pce  = pc(M.conn);
    [SL_G, dSL_G, krL_G, krC_G] = brooks_corey_hyst(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel);
    SC_G   = 1 - SL_G;
    pFR_G  = pCR_G - SL_G.*pc_G;
    rhoC_G = eos.rho(pCR_G, T_G);
    drCdp  = eos.drdp(pCR_G, T_G);
    rhoL_G = P.rho_L0*(1 + P.c_L*(pCR_G - pc_G - P.p0));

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

        sC = phi.*(SC.*rC - SC_nG(:,g).*rhoC_nG(:,g))/dt + SC.*rC.*mech_term;
        sL = phi.*(SL.*rL - SL_nG(:,g).*rhoL_nG(:,g))/dt + SL.*rL.*mech_term;

        mC = rC .* krC_G(:,g) .* k_abs(:,g) / P.mu_C;
        mL = rL .* krL_G(:,g) .* k_abs(:,g) / P.mu_L;

        gpCRx = sum(FE.dNdx{g}.*pCRe, 2);  gpCRy = sum(FE.dNdy{g}.*pCRe, 2);
        gpcx  = sum(FE.dNdx{g}.*pce,  2);  gpcy  = sum(FE.dNdy{g}.*pce,  2);
        gpLRx = gpCRx - gpcx;              gpLRy = gpCRy - gpcy;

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

    max_ratio = max(abs(dpc) ./ max(pc, P.BC.pb_m));
    omega = min(1.0, 0.5 / max(max_ratio, 0.5));
    pCR = pCR + omega*dpCR;
    pc  = max(pc + omega*dpc, 0.5*P.BC.pb_f);
    pCR(fix2P(1:nn))    = P.pBC;
    pc(fix2P(nn+1:end)) = P.pc0;

    if norm(dpCR,inf)/max(norm(pCR-P.p0,inf),1e4) < 1e-4 && ...
       norm(dpc,inf)/max(norm(pc,inf),P.BC.pb_m) < 5e-4
        break;
    end
end
end

function T = solve_T_exp(FE, M, P, eos, Tn, pCR, pc, dg, SC_max_G, phiG, k_abs, dt, fixT, Tbc)
nn = numel(Tn);  ia = FE.ia4;  ib = FE.ib4;
pCRe  = pCR(M.conn);  pce = pc(M.conn);
pCR_G = gp_value(FE, M, pCR);  pc_G = gp_value(FE, M, pc);  T_G = gp_value(FE, M, Tn);
[SL_G, ~, krL_G, krC_G] = brooks_corey_hyst(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel);
SC_G   = 1 - SL_G;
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

function FE = fe_precompute_exp(M, c11, c12, c33)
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
for g = 1:4, ev(:,g) = sum((FE.B1{g} + FE.B2{g}).*Ue, 2); end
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

function [psi, e1, trEe] = strain_gp_exp(FE, M, u, dTg, beta_s, lam, mu)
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

function hist = record_exp(hist, k, FE, M, P, eos, u, pCR, pc, d, T, ...
                           SL_G, SC_max_G, SC_max_nod, dg, wallMask, injN, Vw_cum)
pc_G = gp_value(FE, M, pc);
[~, ~, krL_G, ~, SCt_G] = brooks_corey_hyst(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel);
SC_G = 1 - SL_G;

% Node value at injection point
SL_inj = brooks_corey_hyst(pc(injN), d(injN), SC_max_nod(injN), P.BC, P.twoPhaseModel);
hist.p_inj(k)  = pCR(injN) - SL_inj*pc(injN);
hist.pc_inj(k) = pc(injN);
hist.SC_inj(k) = 1 - SL_inj;

dB = d(1:M.nx+1);
xc = M.xv(dB > 0.9);
if isempty(xc), hist.L(k) = 0; else, hist.L(k) = 2*(max(xc) - P.crack.xc); end

w = crack_width(M, u, d);
[~, i0] = min(abs(M.xv - P.inj(1)));
hist.w_inj(k)  = w(i0);
% Total full-fracture volume (2 wings): 2 * integral_{xc}^{xmax} max(w,0) dx
hist.V_frac(k) = 2 * trapz(M.xv, max(w, 0));
hist.V_w_inj(k) = Vw_cum;
hist.T_min(k)  = min(T);

% Total CO2 mass inside the full domain (symFactor = 4)
pCR_G = gp_value(FE, M, pCR);
T_G   = gp_value(FE, M, T);
rC_G  = eos.rho(pCR_G, T_G);
hist.M_CO2(k) = P.symFactor * sum(sum(FE.dJ .* P.phi_m .* SC_G .* rC_G));

% Matrix leak-off wall averages (outside crack core, y in [2*ell, 6*ell])
wA = FE.dJ(wallMask, :);
A_tot = sum(wA(:));
hist.SC_wall(k)  = sum(sum(wA .* SC_G(wallMask,:)))  / A_tot;
hist.krL_wall(k) = sum(sum(wA .* krL_G(wallMask,:))) / A_tot;
hist.SCt_wall(k) = sum(sum(wA .* SCt_G(wallMask,:))) / A_tot;
end
