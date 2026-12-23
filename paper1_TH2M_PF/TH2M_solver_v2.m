function out = TH2M_solver_v2(P)
% TH2M_SOLVER_V2  Publication-grade non-isothermal CO2-water two-phase
%                 thermo-hydro-mechanical phase-field fracturing solver.
%
% Upgrades over Stage 3/4 solver:
%   1) Variationally consistent Miehe spectral split for elastic stress &
%      exact algorithmic SPD tangent C_eff -> NO crack-face interpenetration
%      under compressive in-situ stress (eliminates negative crack width!).
%   2) Anisotropic Poiseuille fracture permeability tensor (Liu 2025 Eq. 40):
%      K = km*I + d^xi*(w^2/12)*(I - n_Gamma x n_Gamma)
%   3) Real CO2 thermophysical properties: PR-EOS density rho_C(p,T) AND
%      Fenghour-Wakeham-Vesovic variable viscosity mu_C(p,T) (optional const).
%   4) Dual-regime matrix-fracture capillary/rel-perm + Land Drainage-Imbibition
%      hysteresis & capillary trapping ('RevBC_uniform' | 'DualCap_rev' | 'DualCap_hyst').
%   5) Thermal-pressure fixed-stress split stabilization in two-phase solver.
%   6) Supports degenerate single-phase water mode (P.singlePhase = true) for KGD.

baseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(baseDir, '..', 'stage1'));

%% ---------------- EOS, mesh & FE precompute -----------------------------
eos = co2_props_table();
M   = mesh_graded(P.mesh);
nn  = size(M.xy,1);  ne = size(M.conn,1);  ndu = 2*nn;
if ~isfield(P, 'singlePhase'),       P.singlePhase       = false; end
if ~isfield(P, 'singlePhasePrepad'), P.singlePhasePrepad = false; end
if ~isfield(P, 'varMuC'),            P.varMuC            = true;  end
if ~isfield(P, 'anisoPerm'),   P.anisoPerm   = true;  end
if ~isfield(P, 'spectralU'),   P.spectralU   = true;  end

fprintf('[%s | %s | varMu=%d | anisoK=%d | specU=%d] Mesh: %dx%d (%d nodes)\n', ...
    P.caseName, P.twoPhaseModel, P.varMuC, P.anisoPerm, P.spectralU, M.nx, M.ny, nn);

E = P.E; nu = P.nu;
lam = E*nu/((1+nu)*(1-2*nu));  mu = E/(2*(1+nu));
Kdr = lam + 2*mu/3;
Ks  = Kdr / max(1 - P.alpha_m, 1e-6);
ell = P.ell;
Gc_el = (P.Gc / (1 + min(M.he)/(2*ell))) * ones(ne,1);
FE  = fe_precompute_v2(M);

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

% Matrix-wall probe region adjacent to initial crack (for leak-off diagnostics)
ec = zeros(ne,2);
for kdim = 1:2
    ec(:,kdim) = mean(reshape(M.xy(M.conn,kdim), ne, 4), 2);
end
wallMask = (ec(:,1) >= P.crack.xc) & (ec(:,1) <= P.crack.xc + 0.06) & ...
           (ec(:,2) >= 1.5*ell)    & (ec(:,2) <= 4.0*ell);

%% ---------------- initial state -----------------------------------------
Hn  = zeros(ne,4);
d   = zeros(nn,1);  d(fixD) = 1;
d   = solve_pf(FE, M, Hn, d, fixD, Gc_el, ell);
pCR = P.p0 * ones(nn,1);   pCR(fixP) = P.pBC;
pc  = P.pc0 * ones(nn,1);  pc(fixP)  = P.pc0;
T   = P.Tr * ones(nn,1);

[gd, alp, dg] = degrade(FE, M, d, P);
if P.singlePhase
    SL_initG = ones(ne,4);
    SC_max_G = zeros(ne,4);
    SL_nG = SL_initG;  SC_nG = zeros(ne,4);
    SL_nod = ones(nn,1);  SC_max_nod = zeros(nn,1);
    pFR = pCR;
else
    SC_max_G = zeros(ne,4);
    SL_initG = brooks_corey_hyst(gp_value(FE,M,pc), dg, SC_max_G, P.BC, P.twoPhaseModel);
    SC_max_G = 1 - SL_initG;
    SL_nG = SL_initG;  SC_nG = 1 - SL_nG;
    SL_nod = brooks_corey_hyst(pc, d, zeros(nn,1), P.BC, P.twoPhaseModel);
    SC_max_nod = 1 - SL_nod;
    pFR = pCR - SL_nod.*pc;
end

u = zeros(ndu,1);
u = solve_u_spectral(FE, M, P, u, gd, alp, pFR, zeros(ne,4), lam, mu, Kdr, fext, fixU);
u0 = u;

%% ---------------- time loop ---------------------------------------------
tL = P.tList(:);  nst = numel(tL);
hist = struct('t',tL, 'p_inj',nan(nst,1), 'pc_inj',nan(nst,1), ...
              'SC_inj',nan(nst,1), 'L',nan(nst,1), 'w_inj',nan(nst,1), ...
              'T_min',nan(nst,1), 'V_frac',nan(nst,1), 'V_w_inj',zeros(nst,1), ...
              'M_CO2',nan(nst,1), 'M_CO2_trap',nan(nst,1), ...
              'SC_wall',nan(nst,1), 'krL_wall',nan(nst,1), ...
              'SCt_wall',nan(nst,1), 'SC_tip',nan(nst,1), 'iterG',zeros(nst,1));

hist = record_v2(hist, 1, FE, M, P, eos, u, u0, pCR, pc, d, T, ...
                 SL_nG, SC_max_G, SC_max_nod, dg, wallMask, injN, 0);

un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
Vw_cum = 0;
snap = struct('t',{},'d',{},'T',{},'pFR',{},'SC',{},'SCt',{},'krL',{},'syy',{});
hasSnaps = isfield(P, 'snapTimes') && ~isempty(P.snapTimes);
tic;

for k = 2:nst
    dt = tL(k) - tL(k-1);
    [QL_tot, QC_tot, Tinj_k] = P.injSchedule(tL(k));
    if P.singlePhase && P.singlePhasePrepad
        % Single-phase equivalent pre-pad baseline (Gap 1: no two-phase kr or pc)
        if tL(k) <= P.t_switch + 1e-12
            p_ref = max(mean(pCR(fixD)), 5e6);  T_ref = max(min(T), 290);
            P.mu_L   = eos.mu(p_ref, T_ref);
            P.c_L    = eos.drdp(p_ref, T_ref) / max(eos.rho(p_ref, T_ref), 1);
            P.rho_L0 = eos.rho(p_ref, T_ref);
            P.cp_L   = P.cp_C;   P.lam_L = P.lam_C;
            QL_tot   = QC_tot;   % inject CO2 as single phase
        else
            P.mu_L   = P.mu_L_water;  P.c_L = P.c_L_water;  P.rho_L0 = P.rho_L0_water;
            P.cp_L   = P.cp_L_water;  P.lam_L = P.lam_L_water;
        end
    end
    Vw_cum = Vw_cum + QL_tot * dt;
    Tbc = P.Tr*ones(nn,1);  Tbc(injN) = Tinj_k;

    u = un; pCR = pCRn; pc = pcn; d = dn; T = Tn;
    ev_n = vol_strain_gp(FE, un);

    % --- Outer loop: alternate minimization between d and TH2M ---
    for itG = 1:P.maxItG
        d_prev = d;
        [gd, alp, dg] = degrade(FE, M, d, P);
        [nxG, nyG]    = crack_normal_gp(FE, M, d, u, ell);

        % --- Inner loop: fixed-stress split TH2M coupling ---
        for itS = 1:P.maxItS
            T_prev = T;  pCR_prev = pCR;  pc_prev = pc;  u_prev = u;

            [~, e1] = strain_gp_v2(FE, M, u, gp_value(FE,M,T-P.Tr), P.beta_s, lam, mu);
            [Kxx, Kyy, Kxy, phiG] = perm_poro_gp(M, P, e1, dg, nxG, nyG);

            % 1) Step T: Energy conservation with two-phase Darcy advection + SUPG
            if ~P.singlePhase && (abs(Tinj_k - P.Tr) > 1e-9 || max(abs(Tn - P.Tr)) > 1e-6)
                T = solve_T_v2(FE, M, P, eos, Tn, T, pCR, pc, dg, SC_max_G, phiG, Kxx, Kyy, Kxy, dt, fixT, Tbc);
            elseif P.singlePhase && (abs(Tinj_k - P.Tr) > 1e-9 || max(abs(Tn - P.Tr)) > 1e-6)
                T = solve_T_v2(FE, M, P, eos, Tn, T, pCR, pc, dg, SC_max_G, phiG, Kxx, Kyy, Kxy, dt, fixT, Tbc);
            else
                T = Tn;
            end

            % 2) Step [pCR, pc] + Step u (monolithic for incompressible 1ph KGD, fixed-stress for 2ph)
            ev_cur = vol_strain_gp(FE, u);
            dTg = gp_value(FE, M, T - P.Tr);
            if P.singlePhase
                [u, pCR] = solve_up_1ph_mono(FE, M, P, u, un, pCR, pCRn, T, Tn, ...
                    gd, alp, phiG, Kxx, Kyy, Kxy, Ks, lam, mu, dTg, fext, dt, ...
                    fixU, fixP, injN, QL_tot/P.symFactor);
                pFR = pCR;
            else
                [pCR, pc] = solve_p_v2(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
                    SL_nG, SC_nG, SC_max_G, T, Tn, T_prev, ev_cur, ev_n, alp, dg, phiG, ...
                    Kxx, Kyy, Kxy, Ks, Kdr, dt, fix2P, injN, ...
                    QL_tot/P.symFactor, QC_tot/P.symFactor, Tinj_k);
                SL_nod = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
                pFR    = pCR - SL_nod.*pc;
                u      = solve_u_spectral(FE, M, P, u, gd, alp, pFR, dTg, lam, mu, Kdr, fext, fixU);
            end

            eT  = norm(T - T_prev, inf) / max(abs(P.dT), 1);
            epC = norm(pCR - pCR_prev, inf) / max(norm(pCR - P.p0, inf), 1e4);
            epc = norm(pc - pc_prev, inf) / max(norm(pc, inf), P.BC.pb_m);
            eu  = norm(u - u_prev, inf) / max(norm(u, inf), eps);
            if (P.singlePhase || itS >= 2) && eT < P.tol_T && epC < P.tol_p && epc < P.tol_pc && eu < P.tol_u
                break;
            end
        end

        % 4) Step d: AT2 phase field with thermo-poro-elastic driving force
        dTg = gp_value(FE, M, T - P.Tr);
        [psi, ~, trEe] = strain_gp_v2(FE, M, u, dTg, P.beta_s, lam, mu);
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
    if ~P.singlePhase
        SL_nG    = brooks_corey_hyst(gp_value(FE,M,pc), dg_end, SC_max_G, P.BC, P.twoPhaseModel);
        SC_nG    = 1 - SL_nG;
        SC_max_G = max(SC_max_G, SC_nG);
        SL_nod     = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
        SC_max_nod = max(SC_max_nod, 1 - SL_nod);
    end

    Hn = H; un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
    hist = record_v2(hist, k, FE, M, P, eos, u, u0, pCR, pc, d, T, ...
                     SL_nG, SC_max_G, SC_max_nod, dg_end, wallMask, injN, Vw_cum);
    hist.iterG(k) = itG;

    if mod(k-1, 5) == 0 || k == nst || (isfield(P,'t_switch') && abs(tL(k)-P.t_switch) < 1e-6)
        fprintf('t=%5.2f s | itG=%2d | p_inj=%6.2f MPa | L=%5.3f m | w=%.2e m | SC_w=%.3f | krL_w=%.3f | %.0fs\n', ...
            tL(k), itG, hist.p_inj(k)/1e6, hist.L(k), hist.w_inj(k), ...
            hist.SC_wall(k), hist.krL_wall(k), toc);
    end

    if hasSnaps && any(abs(P.snapTimes - tL(k)) < 1e-6)
        if P.singlePhase
            SL_k = ones(nn,1); krL_k = ones(nn,1); SCt_k = zeros(nn,1); pFR_k = pCR;
        else
            [SL_k, ~, krL_k, ~, SCt_k] = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
            pFR_k = pCR - SL_k.*pc;
        end
        syy_k = nodal_stress_yy_v2(FE, M, P, u, d, pFR_k, T, lam, mu);
        snap(end+1) = struct('t',tL(k),'d',d,'T',T,'pFR',pFR_k, ...
                             'SC',1-SL_k,'SCt',SCt_k,'krL',krL_k,'syy',syy_k); %#ok<AGROW>
    end
end

if P.singlePhase
    SL_end = ones(nn,1); krL_end = ones(nn,1); SCt_end = zeros(nn,1); pFR_end = pCR;
else
    [SL_end, ~, krL_end, ~, SCt_end] = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
    pFR_end = pCR - SL_end.*pc;
end
syy_end = nodal_stress_yy_v2(FE, M, P, u, d, pFR_end, T, lam, mu);
out = struct('M',M,'u',u,'u0',u0,'pCR',pCR,'pc',pc,'pFR',pFR_end,'SC',1-SL_end, ...
             'SCt',SCt_end,'krL',krL_end,'d',d,'T',T,'syy',syy_end, ...
             'hist',hist,'snap',snap,'wprof',crack_width(M,u-u0,d));
end

%% ========================================================================
function u = solve_u_spectral(FE, M, P, u, gd, alp, pFR, dTg, lam, mu, Kdr, fext, fixU)
% Newton solver for mechanics with variationally consistent Miehe spectral split
% (retains compressive stiffness -> eliminates crack-face interpenetration).
ndu = numel(u);  ne = size(FE.conn,1);
% Pore-pressure nodal load vector Qup * pFR (independent of u)
pFRe = pFR(FE.conn);
fp_e = 0;
for g = 1:4
    pFRg = pFRe * FE.N{g}';
    fp_e = fp_e + (FE.dJ(:,g) .* alp(:,g) .* pFRg) .* (FE.B1{g} + FE.B2{g});
end
f_rhs_ext = fext + accumarray(FE.edofU(:), fp_e(:), [ndu 1]);

if ~P.spectralU
    % Legacy isotropic hybrid degradation (for diagnostic comparison only)
    c11 = lam + 2*mu; c12 = lam; c33 = mu;
    Vk = 0;  fth_e = 0;
    for g = 1:4
        B1 = FE.B1{g}; B2 = FE.B2{g}; B3 = FE.B3{g};
        KB = c11*(B1(:,FE.ia8).*B1(:,FE.ib8) + B2(:,FE.ia8).*B2(:,FE.ib8)) ...
           + c12*(B1(:,FE.ia8).*B2(:,FE.ib8) + B2(:,FE.ia8).*B1(:,FE.ib8)) ...
           + c33*(B3(:,FE.ia8).*B3(:,FE.ib8));
        Vk    = Vk + (FE.dJ(:,g).*gd(:,g)) .* KB;
        fth_e = fth_e + (FE.dJ(:,g).*gd(:,g).*dTg(:,g)*3*P.beta_s*Kdr) .* (B1 + B2);
    end
    Kuu = sparse(FE.Iuu(:), FE.Juu(:), Vk(:), ndu, ndu);
    fth = accumarray(FE.edofU(:), fth_e(:), [ndu 1]);
    u   = zeros(ndu,1);
    u(~fixU) = Kuu(~fixU,~fixU) \ (f_rhs_ext(~fixU) + fth(~fixU));
    return;
end

% Local Newton loop for spectral-split nonlinear elasticity (typically 1-4 iters)
fr = ~fixU;
for itN = 1:4
    Ue = u(FE.edofU);
    fint_e = zeros(ne, 8);
    Vk     = zeros(ne, 64);
    for g = 1:4
        B1 = FE.B1{g}; B2 = FE.B2{g}; B3 = FE.B3{g};
        wJ = FE.dJ(:,g);
        gval = gd(:,g);
        eth  = P.beta_s * dTg(:,g);

        exx = sum(B1.*Ue, 2) - eth;
        eyy = sum(B2.*Ue, 2) - eth;
        gxy = sum(B3.*Ue, 2);
        exy = 0.5 * gxy;
        trE = exx + eyy - eth;   % plane strain: e_zz = -eth

        % Principal values & directions of in-plane elastic strain
        c  = 0.5*(exx + eyy);
        dx = 0.5*(exx - eyy);
        r  = sqrt(dx.^2 + exy.^2);
        a1 = c + r;
        a2 = c - r;

        th = 0.5 * atan2(2*exy, exx - eyy);
        ct = cos(th);  st = sin(th);
        c2 = ct.^2;    s2 = st.^2;   cs = ct.*st;

        % f(a) = g*<a>_+ + <a>_- ,  f'(a) = g*H(a) + H(-a)
        hp_tr = (trE > 0);
        fp_tr = gval.*hp_tr + (~hp_tr);
        f_tr  = gval.*max(trE,0) + min(trE,0);

        hp1 = (a1 > 0);  fp1 = gval.*hp1 + (~hp1);  f1 = gval.*max(a1,0) + min(a1,0);
        hp2 = (a2 > 0);  fp2 = gval.*hp2 + (~hp2);  f2 = gval.*max(a2,0) + min(a2,0);

        % Elastic stress sigma_e = [sxx, syy, sxy]
        s_vol = lam * f_tr;
        sxx = s_vol + 2*mu*(f1.*c2 + f2.*s2);
        syy = s_vol + 2*mu*(f1.*s2 + f2.*c2);
        sxy =         2*mu*(f1 - f2).*cs;

        fint_e = fint_e + (wJ.*sxx).*B1 + (wJ.*syy).*B2 + (wJ.*sxy).*B3;

        % Exact algorithmic tangent C_eff (symmetric 3x3 Voigt)
        % Shear rotation coefficient: (f1 - f2) / (a1 - a2) with safe limit when a1~a2
        da = a1 - a2;
        q12 = zeros(ne,1);
        sep = da > 1e-12;
        q12(sep)  = (f1(sep) - f2(sep)) ./ da(sep);
        q12(~sep) = 0.5*(fp1(~sep) + fp2(~sep));

        % Voigt projection components: m1=[c2,s2,cs], m2=[s2,c2,-cs], v12=[-2cs,2cs,c2-s2]
        c_vol = lam * fp_tr;
        v3    = c2 - s2;
        D11 = c_vol + 2*mu*(fp1.*c2.^2 + fp2.*s2.^2 + 2*q12.*cs.^2);
        D22 = c_vol + 2*mu*(fp1.*s2.^2 + fp2.*c2.^2 + 2*q12.*cs.^2);
        D12 = c_vol + 2*mu*((fp1 + fp2).*c2.*s2     - 2*q12.*cs.^2);
        D13 =         2*mu*((fp1.*c2 - fp2.*s2).*cs - q12.*cs.*v3);
        D23 =         2*mu*((fp1.*s2 - fp2.*c2).*cs + q12.*cs.*v3);
        D33 =         2*mu*((fp1 + fp2).*cs.^2      + 0.5*q12.*v3.^2);

        ia = FE.ia8; ib = FE.ib8;
        B1a = B1(:,ia); B1b = B1(:,ib);
        B2a = B2(:,ia); B2b = B2(:,ib);
        B3a = B3(:,ia); B3b = B3(:,ib);

        Vk = Vk + wJ .* ( ...
              D11.*(B1a.*B1b) + D22.*(B2a.*B2b) + D33.*(B3a.*B3b) ...
            + D12.*(B1a.*B2b + B2a.*B1b) ...
            + D13.*(B1a.*B3b + B3a.*B1b) ...
            + D23.*(B2a.*B3b + B3a.*B2b) );
    end

    fint = accumarray(FE.edofU(:), fint_e(:), [ndu 1]);
    res  = f_rhs_ext - fint;
    res(fixU) = 0;

    if norm(res(fr), inf) < 1e-5 * max(norm(f_rhs_ext(fr), inf), 1)
        break;
    end

    Ktan = sparse(FE.Iuu(:), FE.Juu(:), Vk(:), ndu, ndu);
    du   = zeros(ndu,1);
    du(fr) = Ktan(fr,fr) \ res(fr);
    u    = u + du;
    u(fixU) = 0;

    if norm(du(fr), inf) < 1e-7 * max(norm(u(fr), inf), 1e-12)
        break;
    end
end
end

%% ========================================================================
function [nxG, nyG] = crack_normal_gp(FE, M, d, u, ell)
% Fracture unit normal vector n_Gamma at Gauss points:
%   Primary: grad(d) / |grad(d)| where |grad(d)| is significant
%   Fallback (inside flat d~1 notch): max principal strain eigenvector
de = d(M.conn);  Ue = u(FE.edofU);  ne = size(de,1);
nxG = zeros(ne,4);  nyG = ones(ne,4);
g_thr = 1e-2 / ell;
for g = 1:4
    gdx = sum(FE.dNdx{g}.*de, 2);
    gdy = sum(FE.dNdy{g}.*de, 2);
    gn  = sqrt(gdx.^2 + gdy.^2);
    ok  = gn > g_thr;
    nx = zeros(ne,1);  ny = ones(ne,1);
    nx(ok) = gdx(ok) ./ gn(ok);
    ny(ok) = gdy(ok) ./ gn(ok);
    if any(~ok)
        exx = sum(FE.B1{g}(~ok,:).*Ue(~ok,:), 2);
        eyy = sum(FE.B2{g}(~ok,:).*Ue(~ok,:), 2);
        gxy = sum(FE.B3{g}(~ok,:).*Ue(~ok,:), 2);
        th  = 0.5 * atan2(gxy, exx - eyy);
        nx(~ok) = cos(th);
        ny(~ok) = sin(th);
    end
    nxG(:,g) = nx;  nyG(:,g) = ny;
end
end

function [Kxx, Kyy, Kxy, phiG] = perm_poro_gp(M, P, e1, dg, nxG, nyG)
ne = size(e1,1);
Kxx = zeros(ne,4); Kyy = Kxx; Kxy = Kxx; phiG = Kxx;
for g = 1:4
    w  = M.he .* max(e1(:,g), 0);
    kf = dg(:,g).^P.xi .* w.^2 / 12;
    if P.anisoPerm
        nx = nxG(:,g);  ny = nyG(:,g);
        Kxx(:,g) = P.km + kf .* (1 - nx.^2);
        Kyy(:,g) = P.km + kf .* (1 - ny.^2);
        Kxy(:,g) = -kf .* (nx .* ny);
    else
        Kxx(:,g) = P.km + kf;
        Kyy(:,g) = P.km + kf;
        Kxy(:,g) = 0;
    end
    phiG(:,g) = min(max(P.phi_m + e1(:,g), 1e-4), 0.99);
end
end

%% ========================================================================
function [pCR, pc] = solve_p_v2(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
    SL_nG, SC_nG, SC_max_G, T, Tn, T_prev, ev_cur, ev_n, alp, dg, phiG, ...
    Kxx, Kyy, Kxy, Ks, Kdr, dt, fix2P, injN, QL_vol, QC_vol, Tinj)
% Monolithic Newton + Thermal-Pressure Fixed-Stress Split for [pCR; pc]
% with anisotropic permeability tensor K and variable CO2 viscosity mu_C(p,T).
nn = numel(pCR);
artDiff = 0.0;
if isfield(P, 'artDiff') && ~isempty(P.artDiff), artDiff = P.artDiff; end

pCR_nG  = gp_value(FE, M, pCRn);  pc_nG = gp_value(FE, M, pcn);
T_G     = gp_value(FE, M, T);     T_nG  = gp_value(FE, M, Tn);
T_pG    = gp_value(FE, M, T_prev);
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
    if P.varMuC
        muC_G = eos.mu(pCR_G, T_G);
    else
        muC_G = P.mu_C * ones(size(pCR_G));
    end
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
        dTfs = (T_G(:,g)    - T_pG(:,g))/dt;   % thermal fixed-stress term (Liu Eq. B.7-B.8)
        dpFR = (pFR_G(:,g)  - pFR_nG(:,g))/dt;
        mech_term = al.*dEv - 3*P.beta_s*(al - phi).*dTd + invM.*dpFR ...
                  + 3*al*P.beta_s.*dTfs;

        sC = phi.*(SC.*rC - SC_nG(:,g).*rhoC_nG(:,g))/dt + SC.*rC.*mech_term;
        sL = phi.*(SL.*rL - SL_nG(:,g).*rhoL_nG(:,g))/dt + SL.*rL.*mech_term;

        mobC = rC .* krC_G(:,g) ./ muC_G(:,g);
        mobL = rL .* krL_G(:,g) / P.mu_L;

        kxx = Kxx(:,g);  kyy = Kyy(:,g);  kxy = Kxy(:,g);
        dNx = FE.dNdx{g}; dNy = FE.dNdy{g};

        gpCRx = sum(dNx.*pCRe, 2);  gpCRy = sum(dNy.*pCRe, 2);
        gpcx  = sum(dNx.*pce,  2);  gpcy  = sum(dNy.*pce,  2);
        gpLRx = gpCRx - gpcx;       gpLRy = gpCRy - gpcy;

        % Anisotropic Darcy flux components: K * grad(p)
        KCx = kxx.*gpCRx + kxy.*gpCRy;   KCy = kxy.*gpCRx + kyy.*gpCRy;
        KLx = kxx.*gpLRx + kxy.*gpLRy;   KLy = kxy.*gpLRx + kyy.*gpLRy;

        if artDiff > 0
            qtx = -(krC_G(:,g)./muC_G(:,g)).*KCx - (krL_G(:,g)/P.mu_L).*KLx;
            qty = -(krC_G(:,g)./muC_G(:,g)).*KCy - (krL_G(:,g)/P.mu_L).*KLy;
            Dart  = 0.5 * artDiff * M.he .* sqrt(qtx.^2 + qty.^2);
            mArtC = rC .* Dart .* (-dSL);
            mArtL = rL .* Dart .* (-dSL);
        else
            mArtC = 0;  mArtL = 0;
        end

        rCe = rCe + (wJ.*sC).*FE.N{g} ...
                  + (wJ.*mobC).*(dNx.*KCx + dNy.*KCy) ...
                  + (wJ.*mArtC).*(dNx.*gpcx + dNy.*gpcy);
        rWe = rWe + (wJ.*sL).*FE.N{g} ...
                  + (wJ.*mobL).*(dNx.*KLx + dNy.*KLy) ...
                  - (wJ.*mArtL).*(dNx.*gpcx + dNy.*gpcy);

        % Anisotropic stiffness element block B^T K B
        BKB = kxx.*FE.Dxx{g} + kyy.*FE.Dyy{g} + kxy.*FE.Dxy{g};

        % Lumped Jacobian storage + Fixed-Stress Split (al^2/Kdr)
        fs  = (al.^2 / Kdr);
        cCC = (phi.*SC.*drCdp(:,g) + SC.*rC.*(invM + fs))/dt;
        cCc = (-phi.*rC.*dSL       - SC.*rC.*(invM.*gamC + fs.*SL))/dt;
        cWC = (phi.*SL.*rL*P.c_L   + SL.*rL.*(invM + fs))/dt;
        cWc = (-phi.*SL.*rL*P.c_L + phi.*rL.*dSL - SL.*rL.*(invM.*gamC + fs.*SL))/dt;

        mCC = mCC + (wJ.*cCC).*FE.N{g};
        mCc = mCc + (wJ.*cCc).*FE.N{g};
        mWC = mWC + (wJ.*cWC).*FE.N{g};
        mWc = mWc + (wJ.*cWc).*FE.N{g};
        dCC = dCC + (wJ.*mobC).*BKB;
        dCc = dCc + (wJ.*mArtC).*FE.DD{g};
        dWC = dWC + (wJ.*mobL).*BKB;
        dWc = dWc - (wJ.*mobL).*BKB - (wJ.*mArtL).*FE.DD{g};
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

function [u, p] = solve_up_1ph_mono(FE, M, P, u, un, p, pn, T, Tn, ...
    gd, alp, phiG, Kxx, Kyy, Kxy, Ks, lam, mu, dTg, fext, dt, fixU, fixP, injN, QL_vol)
% Monolithic Newton for single-phase poroelasticity [u; p] with exact spectral tangent
% and anisotropic permeability tensor (fast & unconditionally stable for incompressible KGD).
ndu = numel(u);  nn = numel(p);  ne = size(FE.conn,1);
fixHM = [fixU; fixP];  fr = ~fixHM;

% Assemble Qup, Spp, Hpp, thermal mass-balance term (independent of u, p in linear fluid)
Vq = 0;  Vs = 0;  Vh = 0;  Spt_e = 0;
T_G = gp_value(FE,M,T);  T_nG = gp_value(FE,M,Tn);
for g = 1:4
    wJ   = FE.dJ(:,g);
    phi  = phiG(:,g);  al = alp(:,g);
    invM = phi*P.c_L + max(al - phi, 0)/Ks;
    Vq   = Vq + (wJ.*al)   .* ((FE.B1{g}(:,FE.iqa) + FE.B2{g}(:,FE.iqa)) .* FE.N{g}(FE.iqb));
    Vs   = Vs + (wJ.*invM) .* FE.NN{g};
    Vh   = Vh + wJ .* (Kxx(:,g).*FE.Dxx{g} + Kyy(:,g).*FE.Dyy{g} + Kxy(:,g).*FE.Dxy{g}) / P.mu_L;
    Spt_e = Spt_e + (wJ.*(3*P.beta_s*max(al - phi,0).*(T_G(:,g)-T_nG(:,g)))) .* FE.N{g};
end
Qup = sparse(FE.Iq(:), FE.Jq(:), Vq(:), ndu, nn);
Spp = sparse(FE.Ip(:), FE.Jp(:), Vs(:), nn, nn);
Hpp = sparse(FE.Ip(:), FE.Jp(:), Vh(:), nn, nn);
fQ  = zeros(nn,1);  fQ(injN) = QL_vol;
b_p = Qup'*un + Spp*pn + accumarray(FE.conn(:), Spt_e(:), [nn 1]) + dt*fQ;

for itN = 1:4
    Ue = u(FE.edofU);
    fint_e = zeros(ne, 8);  Vk = zeros(ne, 64);
    for g = 1:4
        B1 = FE.B1{g}; B2 = FE.B2{g}; B3 = FE.B3{g};
        wJ = FE.dJ(:,g); gval = gd(:,g); eth = P.beta_s * dTg(:,g);
        exx = sum(B1.*Ue,2)-eth; eyy = sum(B2.*Ue,2)-eth; gxy = sum(B3.*Ue,2);
        exy = 0.5*gxy; trE = exx + eyy - eth;
        c = 0.5*(exx+eyy); dx = 0.5*(exx-eyy); r = sqrt(dx.^2 + exy.^2);
        a1 = c+r; a2 = c-r;
        th = 0.5*atan2(2*exy, exx-eyy); ct = cos(th); st = sin(th);
        c2 = ct.^2; s2 = st.^2; cs = ct.*st;
        hp_tr = (trE>0); fp_tr = gval.*hp_tr + (~hp_tr); f_tr = gval.*max(trE,0) + min(trE,0);
        hp1 = (a1>0); fp1 = gval.*hp1 + (~hp1); f1 = gval.*max(a1,0) + min(a1,0);
        hp2 = (a2>0); fp2 = gval.*hp2 + (~hp2); f2 = gval.*max(a2,0) + min(a2,0);
        s_vol = lam*f_tr;
        sxx = s_vol + 2*mu*(f1.*c2 + f2.*s2);
        syy = s_vol + 2*mu*(f1.*s2 + f2.*c2);
        sxy =         2*mu*(f1 - f2).*cs;
        fint_e = fint_e + (wJ.*sxx).*B1 + (wJ.*syy).*B2 + (wJ.*sxy).*B3;
        da = a1 - a2; q12 = zeros(ne,1); sep = da > 1e-12;
        q12(sep) = (f1(sep)-f2(sep))./da(sep); q12(~sep) = 0.5*(fp1(~sep)+fp2(~sep));
        c_vol = lam*fp_tr; v3 = c2 - s2;
        D11 = c_vol + 2*mu*(fp1.*c2.^2 + fp2.*s2.^2 + 2*q12.*cs.^2);
        D22 = c_vol + 2*mu*(fp1.*s2.^2 + fp2.*c2.^2 + 2*q12.*cs.^2);
        D12 = c_vol + 2*mu*((fp1+fp2).*c2.*s2 - 2*q12.*cs.^2);
        D13 =         2*mu*((fp1.*c2 - fp2.*s2).*cs - q12.*cs.*v3);
        D23 =         2*mu*((fp1.*s2 - fp2.*c2).*cs + q12.*cs.*v3);
        D33 =         2*mu*((fp1+fp2).*cs.^2 + 0.5*q12.*v3.^2);
        ia = FE.ia8; ib = FE.ib8;
        B1a=B1(:,ia); B1b=B1(:,ib); B2a=B2(:,ia); B2b=B2(:,ib); B3a=B3(:,ia); B3b=B3(:,ib);
        Vk = Vk + wJ.*(D11.*(B1a.*B1b) + D22.*(B2a.*B2b) + D33.*(B3a.*B3b) ...
             + D12.*(B1a.*B2b + B2a.*B1b) + D13.*(B1a.*B3b + B3a.*B1b) + D23.*(B2a.*B3b + B3a.*B2b));
    end
    fint = accumarray(FE.edofU(:), fint_e(:), [ndu 1]);
    Ktan = sparse(FE.Iuu(:), FE.Juu(:), Vk(:), ndu, ndu);

    % Check exact Newton system:
    %   Ktan*du - Qup*dp              =  fext - fint + Qup*p         (= ru)
    %  -Qup'*du - (Spp + dt*Hpp)*dp   =  Qup'*u + (Spp + dt*Hpp)*p - b_p (= rp)
    ru = fext - fint + Qup*p;
    rp = Qup'*u + (Spp + dt*Hpp)*p - b_p;
    R  = [ru; rp];  R(fixHM) = 0;

    if itN > 1 && norm(ru(~fixU), inf) < 1e-5*max(norm(fext(~fixU),inf), 1) && ...
                  norm(rp(~fixP), inf) < 1e-6*max(norm(b_p(~fixP),inf), 1e-12)
        break;
    end
    A  = [Ktan, -Qup; -Qup', -(Spp + dt*Hpp)];
    dX = zeros(ndu+nn, 1);
    dX = solve_scaled(A, R, fr, dX);
    u  = u + dX(1:ndu);     u(fixU) = 0;
    p  = p + dX(ndu+1:end); p(fixP) = P.pBC;
    if norm(dX(1:ndu),inf) < 1e-6*max(norm(u,inf),1e-12) && ...
       norm(dX(ndu+1:end),inf) < 1e-6*max(norm(p,inf),1)
        break;
    end
end
end

function T = solve_T_v2(FE, M, P, eos, Tn, Tcur, pCR, pc, dg, SC_max_G, phiG, Kxx, Kyy, Kxy, dt, fixT, Tbc)
nn = numel(Tn);  ia = FE.ia4;  ib = FE.ib4;
pCRe  = pCR(M.conn);  pce = pc(M.conn);
pCR_G = gp_value(FE, M, pCR);  pc_G = gp_value(FE, M, pc);  T_G = gp_value(FE, M, Tcur);
if P.singlePhase
    SL_G = ones(size(pCR_G)); SC_G = zeros(size(pCR_G));
    krL_G = ones(size(pCR_G)); krC_G = zeros(size(pCR_G));
    rhoC_G = zeros(size(pCR_G)); muC_G = ones(size(pCR_G));
else
    [SL_G, ~, krL_G, krC_G] = brooks_corey_hyst(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel);
    SC_G   = 1 - SL_G;
    rhoC_G = eos.rho(pCR_G, T_G);
    if P.varMuC, muC_G = eos.mu(pCR_G, T_G); else, muC_G = P.mu_C*ones(size(pCR_G)); end
end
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

    kxx = Kxx(:,g); kyy = Kyy(:,g); kxy = Kxy(:,g);
    qCx = -(krC_G(:,g)./muC_G(:,g)).*(kxx.*gpCRx + kxy.*gpCRy);
    qCy = -(krC_G(:,g)./muC_G(:,g)).*(kxy.*gpCRx + kyy.*gpCRy);
    qLx = -(krL_G(:,g)/P.mu_L).*(kxx.*gpLRx + kxy.*gpLRy);
    qLy = -(krL_G(:,g)/P.mu_L).*(kxy.*gpLRx + kyy.*gpLRy);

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

%% ========================================================================
function FE = fe_precompute_v2(M)
conn = M.conn;  ne = size(conn,1);
a  = 1/sqrt(3);  gpt = [-a -a; a -a; a a; -a a];
xe = reshape(M.xy(conn,1), ne, 4);  ye = reshape(M.xy(conn,2), ne, 4);
FE.conn  = conn;
FE.edofU = zeros(ne,8);  FE.edofU(:,1:2:end) = 2*conn-1;  FE.edofU(:,2:2:end) = 2*conn;
[ia8, ib8] = ndgrid(1:8,1:8);  ia8 = ia8(:)';  ib8 = ib8(:)';
[ia4, ib4] = ndgrid(1:4,1:4);  ia4 = ia4(:)';  ib4 = ib4(:)';
[iqa, iqb] = ndgrid(1:8,1:4);  iqa = iqa(:)';  iqb = iqb(:)';
FE.ia8 = ia8;  FE.ib8 = ib8;
FE.ia4 = ia4;  FE.ib4 = ib4;
FE.iqa = iqa;  FE.iqb = iqb;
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
    FE.Dxx{g} = dNdx(:,ia4).*dNdx(:,ib4);
    FE.Dyy{g} = dNdy(:,ia4).*dNdy(:,ib4);
    FE.Dxy{g} = dNdx(:,ia4).*dNdy(:,ib4) + dNdy(:,ia4).*dNdx(:,ib4);
    FE.DD{g}  = FE.Dxx{g} + FE.Dyy{g};
    FE.NN{g}  = N(ia4).*N(ib4);
end
FE.Iuu = FE.edofU(:,ia8);  FE.Juu = FE.edofU(:,ib8);
FE.Iq  = FE.edofU(:,iqa);  FE.Jq  = conn(:,iqb);
FE.Ip  = conn(:,ia4);      FE.Jp  = conn(:,ib4);
end

function ev = vol_strain_gp(FE, u)
Ue = u(FE.edofU);  ev = zeros(size(Ue,1),4);
for g = 1:4, ev(:,g) = sum((FE.B1{g} + FE.B2{g}).*Ue, 2); end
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

function [psi, e1, trEe] = strain_gp_v2(FE, M, u, dTg, beta_s, lam, mu)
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

function syy = nodal_stress_yy_v2(FE, M, P, u, d, pFR, T, lam, mu)
nn = size(M.xy,1);  Ue = u(FE.edofU);
[gd, alp] = degrade(FE, M, d, P);
pFRg = gp_value(FE, M, pFR);
dTg  = gp_value(FE, M, T - P.Tr);
num = zeros(nn,1);  den = zeros(nn,1);
for g = 1:4
    eth = P.beta_s * dTg(:,g);
    exx = sum(FE.B1{g}.*Ue,2) - eth;  eyy = sum(FE.B2{g}.*Ue,2) - eth;
    exy = 0.5*sum(FE.B3{g}.*Ue,2);    trE = exx + eyy - eth;
    c = 0.5*(exx+eyy); r = sqrt((0.5*(exx-eyy)).^2 + exy.^2);
    a1 = c + r; a2 = c - r;
    th = 0.5*atan2(2*exy, exx-eyy);
    c2 = cos(th).^2; s2 = sin(th).^2;
    gv = gd(:,g);
    f_tr = gv.*max(trE,0) + min(trE,0);
    f1   = gv.*max(a1,0)  + min(a1,0);
    f2   = gv.*max(a2,0)  + min(a2,0);
    sig  = lam*f_tr + 2*mu*(f1.*s2 + f2.*c2) - alp(:,g).*pFRg(:,g);
    wN   = FE.dJ(:,g) .* FE.N{g};
    num  = num + accumarray(M.conn(:), reshape(wN.*sig,[],1), [nn 1]);
    den  = den + accumarray(M.conn(:), reshape(wN,[],1),      [nn 1]);
end
syy = num ./ max(den, eps);
end

function hist = record_v2(hist, k, FE, M, P, eos, u, u0, pCR, pc, d, T, ...
                          SL_G, SC_max_G, SC_max_nod, dg, wallMask, injN, Vw_cum)
if P.singlePhase
    hist.p_inj(k) = pCR(injN);
    hist.pc_inj(k) = 0; hist.SC_inj(k) = 0;
    hist.M_CO2(k) = 0; hist.M_CO2_trap(k) = 0;
    hist.SC_wall(k) = 0; hist.krL_wall(k) = 1; hist.SCt_wall(k) = 0; hist.SC_tip(k) = 0;
else
    pc_G = gp_value(FE, M, pc);
    [~, ~, krL_G, ~, SCt_G] = brooks_corey_hyst(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel);
    SC_G = 1 - SL_G;

    SL_inj = brooks_corey_hyst(pc(injN), d(injN), SC_max_nod(injN), P.BC, P.twoPhaseModel);
    hist.p_inj(k)  = pCR(injN) - SL_inj*pc(injN);
    hist.pc_inj(k) = pc(injN);
    hist.SC_inj(k) = 1 - SL_inj;

    pCR_G = gp_value(FE, M, pCR);
    T_G   = gp_value(FE, M, T);
    rC_G  = eos.rho(pCR_G, T_G);
    hist.M_CO2(k)      = P.symFactor * sum(sum(FE.dJ .* P.phi_m .* SC_G .* rC_G));
    hist.M_CO2_trap(k) = P.symFactor * sum(sum(FE.dJ .* P.phi_m .* min(SC_G, SCt_G) .* rC_G));

    wA = FE.dJ(wallMask, :);  A_tot = sum(wA(:));
    hist.SC_wall(k)  = sum(sum(wA .* SC_G(wallMask,:)))  / A_tot;
    hist.krL_wall(k) = sum(sum(wA .* krL_G(wallMask,:))) / A_tot;
    hist.SCt_wall(k) = sum(sum(wA .* SCt_G(wallMask,:))) / A_tot;

    % Crack-tip CO2 cushion saturation (along crack x > xc + 0.08, y <= 0.006)
    SL_nod = brooks_corey_hyst(pc, d, SC_max_nod, P.BC, P.twoPhaseModel);
    SC_nod = 1 - SL_nod;
    tipMask = (M.xy(:,1) >= P.crack.xc + 0.08) & (M.xy(:,2) <= 0.006) & (d > 0.5);
    if any(tipMask)
        hist.SC_tip(k) = max(SC_nod(tipMask));
    else
        hist.SC_tip(k) = hist.SC_inj(k);
    end
end

dB = d(1:M.nx+1);
xc = M.xv(dB > 0.9);
if isempty(xc), hist.L(k) = 0; else, hist.L(k) = 2*(max(xc) - P.crack.xc); end

w = crack_width(M, u - u0, d);
[~, i0] = min(abs(M.xv - P.inj(1)));
hist.w_inj(k)   = w(i0);
hist.V_frac(k)  = 2 * trapz(M.xv, max(w, 0));
hist.V_w_inj(k) = Vw_cum;
hist.T_min(k)   = min(T);
end
