function out = TH2M_solver_NF(P)
% TH2M_SOLVER_NF  Standalone non-isothermal CO2-water two-phase TH2M-PF solver
%                 with Multi-Attribute Natural Fractures (1/4-symmetric longitudinal NF
%                 or arbitrary NF segments inside the computational domain).
%
% Natural Fracture (NF) Representation via smooth indicator phi_NF(x) in [0,1]:
%   1) Reduced fracture toughness Gc(x)   [P.NF.use_Gc]  (Liu et al. 2025 Sec. 5.4)
%   2) Enhanced tangential perm K0(x)     [P.NF.use_k]   (preferential CO2 channeling)
%   3) Elevated Biot coefficient alpha0(x)[P.NF.use_alp] (You & Yoshioka 2025 remote activation)
%   4) Reduced capillary threshold pb_m(x)[P.NF.use_pb]  (coupled with DualCap-Hyst model)
%
% Completely standalone copy isolated from single-fracture paper1_TH2M_PF solver.

nfDir   = fileparts(mfilename('fullpath'));
baseDir = fileparts(nfDir);
addpath(nfDir);
addpath(fullfile(baseDir, 'stage1'));

%% ---------------- EOS, mesh & FE precompute -----------------------------
eos = co2_props_table();
if ~isfield(P, 'fullDomain'),        P.fullDomain        = false; end
if ~isfield(P, 'halfSym'),           P.halfSym           = false; end
if P.fullDomain
    M = mesh_graded_full_NF(P.mesh);
elseif P.halfSym
    M = mesh_graded_half_NF(P.mesh);
else
    M = mesh_graded(P.mesh);
end
nn  = size(M.xy,1);  ne = size(M.conn,1);  ndu = 2*nn;
if ~isfield(P, 'singlePhase'),       P.singlePhase       = false; end
if ~isfield(P, 'singlePhasePrepad'), P.singlePhasePrepad = false; end
if ~isfield(P, 'varMuC'),            P.varMuC            = true;  end
if ~isfield(P, 'anisoPerm'),         P.anisoPerm         = true;  end
if ~isfield(P, 'spectralU'),         P.spectralU         = true;  end
if ~isfield(P, 'lumpMass'),          P.lumpMass          = true;  end

fprintf('[%s | %s | NF=%s] Mesh: %dx%d (%d nodes)\n', ...
    P.caseName, P.twoPhaseModel, P.NF.mode, M.nx, M.ny, nn);

E = P.E; nu = P.nu;
lam = E*nu/((1+nu)*(1-2*nu));  mu = E/(2*(1+nu));
Kdr = lam + 2*mu/3;
ell = P.ell;
FE  = fe_precompute_NF(M);

%% ---------------- Spatial Natural Fracture (NF) Attribute Fields --------
[phiNF_nod, ~, ~]            = eval_nf_indicator(M.xy(:,1), M.xy(:,2), P.NF);
[phiNF_gp, nNFx_gp, nNFy_gp] = eval_nf_gp(FE, M, P.NF);
% Optional flat-top phase-field-compensated width for Gc (Hansen-Doerr et al. 2019)
if isfield(P.NF, 'flatW_Gc') && P.NF.flatW_Gc > 0
    NF_Gc = P.NF;
    NF_Gc.flatW = P.NF.flatW_Gc;
    if isfield(P.NF, 'halfW_Gc'), NF_Gc.halfW = P.NF.halfW_Gc; end
    [phiNF_Gc_gp, ~, ~] = eval_nf_gp(FE, M, NF_Gc);
    phiNF_el = mean(phiNF_Gc_gp, 2);
else
    phiNF_el = mean(phiNF_gp, 2);
end

% 1) Spatially varying fracture toughness Gc_el (with Bourdin mesh correction)
if P.NF.use_Gc
    Gc_raw = P.Gc - phiNF_el .* (P.Gc - P.NF.Gc_NF);
else
    Gc_raw = P.Gc * ones(ne,1);
end
Gc_el0 = Gc_raw ./ (1 + M.he / (2*ell));
Gc_el  = Gc_el0;
eta_CO2_m  = 0.0;
eta_CO2_NF = 0.0;
if isfield(P.NF, 'eta_CO2_m')  && ~isempty(P.NF.eta_CO2_m),  eta_CO2_m  = P.NF.eta_CO2_m;  end
if isfield(P.NF, 'eta_CO2_NF') && ~isempty(P.NF.eta_CO2_NF), eta_CO2_NF = P.NF.eta_CO2_NF; end
use_CO2_weaken = (~P.singlePhase) && (eta_CO2_m > 0 || eta_CO2_NF > 0);
eta_CO2_el = eta_CO2_m + phiNF_el .* (eta_CO2_NF - eta_CO2_m);

% 2) Spatially varying initial anisotropic permeability K0 (km*I + phiNF*kNF*(I - nNF x nNF))
if P.NF.use_k
    K0xx = P.km + phiNF_gp .* P.NF.k_NF .* (1 - nNFx_gp.^2);
    K0yy = P.km + phiNF_gp .* P.NF.k_NF .* (1 - nNFy_gp.^2);
    K0xy =      - phiNF_gp .* P.NF.k_NF .* (nNFx_gp .* nNFy_gp);
else
    K0xx = P.km * ones(ne,4);
    K0yy = P.km * ones(ne,4);
    K0xy = zeros(ne,4);
end

% 3) Spatially varying initial Biot coefficient alpha_m(x) & 1/Ks(x)
if P.NF.use_alp
    alp_m_gp = P.alpha_m + phiNF_gp .* (P.NF.alp_NF - P.alpha_m);
else
    alp_m_gp = P.alpha_m * ones(ne,4);
end
invKs_gp = max(1 - alp_m_gp, 0) / Kdr;

% 4) Spatially varying matrix/NF capillary entry pressure pb_m(x)
if P.NF.use_pb
    pb_m_gp  = P.BC.pb_m - phiNF_gp  .* (P.BC.pb_m - P.NF.pb_NF);
    pb_m_nod = P.BC.pb_m - phiNF_nod .* (P.BC.pb_m - P.NF.pb_NF);
else
    pb_m_gp  = P.BC.pb_m * ones(ne,4);
    pb_m_nod = P.BC.pb_m * ones(nn,1);
end

%% ---------------- boundary conditions -----------------------------------
x = M.xy(:,1); y = M.xy(:,2); tol = 1e-9;
xmin = P.mesh.x(1); xmax = P.mesh.x(2); ymin = P.mesh.y(1); ymax = P.mesh.y(2);
bot = find(abs(y-ymin)<tol);  lef = find(abs(x-xmin)<tol);
rig = find(abs(x-xmax)<tol);  top = find(abs(y-ymax)<tol);

fixU = false(ndu,1);
fext = zeros(ndu,1);
if P.fullDomain
    % Liu et al. (2025) Fig. 14 full-domain BCs:
    %   bottom y=ymin: rollers u_y=0 + single center node u_x=0 (no rigid-body drift)
    %   top    y=ymax: compressive sigma_yy (t_y = P.Syy < 0)
    %   right  x=xmax: compressive sigma_xx (t_x = P.Sxx < 0)
    %   left   x=xmin: compressive sigma_xx (t_x = -P.Sxx > 0)
    fixU(2*bot) = true;
    [~, midBot] = min((x(bot) - P.crack.xc).^2);
    fixU(2*bot(midBot) - 1) = true;
    fext = edge_load_NF(M, fext, rig, [ P.Sxx, 0]);
    fext = edge_load_NF(M, fext, lef, [-P.Sxx, 0]);
    fext = edge_load_NF(M, fext, top, [0, P.Syy]);
    outerP = unique([lef; rig; top; bot]);
    midY   = find(abs(y) < tol);
    crackN = midY(abs(x(midY) - P.crack.xc) <= P.crack.a0 + tol);
elseif P.halfSym
    fixU(2*bot) = true;  fixU(2*lef-1) = true;
    fext = edge_load_NF(M, fext, rig, [P.Sxx 0]);
    fext = edge_load_NF(M, fext, top, [0 P.Syy]);
    outerP = unique([rig; top; bot]);
    midY   = find(abs(y) < tol);
    crackN = midY(x(midY) <= P.crack.xc + P.crack.a0 + tol);
else
    fixU(2*bot) = true;  fixU(2*lef-1) = true;
    fext = edge_load_NF(M, fext, rig, [P.Sxx 0]);
    fext = edge_load_NF(M, fext, top, [0 P.Syy]);
    outerP = unique([rig; top]);
    crackN = bot(x(bot) <= P.crack.xc + P.crack.a0 + tol);
end
fixP  = false(nn,1);  fixP(outerP) = true;
fix2P = [fixP; fixP];
fixD  = false(nn,1);  fixD(crackN) = true;

[~, injN] = min((x-P.inj(1)).^2 + (y-P.inj(2)).^2);
fixT = false(nn,1);  fixT([outerP; injN]) = true;

%% ---------------- initial state -----------------------------------------
Hn  = zeros(ne,4);
d   = zeros(nn,1);  d(fixD) = 1;
d   = solve_pf_NF(FE, M, Hn, d, fixD, Gc_el, ell);
pCR = P.p0 * ones(nn,1);   pCR(fixP) = P.pBC;
pc  = P.pc0 * ones(nn,1);  pc(fixP)  = P.pc0;
T   = P.Tr * ones(nn,1);

[gd, alp, dg] = degrade_NF(FE, M, d, P, alp_m_gp);
if P.singlePhase
    SL_initG = ones(ne,4);
    SC_max_G = zeros(ne,4);
    SL_nG = SL_initG;  SC_nG = zeros(ne,4);
    SL_nod = ones(nn,1);  SL_n_nod = SL_nod;  SC_n_nod = zeros(nn,1);  SC_max_nod = zeros(nn,1);
    pFR = pCR;
else
    SC_max_G = zeros(ne,4);
    SL_initG = brooks_corey_hyst_NF(gp_value_NF(FE,M,pc), dg, SC_max_G, P.BC, P.twoPhaseModel, pb_m_gp);
    SC_max_G = 1 - SL_initG;
    SL_nG = SL_initG;  SC_nG = 1 - SL_nG;
    SL_nod = brooks_corey_hyst_NF(pc, d, zeros(nn,1), P.BC, P.twoPhaseModel, pb_m_nod);
    SL_n_nod = SL_nod;  SC_n_nod = 1 - SL_n_nod;
    SC_max_nod = 1 - SL_nod;
    pFR = pCR - SL_nod.*pc;
end

u = zeros(ndu,1);
u = solve_u_spectral_NF(FE, M, P, u, gd, alp, pFR, zeros(ne,4), lam, mu, Kdr, fext, fixU);
u0 = u;

%% ---------------- time loop ---------------------------------------------
tL = P.tList(:);  nst = numel(tL);
hist = struct('t',tL, 'p_inj',nan(nst,1), 'pc_inj',nan(nst,1), ...
              'SC_inj',nan(nst,1), 'L_x',nan(nst,1), 'L_y_NF',nan(nst,1), ...
              'L_tot',nan(nst,1), 'w_inj',nan(nst,1), ...
              'T_min',nan(nst,1), 'V_frac',nan(nst,1), 'V_w_inj',zeros(nst,1), ...
              'SC_tip',nan(nst,1), 'iterG',zeros(nst,1));

hist = record_NF(hist, 1, FE, M, P, u, u0, pCR, pc, d, T, ...
                 SC_max_nod, pb_m_nod, phiNF_nod, injN, ell, 0);

un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
Vw_cum = 0;
snap = struct('t',{},'d',{},'T',{},'pFR',{},'SC',{},'SCt',{},'krL',{});
hasSnaps = isfield(P, 'snapTimes') && ~isempty(P.snapTimes);
tic;

for k = 2:nst
    dt = tL(k) - tL(k-1);
    [QL_tot, QC_tot, Tinj_k] = P.injSchedule(tL(k));
    if P.singlePhase && P.singlePhasePrepad
        if tL(k) <= P.t_switch + 1e-12
            p_ref = max(mean(pCR(fixD)), 5e6);  T_ref = max(min(T), 290);
            P.mu_L   = eos.mu(p_ref, T_ref);
            P.c_L    = eos.drdp(p_ref, T_ref) / max(eos.rho(p_ref, T_ref), 1);
            P.rho_L0 = eos.rho(p_ref, T_ref);
            P.cp_L   = P.cp_C;   P.lam_L = P.lam_C;
            QL_tot   = QC_tot;
        else
            P.mu_L   = P.mu_L_water;  P.c_L = P.c_L_water;  P.rho_L0 = P.rho_L0_water;
            P.cp_L   = P.cp_L_water;  P.lam_L = P.lam_L_water;
        end
    end
    Vw_cum = Vw_cum + QL_tot * dt;
    Tbc = P.Tr*ones(nn,1);  Tbc(injN) = Tinj_k;

    u = un; pCR = pCRn; pc = pcn; d = dn; T = Tn;
    ev_n = vol_strain_gp_NF(FE, un);

    % --- Outer loop: alternate minimization between d and TH2M ---
    for itG = 1:P.maxItG
        d_prev = d;
        [gd, alp, dg] = degrade_NF(FE, M, d, P, alp_m_gp);
        [nxG, nyG]    = crack_normal_gp_NF(FE, M, d, u, ell);

        % --- Inner loop: fixed-stress split TH2M coupling ---
        for itS = 1:P.maxItS
            T_prev = T;  pCR_prev = pCR;  pc_prev = pc;  u_prev = u;

            [~, e1] = strain_gp_NF(FE, M, u, gp_value_NF(FE,M,T-P.Tr), P.beta_s, lam, mu);
            [Kxx, Kyy, Kxy, phiG] = perm_poro_gp_NF(M, P, e1, dg, nxG, nyG, K0xx, K0yy, K0xy);

            % 1) Step T: SUPG thermal energy equation
            if abs(Tinj_k - P.Tr) > 1e-9 || max(abs(Tn - P.Tr)) > 1e-6
                T = solve_T_NF(FE, M, P, eos, Tn, T, pCR, pc, dg, SC_max_G, phiG, ...
                               Kxx, Kyy, Kxy, pb_m_gp, dt, fixT, Tbc);
            else
                T = Tn;
            end

            % 2) Step [pCR, pc] + Step u
            ev_cur = vol_strain_gp_NF(FE, u);
            dTg = gp_value_NF(FE, M, T - P.Tr);
            if P.singlePhase
                [u, pCR] = solve_up_1ph_mono_NF(FE, M, P, u, un, pCR, pCRn, T, Tn, ...
                    gd, alp, phiG, Kxx, Kyy, Kxy, invKs_gp, lam, mu, dTg, fext, dt, ...
                    fixU, fixP, injN, QL_tot/P.symFactor);
                pFR = pCR;
            else
                [pCR, pc] = solve_p_NF(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
                    SL_nG, SC_nG, SC_max_G, SL_n_nod, SC_n_nod, SC_max_nod, d, pb_m_nod, ...
                    T, Tn, T_prev, ev_cur, ev_n, alp, dg, phiG, ...
                    Kxx, Kyy, Kxy, invKs_gp, Kdr, pb_m_gp, dt, fix2P, injN, ...
                    QL_tot/P.symFactor, QC_tot/P.symFactor, Tinj_k);
                SL_nod = brooks_corey_hyst_NF(pc, d, SC_max_nod, P.BC, P.twoPhaseModel, pb_m_nod);
                pFR    = pCR - SL_nod.*pc;
                u      = solve_u_spectral_NF(FE, M, P, u, gd, alp, pFR, dTg, lam, mu, Kdr, fext, fixU);
            end

            eT  = norm(T - T_prev, inf) / max(abs(P.dT), 1);
            epC = norm(pCR - pCR_prev, inf) / max(norm(pCR - P.p0, inf), 1e4);
            epc = norm(pc - pc_prev, inf) / max(norm(pc, inf), P.BC.pb_m);
            eu  = norm(u - u_prev, inf) / max(norm(u, inf), eps);
            if (P.singlePhase || itS >= 2) && eT < P.tol_T && epC < P.tol_p && epc < P.tol_pc && eu < P.tol_u
                break;
            end
        end

        % 4) Step d: AT2 phase field with spatially varying Gc_el & alpha_m(x)
        %    Optional irreversible CO2-induced physicochemical toughness weakening
        %    (evaluated once per step at itG==1 to prevent staggered Gc-d oscillation)
        if use_CO2_weaken
            if itG == 1
                SL_wkG   = brooks_corey_hyst_NF(gp_value_NF(FE,M,pc), dg, SC_max_G, P.BC, P.twoPhaseModel, pb_m_gp);
                SC_wk_el = mean(max(SC_max_G, 1 - SL_wkG), 2);
                Gc_el    = Gc_el0 .* (1 - eta_CO2_el .* min(max(SC_wk_el, 0), 1));
            end
        else
            Gc_el    = Gc_el0;
        end
        dTg  = gp_value_NF(FE, M, T - P.Tr);
        [psi, ~, trEe] = strain_gp_NF(FE, M, u, dTg, P.beta_s, lam, mu);
        pFRg = gp_value_NF(FE, M, pFR);
        H    = max(Hn, psi + (1 - alp_m_gp).*pFRg.*max(trEe,0));
        d    = solve_pf_NF(FE, M, H, d, fixD, Gc_el, ell);
        d    = min(max(d, dn), 1);

        if norm(d - d_prev, inf) < P.tol_d
            break;
        end
    end

    % Commit converged state & update historical maximum CO2 saturation
    [~, ~, dg_end] = degrade_NF(FE, M, d, P, alp_m_gp);
    if ~P.singlePhase
        SL_nG      = brooks_corey_hyst_NF(gp_value_NF(FE,M,pc), dg_end, SC_max_G, P.BC, P.twoPhaseModel, pb_m_gp);
        SC_nG      = 1 - SL_nG;
        SC_max_G   = max(SC_max_G, SC_nG);
        SL_nod     = brooks_corey_hyst_NF(pc, d, SC_max_nod, P.BC, P.twoPhaseModel, pb_m_nod);
        SL_n_nod   = SL_nod;
        SC_n_nod   = 1 - SL_n_nod;
        SC_max_nod = max(SC_max_nod, SC_n_nod);
    end

    Hn = H; un = u; pCRn = pCR; pcn = pc; dn = d; Tn = T;
    hist = record_NF(hist, k, FE, M, P, u, u0, pCR, pc, d, T, ...
                     SC_max_nod, pb_m_nod, phiNF_nod, injN, ell, Vw_cum);
    hist.iterG(k) = itG;

    if (isfield(P,'printEvery') && P.printEvery) || mod(k-1, 4) == 0 || k == nst || (isfield(P,'t_switch') && abs(tL(k)-P.t_switch) < 1e-6)
        fprintf('t=%5.2f s | itG=%2d | p_inj=%6.2f MPa | Lx=%.3f m | Ly_NF=%.3f m | Ltot=%.3f m | %.0fs\n', ...
            tL(k), itG, hist.p_inj(k)/1e6, hist.L_x(k), hist.L_y_NF(k), hist.L_tot(k), toc);
    end

    if hasSnaps && any(abs(P.snapTimes - tL(k)) < 1e-6)
        if P.singlePhase
            SL_k = ones(nn,1); krL_k = ones(nn,1); SCt_k = zeros(nn,1); pFR_k = pCR;
        else
            [SL_k, ~, krL_k, ~, SCt_k] = brooks_corey_hyst_NF(pc, d, SC_max_nod, P.BC, P.twoPhaseModel, pb_m_nod);
            pFR_k = pCR - SL_k.*pc;
        end
        snap(end+1) = struct('t',tL(k),'d',d,'T',T,'pFR',pFR_k, ...
                             'SC',1-SL_k,'SCt',SCt_k,'krL',krL_k); %#ok<AGROW>
    end
end

if P.singlePhase
    SL_end = ones(nn,1); krL_end = ones(nn,1); SCt_end = zeros(nn,1); pFR_end = pCR;
else
    [SL_end, ~, krL_end, ~, SCt_end] = brooks_corey_hyst_NF(pc, d, SC_max_nod, P.BC, P.twoPhaseModel, pb_m_nod);
    pFR_end = pCR - SL_end.*pc;
end
out = struct('M',M,'u',u,'u0',u0,'pCR',pCR,'pc',pc,'pFR',pFR_end,'SC',1-SL_end, ...
             'SCt',SCt_end,'krL',krL_end,'d',d,'T',T,'phiNF_nod',phiNF_nod, ...
             'hist',hist,'snap',snap);
end

%% ========================================================================
%  Natural Fracture Geometry & Smooth Indicator Field
%% ========================================================================
function [phi, nNFx, nNFy] = eval_nf_indicator(px, py, NF)
phi  = zeros(size(px));
nNFx = ones(size(px));
nNFy = zeros(size(px));
if isempty(NF.segs), return; end
hw = NF.halfW;
fw = 0;
if isfield(NF, 'flatW') && NF.flatW > 0, fw = min(NF.flatW, hw - 1e-12); end
for s = 1:size(NF.segs, 1)
    x1 = NF.segs(s,1); y1 = NF.segs(s,2);
    x2 = NF.segs(s,3); y2 = NF.segs(s,4);
    dx = x2 - x1; dy = y2 - y1;
    L2 = dx^2 + dy^2;
    if L2 < 1e-16, continue; end
    t  = min(max(((px - x1)*dx + (py - y1)*dy) / L2, 0), 1);
    cx = x1 + t*dx;  cy = y1 + t*dy;
    dist = sqrt((px - cx).^2 + (py - cy).^2);
    % Smooth band: 1 for dist <= fw, raised-cosine to 0 at dist = hw
    ph_s = zeros(size(px));
    inF  = dist <= fw;
    inT  = (dist > fw) & (dist < hw);
    ph_s(inF) = 1.0;
    ph_s(inT) = 0.5 * (1 + cos(pi * (dist(inT) - fw) / (hw - fw)));
    better = ph_s > phi;
    phi(better) = ph_s(better);
    % Unit normal to NF segment
    Ls = sqrt(L2);
    nNFx(better) = -dy / Ls;
    nNFy(better) =  dx / Ls;
end
end

function [phiG, nNFxG, nNFyG] = eval_nf_gp(FE, M, NF)
ne = size(M.conn,1);
xe = reshape(M.xy(M.conn,1), ne, 4);
ye = reshape(M.xy(M.conn,2), ne, 4);
phiG = zeros(ne,4); nNFxG = ones(ne,4); nNFyG = zeros(ne,4);
for g = 1:4
    xg = xe * FE.N{g}';
    yg = ye * FE.N{g}';
    [phiG(:,g), nNFxG(:,g), nNFyG(:,g)] = eval_nf_indicator(xg, yg, NF);
end
end

%% ========================================================================
%  Mechanics (Spectral Split)
%% ========================================================================
function u = solve_u_spectral_NF(FE, M, P, u, gd, alp, pFR, dTg, lam, mu, Kdr, fext, fixU)
ndu = numel(u);  ne = size(FE.conn,1);
pFRe = pFR(FE.conn);
fp_e = 0;
for g = 1:4
    pFRg = pFRe * FE.N{g}';
    fp_e = fp_e + (FE.dJ(:,g) .* alp(:,g) .* pFRg) .* (FE.B1{g} + FE.B2{g});
end
f_rhs_ext = fext + accumarray(FE.edofU(:), fp_e(:), [ndu 1]);

fr = ~fixU;
for itN = 1:4
    Ue = u(FE.edofU);
    fint_e = zeros(ne, 8);  Vk = zeros(ne, 64);
    for g = 1:4
        B1 = FE.B1{g}; B2 = FE.B2{g}; B3 = FE.B3{g};
        wJ = FE.dJ(:,g); gval = gd(:,g); eth = P.beta_s * dTg(:,g);
        exx = sum(B1.*Ue, 2) - eth;
        eyy = sum(B2.*Ue, 2) - eth;
        gxy = sum(B3.*Ue, 2);
        exy = 0.5 * gxy;
        trE = exx + eyy - eth;

        c  = 0.5*(exx + eyy); dx = 0.5*(exx - eyy); r = sqrt(dx.^2 + exy.^2);
        a1 = c + r; a2 = c - r;
        th = 0.5 * atan2(2*exy, exx - eyy);
        ct = cos(th); st = sin(th); c2 = ct.^2; s2 = st.^2; cs = ct.*st;

        hp_tr = (trE > 0); fp_tr = gval.*hp_tr + (~hp_tr); f_tr = gval.*max(trE,0) + min(trE,0);
        hp1   = (a1 > 0);  fp1   = gval.*hp1   + (~hp1);   f1   = gval.*max(a1,0)  + min(a1,0);
        hp2   = (a2 > 0);  fp2   = gval.*hp2   + (~hp2);   f2   = gval.*max(a2,0)  + min(a2,0);

        s_vol = lam * f_tr;
        sxx = s_vol + 2*mu*(f1.*c2 + f2.*s2);
        syy = s_vol + 2*mu*(f1.*s2 + f2.*c2);
        sxy =         2*mu*(f1 - f2).*cs;
        fint_e = fint_e + (wJ.*sxx).*B1 + (wJ.*syy).*B2 + (wJ.*sxy).*B3;

        da = a1 - a2; q12 = zeros(ne,1); sep = da > 1e-12;
        q12(sep)  = (f1(sep) - f2(sep)) ./ da(sep);
        q12(~sep) = 0.5*(fp1(~sep) + fp2(~sep));

        c_vol = lam * fp_tr; v3 = c2 - s2;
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
        Vk = Vk + wJ .* ( D11.*(B1a.*B1b) + D22.*(B2a.*B2b) + D33.*(B3a.*B3b) ...
            + D12.*(B1a.*B2b + B2a.*B1b) + D13.*(B1a.*B3b + B3a.*B1b) + D23.*(B2a.*B3b + B3a.*B2b) );
    end
    fint = accumarray(FE.edofU(:), fint_e(:), [ndu 1]);
    res  = f_rhs_ext - fint;  res(fixU) = 0;
    if norm(res(fr), inf) < 1e-5 * max(norm(f_rhs_ext(fr), inf), 1), break; end
    Ktan = sparse(FE.Iuu(:), FE.Juu(:), Vk(:), ndu, ndu);
    du   = zeros(ndu,1);
    du(fr) = Ktan(fr,fr) \ res(fr);
    u = u + du;  u(fixU) = 0;
    if norm(du(fr), inf) < 1e-7 * max(norm(u(fr), inf), 1e-12), break; end
end
end

%% ========================================================================
%  Crack Normal, Anisotropic Permeability (Rock + NF + Propagating HF)
%% ========================================================================
function [nxG, nyG] = crack_normal_gp_NF(FE, M, d, u, ell)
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

function [Kxx, Kyy, Kxy, phiG] = perm_poro_gp_NF(M, P, e1, dg, nxG, nyG, K0xx, K0yy, K0xy)
ne = size(e1,1);
Kxx = zeros(ne,4); Kyy = Kxx; Kxy = Kxx; phiG = Kxx;
for g = 1:4
    w  = M.he .* max(e1(:,g), 0);
    kf = dg(:,g).^P.xi .* w.^2 / 12;
    if P.anisoPerm
        nx = nxG(:,g);  ny = nyG(:,g);
        Kxx(:,g) = K0xx(:,g) + kf .* (1 - nx.^2);
        Kyy(:,g) = K0yy(:,g) + kf .* (1 - ny.^2);
        Kxy(:,g) = K0xy(:,g) - kf .* (nx .* ny);
    else
        Kxx(:,g) = K0xx(:,g) + kf;
        Kyy(:,g) = K0yy(:,g) + kf;
        Kxy(:,g) = K0xy(:,g);
    end
    phiG(:,g) = min(max(P.phi_m + e1(:,g), 1e-4), 0.99);
end
end

%% ========================================================================
%  Two-Phase Flow & Single-Phase Flow & Energy Conservation
%% ========================================================================
function [pCR, pc] = solve_p_NF(FE, M, P, eos, pCR, pc, pCRn, pcn, ...
    SL_nG, SC_nG, SC_max_G, SL_n_nod, SC_n_nod, SC_max_nod, d_nod, pb_m_nod, ...
    T, Tn, T_prev, ev_cur, ev_n, alp, dg, phiG, ...
    Kxx, Kyy, Kxy, invKs_gp, Kdr, pb_m_gp, dt, fix2P, injN, QL_vol, QC_vol, Tinj)
nn = numel(pCR);
artDiff = 0.0;
if isfield(P, 'artDiff') && ~isempty(P.artDiff), artDiff = P.artDiff; end
lumpMass = isfield(P, 'lumpMass') && P.lumpMass;

pCR_nG  = gp_value_NF(FE, M, pCRn);  pc_nG = gp_value_NF(FE, M, pcn);
T_G     = gp_value_NF(FE, M, T);     T_nG  = gp_value_NF(FE, M, Tn);
T_pG    = gp_value_NF(FE, M, T_prev);
pFR_nG  = pCR_nG - SL_nG.*pc_nG;
rhoC_nG = eos.rho(pCR_nG, T_nG);
rhoL_nG = P.rho_L0*(1 + P.c_L*(pCR_nG - pc_nG - P.p0));

% Precompute lumped nodal control volume & mechanical source terms (CVFE mass lumping)
if lumpMass
    Vn_e = 0; phi_e = 0; alp_e = 0; invM_e = 0; mb_e = 0;
    for g = 1:4
        wJ   = FE.dJ(:,g);
        phi  = phiG(:,g);  al = alp(:,g);  invM = max(al - phi, 0) .* invKs_gp(:,g);
        dEv  = (ev_cur(:,g) - ev_n(:,g))/dt;
        dTd  = (T_G(:,g)    - T_nG(:,g))/dt;
        dTfs = (T_G(:,g)    - T_pG(:,g))/dt;
        mb_g = al.*dEv - 3*P.beta_s*(al - phi).*dTd + 3*al*P.beta_s.*dTfs;
        Vn_e   = Vn_e   + wJ .* FE.N{g};
        phi_e  = phi_e  + (wJ .* phi)  .* FE.N{g};
        alp_e  = alp_e  + (wJ .* al)   .* FE.N{g};
        invM_e = invM_e + (wJ .* invM) .* FE.N{g};
        mb_e   = mb_e   + (wJ .* mb_g) .* FE.N{g};
    end
    Vnod     = accumarray(M.conn(:), Vn_e(:),   [nn 1]);
    phi_nod  = accumarray(M.conn(:), phi_e(:),  [nn 1]) ./ Vnod;
    alp_nod  = accumarray(M.conn(:), alp_e(:),  [nn 1]) ./ Vnod;
    invM_nod = accumarray(M.conn(:), invM_e(:), [nn 1]) ./ Vnod;
    mb_nod   = accumarray(M.conn(:), mb_e(:),   [nn 1]) ./ Vnod;
    pFR_n_nod  = pCRn - SL_n_nod .* pcn;
    rhoC_n_nod = eos.rho(pCRn, Tn);
    rhoL_n_nod = P.rho_L0 * (1 + P.c_L*(pCRn - pcn - P.p0));
end

rhoC_inj = eos.rho(pCR(injN), Tinj);
rhoL_inj = P.rho_L0*(1 + P.c_L*(pCR(injN) - pc(injN) - P.p0));
fQC = zeros(nn,1);  fQC(injN) = rhoC_inj * QC_vol;
fQL = zeros(nn,1);  fQL(injN) = rhoL_inj * QL_vol;

for nit = 1:10
    pCR_G = gp_value_NF(FE, M, pCR);  pc_G = gp_value_NF(FE, M, pc);
    pCRe  = pCR(M.conn);              pce  = pc(M.conn);
    [SL_G, dSL_G, krL_G, krC_G] = brooks_corey_hyst_NF(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel, pb_m_gp);
    SC_G   = 1 - SL_G;
    pFR_G  = pCR_G - SL_G.*pc_G;
    rhoC_G = eos.rho(pCR_G, T_G);
    drCdp  = eos.drdp(pCR_G, T_G);
    if P.varMuC, muC_G = eos.mu(pCR_G, T_G); else, muC_G = P.mu_C * ones(size(pCR_G)); end
    rhoL_G = P.rho_L0*(1 + P.c_L*(pCR_G - pc_G - P.p0));

    mCC = 0; mCc = 0; mWC = 0; mWc = 0;
    dCC = 0; dCc = 0; dWC = 0; dWc = 0;
    rCe = 0; rWe = 0;
    for g = 1:4
        wJ   = FE.dJ(:,g);
        phi  = phiG(:,g);  al = alp(:,g);  invM = max(al - phi, 0) .* invKs_gp(:,g);
        SL   = SL_G(:,g);  SC = SC_G(:,g); dSL  = dSL_G(:,g);
        rC   = rhoC_G(:,g); rL = rhoL_G(:,g);
        gamC = SL + pc_G(:,g).*dSL;

        mobC = rC .* krC_G(:,g) ./ muC_G(:,g);
        mobL = rL .* krL_G(:,g) / P.mu_L;

        kxx = Kxx(:,g);  kyy = Kyy(:,g);  kxy = Kxy(:,g);
        dNx = FE.dNdx{g}; dNy = FE.dNdy{g};

        gpCRx = sum(dNx.*pCRe, 2);  gpCRy = sum(dNy.*pCRe, 2);
        gpcx  = sum(dNx.*pce,  2);  gpcy  = sum(dNy.*pce,  2);
        gpLRx = gpCRx - gpcx;       gpLRy = gpCRy - gpcy;

        KCx = kxx.*gpCRx + kxy.*gpCRy;   KCy = kxy.*gpCRx + kyy.*gpCRy;
        KLx = kxx.*gpLRx + kxy.*gpLRy;   KLy = kxy.*gpLRx + kyy.*gpLRy;

        if artDiff > 0
            qtx = -(krC_G(:,g)./muC_G(:,g)).*KCx - (krL_G(:,g)/P.mu_L).*KLx;
            qty = -(krC_G(:,g)./muC_G(:,g)).*KCy - (krL_G(:,g)/P.mu_L).*KLy;
            Dart  = 0.5 * artDiff * M.he .* sqrt(qtx.^2 + qty.^2);
            if strcmpi(P.twoPhaseModel, 'RevBC_uniform')
                pb_eff_g = pb_m_gp(:,g);
            else
                wFg = dg(:,g).^2;
                pb_eff_g = (1 - wFg).*pb_m_gp(:,g) + wFg.*P.BC.pb_f;
            end
            dSL_stab = max(-dSL, 0.05 ./ max(pb_eff_g, 1e3));
            mArtC = rC .* Dart .* dSL_stab;
            mArtL = rL .* Dart .* dSL_stab;
        else
            mArtC = 0;  mArtL = 0;
        end

        rCe = rCe + (wJ.*mobC).*(dNx.*KCx + dNy.*KCy) + (wJ.*mArtC).*(dNx.*gpcx + dNy.*gpcy);
        rWe = rWe + (wJ.*mobL).*(dNx.*KLx + dNy.*KLy) - (wJ.*mArtL).*(dNx.*gpcx + dNy.*gpcy);

        BKB = kxx.*FE.Dxx{g} + kyy.*FE.Dyy{g} + kxy.*FE.Dxy{g};
        dCC = dCC + (wJ.*mobC).*BKB;
        dCc = dCc + (wJ.*mArtC).*FE.DD{g};
        dWC = dWC + (wJ.*mobL).*BKB;
        dWc = dWc - (wJ.*mobL).*BKB - (wJ.*mArtL).*FE.DD{g};

        if ~lumpMass
            dEv  = (ev_cur(:,g) - ev_n(:,g))/dt;
            dTd  = (T_G(:,g)    - T_nG(:,g))/dt;
            dTfs = (T_G(:,g)    - T_pG(:,g))/dt;
            dpFR = (pFR_G(:,g)  - pFR_nG(:,g))/dt;
            mech_term = al.*dEv - 3*P.beta_s*(al - phi).*dTd + invM.*dpFR + 3*al*P.beta_s.*dTfs;
            sC = phi.*(SC.*rC - SC_nG(:,g).*rhoC_nG(:,g))/dt + SC.*rC.*mech_term;
            sL = phi.*(SL.*rL - SL_nG(:,g).*rhoL_nG(:,g))/dt + SL.*rL.*mech_term;
            rCe = rCe + (wJ.*sC).*FE.N{g};
            rWe = rWe + (wJ.*sL).*FE.N{g};

            fs  = (al.^2 / Kdr);
            cCC = (phi.*SC.*drCdp(:,g) + SC.*rC.*(invM + fs))/dt;
            cCc = (-phi.*rC.*dSL       - SC.*rC.*(invM.*gamC + fs.*SL))/dt;
            cWC = (phi.*SL.*rL*P.c_L   + SL.*rL.*(invM + fs))/dt;
            cWc = (-phi.*SL.*rL*P.c_L + phi.*rL.*dSL - SL.*rL.*(invM.*gamC + fs.*SL))/dt;
            mCC = mCC + (wJ.*cCC).*FE.N{g};
            mCc = mCc + (wJ.*cCc).*FE.N{g};
            mWC = mWC + (wJ.*cWC).*FE.N{g};
            mWc = mWc + (wJ.*cWc).*FE.N{g};
        end
    end

    if lumpMass
        [SL_nd, dSL_nd] = brooks_corey_hyst_NF(pc, d_nod, SC_max_nod, P.BC, P.twoPhaseModel, pb_m_nod);
        SC_nd   = 1 - SL_nd;
        pFR_nd  = pCR - SL_nd .* pc;
        rC_nd   = eos.rho(pCR, T);
        drC_nd  = eos.drdp(pCR, T);
        rL_nd   = P.rho_L0 * (1 + P.c_L*(pCR - pc - P.p0));
        gamC_nd = SL_nd + pc .* dSL_nd;
        mech_nd = mb_nod + invM_nod .* (pFR_nd - pFR_n_nod) / dt;
        sC_nd   = phi_nod .* (SC_nd.*rC_nd - SC_n_nod.*rhoC_n_nod)/dt + SC_nd.*rC_nd.*mech_nd;
        sL_nd   = phi_nod .* (SL_nd.*rL_nd - SL_n_nod.*rhoL_n_nod)/dt + SL_nd.*rL_nd.*mech_nd;

        RC = Vnod .* sC_nd + accumarray(M.conn(:), rCe(:), [nn 1]) - fQC;
        RW = Vnod .* sL_nd + accumarray(M.conn(:), rWe(:), [nn 1]) - fQL;

        fs_nd  = alp_nod.^2 / Kdr;
        cCC_nd = (phi_nod.*SC_nd.*drC_nd  + SC_nd.*rC_nd.*(invM_nod + fs_nd))/dt;
        cCc_nd = (-phi_nod.*rC_nd.*dSL_nd - SC_nd.*rC_nd.*(invM_nod.*gamC_nd + fs_nd.*SL_nd))/dt;
        cWC_nd = (phi_nod.*SL_nd.*rL_nd*P.c_L + SL_nd.*rL_nd.*(invM_nod + fs_nd))/dt;
        cWc_nd = (-phi_nod.*SL_nd.*rL_nd*P.c_L + phi_nod.*rL_nd.*dSL_nd - SL_nd.*rL_nd.*(invM_nod.*gamC_nd + fs_nd.*SL_nd))/dt;

        KCC = spdiags(Vnod.*cCC_nd, 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dCC(:), nn, nn);
        KCc = spdiags(Vnod.*cCc_nd, 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dCc(:), nn, nn);
        KWC = spdiags(Vnod.*cWC_nd, 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dWC(:), nn, nn);
        KWc = spdiags(Vnod.*cWc_nd, 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dWc(:), nn, nn);
    else
        RC = accumarray(M.conn(:), rCe(:), [nn 1]) - fQC;
        RW = accumarray(M.conn(:), rWe(:), [nn 1]) - fQL;
        KCC = spdiags(accumarray(M.conn(:), mCC(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dCC(:), nn, nn);
        KCc = spdiags(accumarray(M.conn(:), mCc(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dCc(:), nn, nn);
        KWC = spdiags(accumarray(M.conn(:), mWC(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dWC(:), nn, nn);
        KWc = spdiags(accumarray(M.conn(:), mWc(:), [nn 1]), 0, nn, nn) + sparse(FE.Ip(:), FE.Jp(:), dWc(:), nn, nn);
    end
    R  = [RC; RW];  R(fix2P) = 0;
    J  = [KCC, KCc; KWC, KWc];

    dx = zeros(2*nn,1);
    dx = solve_scaled_NF(J, -R, ~fix2P, dx);
    dpCR = dx(1:nn);  dpc = dx(nn+1:end);

    pc_scale  = max(pc, 5e3);
    max_ratio = max(abs(dpc) ./ pc_scale);
    omega = min(1.0, 0.5 / max(max_ratio, 0.5));
    pCR = pCR + omega*dpCR;
    pc  = max(pc + omega*dpc, 0.5*P.BC.pb_f);
    pCR(fix2P(1:nn))    = P.pBC;
    pc(fix2P(nn+1:end)) = P.pc0;

    if norm(dpCR,inf)/max(norm(pCR-P.p0,inf),1e4) < 1e-4 && ...
       norm(dpc,inf)/max(norm(pc,inf),5e3) < 5e-4
        break;
    end
end
end

function [u, p] = solve_up_1ph_mono_NF(FE, M, P, u, un, p, pn, T, Tn, ...
    gd, alp, phiG, Kxx, Kyy, Kxy, invKs_gp, lam, mu, dTg, fext, dt, fixU, fixP, injN, QL_vol)
ndu = numel(u);  nn = numel(p);  ne = size(FE.conn,1);
fixHM = [fixU; fixP];  fr = ~fixHM;
Vq = 0; Vs = 0; Vh = 0; Spt_e = 0;
T_G = gp_value_NF(FE,M,T);  T_nG = gp_value_NF(FE,M,Tn);
for g = 1:4
    wJ   = FE.dJ(:,g); phi = phiG(:,g); al = alp(:,g);
    invM = phi*P.c_L + max(al - phi, 0).*invKs_gp(:,g);
    Vq = Vq + (wJ.*al)   .* ((FE.B1{g}(:,FE.iqa) + FE.B2{g}(:,FE.iqa)) .* FE.N{g}(FE.iqb));
    Vs = Vs + (wJ.*invM) .* FE.NN{g};
    Vh = Vh + wJ .* (Kxx(:,g).*FE.Dxx{g} + Kyy(:,g).*FE.Dyy{g} + Kxy(:,g).*FE.Dxy{g}) / P.mu_L;
    Spt_e = Spt_e + (wJ.*(3*P.beta_s*max(al - phi,0).*(T_G(:,g)-T_nG(:,g)))) .* FE.N{g};
end
Qup = sparse(FE.Iq(:), FE.Jq(:), Vq(:), ndu, nn);
Spp = sparse(FE.Ip(:), FE.Jp(:), Vs(:), nn, nn);
Hpp = sparse(FE.Ip(:), FE.Jp(:), Vh(:), nn, nn);
fQ  = zeros(nn,1);  fQ(injN) = QL_vol;
b_p = Qup'*un + Spp*pn + accumarray(FE.conn(:), Spt_e(:), [nn 1]) + dt*fQ;

for itN = 1:4
    Ue = u(FE.edofU); fint_e = zeros(ne,8); Vk = zeros(ne,64);
    for g = 1:4
        B1 = FE.B1{g}; B2 = FE.B2{g}; B3 = FE.B3{g};
        wJ = FE.dJ(:,g); gval = gd(:,g); eth = P.beta_s * dTg(:,g);
        exx = sum(B1.*Ue,2)-eth; eyy = sum(B2.*Ue,2)-eth; gxy = sum(B3.*Ue,2);
        exy = 0.5*gxy; trE = exx + eyy - eth;
        c = 0.5*(exx+eyy); dx = 0.5*(exx-eyy); r = sqrt(dx.^2 + exy.^2);
        a1 = c+r; a2 = c-r;
        th = 0.5*atan2(2*exy, exx-eyy); ct = cos(th); st = sin(th);
        c2 = ct.^2; s2 = st.^2; cs = ct.*st;
        hp_tr=(trE>0); fp_tr=gval.*hp_tr+(~hp_tr); f_tr=gval.*max(trE,0)+min(trE,0);
        hp1=(a1>0); fp1=gval.*hp1+(~hp1); f1=gval.*max(a1,0)+min(a1,0);
        hp2=(a2>0); fp2=gval.*hp2+(~hp2); f2=gval.*max(a2,0)+min(a2,0);
        s_vol=lam*f_tr; sxx=s_vol+2*mu*(f1.*c2+f2.*s2); syy=s_vol+2*mu*(f1.*s2+f2.*c2); sxy=2*mu*(f1-f2).*cs;
        fint_e = fint_e + (wJ.*sxx).*B1 + (wJ.*syy).*B2 + (wJ.*sxy).*B3;
        da=a1-a2; q12=zeros(ne,1); sep=da>1e-12; q12(sep)=(f1(sep)-f2(sep))./da(sep); q12(~sep)=0.5*(fp1(~sep)+fp2(~sep));
        c_vol=lam*fp_tr; v3=c2-s2;
        D11=c_vol+2*mu*(fp1.*c2.^2+fp2.*s2.^2+2*q12.*cs.^2);
        D22=c_vol+2*mu*(fp1.*s2.^2+fp2.*c2.^2+2*q12.*cs.^2);
        D12=c_vol+2*mu*((fp1+fp2).*c2.*s2-2*q12.*cs.^2);
        D13=2*mu*((fp1.*c2-fp2.*s2).*cs-q12.*cs.*v3);
        D23=2*mu*((fp1.*s2-fp2.*c2).*cs+q12.*cs.*v3);
        D33=2*mu*((fp1+fp2).*cs.^2+0.5*q12.*v3.^2);
        ia=FE.ia8; ib=FE.ib8;
        B1a=B1(:,ia); B1b=B1(:,ib); B2a=B2(:,ia); B2b=B2(:,ib); B3a=B3(:,ia); B3b=B3(:,ib);
        Vk = Vk + wJ.*(D11.*(B1a.*B1b)+D22.*(B2a.*B2b)+D33.*(B3a.*B3b) ...
             +D12.*(B1a.*B2b+B2a.*B1b)+D13.*(B1a.*B3b+B3a.*B1b)+D23.*(B2a.*B3b+B3a.*B2b));
    end
    fint = accumarray(FE.edofU(:), fint_e(:), [ndu 1]);
    Ktan = sparse(FE.Iuu(:), FE.Juu(:), Vk(:), ndu, ndu);
    ru = fext - fint + Qup*p;
    rp = Qup'*u + (Spp + dt*Hpp)*p - b_p;
    R  = [ru; rp]; R(fixHM) = 0;
    if itN > 1 && norm(ru(~fixU), inf) < 1e-5*max(norm(fext(~fixU),inf), 1) && ...
                  norm(rp(~fixP), inf) < 1e-6*max(norm(b_p(~fixP),inf), 1e-12), break; end
    A  = [Ktan, -Qup; -Qup', -(Spp + dt*Hpp)];
    dX = zeros(ndu+nn, 1);
    dX = solve_scaled_NF(A, R, fr, dX);
    u  = u + dX(1:ndu);     u(fixU) = 0;
    p  = p + dX(ndu+1:end); p(fixP) = P.pBC;
    if norm(dX(1:ndu),inf) < 1e-6*max(norm(u,inf),1e-12) && ...
       norm(dX(ndu+1:end),inf) < 1e-6*max(norm(p,inf),1), break; end
end
end

function T = solve_T_NF(FE, M, P, eos, Tn, Tcur, pCR, pc, dg, SC_max_G, phiG, Kxx, Kyy, Kxy, pb_m_gp, dt, fixT, Tbc)
nn = numel(Tn); ia = FE.ia4; ib = FE.ib4;
pCRe  = pCR(M.conn);  pce = pc(M.conn);
pCR_G = gp_value_NF(FE, M, pCR);  pc_G = gp_value_NF(FE, M, pc);  T_G = gp_value_NF(FE, M, Tcur);
if P.singlePhase
    SL_G = ones(size(pCR_G)); SC_G = zeros(size(pCR_G));
    krL_G = ones(size(pCR_G)); krC_G = zeros(size(pCR_G));
    rhoC_G = zeros(size(pCR_G)); muC_G = ones(size(pCR_G));
else
    [SL_G, ~, krL_G, krC_G] = brooks_corey_hyst_NF(pc_G, dg, SC_max_G, P.BC, P.twoPhaseModel, pb_m_gp);
    SC_G   = 1 - SL_G;
    rhoC_G = eos.rho(pCR_G, T_G);
    if P.varMuC, muC_G = eos.mu(pCR_G, T_G); else, muC_G = P.mu_C*ones(size(pCR_G)); end
end
rhoL_G = P.rho_L0*(1 + P.c_L*(pCR_G - pc_G - P.p0));

Mt = 0; Kt = 0;
for g = 1:4
    phi  = phiG(:,g); SL = SL_G(:,g); SC = SC_G(:,g);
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
% Enforce discrete maximum principle (prevent unphysical SUPG undershoot/overshoot)
Tlo = min(min(Tbc), min(Tn));
Thi = max(max(Tbc), max(Tn));
T   = min(max(T, Tlo), Thi);
end

%% ========================================================================
%  FE Utilities & Complex Fracture Diagnostics
%% ========================================================================
function FE = fe_precompute_NF(M)
conn = M.conn;  ne = size(conn,1);
a  = 1/sqrt(3);  gpt = [-a -a; a -a; a a; -a a];
xe = reshape(M.xy(conn,1), ne, 4);  ye = reshape(M.xy(conn,2), ne, 4);
FE.conn  = conn;
FE.edofU = zeros(ne,8);  FE.edofU(:,1:2:end) = 2*conn-1;  FE.edofU(:,2:2:end) = 2*conn;
[ia8, ib8] = ndgrid(1:8,1:8);  ia8 = ia8(:)';  ib8 = ib8(:)';
[ia4, ib4] = ndgrid(1:4,1:4);  ia4 = ia4(:)';  ib4 = ib4(:)';
[iqa, iqb] = ndgrid(1:8,1:4);  iqa = iqa(:)';  iqb = iqb(:)';
FE.ia8 = ia8; FE.ib8 = ib8; FE.ia4 = ia4; FE.ib4 = ib4; FE.iqa = iqa; FE.iqb = iqb;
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

function ev = vol_strain_gp_NF(FE, u)
Ue = u(FE.edofU);  ev = zeros(size(Ue,1),4);
for g = 1:4, ev(:,g) = sum((FE.B1{g} + FE.B2{g}).*Ue, 2); end
end

function [gd, alp, dg] = degrade_NF(FE, M, d, P, alp_m_gp)
de = d(M.conn);  ne = size(de,1);
gd = zeros(ne,4);  alp = gd;  dg = gd;
for g = 1:4
    dg(:,g)  = de*FE.N{g}';
    gd(:,g)  = (1-P.kres)*(1-dg(:,g)).^2 + P.kres;
    alp(:,g) = 1 - gd(:,g).*(1 - alp_m_gp(:,g));
end
end

function v = gp_value_NF(FE, M, f)
fe = f(M.conn);  v = zeros(size(fe,1),4);
for g = 1:4, v(:,g) = fe*FE.N{g}'; end
end

function [psi, e1, trEe] = strain_gp_NF(FE, M, u, dTg, beta_s, lam, mu)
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

function d = solve_pf_NF(FE, M, H, d, fixD, Gc_el, ell)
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

function x = solve_scaled_NF(A, b, fr, x)
rhs = b(fr) - A(fr,~fr)*x(~fr);
Af  = A(fr,fr);
dg  = abs(diag(Af));  dg(dg==0) = 1;  s = 1./sqrt(dg);
S   = spdiags(s, 0, numel(s), numel(s));
x(fr) = s .* ((S*Af*S) \ (s.*rhs));
end

function f = edge_load_NF(M, f, nodes, t)
[~, o] = sort(M.xy(nodes,1) + M.xy(nodes,2));  nodes = nodes(o);
L  = sqrt(sum(diff(M.xy(nodes,:)).^2, 2));
fn = accumarray([(1:numel(L))'; (2:numel(L)+1)'], [L/2; L/2]);
f(2*nodes-1) = f(2*nodes-1) + t(1)*fn;
f(2*nodes)   = f(2*nodes)   + t(2)*fn;
end

function w = crack_width_NF(M, u, d, halfSym)
Uy = reshape(u(2:2:end), M.nx+1, M.ny+1);
D  = reshape(d,          M.nx+1, M.ny+1);
if nargin >= 4 && halfSym
    w = sum(0.5*(Uy(:,1:end-1)+Uy(:,2:end)) .* (D(:,1:end-1)-D(:,2:end)), 2);
else
    w = 2*sum(0.5*(Uy(:,1:end-1)+Uy(:,2:end)) .* (D(:,1:end-1)-D(:,2:end)), 2);
end
end

function hist = record_NF(hist, k, FE, M, P, u, u0, pCR, pc, d, T, ...
                          SC_max_nod, pb_m_nod, phiNF_nod, injN, ell, Vw_cum)
if P.singlePhase
    hist.p_inj(k) = pCR(injN); hist.pc_inj(k) = 0; hist.SC_inj(k) = 0; hist.SC_tip(k) = 0;
else
    SL_inj = brooks_corey_hyst_NF(pc(injN), d(injN), SC_max_nod(injN), P.BC, P.twoPhaseModel, pb_m_nod(injN));
    hist.p_inj(k)  = pCR(injN) - SL_inj*pc(injN);
    hist.pc_inj(k) = pc(injN);
    hist.SC_inj(k) = 1 - SL_inj;
    SL_nod = brooks_corey_hyst_NF(pc, d, SC_max_nod, P.BC, P.twoPhaseModel, pb_m_nod);
    SC_nod = 1 - SL_nod;
    tipMask = (M.xy(:,1) >= P.crack.xc + 0.06) & (d > 0.5);
    if any(tipMask), hist.SC_tip(k) = max(SC_nod(tipMask)); else, hist.SC_tip(k) = hist.SC_inj(k); end
end

% 1) Horizontal crack full extent along y = 0
[~, iy0] = min(abs(M.yv));
idxY0 = (1:M.nx+1) + (iy0-1)*(M.nx+1);
dB = d(idxY0);
xc = M.xv(dB > 0.85);
if isempty(xc)
    hist.L_x(k) = 0;
elseif P.fullDomain
    hist.L_x(k) = max(xc) - min(xc);
else
    hist.L_x(k) = 2*(max(xc) - P.crack.xc);
end

% 2) Activated NF length off the main crack axis (|y| > 2*ell)
nfAct = (phiNF_nod > 0.5) & (d > 0.5) & (abs(M.xy(:,2)) > 2*ell);
if any(nfAct)
    if P.fullDomain || P.halfSym
        hist.L_y_NF(k) = max(abs(M.xy(nfAct, 2)));
    else
        hist.L_y_NF(k) = 2 * max(abs(M.xy(nfAct, 2)));
    end
else
    hist.L_y_NF(k) = 0;
end

% 3) Exact variational total complex fracture length in full domain
de = d(M.conn);
surf_int = 0;
for g = 1:4
    dg  = de * FE.N{g}';
    gdx = sum(FE.dNdx{g}.*de, 2);
    gdy = sum(FE.dNdy{g}.*de, 2);
    surf_int = surf_int + sum(FE.dJ(:,g) .* 0.5 .* (dg.^2 / ell + ell * (gdx.^2 + gdy.^2)));
end
hist.L_tot(k) = P.symFactor * surf_int;

% 4) Net fracture opening at injection & total fracture opening volume
w = crack_width_NF(M, u - u0, d, P.halfSym || P.fullDomain);
[~, i0] = min(abs(M.xv - P.inj(1)));
hist.w_inj(k) = w(i0);
Ue = (u - u0); Ue = Ue(FE.edofU);
v_int = 0;
for g = 1:4
    dg  = de * FE.N{g}';
    exx = sum(FE.B1{g}.*Ue,2); eyy = sum(FE.B2{g}.*Ue,2); gxy = sum(FE.B3{g}.*Ue,2);
    e1  = 0.5*(exx+eyy) + sqrt((0.5*(exx-eyy)).^2 + (0.5*gxy).^2);
    v_int = v_int + sum(FE.dJ(:,g) .* (dg.^2) .* max(e1, 0));
end
hist.V_frac(k)  = P.symFactor * v_int;
hist.V_w_inj(k) = Vw_cum;
hist.T_min(k)   = min(T);
end
