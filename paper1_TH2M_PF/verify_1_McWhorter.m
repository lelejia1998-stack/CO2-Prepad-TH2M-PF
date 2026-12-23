%% Verification 1: McWhorter & Sunada (1990) 1D Two-Phase Flow Benchmark
% Ref: Liu et al. (2025) Sec. 4.1, Table 1, Figs. 2-3
% Verifies the monolithic [pCR, pc] FEM discretization (lumped storage + Brooks-Corey)
% against the exact McWhorter-Sunada semi-analytical integral solution at t = 1000 s.

clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
addpath(outDir);

%% ---------------- Table 1 Parameters ------------------------------------
phi   = 0.15;
ks    = 1e-10;
Sr    = 0.02;
Smax  = 0.999;
muL   = 1e-3;
muC   = 5e-3;
pb    = 5000;
lam   = 3.0;
SL_init = 0.05;
SL_left = 0.80;
pCR_0   = 1e5;      % 0.1 MPa
t_end   = 1000;     % s

BC = struct('pb_m',pb, 'pb_f',pb, 'lambda',lam, 'Smax',Smax, ...
            'Sr',Sr, 'kr_min',1e-12, 'C_Land',0, 'SL0_ref',Smax);

inv_pc = @(SL) pb * ((SL - Sr)/(Smax - Sr)).^(-1/lam);
pc_init = inv_pc(SL_init);
pc_left = inv_pc(SL_left);

%% ---------------- Exact McWhorter & Sunada (1990) Integral Solution -----
[x_ana, SL_ana, A_const] = mcwhorter_analytical(phi, ks, muL, muC, pb, lam, Sr, Smax, SL_init, SL_left, t_end);
fprintf('McWhorter analytical: A = %.4e m/s^(1/2), front x_max = %.4f m\n', A_const, max(x_ana));

%% ---------------- 1D FEM Monolithic [pCR, pc] Solution ------------------
% Domain [0, 2.0 m] (semi-infinite for front at ~0.48 m), uniform dx = 0.01 m
Ldom = 2.0;  nx = 200;
xv   = linspace(0, Ldom, nx+1)';
dx   = xv(2) - xv(1);
dt_list = [repmat(0.5, 1, 20), repmat(2.0, 1, 45), repmat(5.0, 1, 180)]; % sums to 1000 s
t_vec   = [0, cumsum(dt_list)];

[SL_fem0, ~] = run_1d_mcwhorter(xv, t_vec, phi, ks, muL, muC, BC, pCR_0, pc_init, pc_left, 0.0);
[SL_femU, ~] = run_1d_mcwhorter(xv, t_vec, phi, ks, muL, muC, BC, pCR_0, pc_init, pc_left, 0.5);

% Interpolate analytical solution onto FEM grid for L2 error evaluation
SL_ana_grid = interp1([0; x_ana; x_ana(end)+1e-6; Ldom], [SL_left; SL_ana; SL_init; SL_init], xv, 'linear');
mask_err = xv <= 0.6;
err_L2_0 = sqrt(trapz(xv(mask_err), (SL_fem0(mask_err) - SL_ana_grid(mask_err)).^2) / 0.6);
err_L2_U = sqrt(trapz(xv(mask_err), (SL_femU(mask_err) - SL_ana_grid(mask_err)).^2) / 0.6);
fprintf('McWhorter L2 error (x<=0.6m): artDiff=0 -> %.4f | artDiff=0.5 -> %.4f\n', err_L2_0, err_L2_U);

save(fullfile(outDir, 'res_V1_McWhorter.mat'), ...
     'x_ana','SL_ana','xv','SL_fem0','SL_femU','err_L2_0','err_L2_U');

%% ---------------- Publication Figure ------------------------------------
set(0,'DefaultFigureVisible','off');
fig = figure('Color','w','Position',[100 100 620 430]); hold on; grid on;
plot(x_ana, SL_ana, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Analytical (McWhorter & Sunada, 1990)');
idx = 1:2:61;
plot(xv(idx), SL_fem0(idx), 'bo', 'MarkerSize', 5, 'LineWidth', 1.2, ...
     'DisplayName', sprintf('FEM (artDiff=0, L_2=%.4f)', err_L2_0));
plot(xv(idx), SL_femU(idx), 'r^', 'MarkerSize', 4.5, 'LineWidth', 1.1, ...
     'DisplayName', sprintf('FEM (artDiff=0.5, L_2=%.4f)', err_L2_U));
xlim([0 0.6]); ylim([0 0.85]);
xlabel('x [m]', 'FontSize', 11); ylabel('Wetting-phase saturation S_L [-]', 'FontSize', 11);
title('Verification 1: McWhorter 1D Two-Phase Flow (t = 1000 s)', 'FontSize', 12);
legend('Location', 'northeast', 'FontSize', 9.5);
exportgraphics(fig, fullfile(outDir, 'fig_V1_McWhorter.png'), 'Resolution', 300);
fprintf('Saved fig_V1_McWhorter.png\n');

%% ========================================================================
function [SL_out, pc_out] = run_1d_mcwhorter(xv, t_vec, phi, ks, muL, muC, BC, pCR0, pc0, pcL, artDiff)
nn = numel(xv);  ne = nn - 1;
dx = diff(xv);
pCR = pCR0 * ones(nn,1);
pc  = pc0  * ones(nn,1);  pc(1) = pcL;
% Counter-current imbibition (McWhorter & Sunada 1990):
% Left boundary (x=0): fixed pCR = 0.1 MPa and SL = 0.80 (pc = pcL)
% Right boundary (x=L): zero-flux (no-flow, natural Neumann BC)
fix = false(nn,1);  fix(1) = true;
fix2 = [fix; fix];

gpt = [-1/sqrt(3), 1/sqrt(3)];
N_g = [0.5*(1-gpt); 0.5*(1+gpt)];   % 2 x 2 (node x gp)

for k = 2:numel(t_vec)
    dt   = t_vec(k) - t_vec(k-1);
    pc_n = pc;
    for nit = 1:15
        RC = zeros(nn,1); RW = zeros(nn,1);
        mCC = zeros(nn,1); mCc = zeros(nn,1); mWC = zeros(nn,1); mWc = zeros(nn,1);
        iK = zeros(4*ne,1); jK = iK;
        vCC = iK; vCc = iK; vWC = iK; vWc = iK;
        ptr = 0;

        for g = 1:2
            Ng  = N_g(:,g)'; % 1 x 2
            dNx = [-1./dx, 1./dx]; % ne x 2
            wJ  = 0.5 * dx;

            pCRe = [pCR(1:ne), pCR(2:nn)];
            pce  = [pc(1:ne),  pc(2:nn)];
            pce_n = [pc_n(1:ne), pc_n(2:nn)];

            pc_g   = pce   * Ng';
            pc_ng  = pce_n * Ng';
            [SL, dSL, krL, krC] = brooks_corey_hyst(pc_g, zeros(ne,1), zeros(ne,1), BC, 'RevBC_uniform');
            [SL_n]              = brooks_corey_hyst(pc_ng, zeros(ne,1), zeros(ne,1), BC, 'RevBC_uniform');
            SC   = 1 - SL;
            SC_n = 1 - SL_n;

            sC = phi * (SC - SC_n) / dt;
            sL = phi * (SL - SL_n) / dt;

            mobC = krC * ks / muC;
            mobL = krL * ks / muL;

            gpCR = sum(dNx .* pCRe, 2);
            gpc  = sum(dNx .* pce,  2);
            gpLR = gpCR - gpc;

            if artDiff > 0
                qt = -mobC.*gpCR - mobL.*gpLR;
                Dart = 0.5 * artDiff * dx .* abs(qt);
                mArt = Dart .* (-dSL);
            else
                mArt = zeros(ne,1);
            end

            rCe = (wJ.*sC).*Ng + (wJ.*mobC.*gpCR).*dNx + (wJ.*mArt.*gpc).*dNx;
            rWe = (wJ.*sL).*Ng + (wJ.*mobL.*gpLR).*dNx - (wJ.*mArt.*gpc).*dNx;

            RC = RC + accumarray([1:ne, 2:nn]', rCe(:), [nn 1]);
            RW = RW + accumarray([1:ne, 2:nn]', rWe(:), [nn 1]);

            cCc = (-phi .* dSL) / dt;
            cWc = ( phi .* dSL) / dt;
            mCc = mCc + accumarray([1:ne, 2:nn]', reshape((wJ.*cCc).*Ng, [], 1), [nn 1]);
            mWc = mWc + accumarray([1:ne, 2:nn]', reshape((wJ.*cWc).*Ng, [], 1), [nn 1]);

            % Element 2x2 diffusion matrices
            if g == 1
                D_el = [1./dx.^2, -1./dx.^2, -1./dx.^2, 1./dx.^2];
                idx_i = [1:ne, 1:ne, 2:nn, 2:nn]';
                idx_j = [1:ne, 2:nn, 1:ne, 2:nn]';
                iK = idx_i; jK = idx_j;
            end
            vCC = vCC + reshape(0.5*dx .* (mobC .* D_el), [], 1);
            vCc = vCc + reshape(0.5*dx .* (mArt .* D_el), [], 1);
            vWC = vWC + reshape(0.5*dx .* (mobL .* D_el), [], 1);
            vWc = vWc - reshape(0.5*dx .* ((mobL + mArt) .* D_el), [], 1);
        end

        R = [RC; RW];  R(fix2) = 0;
        KCC = sparse(iK, jK, vCC, nn, nn) + spdiags(1e-18*ones(nn,1),0,nn,nn);
        KCc = spdiags(mCc, 0, nn, nn) + sparse(iK, jK, vCc, nn, nn);
        KWC = sparse(iK, jK, vWC, nn, nn);
        KWc = spdiags(mWc, 0, nn, nn) + sparse(iK, jK, vWc, nn, nn);
        J   = [KCC, KCc; KWC, KWc];

        fr  = ~fix2;
        dxv = zeros(2*nn,1);
        dxv(fr) = J(fr,fr) \ (-R(fr));
        dpCR = dxv(1:nn);  dpc = dxv(nn+1:end);

        mr = max(abs(dpc) ./ max(pc, BC.pb_m));
        om = min(1.0, 0.5 / max(mr, 0.5));
        pCR = pCR + om*dpCR;
        pc  = max(pc + om*dpc, 0.8*BC.pb_m);
        pCR(1) = pCR0;  pc(1) = pcL;

        if norm(dpc, inf)/max(norm(pc,inf), 1) < 1e-5 && norm(dpCR, inf)/1e5 < 1e-5
            break;
        end
    end
end
SL_out = brooks_corey_hyst(pc, zeros(nn,1), zeros(nn,1), BC, 'RevBC_uniform');
pc_out = pc;
end

function [x_s, S_s, A] = mcwhorter_analytical(phi, ks, muL, muC, pb, lam, Sr, Smax, Si, S0, t)
% Exact iterative integral solution of McWhorter & Sunada (1990), WRR 26(3)
N = 400;
S = linspace(Si + 1e-5, S0, N)';
Se = (S - Sr) / (Smax - Sr);
krL = Se.^((2 + 3*lam)/lam);
krC = (1 - Se).^2 .* (1 - Se.^((2 + lam)/lam));
dS = Smax - Sr;
% -dpc/dS > 0
dpc_dS = (pb / (lam * dS)) * Se.^(-1/lam - 1);
% Capillary diffusivity D(S) = -(ks * krL * krC) / (krC*muL + krL*muC) * dpc/dS
D = ks .* (krL .* krC) ./ (krC*muL + krL*muC) .* dpc_dS;

% Fixed-point iteration for fractional flow function F(S)
F = (S - Si) / (S0 - Si);
for it = 1:200
    % I_num(S_j) = int_{S_j}^{S0} (beta - S_j) * D(beta) / F(beta) d beta
    integrand = D ./ max(F, 1e-12);
    I_all = zeros(N,1);
    for j = 1:N-1
        beta = S(j:N);
        I_all(j) = trapz(beta, (beta - S(j)) .* integrand(j:N));
    end
    F_new = 1 - I_all / I_all(1);
    F_new = max(min(F_new, 1), 1e-12);
    if max(abs(F_new - F)) < 1e-8
        F = F_new; break;
    end
    F = 0.5*F + 0.5*F_new;
end
A = sqrt(phi * I_all(1) / 2);
dFdS = gradient(F, S);
x_s  = (2 * A / phi) * dFdS * sqrt(t);
% Ensure monotonically decreasing S(x) from x=0
[x_s, idx] = sort(x_s);
S_s = S(idx);
end
