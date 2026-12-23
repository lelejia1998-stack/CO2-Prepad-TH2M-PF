function stage1_plot(out, P)
% STAGE1_PLOT  Time histories + fields (quarter model mirrored to full view)
h  = out.hist;  M = out.M;  t = h.t;
Ep = P.E/(1-P.nu^2);
figure('Color','w','Position',[80 80 1200 700]);

subplot(2,3,1); plot(t, h.p_inj/1e6, 'b-', 'LineWidth',1.5); hold on;
subplot(2,3,2); plot(t, h.L, 'b-', 'LineWidth',1.5); hold on;
subplot(2,3,3); plot(t, h.w_inj*1e3, 'b-', 'LineWidth',1.5); hold on;
if strcmp(P.caseName,'KGD')
    [La, pa, wa] = kgd_toughness(t, P.Q, Ep, P.Gc, P.crack.a0);
    subplot(2,3,1); plot(t, pa/1e6, 'k--', 'LineWidth',1.2); legend('PF','Analytical');
    subplot(2,3,2); plot(t, 2*La,   'k--', 'LineWidth',1.2); legend('PF','Analytical');
    subplot(2,3,3); plot(t, wa*1e3, 'k--', 'LineWidth',1.2); legend('PF','Analytical');
else
    pc = -P.Syy + sqrt(Ep*P.Gc/(pi*P.crack.a0));   % Griffith/Sneddon estimate
    subplot(2,3,1); yline(pc/1e6,'k--', sprintf('p_c \\approx %.1f MPa', pc/1e6));
end
subplot(2,3,1); xlabel('t [s]'); ylabel('p_{inj} [MPa]'); grid on; title('Injection pressure');
subplot(2,3,2); xlabel('t [s]'); ylabel('Fracture length [m]'); grid on; title('Total length 2L');
subplot(2,3,3); xlabel('t [s]'); ylabel('w_{inj} [mm]'); grid on; title('Opening at injection');

% fields mirrored about x = xc and y = 0
xc = P.crack.xc;
V1 = M.xy;  V2 = [2*xc-M.xy(:,1), M.xy(:,2)];
V3 = [M.xy(:,1), -M.xy(:,2)];  V4 = [2*xc-M.xy(:,1), -M.xy(:,2)];
Vall = [V1; V2; V3; V4];  nn = size(M.xy,1);  C = M.conn;
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lw = max(4*P.crack.a0, 1.5*max(h.L)/2);
win = [xc-Lw, xc+Lw, -Lw/2, Lw/2];

subplot(2,3,4);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.d,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; caxis([0 1]); title(sprintf('Phase field d, t=%.1f s', t(end)));
subplot(2,3,5);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out.p/1e6,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; title('Pore pressure [MPa]');
subplot(2,3,6);
plot(M.xv - xc, out.wprof*1e3, 'b-', 'LineWidth',1.5); hold on;
if strcmp(P.caseName,'KGD')
    La = La(end); pa = pa(end); xx = linspace(0, La, 200);
    plot(xx, 4*pa/Ep*sqrt(La^2-xx.^2)*1e3, 'k--'); legend('PF','Sneddon');
end
xlim([0 Lw]); xlabel('x - x_c [m]'); ylabel('w [mm]'); grid on; title('Opening profile');
colormap(jet);
end
