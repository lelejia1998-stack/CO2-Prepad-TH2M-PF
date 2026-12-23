function stage4_plot(out_pre, P_pre, out_wat, P_wat)
% STAGE4_PLOT  Compare CO2 pre-pad fracturing vs conventional water fracturing
figure('Color','w','Position',[50 50 1300 740]);
tsw = P_pre.t_switch;

subplot(2,3,1);
plot(out_wat.hist.t, out_wat.hist.p_inj/1e6, 'b--', 'LineWidth',1.6); hold on;
plot(out_pre.hist.t, out_pre.hist.p_inj/1e6, 'r-',  'LineWidth',1.8);
xline(tsw, 'k:', 'Switch CO_2 \rightarrow Water', 'LabelVerticalAlignment','bottom', 'LineWidth',1.2);
xlabel('t [s]'); ylabel('p_{FR,inj} [MPa]'); grid on; title('Injection pressure');
legend('Water only', 'CO_2 pre-pad + Water', 'Location','best');

subplot(2,3,2);
plot(out_wat.hist.t, out_wat.hist.L, 'b--', 'LineWidth',1.6); hold on;
plot(out_pre.hist.t, out_pre.hist.L, 'r-',  'LineWidth',1.8);
xline(tsw, 'k:', 'LineWidth',1.2);
xlabel('t [s]'); ylabel('Total fracture length 2L [m]'); grid on; title('Fracture length');
legend('Water only', 'CO_2 pre-pad + Water', 'Location','best');

subplot(2,3,3);
plot(out_wat.hist.t, out_wat.hist.w_inj*1e3, 'b--', 'LineWidth',1.6); hold on;
plot(out_pre.hist.t, out_pre.hist.w_inj*1e3, 'r-',  'LineWidth',1.8);
xline(tsw, 'k:', 'LineWidth',1.2);
xlabel('t [s]'); ylabel('w_{inj} [mm]'); grid on; title('Opening at injection');
legend('Water only', 'CO_2 pre-pad + Water', 'Location','best');

% Mirrored 2D fields for CO2 pre-pad fracturing at end of simulation
M  = out_pre.M;  xc = P_pre.crack.xc;
V1 = M.xy;  V2 = [2*xc-M.xy(:,1), M.xy(:,2)];
V3 = [M.xy(:,1), -M.xy(:,2)];  V4 = [2*xc-M.xy(:,1), -M.xy(:,2)];
Vall = [V1; V2; V3; V4];  nn = size(M.xy,1);  C = M.conn;
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lw = max(0.18, 1.35*max(out_pre.hist.L)/2);
win = [xc-Lw, xc+Lw, -Lw/2, Lw/2];

subplot(2,3,4);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out_pre.d,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; caxis([0 1]); title(sprintf('Phase field d (CO_2 pre-pad, t=%.0fs)', out_pre.hist.t(end)));

subplot(2,3,5);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(P_pre.Tr - out_pre.T,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; caxis([0 40]); title('Residual cooling \DeltaT = T_r - T [K]');

subplot(2,3,6);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out_pre.SC,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; caxis([0 1]); title('CO_2 saturation S_{CO2} [-]');

colormap(jet);
end
