function stage2_plot(out_iso, P_iso, out_cold, P_cold)
% STAGE2_PLOT  Compare isothermal (dT=0) vs cold water injection (dT=40 K)
figure('Color','w','Position',[60 60 1280 720]);

subplot(2,3,1);
plot(out_iso.hist.t,  out_iso.hist.p_inj/1e6,  'k--', 'LineWidth',1.5); hold on;
plot(out_cold.hist.t, out_cold.hist.p_inj/1e6, 'b-',  'LineWidth',1.8);
xlabel('t [s]'); ylabel('p_{inj} [MPa]'); grid on; title('Injection pressure');
legend('\DeltaT = 0 K (isothermal)', sprintf('\\DeltaT = %d K (cold)', P_cold.dT), 'Location','best');

subplot(2,3,2);
plot(out_iso.hist.t,  out_iso.hist.L,  'k--', 'LineWidth',1.5); hold on;
plot(out_cold.hist.t, out_cold.hist.L, 'b-',  'LineWidth',1.8);
xlabel('t [s]'); ylabel('Total fracture length 2L [m]'); grid on; title('Fracture length');
legend('\DeltaT = 0 K', sprintf('\\DeltaT = %d K', P_cold.dT), 'Location','best');

subplot(2,3,3);
plot(out_iso.hist.t,  out_iso.hist.w_inj*1e3,  'k--', 'LineWidth',1.5); hold on;
plot(out_cold.hist.t, out_cold.hist.w_inj*1e3, 'b-',  'LineWidth',1.8);
xlabel('t [s]'); ylabel('w_{inj} [mm]'); grid on; title('Opening at injection');
legend('\DeltaT = 0 K', sprintf('\\DeltaT = %d K', P_cold.dT), 'Location','best');

% Mirrored fields for the cold case
M  = out_cold.M;  xc = P_cold.crack.xc;
V1 = M.xy;  V2 = [2*xc-M.xy(:,1), M.xy(:,2)];
V3 = [M.xy(:,1), -M.xy(:,2)];  V4 = [2*xc-M.xy(:,1), -M.xy(:,2)];
Vall = [V1; V2; V3; V4];  nn = size(M.xy,1);  C = M.conn;
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lw = max(4*P_cold.crack.a0, 1.35*max(out_cold.hist.L)/2);
win = [xc-Lw, xc+Lw, -Lw/2, Lw/2];

subplot(2,3,4);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out_cold.d,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; caxis([0 1]); title(sprintf('Phase field d (\\DeltaT=%d K, t=%.0fs)', P_cold.dT, out_cold.hist.t(end)));

subplot(2,3,5);
dTfield = P_cold.Tr - out_cold.T;
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(dTfield,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; caxis([0 P_cold.dT]); title('Cooling \DeltaT = T_r - T [K]');

subplot(2,3,6);
patch('Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(out_cold.p/1e6,4,1), ...
      'FaceColor','interp','EdgeColor','none'); axis equal; axis(win);
colorbar; title('Pore pressure [MPa]');

colormap(jet);
end
