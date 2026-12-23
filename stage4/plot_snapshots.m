function plot_snapshots(out, P, savePrefix)
% PLOT_SNAPSHOTS  Plot multi-time evolution contours of key TH2M fields:
%   Row 1: Phase field d (fracture)
%   Row 2: Cooling dT = Tr - T [K]
%   Row 3: Equivalent pore pressure p_FR [MPa]
%   Row 4: CO2 saturation S_CO2 [-]
%   Row 5: Vertical stress sigma_yy [MPa]
% Usage:
%   plot_snapshots(out_pre, P_pre, 'fig_snaps_prepad')

if ~isfield(out, 'snap') || isempty(out.snap)
    error('No snapshots recorded. Set P.snapTimes before running TH2M_solver.');
end
sn = out.snap;  ns = numel(sn);
M  = out.M;     xc = P.crack.xc;

% Mirror quarter model to full 2D view
V1 = M.xy;  V2 = [2*xc-M.xy(:,1), M.xy(:,2)];
V3 = [M.xy(:,1), -M.xy(:,2)];  V4 = [2*xc-M.xy(:,1), -M.xy(:,2)];
Vall = [V1; V2; V3; V4];  nn = size(M.xy,1);  C = M.conn;
Fall = [C; C+nn; C+2*nn; C+3*nn];
Lw   = max(0.18, 1.35*max(out.hist.L)/2);
win  = [xc-Lw, xc+Lw, -Lw/2, Lw/2];

% Consistent color limits across all snapshots for fair visual comparison
pMax = max(arrayfun(@(s) max(s.pFR)/1e6, sn));
pMin = min(arrayfun(@(s) min(s.pFR)/1e6, sn));

fields = {
    @(s) s.d,           [0 1],         'Phase field d';
    @(s) P.Tr - s.T,    [0 40],        '\DeltaT [K]';
    @(s) s.pFR/1e6,     [pMin pMax],   'p_{FR} [MPa]';
    @(s) s.SC,          [0 1],         'S_{CO2} [-]';
    @(s) s.syy/1e6,     [-25 -5],      '\sigma_{yy} [MPa]'
};
nf = size(fields, 1);

figure('Color','w','Position',[40 30 250*ns+150 175*nf+80]);
% Explicit uniform panel geometry so external colorbars never squish the last column
ml = 0.06; mr = 0.09; mb = 0.06; mt = 0.07; gx = 0.012; gy = 0.025;
pw = (1 - ml - mr - (ns-1)*gx) / ns;
ph = (1 - mb - mt - (nf-1)*gy) / nf;

for r = 1:nf
    fn = fields{r,1};  clim = fields{r,2};  ylab = fields{r,3};
    by = 1 - mt - r*ph - (r-1)*gy;
    for c = 1:ns
        bx = ml + (c-1)*(pw + gx);
        ax = axes('Position', [bx, by, pw, ph]); %#ok<LAXES>
        val = fn(sn(c));
        patch(ax, 'Faces',Fall,'Vertices',Vall,'FaceVertexCData',repmat(val,4,1), ...
              'FaceColor','interp','EdgeColor','none');
        axis(ax, 'equal'); axis(ax, win); caxis(ax, clim); box(ax, 'on');
        if r == 1, title(ax, sprintf('t = %.0f s', sn(c).t), 'FontWeight','bold'); end
        if c == 1, ylabel(ax, ylab, 'FontWeight','bold'); else, set(ax,'YTickLabel',[]); end
        if r < nf, set(ax,'XTickLabel',[]); else, xlabel(ax, 'x [m]'); end
        if c == ns
            cb = colorbar(ax, 'Position', [ml + ns*pw + (ns-1)*gx + 0.012, by, 0.015, ph]); %#ok<NASGU>
        end
    end
end
colormap(jet);
annotation('textbox', [0, 1-mt+0.01, 1, 0.05], ...
    'String', sprintf('Time-Evolution Contours: %s', strrep(P.caseName,'_',' ')), ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',12,'FontWeight','bold');

if nargin >= 3 && ~isempty(savePrefix)
    exportgraphics(gcf, [savePrefix '.png'], 'Resolution', 150);
    fprintf('Saved multi-time contour figure: %s.png\n', savePrefix);
end
end
