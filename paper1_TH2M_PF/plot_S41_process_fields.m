%% Plot 2D Multi-Field Contour Comparison: Pure Water vs Pure SC-CO2 vs CO2 Pre-Pad + Water
clear; close all; clc;
outDir = fileparts(mfilename('fullpath'));
S = load(fullfile(outDir, 'res_S41.mat'), 'P_wat','out_wat','P_co2','out_co2','P_full','out_full');

outs   = {S.out_wat, S.out_co2, S.out_full};
Ps     = {S.P_wat,   S.P_co2,   S.P_full};
titles = {'Pure Water (t = 20 s)', 'Pure SC-CO_2 (t = 20 s)', 'CO_2 Pre-Pad + Water (t = 40 s)'};

M  = S.out_full.M;
xc = S.P_full.crack.xc;
nn = size(M.xy, 1);
C  = M.conn;
Vall = [M.xy;
        [2*xc - M.xy(:,1),  M.xy(:,2)];
        [M.xy(:,1),        -M.xy(:,2)];
        [2*xc - M.xy(:,1), -M.xy(:,2)]];
Fall = [C; C+nn; C+2*nn; C+3*nn];

% Window covering full propagation span of all 3 processes (up to 2L = 0.823 m)
win = [xc - 0.45, xc + 0.45, -0.14, 0.14];

fields = {
    @(o,P) o.d,            [0 1],     'Phase field d [-]';
    @(o,P) o.pFR/1e6,      [15 24],   'p_{FR} [MPa]';
    @(o,P) o.SC,           [0 0.85],  'S_{CO2} [-]';
    @(o,P) o.krL,          [0 1],     'k_{rL} [-]';
    @(o,P) P.Tr - o.T,     [0 40],    '\DeltaT [K]';
    @(o,P) o.syy/1e6,      [-24 -12], '\sigma_{yy} [MPa]'
};
nf = size(fields, 1);

set(0, 'DefaultFigureVisible', 'off');
fig = figure('Color','w', 'Position',[40 30 1320 1080]);
ml = 0.08; mr = 0.09; mb = 0.05; mt = 0.05; gx = 0.02; gy = 0.022;
pw = (1 - ml - mr - 2*gx) / 3;
ph = (1 - mb - mt - (nf-1)*gy) / nf;

for r = 1:nf
    fn = fields{r,1}; clim = fields{r,2}; ylab = fields{r,3};
    by = 1 - mt - r*ph - (r-1)*gy;
    for c = 1:3
        bx = ml + (c-1)*(pw + gx);
        ax = axes('Position', [bx, by, pw, ph]); %#ok<LAXES>
        val = fn(outs{c}, Ps{c});
        patch(ax, 'Faces',Fall, 'Vertices',Vall, 'FaceVertexCData',repmat(val,4,1), ...
              'FaceColor','interp', 'EdgeColor','none');
        axis(ax, 'equal'); axis(ax, win); caxis(ax, clim); box(ax, 'on');
        if r == 1
            title(ax, titles{c}, 'FontSize', 11, 'FontWeight', 'bold');
        end
        if c == 1
            ylabel(ax, ylab, 'FontSize', 10, 'FontWeight', 'bold');
        else
            set(ax, 'YTickLabel', []);
        end
        if r < nf
            set(ax, 'XTickLabel', []);
        else
            xlabel(ax, 'x [m]', 'FontSize', 10);
        end
        if c == 3
            colorbar(ax, 'Position', [ml + 3*pw + 2*gx + 0.015, by, 0.016, ph]);
        end
    end
end
colormap(jet);

outPng = fullfile(outDir, 'fig_41d_process_fields.png');
exportgraphics(fig, outPng, 'Resolution', 300);
fprintf('Saved %s\n', outPng);
