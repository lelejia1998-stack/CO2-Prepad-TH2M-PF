function M = mesh_graded_full_NF(cfg)
% MESH_GRADED_FULL_NF  Structured Q4 graded mesh for FULL 8 m x 4 m domain
%                      x in [0, 8], y in [-2, +2], centered at (xc, 0),
%                      strictly symmetric around x = xc and y = 0.
%                      Exact node lines at x = xc and y = 0 (Liu et al. 2025 Fig. 14).

xc = 0.5 * (cfg.x(1) + cfg.x(2));
hx_max = 0.5 * (cfg.fx(2) - cfg.fx(1));
hy_max = 0.5 * (cfg.fy(2) - cfg.fy(1));

xp = [0:cfg.h:hx_max, geom_1d(hx_max, cfg.x(2) - xc, cfg.h, cfg.r)];
xp = unique(round(xp, 10));
xv = xc + [-fliplr(xp(2:end)), xp];

yp = [0:cfg.h:hy_max, geom_1d(hy_max, cfg.y(2), cfg.h, cfg.r)];
yp = unique(round(yp, 10));
yv = [-fliplr(yp(2:end)), yp];

nx = numel(xv) - 1;  ny = numel(yv) - 1;
[X, Y] = ndgrid(xv, yv);
xy = [X(:), Y(:)];

[i, j] = ndgrid(1:nx, 1:ny);
n1 = i(:) + (j(:)-1)*(nx+1);
conn = [n1, n1+1, n1+nx+2, n1+nx+1];

dx = diff(xv);  dy = diff(yv);
[DX, DY] = ndgrid(dx, dy);
he = sqrt(DX(:).*DY(:));

M = struct('xy',xy, 'conn',conn, 'xv',xv, 'yv',yv, 'nx',nx, 'ny',ny, 'he',he);
end

function v = geom_1d(x0, x1, h0, r)
v = [];  x = x0;  h = h0;
while x < x1 - 1e-12
    h = h * r;
    if x + h >= x1 - 0.35*h
        v(end+1) = x1; %#ok<AGROW>
        break;
    end
    x = x + h;
    v(end+1) = x; %#ok<AGROW>
end
if isempty(v) || abs(v(end) - x1) > 1e-12
    v(end+1) = x1;
end
end
