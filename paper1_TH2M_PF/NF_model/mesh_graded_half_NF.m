function M = mesh_graded_half_NF(cfg)
% MESH_GRADED_HALF_NF  Structured Q4 graded mesh for 1/2-symmetric domain
%                      x in [xc, xmax], y in [-ymax, +ymax]
%                      with isotropic fine box [xc, fx_max] x [-fy_max, +fy_max].
%
% Exact node line along y = 0 (interior crack plane, NO y=0 symmetry lock!).

xv = [cfg.fx(1):cfg.h:cfg.fx(2), geom_1d(cfg.fx(2), cfg.x(2), cfg.h, cfg.r)];
xv = unique(round(xv, 10));

yp = [0:cfg.h:cfg.fy(2), geom_1d(cfg.fy(2), cfg.y(2), cfg.h, cfg.r)];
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
