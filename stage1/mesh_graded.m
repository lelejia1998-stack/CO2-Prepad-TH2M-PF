function M = mesh_graded(G)
% MESH_GRADED  Structured Q4 mesh on a rectangle with a uniformly refined
% zone [fx(1),fx(2)] x [fy(1),fy(2)] (size h) and geometric growth (ratio r)
% towards the outer boundaries.
%   G.x=[xmin xmax], G.y=[ymin ymax], G.fx, G.fy, G.h, G.r
% Node numbering: id = j*(nx+1)+i+1  (i: x-index 0..nx, j: y-index 0..ny)
% Element nodes are counter-clockwise: [BL BR TR TL]

xv = graded_coords(G.x(1), G.x(2), G.fx(1), G.fx(2), G.h, G.r);
yv = graded_coords(G.y(1), G.y(2), G.fy(1), G.fy(2), G.h, G.r);
nx = numel(xv)-1;  ny = numel(yv)-1;

[X, Y] = ndgrid(xv, yv);                 % (nx+1) x (ny+1)
M.xy = [X(:), Y(:)];

[I, J] = ndgrid(0:nx-1, 0:ny-1);
n1 = J(:)*(nx+1) + I(:) + 1;
M.conn = [n1, n1+1, n1+nx+2, n1+nx+1];
M.nx = nx;  M.ny = ny;  M.xv = xv(:);  M.yv = yv(:);
M.he = sqrt(polyarea_q4(M));             % element characteristic size
end

function c = graded_coords(a, b, f0, f1, h, r)
n   = max(1, round((f1-f0)/h));
mid = linspace(f0, f1, n+1);
sL  = grow(f0-a, h, r);
sR  = grow(b-f1, h, r);
c   = [fliplr(f0 - sL), mid, f1 + sR];
end

function s = grow(L, h, r)
if L <= 1e-12, s = []; return; end
g = []; k = 1;
while sum(g) < L
    g(end+1) = h * r^k; %#ok<AGROW>
    k = k + 1;
end
g = g * L / sum(g);
s = cumsum(g);
end

function A = polyarea_q4(M)
x = reshape(M.xy(M.conn,1), [], 4);
y = reshape(M.xy(M.conn,2), [], 4);
A = 0.5*abs( (x(:,1).*y(:,2)-x(:,2).*y(:,1)) + (x(:,2).*y(:,3)-x(:,3).*y(:,2)) ...
           + (x(:,3).*y(:,4)-x(:,4).*y(:,3)) + (x(:,4).*y(:,1)-x(:,1).*y(:,4)) );
end
