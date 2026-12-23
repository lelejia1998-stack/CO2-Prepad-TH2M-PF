function run_batch(caseName, tEnd)
% Batch runner (no GUI): runs a case and saves figure + mat
P = stage1_params(caseName);
if nargin > 1 && ~isempty(tEnd), P.tList = P.tList(P.tList <= tEnd + 1e-12); P.snapTimes = []; end
out = HF_solver(P);
set(0,'DefaultFigureVisible','off');
stage1_plot(out, P);
exportgraphics(gcf, ['fig_' caseName '.png'], 'Resolution', 110);
save(['result_' caseName '.mat'], 'out', 'P', '-v7.3');
end
