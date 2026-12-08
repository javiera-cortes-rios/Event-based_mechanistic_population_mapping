function [t0,zGrid,rhoGrid] = cell_grid(rootDir,drug)
% Grid of the division events: initial phases of the virtual cells (t0), drug-sensitivity nodes (zGrid)
% and read-out factors (rhoGrid; only max(rhoGrid) is used, to set the time span of the trajectories).
%
% t0: 250 phases at the quantiles ((1:250)-0.5)/250 of the untreated cells' cycle time. Each untreated
%     cell's time is its rank along the axis times 2*pi/12000, counted from the cell nearest the M/G1
%     angle 0.2288*pi; the quantiles are interpolated linearly between ranks.
% zGrid: palbociclib 202 nodes on [-4, 8]; nocodazole 182 nodes on [-7, 3] (log10 units).
% rhoGrid: 136 values 1 + 0.4*s, s logistic on a uniform grid of logit(0.002) ... logit(0.998).

S = load(fullfile(rootDir,'data','workspaceCMDembedding_rng100.mat'),'angle_occ','sorted_idcs_occ');
theta = S.angle_occ(:);
idx = S.sorted_idcs_occ(:);
thetaRef = sort(theta(idx)+2*pi,'ascend');
N = numel(thetaRef);
tRef = (0:N-1)'/N*2*pi;
[~,iMG1] = min(abs(thetaRef-0.2288*pi));
rot = [iMG1:N 1:iMG1-1]';
tCell = wrap2pi(tRef(rot)-tRef(iMG1));
ts = sort(mod(tCell(:),2*pi));
nCells = 250;
q = ((1:nCells)'-0.5)./nCells;
t0 = interp1(1:N,ts,1+q.*(N-1),'linear','extrap');
t0 = mod(t0(:),2*pi);

switch upper(drug)
    case 'ICP', zGrid = linspace(-4,8,202)';
    case 'ICN', zGrid = linspace(-7,3,182)';
    otherwise, error('cell_grid:drug','drug must be ICp or ICn, got %s',drug);
end
zGrid = zGrid(:);

lg = log(2e-3/(1-2e-3));
u = linspace(lg,-lg,136)';
rhoMin = 1.00; rhoMax = 1.40;
s = 1./(1+exp(-double(u)));
rhoGrid = rhoMin+(rhoMax-rhoMin).*s;
rhoGrid = double(rhoGrid(:));
end

function x = wrap2pi(x)
x = mod(x,2*pi);
x(x<0) = x(x<0)+2*pi;
end
