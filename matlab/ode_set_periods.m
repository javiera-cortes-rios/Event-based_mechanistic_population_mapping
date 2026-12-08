rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
cfg = setup();
A = load(fullfile(rootDir,'data','PLE_PALBONOCO13102024.mat'),'ar');
ar = A.ar;
lab = cellstr(ar.pLabel(:));
pmle = ar.p(:);
P0s = cellcycle_model6_rhs();
KIN = fieldnames(P0s)';
P0 = cellfun(@(f) P0s.(f),KIN);
kinIdx = cellfun(@(k) find(strcmp(lab,k),1),KIN);
cand = struct('name',{},'row',{},'dchi2',{},'dev',{});
for i = 1:numel(lab)
    if i > numel(ar.ple.ps) || isempty(ar.ple.ps{i}), continue; end
    PS = ar.ple.ps{i};
    c2 = ar.ple.chi2s{i}(:);
    if size(PS,1) ~= numel(c2), continue; end
    fin = isfinite(c2) & all(isfinite(PS),2);
    if ~any(fin), continue; end
    c2min = min(c2(fin));
    for r = find(fin & c2 <= c2min + 3.841458820694124)'
        cand(end+1) = struct('name',lab{i},'row',r,'dchi2',c2(r) - c2min,'dev',10.^(PS(r,kinIdx) - pmle(kinIdx)'));
    end
end
[~,iu] = unique(round(vertcat(cand.dev),8),'rows','stable');
Pool = cand(sort(iu));
N = numel(Pool);
devs = vertcat(Pool.dev)';
start_pool(12);
perPub = settle(cfg,P0s);
PER = nan(N,1);
OK = false(N,1);
parfor q = 1:N
    [PER(q),OK(q)] = settle(cfg,cell2struct(num2cell(P0(:).*devs(:,q)),KIN,1));
end
for q = 1:N
    Pool(q).per = PER(q);
    Pool(q).converged = OK(q);
end
outDir = fullfile(rootDir,'results','ode_sets');
if ~exist(outDir,'dir'), mkdir(outDir); end
save(fullfile(outDir,'ode_set_periods.mat'),'Pool','perPub','-v7');

function [per,ok] = settle(cfg,pars)
per = NaN;
ok = false;
u = struct('ICp',realmin,'SN',realmin,'palbo',0,'noco',0,'GF',1,'cfg',cfg,'pars',pars);
tspan = linspace(0,80*2*pi,80*600 + 1);
try
    [t,Y] = ode15s(@(tt,yy) cellcycle_model6_rhs(tt,yy,u),tspan,cfg.mg1State(:),cfg.odeOptions);
catch
    return
end
if numel(t) < numel(tspan) || ~all(isfinite(Y(:))), return; end
half = t >= t(end)/2;
cbh = Y(half,6);
th = t(half);
amp = max(cbh) - min(cbh);
pk = find(cbh(2:end-1) > cbh(1:end-2) & cbh(2:end-1) >= cbh(3:end)) + 1;
pk = pk(cbh(pk) > min(cbh) + 0.2*amp);
if numel(pk) < 7, return; end
dt = th(2) - th(1);
tp = th(pk);
hp = cbh(pk);
for q = 1:numel(pk)
    i = pk(q);
    den = cbh(i-1) - 2*cbh(i) + cbh(i+1);
    if den ~= 0
        d = 0.5*(cbh(i-1) - cbh(i+1))/den;
        tp(q) = th(i) + d*dt;
        hp(q) = cbh(i) - 0.25*(cbh(i-1) - cbh(i+1))*d;
    end
end
pp = diff(tp(end-5:end));
hh = hp(end-5:end);
per = mean(pp);
Yh = Y(half,:);
r = max(Yh,[],1) - min(Yh,[],1);
r(r <= 0) = 1;
m = th >= th(end) - 2*per & th <= th(end) - per;
if nnz(m) < 10, return; end
ret = max(max(abs(interp1(th,Yh,th(m) + per,'linear') - Yh(m,:))./r));
ok = (max(pp) - min(pp))/per < 0.005 && (max(hh) - min(hh))/mean(hh) < 0.01 && ret < 0.01;
end
