function [per,mg1] = settled_origin(cfg,pars,nCycles,y0)
u = struct('ICp',realmin,'SN',realmin,'palbo',0,'noco',0,'GF',1,'cfg',cfg,'pars',pars);
[t,Y] = ode15s(@(tt,yy) cellcycle_model6_rhs(tt,yy,u),linspace(0,nCycles*2*pi,nCycles*600 + 1),y0(:),cfg.odeOptions);
cb = Y(:,6);
half = t >= t(end)/2;
amp = max(cb(half)) - min(cb(half));
pk = find(cb(2:end-1) > cb(1:end-2) & cb(2:end-1) >= cb(3:end)) + 1;
pk = pk(half(pk) & cb(pk) > min(cb(half)) + 0.2*amp);
dt = t(2) - t(1);
tp = t(pk);
for k = 1:numel(pk)
    i = pk(k);
    den = cb(i-1) - 2*cb(i) + cb(i+1);
    if den ~= 0, tp(k) = t(i) + 0.5*(cb(i-1) - cb(i+1))/den*dt; end
end
per = mean(diff(tp(end-5:end)));
i0 = pk(end-1); i1 = pk(end);
tc = (t(i0:i1) - t(i0))/(t(i1) - t(i0))*2*pi;
Yc = Y(i0:i1,:);
ref = reference(build_ode_phase_maps(cfg),cfg.phaseMap.stateIdx);
Xk = interp1(tc,Yc(:,ref.idx),ref.theta,'linear');
[c,w] = scaling(Xk);
Xs = (Xk - c)./w;
cost = zeros(numel(ref.theta),1);
for s = 0:numel(ref.theta)-1
    cost(s+1) = sum(sum((circshift(Xs,-s,1) - ref.Xs).^2));
end
[~,s0] = min(cost);
mg1 = interp1(tc,Yc,ref.theta(s0),'linear');
end

function ref = reference(maps,idx)
theta = (0:719)'/720*2*pi;
X = phase_to_state(theta,maps);
[c,w] = scaling(maps.yRef(:,idx));
ref = struct('theta',theta,'idx',idx,'Xs',(X(:,idx) - c)./w);
end

function [c,w] = scaling(Y)
c = median(Y,1);
w = pct(Y,0.75) - pct(Y,0.25);
end

function q = pct(X,p)
X = sort(X,1);
pos = 1 + (size(X,1) - 1)*p;
f = pos - floor(pos);
q = (1-f).*X(floor(pos),:) + f.*X(ceil(pos),:);
end
