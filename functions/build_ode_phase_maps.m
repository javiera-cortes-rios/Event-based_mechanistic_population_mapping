function maps = build_ode_phase_maps(cfg)
u = struct('ICp',realmin,'SN',realmin,'palbo',0,'noco',0,'GF',1,'cfg',cfg);
if isfield(cfg,'odePars'), u.pars = cfg.odePars; end
[t,Y] = ode15s(@(tt,yy) cellcycle_model6_rhs(tt,yy,u),linspace(0,2*pi,cfg.nPhaseRef+1),cfg.mg1State(:),cfg.odeOptions);
maps.tRef = mod(t(1:end-1),2*pi);
maps.yRef = Y(1:end-1,:);
maps.yScale = std(maps.yRef,0,1);
maps.yScale(~isfinite(maps.yScale) | maps.yScale <= 0) = 1;
end
