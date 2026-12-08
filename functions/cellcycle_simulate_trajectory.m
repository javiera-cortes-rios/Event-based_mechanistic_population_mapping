function Tr = cellcycle_simulate_trajectory(theta0,z,drug,tModel,maps,cfg)
u = struct('ICp',realmin,'SN',realmin,'palbo',0,'noco',0,'GF',1,'cfg',cfg);
if isfield(cfg,'odePars'), u.pars = cfg.odePars; end
if strcmp(drug,'ICp')
    u.palbo = 1; u.ICp = 10.^z;
else
    u.noco = 1; u.SN = 10.^z;
end
[t,Y] = ode15s(@(tt,yy) cellcycle_model6_rhs(tt,yy,u),tModel(:),phase_to_state(theta0,maps)',cfg.odeOptions);
if numel(t) ~= numel(tModel), Y = nan(numel(tModel),6); end
Tr = struct('ok',all(isfinite(Y(:))),'Y',Y);
end
