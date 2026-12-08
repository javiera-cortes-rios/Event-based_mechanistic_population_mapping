function Events = division_events_grid(drug,t0,zGrid,rhoGrid,maps,cfg,nCycles)
Rd = division_reference(maps,cfg);
tOld = linspace(0,4*pi*max(rhoGrid),2*(cfg.em_nTime-1)+1)';
dt = tOld(2) - tOld(1);
tGrid = [tOld; tOld(end) + dt*(1:ceil((2*pi*nCycles - tOld(end))/dt))'];
cfg.odeOptions = odeset(cfg.odeOptions,'MaxStep',0.1*tOld(end));
M = numel(t0); J = numel(zGrid);
TPK = nan(M,J,32); HPK = TPK; TDV = TPK; CARRY = TPK;
parfor ii = 1:M
    tpk = nan(J,32); hpk = tpk; tdv = tpk; cry = tpk;
    for jj = 1:J
        Tr = cellcycle_simulate_trajectory(t0(ii),zGrid(jj),drug,tGrid,maps,cfg);
        assert(Tr.ok);
        [tpk(jj,:),hpk(jj,:),tdv(jj,:),cry(jj,:)] = division_events(Tr.Y,tGrid,Rd,t0(ii));
    end
    TPK(ii,:,:) = reshape(tpk,[1 J 32]); HPK(ii,:,:) = reshape(hpk,[1 J 32]);
    TDV(ii,:,:) = reshape(tdv,[1 J 32]); CARRY(ii,:,:) = reshape(cry,[1 J 32]);
end
Events = struct('t0',t0,'zGrid',zGrid,'reference',Rd,'tPeak',TPK,'hPeak',HPK,'tDivision',TDV,'divisionIsCarryIn',CARRY);
end
