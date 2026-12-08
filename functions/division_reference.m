function Rd = division_reference(maps,cfg)
cb = maps.yRef(:,6);
[cbPeak,iPk] = max(cb);
Rd = struct('cbRefPeak',cbPeak,'cbRefAmplitude',cbPeak - min(cb),'thetaPeakRef',maps.tRef(iPk), ...
    'mg1State',cfg.mg1State(:)','mg1Scale',maps.yScale(:)');
end
