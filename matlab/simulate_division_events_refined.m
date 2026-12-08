rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
cfg = setup();
maps = build_ode_phase_maps(cfg);
outDir = fullfile(rootDir,'outputs','intermediate');
midc = @(v) mod((v + [v(2:end); v(1) + 2*pi])/2, 2*pi);
midz = @(v) (v(1:end-1) + v(2:end))/2;
start_pool(12);
for drug = {'ICp','ICn'}
    [t0,z,rhoGrid] = cell_grid(rootDir,drug{1});
    t0 = sort(t0);
    G = {'cells_finer', midc(t0), z; 'nodes_finer', t0, midz(z); 'cells_finest', midc(sort([t0; midc(t0)])), z; 'nodes_finest', t0, midz(sort([z; midz(z)]))};
    for k = 1:size(G,1)
        Events = division_events_grid(drug{1},G{k,2},G{k,3},rhoGrid,maps,cfg,5);
        save(fullfile(outDir,sprintf('DivisionEvents_%s_%s.mat',G{k,1},drug{1})),'Events','-v7.3');
    end
end
