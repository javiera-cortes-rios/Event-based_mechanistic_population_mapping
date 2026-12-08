rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
cfg = setup();
maps = build_ode_phase_maps(cfg);
outDir = fullfile(rootDir,'outputs','intermediate');
if ~exist(outDir,'dir'), mkdir(outDir); end
start_pool(12);
for drug = {'ICp','ICn'}
    [t0,zGrid,rhoGrid] = cell_grid(rootDir,drug{1});
    Events = division_events_grid(drug{1},t0,zGrid,rhoGrid,maps,cfg,5);
    save(fullfile(outDir,sprintf('DivisionEvents_%s.mat',drug{1})),'Events','-v7.3');
end
