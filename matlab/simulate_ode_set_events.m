rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
cfg = setup();
D = fullfile(rootDir,'results','ode_sets');
P = load(fullfile(D,'ode_set_periods.mat'));
draw = jsondecode(fileread(fullfile(D,'ode_set_draw.json')));
R = jsondecode(fileread(fullfile(D,'stable_cycle_rule.json')));
P0s = cellcycle_model6_rhs();
KIN = fieldnames(P0s)';
P0 = cellfun(@(f) P0s.(f),KIN);
outDir = fullfile(rootDir,'outputs','intermediate','ode_parameter_sets');
if ~exist(outDir,'dir'), mkdir(outDir); end
start_pool(12);
for pos = [0; R.conservados(:)]'
    cfgK = cfg;
    c = 1;
    if pos > 0
        pars = cell2struct(num2cell(P0(:).*P.Pool(draw.orden(pos).q).dev(:)),KIN,1);
        a = R.arranques([R.arranques.pos] == pos);
        if isempty(a)
            c = P.Pool(draw.orden(pos).q).per/P.perPub;
            pars.tscale = c;
            [~,mg1] = settled_origin(cfg,pars,80,cfg.mg1State);
        else
            [per,mg1] = settled_origin(cfg,pars,120,a.y0);
            c = per/P.perPub;
            pars.tscale = c;
        end
        cfgK.odePars = pars;
        cfgK.mg1State = mg1(:)';
    end
    mapsK = build_ode_phase_maps(cfgK);
    rec = struct('c',c);
    save(fullfile(outDir,sprintf('OdeSet_P%04d.mat',pos)),'rec','mapsK','-v7.3');
    for drug = {'ICp','ICn'}
        [t0,zGrid,rhoGrid] = cell_grid(rootDir,drug{1});
        Events = division_events_grid(drug{1},t0,zGrid,rhoGrid,mapsK,cfgK,4);
        save(fullfile(outDir,sprintf('DivisionEvents_P%04d_%s.mat',pos,drug{1})),'Events','-v7.3');
    end
end
