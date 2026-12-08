rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir); startup_repro;
outDir = fullfile(rootDir,'outputs','intermediate');
if ~exist(outDir,'dir'), mkdir(outDir); end
t0 = cell_grid(rootDir,'ICp');
Y0 = phase_to_state(t0,build_ode_phase_maps(setup()));
save(fullfile(outDir,'OdeStates_ICp.mat'),'Y0','-v7');
