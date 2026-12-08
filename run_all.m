function run_all(first)
%RUN_ALL Runs every step of "Reproducing the results" in README.md, in order, and prints what each step does.
%   run_all      runs steps 1 to 48: the MATLAB steps in this MATLAB session, each in its own workspace,
%                and the Python steps through system(), with the Python of README.md (Requirements).
%   run_all(k)   starts again at step k.
%   It needs the three files of measured cells in the package folder (README.md, Inputs) and stops at the
%   first step that fails. Results go to results/ and outputs/; the figures to outputs/figures/.
python = 'python';   % if MATLAB does not find Python, write its full path here

if nargin < 1, first = 1; end
root = fileparts(mfilename('fullpath'));
cd(root);
for f = {'dataset_MCF10a.mat', 'Indexes_MCF10a.mat', 'markers_MCF10a.mat'}
    assert(isfile(fullfile(root, f{1})), 'run_all:data', ...
        '%s is missing: download it from Synapse into the package folder (README.md, Inputs).', f{1});
end
steps = {
    % part 0 - inputs
    'analysis/untreated_angle.py', 'CMD angle of the untreated 24 h cells, recomputed and checked against the stored one'
    % part 1 - division events and ODE parameter sets
    'matlab/simulate_division_events.m', 'division events of the virtual cells under each drug, with the estimated ODE set'
    'matlab/ode_initial_states.m', 'ODE state of each virtual cell at its starting phase'
    'matlab/simulate_division_events_refined.m', 'the same on finer grids of starting phases and sensitivity nodes (numerical checks)'
    'matlab/ode_set_periods.m', 'ODE parameter sets from the profile likelihoods of the 2025 calibration, and the period of each'
    'analysis/draw_ode_sets.py', 'random order (fixed seed) of the ODE parameter sets whose cycle settled'
    'analysis/stable_cycle_rule.py', 'of the first 120 drawn sets, keeps those whose early period is within 5% of the settled one'
    'matlab/simulate_ode_set_events.m', 'division events of the virtual cells for the estimated ODE set and each kept set'
    % part 2 - results
    'analysis/marker_states.py', 'marker thresholds: pRB, pHH3 (24 h and 48 h), DNA peaks and valley of each condition'
    'analysis/treated_angles.py', 'CMD angle of each treated cell (24 h and 48 h) on the circle of the untreated 24 h cells'
    'analysis/figS1_data.py', 'data of S1 Fig: one cycle of the six ODE species for each ODE parameter set'
    'analysis/sub2n_composition.py', 'untreated 24 h state fractions per well, sub-2N cells excluded'
    'analysis/fig2_data.py', 'data of Fig 2 (states, state boundaries, ODE curves)'
    'analysis/ki67_untreated_g1.py', 'Ki-67 along the G1 bins of the untreated cells'
    'analysis/nocodazole_normal_sensitivity.py', 'joint fit with a normal nocodazole sensitivity'
    'analysis/fit_joint_model.py', 'joint fit at 24 h and its profile-likelihood intervals'
    'analysis/fig3_data.py', 'data of Fig 3 (distributions and classes)'
    'analysis/figS3_data.py', 'data of S3 Fig (profile likelihoods)'
    'analysis/fate_heterogeneity.py', 'fate variation by phase, sensitivity, interaction and chance (S6 Fig); maps for S2 Fig'
    'analysis/fate_classes.py', 'fate classes hour by hour, by starting group (S2 Fig)'
    'analysis/palbociclib_fates.py', 'palbociclib fates at 24 h and 48 h (stopped, cycling, above the switch)'
    'analysis/division_timing.py', 'times of the first and second divisions under palbociclib'
    'analysis/fig4_timelapse_data.py', 'data of Fig 4 (100 starting cells per drug) and of S5 Fig B-C (Ki-67)'
    'analysis/cell_loss_sensitivity.py', 'nocodazole distributions with part of the held or resting-site cells lost (S5 Fig A)'
    'analysis/fig1b_data.py', 'data of Fig 1B: virtual cells drawn at six effect levels'
    'analysis/axis_bins.py', 'the 30 bins of the axis: edges and untreated cells per bin'
    'analysis/envelope_distributions.py', 'model distributions at 24 h and 48 h for each ODE set and each compatible parameter set'
    'analysis/envelope_time_courses.py compute', 'class time courses (0-48 h) for each ODE set and each compatible parameter set'
    'analysis/envelope_time_courses.py combine', 'envelopes of Fig 3'
    'analysis/numerical_checks.py --block multistart', 'numerical checks of the fit (S4 Fig): multistart'
    'analysis/numerical_checks.py --block virtual_cells', 'numerical checks of the fit (S4 Fig): virtual cells'
    'analysis/numerical_checks.py --block sensitivity_nodes', 'numerical checks of the fit (S4 Fig): sensitivity nodes'
    'analysis/numerical_checks.py --block speed_nodes', 'numerical checks of the fit (S4 Fig): speed nodes'
    'analysis/figS4_numerical_checks.py', 'draws S4 Fig'
    'analysis/synthetic_recovery.py', 'synthetic data from the estimates and 8 alternatives (20 data sets each), refitted'
    'analysis/synthetic_two_groups.py control', 'synthetic data fitted with two groups: control (one group)'
    'analysis/synthetic_two_groups.py palbo', 'synthetic data fitted with two groups: palbo'
    'analysis/synthetic_two_groups.py noco', 'synthetic data fitted with two groups: noco'
    'analysis/figS7_synthetic.py', 'draws S7 Fig'
    % part 3 - MATLAB figures
    'matlab/fig1b_simulations.m', 'draws Fig 1B'
    'matlab/fig2_phase_assignment.m', 'draws Fig 2'
    'matlab/fig3_fit_and_classes.m', 'draws Fig 3'
    'matlab/fig4_timelapse.m', 'draws Fig 4'
    'matlab/figS1_parameter_sets.m', 'draws S1 Fig'
    'matlab/figS2_fate_maps.m', 'draws S2 Fig'
    'matlab/figS3_profile_likelihoods.m', 'draws S3 Fig'
    'matlab/figS5_loss_and_ki67.m', 'draws S5 Fig'
    'matlab/figS6_heterogeneity.m', 'draws S6 Fig'};
vis = get(groot, 'DefaultFigureVisible');
set(groot, 'DefaultFigureVisible', 'off');               % figures are drawn and saved without opening windows
restore = onCleanup(@() set(groot, 'DefaultFigureVisible', vis));
for k = first:size(steps, 1)
    [s, what] = steps{k, :};
    fprintf('\n%s  step %d of %d: %s\n    %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), k, size(steps, 1), s, what);
    if endsWith(s, '.m')
        figs = findall(groot, 'Type', 'figure');
        try
            run_script(fullfile(root, s));
        catch e
            fprintf(2, 'step %d failed; run_all(%d) starts again here.\n', k, k);
            rethrow(e);
        end
        for h = findall(groot, 'Type', 'figure')'      % closes the figures this step opened
            if ~any(h == figs), close(h); end
        end
        delete(gcp('nocreate'));                         % each MATLAB step starts its own parallel pool, as in a new session
        cd(root);
    else
        status = system(sprintf('"%s" -E -B -X utf8 %s', python, s));
        assert(status == 0, 'run_all:step', 'step %d (%s) failed (exit code %d); run_all(%d) starts again here.', ...
            k, s, status, k);
    end
end
fprintf('\nall %d steps done\n', size(steps, 1));
end

function run_script(file)
% runs a script of matlab/ in its own workspace, so that no variable passes from one step to the next
run(file);
end
