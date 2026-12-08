function cfg = setup()
% Settings of part 1 (division events), each with its origin.

% Untreated reference cycle (build_ode_phase_maps): 1000 points; the initial phase of a virtual cell is
% turned into an ODE state by linear interpolation between them.
cfg.nPhaseRef = 1000;
% Time step of the stored trajectories (division_events_grid): 4*pi*max(rhoGrid)/(2*(181-1)) = 0.0488 rad,
% 0.0078 cycle (value of the earlier analysis; division times are interpolated between time points).
cfg.em_nTime = 181;
% Solver tolerances of the earlier analysis.
cfg.odeOptions = odeset('RelTol',1e-4,'AbsTol',1e-6,'NonNegative',1:6);
% ODE state (p21, cyclin D, E2F, cyclin E, cyclin A, cyclin B) at the M/G1 point of the untreated cycle, computed
% once from the untreated angle of results/untreated_angle.mat (the script is not included in this package) and
% written with 15 significant digits.
cfg.mg1State = [0.213353520012582, 0.323339389634658, 0.141486124874392, 0.570785687438544, 1.03051964912267, 0.078431794579611];
% Nocodazole effect on p21 degradation (S1 Text, Equation S11): E(z) = Emin + (1-Emin)/(1+(10^z/K)^h).
% K and Emin are set so that at z = -1.2 only 5 % of the range is left and the effect equals the one of the
% earlier model, 1/(1+IEn), with IEn = 0.054 (S1 Table of [34]).
cfg.nocoHill = 1;
cfg.nocoK = (10.^-1.2)./((1/0.05 - 1).^(1/cfg.nocoHill));
cfg.nocoEmin = 0.94607;
cfg.nocoIEn = 0.054;
assert(abs(cfg.nocoEmin-(1/(1+cfg.nocoIEn)-0.05)/(1-0.05)) < 1e-6,'setup:nocoEmin', ...
    'nocoEmin no longer matches its derivation from IEn = %g.',cfg.nocoIEn);
% Variables (cyclin D, cyclin E, cyclin B) whose shape along the cycle places the M/G1 point of each drawn
% ODE parameter set (settled_origin, used only for the drawn sets).
cfg.phaseMap.stateIdx = [2 4 6];
end
