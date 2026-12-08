# Event-based inference of heterogeneous response dynamics

## Overview

Cells exposed to the same drug can respond differently, depending on their sensitivity and on their state when the treatment starts. Single-cell measurements record the resulting distribution of phenotypes, but not the histories that produced it. **Event-based mechanistic population mapping** infers how individual response properties vary across cells: it uses the timing of biological events to relate the dynamics predicted by a mechanistic model to measured population distributions, without modeling every measured variable. It combines three parts:

1. **Mechanistic model.** Each simulated cell, defined by its initial state and its response properties (for example, drug sensitivity), follows its own trajectory and event history (for example, division and arrest).
2. **Observation model.** The time since the preceding event and the time until the next one place the cell in the measured phenotypic space, through reference distributions characterized from the data. Both times are used because, under a perturbation, the time since an event need not reflect progress towards the next one.
3. **Population model.** Each history is weighted by its relative frequency and its contribution to population growth. Comparing the predicted and measured distributions estimates the distribution of the response properties.

Because the mechanistic dynamics are kept separate from their experimental representation, the approach can be adapted to other biological systems and types of measurements.

### Application in this repository

MCF-10A cells treated with palbociclib (1 μM) or nocodazole (5 μM) for 24 h and 48 h, with untreated cells as reference, measured by multiplexed immunofluorescence (Gaglia et al. 2022) and placed on a circular cell-cycle axis reconstructed from 12 markers. The event histories come from the cell-cycle ODE model calibrated by Cortés-Ríos et al. (2025), with its parameters held fixed; retention in mitosis under nocodazole and exit without division are added as an event rule.

- **Fitted:** the 24 h distributions of the palbociclib- and nocodazole-treated cells, jointly.
- **Inferred:** the distribution of palbociclib sensitivity, the distribution of mitotic retention duration under nocodazole, and three observation parameters shared by the two drugs.
- **Predicted:** the 48 h distributions for both drugs, without refitting.
- **Tested:** recovery of known distributions from synthetic data.

## Layout

| folder | description |
|---|---|
| `analysis/` | Python scripts and modules |
| `matlab/` | MATLAB scripts: division events, ODE parameter sets, figures |
| `functions/`, `setup.m`, `startup_repro.m` | MATLAB functions: ODE model, division detection, virtual-cell grid, figure style; the settings of part 1 (`setup.m`); the licence notice of `CircleFitByPratt.m` (`CircleFitByPratt_LICENSE.txt`), translated in `analysis/treated_angles.py` |
| `run_all.m` | runs every step of "Reproducing the results" in order, from MATLAB, and prints what each step does |
| `data/` | the two CMD workspaces made from the measured cells (Gaglia et al. 2022), reduced to what the code reads; the ODE calibration of Cortés-Ríos et al. 2025 (`PLE_PALBONOCO13102024.mat`) |
| `outputs/intermediate/` | division events (part 1) |
| `results/` | the results written by the scripts |
| `outputs/figures/` | the figures |

## Requirements

- Python 3.13.14 with the following packages: numpy==2.5.1; scipy==1.18.0; h5py==3.16.0; matplotlib==3.11.1; Pillow==12.3.0
- MATLAB R2024b, with the Parallel Computing Toolbox.

## Inputs

The measured cells are not in the package. Download these three files into the package folder from the Synapse project (https://www.synapse.org/Synapse:syn55267562), folder "Data Analysis / MCF10A Data Analysis" (https://www.synapse.org/Synapse:syn68929701):

| file | Synapse | MD5 of the file used here |
|---|---|---|
| `dataset_MCF10a.mat` | syn64153529 | 348696d08a0b230f043878693bf32cfc |
| `Indexes_MCF10a.mat` | syn64153528 | 74da375f8221c72ee312315746267b1e |
| `markers_MCF10a.mat` | syn64153527 | 3c5b70ae996f46548f685364cb923064 |

`data/workspaceCMDembedding_rng100.mat` (24 h plate) and `workspaceCMDembedding_rng100_48h.mat` (48 h plate) are CMD workspaces made with the code of Cortés-Ríos et al. (PLOS Comput Biol 2025, doi:10.1371/journal.pcbi.1012890), `CMD_selectedmarksMCF10a.m` (Synapse syn64927320, in the folder above; for the 48 h plate, the same code adapted to the 48 h wells). They keep only the variables that the code reads, and of `dataset` and `Indexes` only the rows of the drawn cells.

## Reproducing the results

With the three files of measured cells in the package folder (see Inputs), open MATLAB in that folder and run:

```
run_all
```

`run_all.m` runs the lines below in order (the lines with `--chunk` whole, the lines with `b` or `g` once for each value), prints each step with what it does, and stops at the first step that fails; `run_all(k)` starts again at step k. The MATLAB lines run in the same MATLAB session and the Python lines through `system`; if MATLAB does not find Python, write its full path at the top of `run_all.m`. A line can also be run on its own from the package folder.

**Part 0 — inputs** (nothing in `data/` is written)

```
python analysis/untreated_angle.py                                      CMD angle of the untreated 24 h cells, recomputed and checked against the stored one
```

**Part 1 — division events and ODE parameter sets** (outputs in `outputs/intermediate/` and `results/ode_sets/`)

```
run('matlab/simulate_division_events.m')                                division events of the virtual cells under each drug, with the estimated ODE set
run('matlab/ode_initial_states.m')                                      ODE state of each virtual cell at its starting phase
run('matlab/simulate_division_events_refined.m')                        the same on finer grids of starting phases and sensitivity nodes (numerical checks)
run('matlab/ode_set_periods.m')                                         ODE parameter sets from the profile likelihoods of the 2025 calibration, and the period of each
python analysis/draw_ode_sets.py                                        random order (fixed seed) of the ODE parameter sets whose cycle settled
python analysis/stable_cycle_rule.py                                    of the first 120 drawn sets, keeps those whose early period is within 5% of the settled one
run('matlab/simulate_ode_set_events.m')                                 division events of the virtual cells for the estimated ODE set and each kept set
```

**Part 2 — results**

```
python analysis/marker_states.py                                        marker thresholds: pRB, pHH3 (24 h and 48 h), DNA peaks and valley of each condition
python analysis/treated_angles.py                                       CMD angle of each treated cell (24 h and 48 h) on the circle of the untreated 24 h cells
python analysis/figS1_data.py                                           data of S1 Fig: one cycle of the six ODE species for each ODE parameter set
python analysis/sub2n_composition.py                                    untreated 24 h state fractions per well, sub-2N cells excluded; after marker_states
python analysis/fig2_data.py                                            data of Fig 2 (states, state boundaries, ODE curves); after marker_states, sub2n_composition
python analysis/ki67_untreated_g1.py                                    Ki-67 along the G1 bins of the untreated cells; after marker_states, sub2n_composition
python analysis/nocodazole_normal_sensitivity.py                        joint fit with a normal nocodazole sensitivity; after treated_angles, sub2n_composition
python analysis/fit_joint_model.py                                      joint fit at 24 h and its profile-likelihood intervals; after treated_angles, sub2n_composition
python analysis/fig3_data.py                                            data of Fig 3 (distributions and classes); after fit_joint_model (and every line below)
python analysis/figS3_data.py                                           data of S3 Fig (profile likelihoods)
python analysis/fate_heterogeneity.py                                   fate variation by phase, sensitivity, interaction and chance (S6 Fig); maps for S2 Fig
python analysis/fate_classes.py                                         fate classes hour by hour, by starting group (S2 Fig)
python analysis/palbociclib_fates.py                                    palbociclib fates at 24 h and 48 h (stopped, cycling, above the switch)
python analysis/division_timing.py                                      times of the first and second divisions under palbociclib
python analysis/fig4_timelapse_data.py                                  data of Fig 4 (100 starting cells per drug) and of S5 Fig B-C (Ki-67)
python analysis/cell_loss_sensitivity.py                                nocodazole distributions with part of the held or resting-site cells lost (S5 Fig A)
python analysis/fig1b_data.py                                           data of Fig 1B: virtual cells drawn at six effect levels
python analysis/axis_bins.py                                            the 30 bins of the axis: edges and untreated cells per bin
python analysis/envelope_distributions.py --chunk k/6                   model distributions at 24 h and 48 h for each ODE set and each compatible parameter set; k = 0 ... 5
python analysis/envelope_time_courses.py compute --chunk k/6            class time courses (0-48 h) for each ODE set and each compatible parameter set; k = 0 ... 5
python analysis/envelope_time_courses.py combine                        envelopes of Fig 3; after fig3_data, envelope_distributions, envelope_time_courses compute
python analysis/numerical_checks.py --block b                           numerical checks of the fit (S4 Fig); b = multistart, virtual_cells, sensitivity_nodes, speed_nodes
python analysis/figS4_numerical_checks.py                               draws S4 Fig; after the four numerical_checks blocks
python analysis/synthetic_recovery.py                                   synthetic data from the estimates and 8 alternatives (20 data sets each), refitted
python analysis/synthetic_two_groups.py g                               synthetic data fitted with two groups; g = control (one group), palbo, noco; after synthetic_recovery
python analysis/figS7_synthetic.py                                      draws S7 Fig; after synthetic_recovery and the three synthetic_two_groups runs
```

`--chunk k/n` splits a step into n independent pieces (without it, the step runs whole).

**Part 3 — MATLAB figures** (after part 2; outputs in `outputs/figures/`)
```
run('matlab/fig1b_simulations.m')                                       draws Fig 1B
run('matlab/fig2_phase_assignment.m')                                   draws Fig 2
run('matlab/fig3_fit_and_classes.m')                                    draws Fig 3
run('matlab/fig4_timelapse.m')                                          draws Fig 4
run('matlab/figS1_parameter_sets.m')                                    draws S1 Fig
run('matlab/figS2_fate_maps.m')                                         draws S2 Fig
run('matlab/figS3_profile_likelihoods.m')                               draws S3 Fig
run('matlab/figS5_loss_and_ki67.m')                                     draws S5 Fig
run('matlab/figS6_heterogeneity.m')                                     draws S6 Fig
```

## Figures

| figure | drawn by | reads (in `results/`) |
|---|---|---|
| Fig 1B | `matlab/fig1b_simulations.m` | `fig1b_data.mat` |
| Fig 2 | `matlab/fig2_phase_assignment.m` | `fig2_data.mat` |
| Fig 3 | `matlab/fig3_fit_and_classes.m` | `fig3_envelope.mat` |
| Fig 4 | `matlab/fig4_timelapse.m` | `fig4_timelapse_data.mat` |
| S1 Fig | `matlab/figS1_parameter_sets.m` | `figS1_data.mat` |
| S2 Fig | `matlab/figS2_fate_maps.m` | `fate_heterogeneity.mat`, `fate_classes.mat` |
| S3 Fig | `matlab/figS3_profile_likelihoods.m` | `figS3_data.mat` |
| S4 Fig | `analysis/figS4_numerical_checks.py` | `numerical_checks/*.json` |
| S5 Fig | `matlab/figS5_loss_and_ki67.m` | `cell_loss_sensitivity.json`, `fig4_timelapse_data.json` |
| S6 Fig | `matlab/figS6_heterogeneity.m` | `fate_heterogeneity.json` |
| S7 Fig | `analysis/figS7_synthetic.py` | `synthetic_recovery/results.json`, `synthetic_two_groups/*.json` |
| S1 Text, Table A | — | `synthetic_recovery/results.json`, `synthetic_two_groups/results_{palbo,noco}.json` |

## Third-party code and data

| item | in the package | used for | source |
|---|---|---|---|
| The measured MCF-10A cells of Gaglia et al. (Nat Cell Biol 2022, doi:10.1038/s41556-022-00860-9) | the two CMD workspaces made from them, reduced, in `data/`; `dataset_MCF10a.mat`, `Indexes_MCF10a.mat` and `markers_MCF10a.mat` are downloaded (see Inputs) | every result | Synapse project syn22300771: https://www.synapse.org/Synapse:syn22300771 |
| `dim_reduction.m` and `CircularFitMapping.m` of Gaglia et al. (2022) | not included; Python versions written for this package are in `analysis/treated_angles.py` | the CMD embedding and the angle of each cell on the fitted circle: `znorm`, `d2` and `escalar` (the distance of `dim_reduction.m` and classical multidimensional scaling, with the outlier filter off as in the authors' scripts) and `angulo` (`CircularFitMapping.m`, adapted so that the −π error does not occur), used by `analysis/treated_angles.py` and `analysis/untreated_angle.py` | folder "functions" of the same Synapse project: https://www.synapse.org/Synapse:syn26532595 |
| `CircleFitByPratt.m`: the circle fit of Pratt (1987) written by N. Chernov, in the copy deposited by Gaglia et al. | not included; its licence notice is in `functions/CircleFitByPratt_LICENSE.txt` | `pratt` in `analysis/treated_angles.py` is its Python translation | N. Chernov, "Circle Fit (Pratt method)", MATLAB Central File Exchange 22643: https://www.mathworks.com/matlabcentral/fileexchange/22643-circle-fit-pratt-method (BSD licence). Pratt V. Direct least-squares fitting of algebraic surfaces. SIGGRAPH Comput Graph. 1987;21: 145–152. doi:10.1145/37402.37420 |
| `arFit.m` of Data2Dynamics, with the authors' edits | previous fitting results from the 2025 calibration of the ODE model (https://www.synapse.org/Synapse:syn55267562/files/)| Data2Dynamics: https://github.com/Data2Dynamics/d2d. Raue A, Steiert B, Schelker M, Kreutz C, Maiwald T, Hass H, et al. Data2Dynamics: a modeling environment tailored to parameter estimation in dynamical systems. Bioinformatics. 2015;31: 3558–3560. doi:10.1093/bioinformatics/btv405 |

## Licence

The code written for this study is released under the MIT License (see `LICENSE.txt`); the data and code of other authors keep their own terms.

## Use of AI tools

Claude Code (Anthropic) was used to write the analysis code, including scripts for model fitting, computation of results, and figure generation. Claude was also used to assist in drafting and revising the manuscript and to check the text, code, and figures for consistency and errors. The authors reviewed all code, re-ran the analyses from the original input files, and reviewed and verified the manuscript and figures. All scientific interpretations and conclusions are those of the authors, who take full responsibility for the content of this article.