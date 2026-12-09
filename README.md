# AMPAR Trajectory Simulation

[中文版](README_zh-CN.md)

This repository simulates two-dimensional AMPA receptor (AMPAR) diffusion, receptor collisions, and binding to and unbinding from PDZ sites. Experimental localization data define the simulation geometry. Localization noise, temporal sampling, experimental track-duration matching, and trajectory preprocessing produce simulated observation trajectories.

## Requirements

- MATLAB
- Statistics and Machine Learning Toolbox
- Image Processing Toolbox

## Usage

Open the project folder in MATLAB and run:

```matlab
run_simulation
```

Physical-model parameters are defined in `simulate_AMPAR_physics.m`. Observation and duration-matching parameters are defined in `run_simulation.m`. Supported physical-model options can also be supplied through `simulation_options` before running the entry script.

## Files

| File | Purpose |
| --- | --- |
| `run_simulation.m` | Runs the physical simulation and observation processing, then saves the final trajectories. Includes local duration-matching functions. |
| `simulate_AMPAR_physics.m` | Constructs geometry and binding sites, initializes receptors, and advances the physical simulation with receptor exit and replacement. |
| `moving_simulation_new.m` | Advances one physical time step through collision, capture-zone crossing, binding, and unbinding events. |
| `AMPAR_collision_new.m` | Predicts receptor collisions and updates movement targets for approaching contacts. |
| `AMPAR_PDZ_binding.m` | Finds crossings of binding-site capture boundaries. Chemical binding is determined by the on-clocks. |
| `AMPAR_in_t.m` | Finds the earliest eligible on-clock expiration. |
| `AMPAR_separation.m` | Finds off-clock expirations due within the remaining time interval. |

## Input data

| File and variable | Meaning |
| --- | --- |
| `data/All_loc_data_36_projection_loc.mat`: `projection_loc` | Protein localization array. The first column contains protein labels; the following coordinate columns contain spatial positions used for projection and geometry construction. |
| `data/time.mat`: `A` | Experimental trajectory array used as a duration reference. Column 5 contains trajectory IDs and column 6 contains timestamps. Each duration is the last timestamp minus the first timestamp for that ID, converted to seconds. |

## Parameter meanings

### Geometry and physical simulation

The table describes parameter meanings and units without listing study settings. Paired names identify source variables and corresponding option fields, or related parameters.

| Parameter | Meaning | Unit |
| --- | --- | --- |
| `AMPAR_N` / `N_receptors` | Target number of simultaneously active receptors. | Count |
| `dt` | Physical simulation time step. | s |
| `t_tol` / `steps` | Number of physical steps; total simulated duration is `t_tol * dt`. | Count |
| `D1` | Diffusion coefficient of free receptors. | nm²/s |
| `D2` | Diffusion coefficient of bound receptors. | nm²/s |
| `AMPAR_radius` | Receptor radius used for steric exclusion and collision handling. | nm |
| `R_bound` | Capture radius around a binding site. | nm |
| `kon` | Rate of the exponential on-clock while a receptor–site pair is eligible for binding. | s⁻¹ |
| `koff` | Rate of the exponential off-clock for an occupied site. | s⁻¹ |
| `k_bind` | Restoring-drift rate for a fully mature bond beyond its slack length. | s⁻¹ |
| `bound_upper` | Maximum number of simultaneous bonds per receptor. | Count |
| `bond_rest_length_nm` | Bond slack length, within which the bond produces no restoring drift. | nm |
| `bond_ramp_tau_s` | Time constant governing the increase in a newly formed bond's restoring strength. | s |
| `first_bond_immediate` | Whether a newly formed first bond starts at full strength; otherwise it matures gradually. | Boolean |
| `geometry_label` | Protein label selecting localization points for diffusion-region construction. | Label |
| `kde_percentile` | Percentile of positive KDE density values used to threshold the diffusion-region mask. | Percentile |
| `Nx` / `Ny` | Numbers of grid points along the two axes for KDE and mask construction. | Count |
| `pair_distance_min` / `pair_distance_max` | Lower and upper separation limits for paired binding sites. | nm |
| `N_per_PSD` | Number of sites per PSD-95 center under the implemented paired-site construction. | Count |
| `PSD95_open_probability` | Probability that a PSD-95 center's sites are retained as available at initialization; describes scaffold-site availability rather than AMPAR channel gating. | Probability |
| `frac_on_PDZ` | Fraction assigned to site-centered placement during initialization and replacement; placement alone does not create a bond. | Fraction |
| `simulation_seed` / `seed` | Random seed for receptor initialization and physical dynamics. | Seed |
| `geometry_seed` | Random seed for binding-site geometry generation. | Seed |
| `PSD95_open_seed` | Independent seed for initial PSD-95 site availability. | Seed |
| `draw_geometry` | Optional flag controlling geometry visualization. | Boolean |

The accepted `simulation_options` fields are `seed`, `geometry_seed`, `dt`, `steps`, `geometry_label`, `N_receptors`, `bond_rest_length_nm`, `bond_ramp_tau_s`, `first_bond_immediate`, and `draw_geometry`. Other parameters are edited in their source-file parameter sections.

### Observation and duration matching

| Parameter | Meaning | Unit |
| --- | --- | --- |
| `bridge_options.noise_sigma_nm` | Standard deviation of independent Gaussian localization noise added to each spatial coordinate. | nm |
| `bridge_options.noise_seed` | Random seed for localization-noise generation. | Seed |
| `dt_base` | Base interval used to identify regular physical-time grid points; it should agree with the physical time step. | s |
| `dt_target` | Observation sampling interval; sampling frequency is `1 / dt_target`. | s |
| `duration_dt` | Time interval used by duration matching. | s |
| `duration_aTimeScale` | Conversion factor from experimental timestamp units to seconds. | s per input time unit |
| `duration_multiplier` | Additional scaling factor applied to experimental track durations. | Dimensionless |
| `duration_N` | Reference trajectory count used to define the candidate-pool size. | Count |
| `duration_pool_multiplier` | Multiplier applied to `duration_N` when defining the candidate pool. | Dimensionless |
| `duration_pool_N` | Requested candidate count: `round(duration_N * duration_pool_multiplier)`. | Count |
| `duration_seed` | Random seed for duration sampling and source-window selection. | Seed |

Duration matching prioritizes windows beginning in the bound state. Source-track continuity and capacity determine which experimental durations can be represented. Short-track filtering and coordinate smoothing follow duration matching, so the final count can differ from the requested candidate count.

## Output

The entry script saves `outputs/simulated_trajectories.mat`, containing only the numeric matrix `data`. Each row represents one observation. Running again overwrites this file.

| Column | Meaning | Unit or encoding |
| --- | --- | --- |
| 1 | X coordinate after observation processing. | nm |
| 2 | Y coordinate after observation processing. | nm |
| 3 | Reserved placeholder column. | Stored as `0` |
| 4 | Observation-state code. | `1`: bound; `2`: free or a retained exit endpoint |
| 5 | Observation trajectory ID. | Identifier |
| 6 | Absolute simulation timestamp. | s |

An observation ID identifies an extracted track. Separate windows from the same physical receptor can receive different observation IDs. Timestamps retain their absolute simulation times rather than restarting at each track's first point.

## Workspace variables

| Variable | Meaning |
| --- | --- |
| `trajectories_all` | Cell array of complete physical trajectories. Each cell corresponds to a physical receptor ID; its columns are X, Y, absolute time, and physical binding-state code. |
| `data_200Hz` | Duration-matched observations before short-track filtering and smoothing. Its name is inherited from the source code; the actual sampling interval is determined by `dt_target`. |
| `data` | Final observation trajectories saved to the output MAT file. |
| `simulation_result` | Structure containing physical trajectories, geometry, states, parameters, and event histories returned by the simulator. |

In physical trajectories, state `0` denotes a free receptor, a positive integer encodes bound site IDs using `BASE`, and `-1` denotes an exited inactive receptor. This physical encoding differs from the observation-state code in column 4 of `data`.
