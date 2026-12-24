# Simple Robotic Trajectory Optimization

Trajectory optimization and optimal control for simple robotic systems, mostly in
MATLAB with some Python: differential dynamic programming (DDP/SLQ) and its multiple-shooting and
constrained variants, with direct methods for comparison.

## Layout

| Folder | Contents |
| --- | --- |
| `ddp/basic/` | Classical single-shooting DDP/SLQ and multiple-shooting DDP (MS-DDP) |
| `ddp/augmented_lagrangian/` | Constrained DDP using the augmented Lagrangian method (AL) |
| `ddp/relaxed_barrier/` | Constrained MS-DDP using a relaxed log barrier |
| `ddp/al_barrier/` | Relaxed-barrier polishing, warm-started from the AL solution |
| `hm_ddp/` | Python rewrite: unified constrained multiple-shooting DDP on MuJoCo ([README](hm_ddp/README.md)) |
| `direct_methods/collocation/` | Direct collocation with OptimTraj |
| `direct_methods/shooting/` | Direct shooting |
| `numerical_optimal_control/` | Course material: DDP and SLQ-MPC for cart-pole and pendubot |
| `sum_of_squares/` | Sum-of-squares programming and region-of-attraction estimation |
| `legged_robots/` | Three-link biped: modelling, control and gait optimization |
| `manipulator/iiwa/` | iLQR in Python with Drake (`pydrake`) |
| `tools/` | Standalone scripts: box QP demo, barrier plot, finite-difference check |
| `docs/` | Reference figure for the relaxed barrier function |
| `third_party/OptimTraj/` | [OptimTraj](https://github.com/MatthewPeterKelly/OptimTraj) by Matthew P. Kelly (MIT) |

### DDP examples by system

| System | `basic` | `augmented_lagrangian` | `relaxed_barrier` | `al_barrier` |
| --- | :-: | :-: | :-: | :-: |
| 2D car | x | x (also `2D_Car_single_shooting`) | x | x |
| Cart-pole | | x | | x |
| Planar quadrotor | x | x | x | x |
| Falling cat | x | | x | |
| Bipedal robot | | | x | |
| Pendulum, Acrobot, RR robot | x | | | |

## Running an example

Each example folder is self-contained. Make it MATLAB's **current folder**, then run
one of its `MAIN*.m` scripts:

```matlab
cd ddp/basic/2D_Car
MAIN_MultiShoot
```

- Do not add the whole repository to the path (`genpath`). Examples define different
  classes and functions with the same names (`cst_mdl`, `msddp_solver`, `boxQP`, ...),
  which would shadow each other.
- `Setup_Functions*.m` regenerates the symbolic cost functions in `@cst_mdl/`
  (requires the Symbolic Math Toolbox).
- `ddp/al_barrier/*` loads `x_al.mat` and `u_al.mat` from the matching
  `ddp/augmented_lagrangian/*` folder. Run that example first to refresh them.
- In `legged_robots/`, run `set_path` first.
