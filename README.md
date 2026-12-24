# Simple Robotic Trajectory Optimization

Trajectory optimization and optimal control for simple robotic systems, mostly in
MATLAB with some Python: differential dynamic programming (DDP/SLQ) and its multiple-shooting and
constrained variants.

## Python examples (`hm_ddp/`)

| | | |
| :-: | :-: | :-: |
| <img src="hm_ddp/docs/gifs/acrobot.gif" width="270" alt="Acrobot swing-up"><br>Acrobot swing-up | <img src="hm_ddp/docs/gifs/cart_double_pendulum.gif" width="270" alt="Double pendulum on a cart"><br>Double pendulum on a cart | <img src="hm_ddp/docs/gifs/planar_quadrotor.gif" width="270" alt="Planar quadrotor"><br>Planar quadrotor |
| <img src="hm_ddp/docs/gifs/quadrotor3d.gif" width="270" alt="3D quadrotor between pillars"><br>3D quadrotor between pillars | <img src="hm_ddp/docs/gifs/arm7.gif" width="270" alt="7-joint arm around a ball"><br>7-joint arm around a ball | <img src="hm_ddp/docs/gifs/quadruped.gif" width="270" alt="ANYmal stands up and twists"><br>ANYmal stands up and twists |
| <img src="hm_ddp/docs/gifs/quadruped_trot.gif" width="270" alt="ANYmal trots, one long plan"><br>ANYmal trots, one long plan | <img src="hm_ddp/docs/gifs/mpc_trot.gif" width="270" alt="ANYmal under MPC, pushed with 40 N s"><br>ANYmal under MPC, pushed with 40 N s | <img src="hm_ddp/docs/gifs/g1_mpc.gif" width="270" alt="Unitree G1 under MPC, pushed with 40 N s"><br>Unitree G1 under MPC, pushed with 40 N s |
| <img src="hm_ddp/docs/gifs/g1_errors.gif" width="270" alt="G1 with sensor noise, 3 kg payload, slippery floor and weaker motors, pushed with 20 N s"><br>G1 with sensor noise, 3 kg payload, slippery floor and weaker motors, pushed with 20 N s |  |  |

Green is the goal, red arrows are pushes. See the [hm_ddp README](hm_ddp/README.md) for how to run them.

## Layout

| Folder | Contents |
| --- | --- |
| `ddp/basic/` | Classical single-shooting DDP/SLQ and multiple-shooting DDP (MS-DDP) |
| `ddp/augmented_lagrangian/` | Constrained DDP using the augmented Lagrangian method (AL) |
| `ddp/relaxed_barrier/` | Constrained MS-DDP using a relaxed log barrier |
| `ddp/al_barrier/` | Relaxed-barrier polishing, warm-started from the AL solution |
| `hm_ddp/` | Python rewrite: unified constrained multiple-shooting DDP on MuJoCo ([README](hm_ddp/README.md)) |
| `numerical_optimal_control/` | Course material: DDP and SLQ-MPC for cart-pole and pendubot |
| `tools/` | Standalone scripts: box QP demo, barrier plot, finite-difference check |
| `docs/` | Reference figure for the relaxed barrier function |
| `third_party/OptimTraj/` | [OptimTraj](https://github.com/MatthewPeterKelly/OptimTraj) by Matthew P. Kelly (MIT) |
| `third_party/sum_of_squares/` | Sum-of-squares programming and region-of-attraction estimation |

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
