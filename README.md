# Simple Robotic Trajectory Optimization

Trajectory optimization and optimal control for robotic systems. The main part is
`hm_ddp/`, a constrained multiple-shooting DDP solver in Python on MuJoCo, with model
predictive control for walking robots.

## Python examples (`hm_ddp/`)

| | | |
| :-: | :-: | :-: |
| <img src="hm_ddp/docs/gifs/acrobot.gif" width="270" alt="Acrobot swing-up"><br>Acrobot swing-up | <img src="hm_ddp/docs/gifs/cart_double_pendulum.gif" width="270" alt="Double pendulum on a cart"><br>Double pendulum on a cart | <img src="hm_ddp/docs/gifs/planar_quadrotor.gif" width="270" alt="Planar quadrotor"><br>Planar quadrotor |
| <img src="hm_ddp/docs/gifs/quadrotor3d.gif" width="270" alt="3D quadrotor between pillars"><br>3D quadrotor between pillars | <img src="hm_ddp/docs/gifs/arm7.gif" width="270" alt="7-joint arm around a ball"><br>7-joint arm around a ball | <img src="hm_ddp/docs/gifs/quadruped.gif" width="270" alt="ANYmal stands up and twists"><br>ANYmal stands up and twists |
| <img src="hm_ddp/docs/gifs/quadruped_trot.gif" width="270" alt="ANYmal trots, one long plan"><br>ANYmal trots, one long plan | <img src="hm_ddp/docs/gifs/mpc_trot.gif" width="270" alt="ANYmal under MPC, pushed with 40 N s"><br>ANYmal under MPC, pushed with 40 N s | <img src="hm_ddp/docs/gifs/g1_mpc.gif" width="270" alt="Unitree G1 under MPC, pushed with 40 N s"><br>Unitree G1 under MPC, pushed with 40 N s |
| <img src="hm_ddp/docs/gifs/g1_errors.gif" width="270" alt="G1 with sensor noise, 3 kg payload, slippery floor and weaker motors, pushed with 20 N s"><br>G1 with sensor noise, 3 kg payload, slippery floor and weaker motors, pushed with 20 N s | <img src="hm_ddp/docs/gifs/mobile_manipulator.gif" width="270" alt="TidyBot carries a cup to a table"><br>TidyBot carries a cup to a table | <img src="hm_ddp/docs/gifs/g1_squat.gif" width="270" alt="G1 repeats a recorded squat"><br>G1 repeats a recorded squat |
| <img src="hm_ddp/docs/gifs/g1_reach_down.gif" width="270" alt="G1 repeats a recorded reach to the foot"><br>G1 repeats a recorded reach to the foot | <img src="hm_ddp/docs/gifs/g1_twist.gif" width="270" alt="G1 repeats recorded trunk twists"><br>G1 repeats recorded trunk twists |  |

Green is the goal, red arrows are pushes, and the person shows the recorded motion. See the [hm_ddp README](hm_ddp/README.md) for how to run them.

## Layout

| Folder | Contents |
| --- | --- |
| `hm_ddp/` | Unified constrained multiple-shooting DDP on MuJoCo ([README](hm_ddp/README.md)) |
| `sum_of_squares/` | Sum-of-squares programming and region-of-attraction estimation |

The MATLAB solvers that `hm_ddp/` replaces (`ddp/`: basic, augmented Lagrangian and
relaxed barrier DDP), the course material (`numerical_optimal_control/`), `tools/` and
OptimTraj were removed. They are still in the git history, for example
`git checkout 28c68c4 -- ddp`.
