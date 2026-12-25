<h1 align="center">Simple Robotic Trajectory Optimization</h1>

<p align="center">
  Trajectory optimization and model predictive control for robots, from a pendulum to a humanoid.<br>
  One constrained multiple-shooting DDP solver, in Python on MuJoCo.
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#tasks">Tasks</a> ·
  <a href="hm_ddp/README.md">Documentation</a> ·
  <a href="hm_ddp/docs/algorithm.md">Algorithm</a>
</p>

## Highlights

- **One solver for every task:** dynamics, torque, joint, obstacle and self-collision limits in one method.
- **Runs in real time:** G1 replans its whole body every 20 ms, in about 14 ms on an 18-core Mac.
- **Recovers from pushes:** while walking, G1 moves its footholds and takes extra steps.
- **Follows people:** G1 repeats recorded human motions, even dances with steps and kicks, within its own limits.

## Quick start

Needs [uv](https://docs.astral.sh/uv/), and `ffmpeg` for videos.

```sh
cd hm_ddp
uv sync
uv run python -m hm_ddp.examples.systems quadruped --video quadruped.mp4
uv run python -m hm_ddp.examples.retarget lambada --video lambada.mp4
```

## Tasks

Green is the goal, red arrows are pushes, and the skeleton is the recorded person
(blue: left side, orange: right side).

### Classic control

<table>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/acrobot.gif" width="260" alt="Acrobot swing-up"><br><sub>Acrobot swing-up</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/cart_double_pendulum.gif" width="260" alt="Double pendulum on a cart"><br><sub>Double pendulum on a cart</sub></td>
  </tr>
</table>

[How it works and results](hm_ddp/README.md#classic-control)

### Flight

<table>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/planar_quadrotor.gif" width="260" alt="Planar quadrotor"><br><sub>Planar quadrotor</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/quadrotor3d.gif" width="260" alt="3D quadrotor through pillars and balls"><br><sub>3D quadrotor through pillars and balls</sub></td>
  </tr>
</table>

[How it works and results](hm_ddp/README.md#flight)

### Manipulation

<table>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/ur5e.gif" width="260" alt="UR5e reaches around a ball"><br><sub>UR5e reaches around a ball</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/mobile_manipulator.gif" width="260" alt="TidyBot carries a cup to a table"><br><sub>TidyBot carries a cup to a table</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/sharpa_cube.gif" width="260" alt="Sharpa hand turns a magic cube"><br><sub>Sharpa hand turns a magic cube</sub></td>
  </tr>
</table>

[How it works and results](hm_ddp/README.md#manipulation)

### Quadruped: ANYmal C

<table>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/quadruped.gif" width="260" alt="Stand up and twist"><br><sub>Stand up and twist</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/quadruped_trot.gif" width="260" alt="Trot, one long plan"><br><sub>Trot, one long plan</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/mpc_trot.gif" width="260" alt="Trot under MPC, 40 N s push"><br><sub>Trot under MPC, 40 N s push</sub></td>
  </tr>
</table>

[How it works and results](hm_ddp/README.md#quadruped-anymal-c)

### Humanoid walking: Unitree G1

<table>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_mpc.gif" width="260" alt="Walk under MPC, 40 N s push"><br><sub>Walk under MPC, 40 N s push</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_errors.gif" width="260" alt="Noise, payload, slippery floor, weak motors, 20 N s push"><br><sub>Noise, payload, slippery floor, weak motors, 20 N s push</sub></td>
  </tr>
</table>

[How it works and results](hm_ddp/README.md#humanoid-walking-unitree-g1)

### Motion tracking: Unitree G1

<table>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_squat.gif" width="260" alt="Squat"><br><sub>Squat</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_reach_down.gif" width="260" alt="Reach to the foot"><br><sub>Reach to the foot</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_twist.gif" width="260" alt="Trunk twists"><br><sub>Trunk twists</sub></td>
  </tr>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_golf.gif" width="260" alt="Golf swing"><br><sub>Golf swing</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_scoop.gif" width="260" alt="Scoop and lift"><br><sub>Scoop and lift</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_wash.gif" width="260" alt="Window washing"><br><sub>Window washing</sub></td>
  </tr>
  <tr>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_lambada.gif" width="260" alt="Lambada"><br><sub>Lambada</sub></td>
    <td align="center"><img src="hm_ddp/docs/gifs/g1_charleston.gif" width="260" alt="Charleston"><br><sub>Charleston, at 80 % speed</sub></td>
  </tr>
</table>

[How it works and results](hm_ddp/README.md#motion-tracking-unitree-g1)

## Repository

| Folder | Contents |
| --- | --- |
| [`hm_ddp/`](hm_ddp/README.md) | The solver, the MPC and all the tasks above |
| `sum_of_squares/` | Sum-of-squares programming and region-of-attraction estimation (MATLAB) |

The MATLAB solvers that `hm_ddp/` replaces (`ddp/`: basic, augmented Lagrangian and
relaxed barrier DDP), the course material (`numerical_optimal_control/`), `tools/` and
OptimTraj were removed. They are still in the git history, for example
`git checkout 28c68c4 -- ddp`.
