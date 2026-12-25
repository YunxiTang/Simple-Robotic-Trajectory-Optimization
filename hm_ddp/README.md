# hm-ddp

**Constrained multiple-shooting DDP and MPC on MuJoCo dynamics.** A Python rewrite of the MATLAB
solvers that used to be in `ddp/` (see the git history), with one penalty and one outer loop in
place of their augmented Lagrangian (AL) and relaxed-barrier stages.

| Tasks | Reference |
| --- | --- |
| [Classic control](#classic-control) | [Setup](#setup) |
| [Flight](#flight) | [Method](#method) |
| [Manipulation](#manipulation) | [Model predictive control](#model-predictive-control) |
| [Quadruped: ANYmal C](#quadruped-anymal-c) | [Layout](#layout) |
| [Humanoid walking: Unitree G1](#humanoid-walking-unitree-g1) | [Limitations](#limitations) |
| [Motion tracking: Unitree G1](#motion-tracking-unitree-g1) | [Algorithm in detail](docs/algorithm.md) |

In the videos, green is the goal, red arrows are pushes, and the skeleton is the recorded person
(blue: left side, orange: right side).
The full videos are in `videos/`.

## Setup

```sh
cd hm_ddp
uv sync
uv run python -m hm_ddp.examples.planar_quadrotor --plot quad.png
uv run python -m hm_ddp.examples.systems quadruped --film quadruped.png
uv run python -m hm_ddp.examples.systems quadruped --video videos/quadruped.mp4  # needs ffmpeg
uv run pytest
```


<details>
<summary><b>MuJoCo Warp backend (GPU)</b></summary>

With the MuJoCo Warp backend (NVIDIA GPU, or CPU for development):

```sh
uv sync --extra warp
uv run python -m hm_ddp.examples.planar_quadrotor --backend warp --device cuda:0 --polish
```

Warp simulates in float32, so the solver relaxes its tolerances to about 1e-4 (they
follow `dyn.precision`). `--polish` continues from that solution, including its
multipliers, with float64 CPU MuJoCo and reaches 1e-6.

`uv run --extra warp python tools/benchmark_gpu.py` times the simulation, the copies between
CPU and GPU, and the backward pass, and saves the results to `benchmark_gpu.json`.

</details>

# Tasks

On the CPU backend, all systems with a cost in the tables below converge to a violation, terminal
error and complementarity below 1e-6, and `mj_step` with the feedback gains reproduces each
trajectory to 1e-5. Run them with `uv run python -m hm_ddp.examples.systems NAME --video NAME.mp4`.

## Classic control

<table>
  <tr>
    <td align="center"><img src="docs/gifs/acrobot.gif" width="260" alt="Acrobot swing-up"><br><sub>Acrobot swing-up</sub></td>
    <td align="center"><img src="docs/gifs/cart_double_pendulum.gif" width="260" alt="Double pendulum on a cart"><br><sub>Double pendulum on a cart</sub></td>
  </tr>
</table>

| System | States, inputs, steps | Task | Cost | Iterations |
| --- | --- | --- | --- | --- |
| `acrobot` | 4, 1, 500 | swing up, torque limit | 1.0137 | 201 |
| `cart_double_pendulum` | 6, 1, 300 | swing up on a short track | 0.7396 | 178 |

## Flight

<table>
  <tr>
    <td align="center"><img src="docs/gifs/planar_quadrotor.gif" width="260" alt="Planar quadrotor"><br><sub>Planar quadrotor</sub></td>
    <td align="center"><img src="docs/gifs/quadrotor3d.gif" width="260" alt="3D quadrotor through pillars and balls"><br><sub>3D quadrotor through pillars and balls</sub></td>
  </tr>
</table>

| System | States, inputs, steps | Task | Cost | Iterations |
| --- | --- | --- | --- | --- |
| `quadrotor3d` | 12, 4, 300 | fly through pillars and floating balls, turn 180 degrees | 2.1054 | 208 |

The planar quadrotor is a separate example: `uv run python -m hm_ddp.examples.planar_quadrotor`.

## Manipulation

<table>
  <tr>
    <td align="center"><img src="docs/gifs/ur5e.gif" width="260" alt="UR5e reaches around a ball"><br><sub>UR5e reaches around a ball</sub></td>
    <td align="center"><img src="docs/gifs/mobile_manipulator.gif" width="260" alt="TidyBot carries a cup to a table"><br><sub>TidyBot carries a cup to a table</sub></td>
    <td align="center"><img src="docs/gifs/sharpa_cube.gif" width="260" alt="Sharpa hand turns a magic cube"><br><sub>Sharpa hand turns a magic cube</sub></td>
  </tr>
</table>

| System | States, inputs, steps | Task | Cost | Iterations |
| --- | --- | --- | --- | --- |
| `ur5e` | 12, 6, 200 | UR5e reaches a point around a ball, tool down at the end | 0.1993 | 51 |
| `mobile_manipulator` | 20, 10, 300 | TidyBot carries a cup to another table | 0.3316 | 240 |

The arm is Universal Robots' UR5e from MuJoCo Menagerie
(`examples/assets/universal_robots_ur5e`; BSD-3-Clause), with its real masses, joint limits,
torque limits (150 N m, and 28 N m at the wrist) and speed limit (180 degrees per second).
It is driven by joint torques, not by Menagerie's position controllers. The direct path
would go through the ball; the solver finds one that clears it by about 1 cm in 2 s. The
solver only checks points on the forearm and wrist against the ball. A test checks the real
shapes against the ball, the floor and each other.

The mobile manipulator is Stanford's TidyBot from MuJoCo Menagerie
(`examples/assets/stanford_tidybot`; MIT, with BSD-licensed arm and gripper): a base that
drives in any direction and a 7-joint arm. It takes a cup from one table, passes between two
posts and holds the cup 1 cm above the middle of a higher and wider table, all in 6 s. The
cup stays within 3 degrees of upright. Only the final position of the cup is given, so the
solver chooses where the base stops and how the arm lifts and reaches.

<details>
<summary><b>What the TidyBot example leaves out</b></summary>

- The solver sees the base as a circle and the arm as a few points. A test checks the real
  meshes and the cup against the tables and posts; the closest they get is about 2 mm, at
  the table's edge. The solver does not check the robot
  against itself, but in this motion the forearm and wrist stay 24 cm from the base and shoulder.
- The cup is fixed to the hand: there is no grasping, and no contact or friction at all.
- The model has no torque limits for the base and no speed limits. The limits used
  for the base (150 N, 60 N m, 1 m/s) are assumptions.
- The base and arm are driven by forces and torques, not by Menagerie's position controllers.

</details>

### Turning a cube in the hand

```sh
uv run python -m hm_ddp.examples.inhand left right forward back roll --video videos/sharpa_cube.mp4
```

A Sharpa Wave hand (22 joints, from MuJoCo Menagerie, `examples/assets/sharpa_wave`, Apache 2.0)
turns a 57 mm, 90 g magic cube by 90 degrees and holds it in the target pose, shown by the small
cube. Only the target is given, not which finger touches the cube when. The controls are joint
targets for the model's own position controllers. The code is in `examples/inhand.py`.

DDP alone gets stuck after about 10 degrees: the fingers have to let go and grip again, and each
such step first looks worse. So the work is shared:

1. **Search.** Every 50 ms, 512 random finger motions are simulated for 0.5 s from the current
   state, and the best one is carried out.
2. **Placement.** Within 10 degrees and 15 mm of the target, HM-DDP plans how the fingers move the
   held cube to the exact pose, every 0.1 s for 2 s.

Before a motion is carried out, the best candidates are simulated at a finer time step with less,
normal and more friction. In the placement, HM-DDP's plans compete with a searched motion there.
From the same 9 states near the target:

| Placement by | Average error at the end | At the target (5 degrees, 10 mm) |
| --- | --- | --- |
| HM-DDP and search | 2.3 degrees, 4.1 mm | 9 of 9 |
| HM-DDP | 3.3 degrees, 4.1 mm | 7 of 9 |
| search | 4.3 degrees, 6.4 mm | 8 of 9 |
| fingers kept still | 7.1 degrees, 9.7 mm | 1 of 9 |

<details>
<summary><b>How reliable it is, and what it leaves out</b></summary>

- 11 of 20 tries end at the target: `forward` 4 of 4, `roll` 3 of 4, `left` and `right` 2 of 4, and
  `back` 0 of 4 (its fifth try works). In the others the search gets stuck with the cube off
  center. The program then starts again with another seed.
- When the simulated robot differs from the planning model, 6 of 9 tries work with a cube that is 30 %
  heavier, but only 1 of 9 with 30 % less friction.
- It is not real time: a search takes about 60 ms on an 18-core Mac and a placement plan about
  0.7 s, and the simulation waits for them.
- The pose of the cube is known exactly. A real hand would have to measure it.
- Following a found motion with `MPC` does not work: small differences in the timing of a contact
  grow until the cube slips.

</details>

## Quadruped: ANYmal C

<table>
  <tr>
    <td align="center"><img src="docs/gifs/quadruped.gif" width="260" alt="Stand up and twist"><br><sub>Stand up and twist</sub></td>
    <td align="center"><img src="docs/gifs/quadruped_trot.gif" width="260" alt="Trot, one long plan"><br><sub>Trot, one long plan</sub></td>
    <td align="center"><img src="docs/gifs/mpc_trot.gif" width="260" alt="Trot under MPC, 40 N s push"><br><sub>Trot under MPC, 40 N s push</sub></td>
  </tr>
</table>

| System | States, inputs, steps | Task | Cost | Iterations |
| --- | --- | --- | --- | --- |
| `quadruped` | 36, 12, 100 | ANYmal C stands up and twists, all feet on the ground | 0.1494 | 42 |
| `quadruped_trot` | 36, 12, 256 | ANYmal C trots 1.2 m, from standing to standing | 0.2423 | 83 |

The four-legged robot is ANYmal C from MuJoCo Menagerie (`examples/assets/anymal_c`, BSD-3-Clause),
with torque motors, contacts only at the feet and simplified friction, see `anymal()`.

For the trot, the gait timing, footholds and trunk speed are given as a kinematic sketch
(`trot_sketch`). It serves as the guess and as the reference in the cost, passed as a
trajectory in `Problem.xf`. The torques, contact forces and actual motion are optimized.

Loaded feet creep about 15 cm in total, because MuJoCo's friction is soft. `--impratio 30 100`
solves again with stiffer friction, starting from the solution: the feet then creep 6 to 10 cm,
and the cost falls to 0.2345. This takes about five times as long as the first solve, but starting with
the stiff friction takes longer still.

### Trot under MPC

```sh
uv run python -m hm_ddp.examples.mpc_trot --push 0 40 --video videos/mpc_trot.mp4
```

This trots ANYmal C with a 0.4 s window, replanning every 20 ms. The robot is simulated
at a 2 ms step instead of the 10 ms of the plans, and each plan takes effect one period
after its measurement. On an 18-core Mac a plan takes about 5 ms (8 ms at most) with nothing
else running.
In simulation, over a 1.2 m trot with pushes in 4 directions at 2 times:

| Push on the trunk [N s] | 40 | 60 | 80 | 100 |
| --- | --- | --- | --- | --- |
| Recovered | 8 / 8 | 7 / 8 | 2 / 8 | 0 / 8 |

It also reached the goal with 10 kg of extra trunk mass, or a friction coefficient of
0.35 instead of 0.8, neither known to the planner. The state is assumed to be measured
perfectly, and the step schedule stays fixed.

### Walk without a step schedule (experimental)

```sh
uv run python -m hm_ddp.examples.quadruped_walk --video walk.mp4
uv run python -m hm_ddp.examples.quadruped_walk --seeds 4 26 41  # keeps the valid walk that slides least
```

Here nobody says which feet step or when. A random search simulates random steps and joint
motions, 1,024 at a time, and follows the best. The step times and footholds of that walk
become the reference for HM-DDP, which solves for the whole 5.5 s with friction made stiffer
in stages. If the search dragged a foot by more than 15 cm, a simple rule adds a step for it, at a time
when few other feet are in the air. Seed 4 walks 0.86 m (`videos/quadruped_walk_improved.mp4`; the dots
mark where each foot touched the floor). `videos/quadruped_walk.mp4` is from an early prototype.

- 5 of the 8 seeds tried gave a valid motion (4, 22, 26, 41 and 42, not 25, 43 and 44), of 0.7 to 1.0 m.
- The feet still slide: by about 50 cm in total over the four feet, or 95 cm with seed 22, for which the
  stiffer friction failed.
- The solver stops before it converges. The motion meets the constraints but is not optimal.
- It takes 4 to 8 minutes per seed on an 18-core Mac, with five running at once.

## Humanoid walking: Unitree G1

<table>
  <tr>
    <td align="center"><img src="docs/gifs/g1_mpc.gif" width="260" alt="Walk under MPC, 40 N s push"><br><sub>Walk under MPC, 40 N s push</sub></td>
    <td align="center"><img src="docs/gifs/g1_errors.gif" width="260" alt="Noise, payload, slippery floor, weak motors, 20 N s push"><br><sub>Noise, payload, slippery floor, weak motors, 20 N s push</sub></td>
  </tr>
</table>

```sh
uv run python -m hm_ddp.examples.humanoid --push 0 40 --video videos/g1_mpc.mp4
```

G1 has 29 motors, 70 state dimensions and four contact points per foot. It walks 1.75 m
in 8 steps under MPC, with a 0.4 s window and a new plan every 20 ms. On an 18-core Mac a
plan takes about 14 ms. The simulation uses the measured planning times: the robot follows
the old plan until the new one is ready. With nothing else running, 9 of 8401 plans were
late in the 32 walks with pushes below. A busy computer makes plans late, and that matters:
in a test before self-collision was added, with 40 N s pushes, 10 of 16 walks stayed up
when every plan took 30 ms, and 5 of 16 at 40 ms.

<details>
<summary><b>How the walking works, and results with pushes</b></summary>

- **Footholds.** At every plan, the linear inverted pendulum predicts where the capture
  point will be when the swing foot lands, and the foothold moves to match it. If the
  robot ends up off balance or away from the goal, it adds steps. Step times are fixed.
  `--fixed` keeps the planned footholds instead. The code is in `examples/stepping.py`.
- **Self-collision.** On the simulated robot, the legs and forearms collide with each other.
  The planner keeps 2 cm between the two legs, and between each forearm or hand and the
  thigh on its side, using capsules (`examples/limbs.py`). The constraint has no effect
  beyond 6 cm. In the walks below, limbs still pressed into each other by more than 3 mm
  in 4 of 32, by up to 11 mm; without the constraint it was 8 of 32 and 28 mm. Contacts between the arms and the trunk are not modelled.
- **Sketch.** The first timing and footholds are given. The sway of the centre of mass comes
  from a linear inverted pendulum, and inverse kinematics gives the legs. The optimizer
  finds the torques, contact forces and the motion of the whole body.
- **Two models.** The planner uses softened contacts and joint damping. The simulated
  robot keeps Menagerie's contact stiffness and dry joint friction, at a 2 ms step.
- **Pushes.** Over a 4-step walk, with 8 directions and 4 times, 16 pushes per size:

  | Push | Fixed footholds | Adaptive footholds |
  | --- | --- | --- |
  | 40 N s | 4 of 16 stay up | 14 of 16 stay up |
  | 55 N s | 0 of 16 | 11 of 16 |

  The fixed footholds were tested without self-collision and without late plans.
  55 N s is about the limit: small numerical changes gave 9 to 13 of 16. Of the 25
  recovered walks, 22 stopped within 2 cm of the goal; the other 3 were still stepping
  when the test ended at 8 s.

</details>

### Errors the planner does not know about

```sh
uv run python -m hm_ddp.examples.humanoid --push 0 20 --noise 1 --payload 3 --floor 0.6 \
    --strength 0.9 --video videos/g1_errors.mp4
```

The controller can get a noisy state estimate that drifts, and the simulated robot can
have a payload, less floor friction and weaker motors (`examples/uncertainty.py`; the
noise sizes are estimates, not measured on a G1). Of these, only friction matters much:
with pushes of 40 N s, twice the usual noise, 10 kg of payload or 15 % weaker motors
changed little. The planner therefore relies on only 60 % of the friction (`--grip`) and
takes shorter catching steps, since a far foot pushes at a flat angle and slips. For 16
pushes of 40 N s that were not used for tuning, with planning times ignored:

| | Full grip assumed | 60 % assumed |
| --- | --- | --- |
| Normal floor | 14 of 16 stay up | 15 of 16 stay up |
| 60 % of the friction | 6 of 16 | 11 of 16 |
| Noise, 3 kg, 60 % friction, 90 % torque | 5 of 16 | 10 of 16 |

With the measured planning times it was 15 of 16 on the normal floor, but only 7 of 16 with
all the errors, where 100 of 4084 plans were late. With all the errors and weaker pushes,
again with planning times ignored, 14 of 16 walks stay up at 10 N s, 15 at 20 N s and 11
at 30 N s.

<details>
<summary><b>More results and limits</b></summary>

The price is a slower return to the goal, and noise causes extra steps. A hard push can
also turn into a run: one of the 15 walks was still 1.4 m from its goal after 38 steps.
With 40 to 45 % of the friction, no 40 N s push was survived in the first tests.

Robustness also depends on the settings. With the very soft contacts tried first, or the full
feedback gains, the robot often fell even without a push.

`--plan` solves the whole motion at once instead. It does not converge yet: after 85 s the
terminal error was still about 5e-4 and the inner iterations stalled.

The robot is from MuJoCo Menagerie (`examples/assets/unitree_g1`, BSD-3-Clause).

</details>

## Motion tracking: Unitree G1

G1 repeats recorded human motions.

<table>
  <tr>
    <td align="center"><img src="docs/gifs/g1_squat.gif" width="260" alt="Squat"><br><sub>Squat</sub></td>
    <td align="center"><img src="docs/gifs/g1_reach_down.gif" width="260" alt="Reach to the foot"><br><sub>Reach to the foot</sub></td>
    <td align="center"><img src="docs/gifs/g1_twist.gif" width="260" alt="Trunk twists"><br><sub>Trunk twists</sub></td>
  </tr>
  <tr>
    <td align="center"><img src="docs/gifs/g1_golf.gif" width="260" alt="Golf swing"><br><sub>Golf swing</sub></td>
    <td align="center"><img src="docs/gifs/g1_scoop.gif" width="260" alt="Scoop and lift"><br><sub>Scoop and lift</sub></td>
    <td align="center"><img src="docs/gifs/g1_wash.gif" width="260" alt="Window washing"><br><sub>Window washing</sub></td>
  </tr>
  <tr>
    <td align="center"><img src="docs/gifs/g1_lambada.gif" width="260" alt="Lambada"><br><sub>Lambada</sub></td>
    <td align="center"><img src="docs/gifs/g1_charleston.gif" width="260" alt="Charleston"><br><sub>Charleston, at 80 % speed</sub></td>
  </tr>
</table>

```sh
uv run python -m hm_ddp.examples.retarget golf --video golf.mp4
uv run python -m hm_ddp.examples.retarget lambada --video lambada.mp4
uv run python -m hm_ddp.examples.retarget reach_down --push 0 20
uv run python -m hm_ddp.examples.retarget --bvh other.bvh --from 2 --to 5  # and --steps if the feet move
```

The eight clips come from six recordings of the CMU motion capture database
(`examples/assets/cmu_mocap`, free to use). The code is in `examples/retarget.py`:

1. **Fit.** Inverse kinematics matches G1 to the person frame by frame: the directions of the
   trunk, pelvis and arms, the height of the hips scaled to G1, both feet in place, the
   centre of mass over the feet, and arms and legs that do
   not touch. It ignores forces. Clips are eased in and out of rest.
   For the dances, it first reads from the recording when and where each foot stands. The feet
   stay flat in these places, and the centre of mass moves over the standing foot in time.
2. **Plan.** MPC on the planning model gives a first valid motion, and the solver improves the
   whole motion at once, within the torque, joint and self-collision limits. It relies on 80 %
   of the friction.
3. **Perform.** The simulated robot, with stiffer contacts and dry joint friction, follows the
   plan with MPC in real time. A plan takes about 14 ms and is renewed every 20 ms.

| Clip | Length | Cost, first to final | Planning | Joint error to the fit (RMS) | with pushes | Stays up |
| --- | --- | --- | --- | --- | --- | --- |
| `squat` | 3.9 s | 0.225 to 0.222 | 16 s | 1.0 deg | 1.0 to 1.6 deg | 4 of 4 |
| `reach_down` | 3.4 s | 0.623 to 0.410 | 51 s | 1.8 deg | 1.9 to 3.8 deg | 4 of 4 |
| `twist` | 4.3 s | 0.247 to 0.160 | 40 s | 1.0 deg | 1.1 to 3.7 deg | 4 of 4 |
| `golf` | 4.2 s | 0.507 to 0.314 | 39 s | 2.2 deg | 1.7 to 7.8 deg | 4 of 4 |
| `scoop` | 3.3 s | 0.322 to 0.291 | 73 s | 1.9 deg | 1.9 to 2.0 deg | 3 of 4 |
| `wash` | 4.5 s | 0.207 to 0.176 | 57 s | 0.9 deg | 1.2 to 2.7 deg | 4 of 4 |
| `lambada` | 7.6 s | 0.315 to 0.299 | 111 s | 1.0 deg | 1.1 to 1.7 deg | 4 of 4 |
| `charleston` | 4.9 s | 0.996 to 0.851 | 36 s | 2.3 deg | 2.5 to 3.7 deg | 3 of 4 |

Each clip was run once without a push and with three single pushes: 10 and 20 N s sideways and
10 N s forward. The robot fell twice, in `scoop` and `charleston` with 20 N s; the errors leave
those runs out. The dances use other cost weights, so do not compare their costs with the rest. In
`golf`, 10 N s sideways during the backswing made it take a large step. The first
three clips were planned at the same time, `golf` and `wash` together, and `scoop` and
`charleston` alone. `lambada` shared the computer with another plan.

<details>
<summary><b>Notes and limits</b></summary>

- The skeleton in the videos shows the recorded joints, scaled to the size of the robot: blue is
  the person's left side and orange the right.
- Standing feet stay flat on the floor, and one foot must always stand: no jumps. In
  `golf`, the person turns the right foot and lifts its heel at the end; G1 keeps it flat. There is
  no club, and `wash` has no window.
- Even without a push, a foot slides up to 9 cm in `golf`, and `scoop` starts with the
  left wrist pressed up to 5 mm into the hip.
- G1's ankles roll by only 15 degrees, so steps to the side shrink where they are too wide: in
  `lambada`, to 40 % of the person's (scaled to G1). Steps forward keep their length. G1 also holds
  its arms further from the body than the dancers do.
- At full speed, G1 also completes the `charleston`, but a standing foot slides up to 21 cm
  instead of 2 cm. A cartoon-like dance with deep lunges (`120_06`) made G1 fall at 60, 80 and 100 % speed.
- The footholds of a dance are fixed: unlike in walking, G1 takes no extra steps after a push.
- The fit matches directions, not places, so hands do not reach the same points as the person's:
  in `reach_down`, G1's hand stops 16 cm above the floor.
- With contacts the solver rarely meets its strict stopping test. Planning stops once the motion
  is valid and a round lowers the cost by less than 1 %, so the plan is not a proven optimum.
- Results are sensitive to the settings. With 60 % of the friction, or without easing the clips
  in and out of rest, `reach_down` needed an extra step or got no valid plan.

</details>

# Reference

## Method

Each outer iteration minimizes the cost plus an *augmented barrier* penalty with
multiple-shooting DDP, updates the multipliers, and shrinks `tau`. The penalty is
a relaxed log barrier shifted and scaled by the multipliers, so it is also an
augmented Lagrangian. See `src/hm_ddp/penalty.py` for the formula, and
[docs/algorithm.md](docs/algorithm.md) for a full description of the algorithm.

Each inner iteration:

1. linearizes all time steps in one batch (central differences),
2. runs the backward pass, including the gaps between phases,
3. gets every phase start from a linear rollout, so gaps shrink by `1 - alpha`,
4. simulates all phases in one batch, trying the full step first and the smaller
   steps together only if it fails, and
5. picks a step by cost, penalty and the predicted cost of closing the remaining
   gaps, `p . g + 5 g' Vxx g`, from the value function of the backward pass.

If the steps stall, the phases are merged: the solution is simulated from `x0` with
its feedback gains, which closes all gaps, and the solve continues with one phase.
This mostly happens with contacts, whose kinks (touching, sticking and slipping) can
make multiple shooting zigzag forever. Merging is off for float32 backends unless
`Options.merge` is set, because it gives up batching over the phases.

Differences from the MATLAB solvers: phases do not wait for each other, gaps are
closed gradually and are part of the line search, input limits are handled by the
penalty instead of clamping, and terminal equalities are enforced.

## Model predictive control

`MPC` (`mpc.py`) follows the reference of a long problem by solving a short window from
the measured state, again and again. Each plan takes one DDP iteration from the previous
plan, with one phase per time step; the difference between the measured and the planned
state is just a gap that the step closes.

For large systems use `MujocoCPU(model, central=False)`: forward differences halve the
time for the derivatives. `MPC(..., feedback=0.5)` scales the feedback gains between
plans, which helps when the real contacts differ from the planned ones.

Keep one phase per time step (the default). With 10 phases and a plan every 40 ms the
robot fell even without a push.

## Layout

| File | Contents |
| --- | --- |
| `dynamics.py` | Batched `step` / `linearize` interface and the CPU MuJoCo backend |
| `warp_dynamics.py` | MuJoCo Warp backend, one world per batch row |
| `penalty.py` | The augmented barrier |
| `statespace.py` | State differences for free and ball joints (rotations) |
| `problem.py` | Cost and constraints |
| `riccati.py` | Backward pass and linear rollout, compiled with Numba |
| `solver.py` | `HMDDP`, `Options`, `Result`, and restarts after getting stuck |
| `mpc.py` | `MPC` |
| `examples/` | Example systems, ANYmal and G1 walking, motion retargeting, a mobile manipulator, turning a cube in a hand, sensor noise and model errors, video output |
| `tools/blender/` | Blender (Cycles) snapshot renders of the examples ([README](tools/blender/README.md)) |
| `tools/benchmark_gpu.py` | Times the parts of the solver on a GPU |
| `docs/algorithm.md` | Description of the algorithm |

## Limitations

- `Result.status == "infeasible"` means that the solver got stuck at an infeasible point from
  the guess and from 12 random changes of it (`Options.restarts`), not that no solution exists.
  The restarts solve `quadrotor3d` with every phase count tried, but only about half of the time a
  planar case that needs a long detour. They also make a hopeless problem take up to 13 times as long.
- The first run takes about 2 s longer while Numba compiles; the result is cached.
- Solutions are local: a restart only follows an infeasible result, not a poor one.
- Models with plugin states or delays are rejected.
- The Warp backend has only been run on Warp's CPU device. The CUDA path (which
  records the step as a graph) is untested.
- With Warp, only the simulation runs on the GPU. States are copied to and from the
  host at every step, and the backward pass runs on the CPU.
- With contacts, solutions depend on the options more than usual: different phase counts
  end in slightly different local optima.
- The solver does not find by itself how to let go and grip again; `examples/inhand.py` uses a
  random search for that.
- The solver does not choose which feet step or when; the trot follows a given
  schedule, and `examples/quadruped_walk.py` gets one from a random search, which is not
  reliable yet. For G1, a separate rule moves the footholds, and the step times stay fixed.
- A single plan is not a controller: with only the feedback gains of `quadruped_trot`, a
  5 N s push makes the robot fall or stray. Use `MPC` for that.
- Loaded feet creep because MuJoCo's friction is soft, still by 6 to 10 cm over the 1.2 m trot
  after refining it with `--impratio 30 100`.
- On Warp, contact models need a smaller finite-difference step for positions
  (`eps=(5e-5, 3e-3, 2e-2)`). On Warp's CPU device, `quadruped` gets to the same cost as
  the CPU backend but does not meet the stop test, and `quadruped_trot` did not converge
  within 85 s. `mobile_manipulator`, which has no contacts, converged in about 100 s.
- Solver warm starts are not carried between steps.
- Constraint Jacobians that are not supplied come from finite differences, which is slow for
  constraints that loop over the states, such as those with `SiteKinematics`.
