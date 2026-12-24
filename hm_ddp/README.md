# hm-ddp

Constrained multiple-shooting DDP on MuJoCo dynamics: a Python rewrite of the MATLAB
solvers that used to be in `ddp/` (see the git history). Their augmented Lagrangian (AL)
and relaxed-barrier stages are replaced by one penalty and one outer loop.

| | | |
| :-: | :-: | :-: |
| <img src="docs/gifs/acrobot.gif" width="270" alt="Acrobot swing-up"><br>Acrobot swing-up | <img src="docs/gifs/cart_double_pendulum.gif" width="270" alt="Double pendulum on a cart"><br>Double pendulum on a cart | <img src="docs/gifs/planar_quadrotor.gif" width="270" alt="Planar quadrotor"><br>Planar quadrotor |
| <img src="docs/gifs/quadrotor3d.gif" width="270" alt="3D quadrotor between pillars"><br>3D quadrotor between pillars | <img src="docs/gifs/arm7.gif" width="270" alt="7-joint arm around a ball"><br>7-joint arm around a ball | <img src="docs/gifs/quadruped.gif" width="270" alt="ANYmal stands up and twists"><br>ANYmal stands up and twists |
| <img src="docs/gifs/quadruped_trot.gif" width="270" alt="ANYmal trots, one long plan"><br>ANYmal trots, one long plan | <img src="docs/gifs/mpc_trot.gif" width="270" alt="ANYmal under MPC, pushed with 40 N s"><br>ANYmal under MPC, pushed with 40 N s | <img src="docs/gifs/g1_mpc.gif" width="270" alt="Unitree G1 under MPC, pushed with 40 N s"><br>Unitree G1 under MPC, pushed with 40 N s |
| <img src="docs/gifs/g1_errors.gif" width="270" alt="G1 with sensor noise, 3 kg payload, slippery floor and weaker motors, pushed with 20 N s"><br>G1 with sensor noise, 3 kg payload, slippery floor and weaker motors, pushed with 20 N s | <img src="docs/gifs/mobile_manipulator.gif" width="270" alt="TidyBot carries a cup to a table"><br>TidyBot carries a cup to a table | <img src="docs/gifs/g1_squat.gif" width="270" alt="G1 repeats a recorded squat"><br>G1 repeats a recorded squat |
| <img src="docs/gifs/g1_reach_down.gif" width="270" alt="G1 repeats a recorded reach to the foot"><br>G1 repeats a recorded reach to the foot | <img src="docs/gifs/g1_twist.gif" width="270" alt="G1 repeats recorded trunk twists"><br>G1 repeats recorded trunk twists |  |

Green is the goal, red arrows are pushes, and the person shows the recorded motion. The full videos are in `videos/`.

## Setup and run

```sh
cd hm_ddp
uv sync
uv run python -m hm_ddp.examples.planar_quadrotor --plot quad.png
uv run python -m hm_ddp.examples.systems quadruped --film quadruped.png
uv run python -m hm_ddp.examples.systems quadruped --video videos/quadruped.mp4  # needs ffmpeg
uv run pytest
```

With the MuJoCo Warp backend (NVIDIA GPU, or CPU for development):

```sh
uv sync --extra warp
uv run python -m hm_ddp.examples.planar_quadrotor --backend warp --device cuda:0 --polish
```

Warp simulates in float32, so the solver relaxes its tolerances to about 1e-4 (they
follow `dyn.precision`). `--polish` continues from that solution, including its
multipliers, with float64 CPU MuJoCo and reaches 1e-6.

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

## Example systems

`examples/systems.py`. On the CPU backend all converge to a violation, terminal error
and complementarity below 1e-6, and `mj_step` with the feedback gains reproduces each
trajectory to 1e-5.

| System | States, inputs, steps | Task | Cost | Iterations |
| --- | --- | --- | --- | --- |
| `acrobot` | 4, 1, 500 | swing up, torque limit | 1.0137 | 201 |
| `cart_double_pendulum` | 6, 1, 300 | swing up on a short track | 0.7396 | 178 |
| `arm7` | 14, 7, 200 | reach a point around a ball, torque and joint limits | 0.2158 | 53 |
| `quadrotor3d` | 12, 4, 300 | fly between pillars and turn 180 degrees | 2.0167 | 186 |
| `quadruped` | 36, 12, 100 | ANYmal C stands up and twists, all feet on the ground | 0.1494 | 42 |
| `quadruped_trot` | 36, 12, 256 | ANYmal C trots 1.2 m, from standing to standing | 0.2423 | 83 |
| `mobile_manipulator` | 20, 10, 300 | TidyBot carries a cup to another table | 0.3316 | 240 |

The four-legged robot is ANYmal C from MuJoCo Menagerie (`examples/assets/anymal_c`, BSD-3-Clause),
with torque motors, contacts only at the feet and simplified friction, see `anymal()`.

For the trot, the gait timing, footholds and trunk speed are given as a kinematic sketch
(`trot_sketch`). It serves as the guess and as the reference in the cost, passed as a
trajectory in `Problem.xf`. The torques, contact forces and actual motion are optimized.

Differences from the MATLAB solvers: phases do not wait for each other, gaps are
closed gradually and are part of the line search, input limits are handled by the
penalty instead of clamping, and terminal equalities are enforced.

The mobile manipulator is Stanford's TidyBot from MuJoCo Menagerie
(`examples/assets/stanford_tidybot`; MIT, with BSD-licensed arm and gripper): a base that
drives in any direction and a 7-joint arm. It takes a cup from one table, passes between two
posts and holds the cup 1 cm above the middle of a higher and wider table, all in 6 s. The
cup stays within 3 degrees of upright. Only the final position of the cup is given, so the
solver chooses where the base stops and how the arm lifts and reaches.

- The solver sees the base as a circle and the arm as a few points. A test checks the real
  meshes and the cup against the tables and posts; the closest they get is about 2 mm, at
  the table's edge. The solver does not check the robot
  against itself, but in this motion the forearm and wrist stay 24 cm from the base and shoulder.
- The cup is fixed to the hand: there is no grasping, and no contact or friction at all.
- The model has no torque limits for the base and no speed limits. The limits used
  for the base (150 N, 60 N m, 1 m/s) are assumptions.
- The base and arm are driven by forces and torques, not by Menagerie's position controllers.

## Model predictive control

`MPC` (`mpc.py`) follows the reference of a long problem by solving a short window from
the measured state, again and again. Each plan takes one DDP iteration from the previous
plan, with one phase per time step; the difference between the measured and the planned
state is just a gap that the step closes.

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

For large systems use `MujocoCPU(model, central=False)`: forward differences halve the
time for the derivatives. `MPC(..., feedback=0.5)` scales the feedback gains between
plans, which helps when the real contacts differ from the planned ones.

Keep one phase per time step (the default). With 10 phases and a plan every 40 ms the
robot fell even without a push.

## Humanoid: Unitree G1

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

The price is a slower return to the goal, and noise causes extra steps. A hard push can
also turn into a run: one of the 15 walks was still 1.4 m from its goal after 38 steps.
With 40 to 45 % of the friction, no 40 N s push was survived in the first tests.

Robustness also depends on the settings. With the very soft contacts tried first, or the full
feedback gains, the robot often fell even without a push.

`--plan` solves the whole motion at once instead. It does not converge yet: after 85 s the
terminal error was still about 5e-4 and the inner iterations stalled.

The robot is from MuJoCo Menagerie (`examples/assets/unitree_g1`, BSD-3-Clause).

## Motion retargeting: G1 repeats a recorded human motion

```sh
uv run python -m hm_ddp.examples.retarget squat --video videos/g1_squat.mp4
uv run python -m hm_ddp.examples.retarget reach_down --push 0 20
uv run python -m hm_ddp.examples.retarget --bvh other.bvh --from 2 --to 5
```

The clips `squat`, `reach_down` and `twist` come from one recording of the CMU motion capture
database (`examples/assets/cmu_mocap`, free to use). The code is in `examples/retarget.py`:

1. **Fit.** Inverse kinematics matches G1 to the person frame by frame: the directions of the
   trunk, pelvis and arms, the height of the hips scaled to G1, both feet in place, and the
   centre of mass over the feet. It ignores forces. Clips are eased in and out of rest.
2. **Plan.** MPC on the planning model gives a first valid motion, and the solver improves the
   whole motion at once, within the torque, joint and self-collision limits. It relies on 80 %
   of the friction.
3. **Perform.** The simulated robot, with stiffer contacts and dry joint friction, follows the
   plan with MPC in real time. A plan takes about 14 ms and is renewed every 20 ms.

| Clip | Length | Cost, first to final | Planning | Joint error to the fit (RMS), robot | with pushes of 10 to 20 N s |
| --- | --- | --- | --- | --- | --- |
| `squat` | 3.9 s | 0.225 to 0.222 | 16 s | 1.0 deg | 1.0 to 1.6 deg |
| `reach_down` | 3.4 s | 0.623 to 0.410 | 51 s | 1.8 deg | 1.9 to 3.8 deg |
| `twist` | 4.3 s | 0.247 to 0.160 | 40 s | 1.0 deg | 1.1 to 3.7 deg |

The robot stayed up in all 12 runs: each clip without a push, and with one push of 10 or 20 N s
sideways or 10 N s forward. The planning times are for three clips planned at once.

- The person in the videos is MakeHuman's open body mesh (`examples/assets/human`, CC0), bent by
  the recorded skeleton like the SMPL body model. It is only for display: the fit uses the
  recorded joints. SMPL itself is not included because its files need registration and have their own license.
- Both feet must stay on the floor. Steps, jumps and walking recordings are not supported.
- The fit matches directions, not places, so hands do not reach the same points as the person's:
  in `reach_down`, G1's hand stops 16 cm above the floor.
- With contacts the solver rarely meets its strict stopping test. Planning stops once the motion
  is valid and a round lowers the cost by less than 1 %, so the plan is not a proven optimum.
- Results are sensitive to the settings. With 60 % of the friction, or without easing the clips
  in and out of rest, `reach_down` needed an extra step or got no valid plan.

## Layout

| File | Contents |
| --- | --- |
| `dynamics.py` | Batched `step` / `linearize` interface and the CPU MuJoCo backend |
| `warp_dynamics.py` | MuJoCo Warp backend, one world per batch row |
| `penalty.py` | The augmented barrier |
| `statespace.py` | State differences for free and ball joints (rotations) |
| `problem.py` | Cost and constraints |
| `riccati.py` | Backward pass and linear rollout, compiled with Numba |
| `solver.py` | `HMDDP`, `Options`, `Result` |
| `mpc.py` | `MPC` |
| `examples/` | Example systems, ANYmal and G1 walking, motion retargeting, a mobile manipulator, sensor noise and model errors, video output |

## Limitations

- `Result.status == "infeasible"` means the solver got stuck at an infeasible point
  from that guess, not that no solution exists. Try a guess with another route.
- The first run takes about 2 s longer while Numba compiles; the result is cached.
- Solutions are local. In the quadrotor example, 1 or 2 phases (or a different
  `tau0`) can lead to a costlier route over the obstacles.
- Models with actuator states are rejected.
- The Warp backend has only been run on Warp's CPU device. The CUDA path (which
  records the step as a graph) is untested.
- With Warp, only the simulation runs on the GPU. States are copied to and from the
  host at every step, and the backward pass runs on the CPU.
- With contacts, solutions depend on the options more than usual: different phase counts
  end in slightly different local optima.
- The solver does not choose which feet step or when; the trot follows a given
  schedule. For G1, a separate rule moves the footholds, and the step times stay fixed.
- A single plan is not a controller: with only the feedback gains of `quadruped_trot`, a
  5 N s push makes the robot fall or stray. Use `MPC` for that.
- Loaded feet creep about 13 to 15 cm in total over the 1.2 m trot, because MuJoCo's
  friction is soft. A higher `impratio` reduces this but slows convergence a lot.
- On Warp, contact models need a smaller finite-difference step for positions
  (`eps=(5e-5, 3e-3, 2e-2)`). On Warp's CPU device, `quadruped` gets to the same cost as
  the CPU backend but does not meet the stop test, and `quadruped_trot` did not converge
  within 85 s. `mobile_manipulator`, which has no contacts, converged in about 100 s.
- Solver warm starts are not carried between steps.
- Constraint Jacobians are supplied by the user.
