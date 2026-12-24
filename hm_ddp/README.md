# hm-ddp

Constrained multiple-shooting DDP on MuJoCo dynamics: a Python rewrite of the
solvers in `../ddp`. The AL and relaxed-barrier stages are replaced by one penalty
and one outer loop.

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
augmented Lagrangian. See `src/hm_ddp/penalty.py` for the formula.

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
| `quadruped` | 36, 12, 100 | ANYmal C stands up and twists, all feet on the ground | 0.1494 | 44 |
| `quadruped_trot` | 36, 12, 256 | ANYmal C trots 1.2 m, from standing to standing | 0.2423 | 69 |

The robot is ANYmal C from MuJoCo Menagerie (`examples/assets/anymal_c`, BSD-3-Clause),
with torque motors, contacts only at the feet and simplified friction, see `anymal()`.

For the trot, the gait timing, footholds and trunk speed are given as a kinematic sketch
(`trot_sketch`). It serves as the guess and as the reference in the cost, passed as a
trajectory in `Problem.xf`. The torques, contact forces and actual motion are optimized.

Differences from the MATLAB solvers: phases do not wait for each other, gaps are
closed gradually and are part of the line search, input limits are handled by the
penalty instead of clamping, and terminal equalities are enforced.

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

Robustness depends on the settings. With the very soft contacts tried first, or the full
feedback gains, the robot often fell even without a push.

`--plan` solves the whole motion at once instead. It does not converge yet: after 85 s the
terminal error was still about 5e-4 and the inner iterations stalled.

The robot is from MuJoCo Menagerie (`examples/assets/unitree_g1`, BSD-3-Clause).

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
| `examples/` | Example systems, ANYmal and G1 walking, video output |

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
  within 85 s.
- Solver warm starts are not carried between steps.
- Constraint Jacobians are supplied by the user.
