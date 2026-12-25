# The hm_ddp algorithm

`hm_ddp` solves constrained trajectory optimization problems with **multiple-shooting
DDP** (iLQR derivatives) on batched MuJoCo dynamics. Constraints are handled by a single
**augmented barrier** penalty inside one outer loop. This page summarizes the method as
implemented in `src/hm_ddp/`; the file for each part is given in its heading.

- [1. Problem](#1-problem-problempy)
- [2. States with rotations](#2-states-with-rotations-statespacepy)
- [3. Dynamics and derivatives](#3-dynamics-and-derivatives-dynamicspy)
- [4. The augmented barrier](#4-the-augmented-barrier-penaltypy)
- [5. Outer loop](#5-outer-loop-solverpysolve)
- [6. Inner loop: multiple-shooting DDP](#6-inner-loop-multiple-shooting-ddp-solverpy_minimize)
- [7. Merging the phases](#7-merging-the-phases-solverpy_merge)
- [8. Tolerances and float32](#8-tolerances-and-float32)
- [9. Model predictive control](#9-model-predictive-control-mpcpy)
- [10. Default options](#10-default-options)

## 1. Problem (`problem.py`)

$$
\begin{aligned}
\min_{x,u}\quad & \sum_{t=0}^{N-1} \frac{\Delta t}{2}\Big(\|x_t \ominus x^f_t\|_Q^2 + \|u_t - u^{\mathrm{ref}}_t\|_R^2\Big) + \frac12 \|x_N \ominus x^f_N\|_{Q_f}^2 \\
\text{s.t.}\quad & x_{t+1} = f(x_t, u_t), \qquad x_0 \text{ given} \\
& c(x_t, u_t) \le 0 \quad (t = 0,\dots,N-1) \\
& h(x_N) = 0
\end{aligned}
$$

- $f$ is one MuJoCo step of length $\Delta t$. The state is $x = [q_{\mathrm{pos}}, q_{\mathrm{vel}}]$.
- $x^f$ is a goal state or a reference trajectory; $u^{\mathrm{ref}}$ is a constant or a trajectory.
- The path constraints $c$ are supplied by the user. Their Jacobians $c_x, c_u$ may be
  supplied too; otherwise central differences are used (section 3).
- The terminal equality $h$ is a selection of $x_N \ominus x^f_N$ (`terminal_idx`)
  followed by an optional user function `terminal_fn` with its Jacobian.

## 2. States with rotations (`statespace.py`)

Free and ball joints carry unit quaternions, so the state has $n_x = n_q + n_v + n_a$ entries
($n_a$ activations of actuators with their own dynamics, often none) while perturbations
live in a tangent space of $n_{dx} = 2 n_v + n_a$ entries. Two operations
replace $+$ and $-$:

- $x \oplus d$ (`integrate`): adds $d$ to plain entries; for quaternions $q \cdot \exp(\omega)$
  with $\omega$ in the body frame, as in MuJoCo's `mj_integratePos`.
- $x \ominus x_0$ (`diff`): the tangent vector $d$ with $x = x_0 \oplus d$, using the
  quaternion log of $q_0^{-1} q$ (shortest rotation).

All Jacobians ($A$, $B$, $c_x$, cost gradients) are with respect to tangent perturbations.
For the cost, the Jacobian of $\ominus$ (the inverse right Jacobian of SO(3), `diff_jac`)
maps the tracking error into the tangent space, so the Gauss-Newton Hessian is
$J^\top Q J$. Without free or ball joints, everything reduces to plain vectors.

## 3. Dynamics and derivatives (`dynamics.py`)

The solver only needs two batched operations on a backend:

- `step(x, u)`: advance $B$ states by one step. The CPU backend runs MuJoCo's
  multithreaded `rollout`. Diverged rows (values above $10^6$) return NaN instead of
  MuJoCo's silent reset to `qpos0`.
- `linearize(x, u)`: $A_t = \partial f / \partial x$, $B_t = \partial f / \partial u$ by
  finite differences in the tangent space, all time steps in **one batch**:
  - central differences (default): $2 N (n_{dx} + n_u)$ steps, error $O(\varepsilon^2)$;
  - forward differences (`central=False`): $N (n_{dx} + n_u + 1)$ steps, half the cost.

`warp_dynamics.py` implements the same interface with MuJoCo Warp (one world per
batch row, float32).

Second derivatives of the dynamics and of the constraints are never used: this is
iLQR / Gauss-Newton DDP.

## 4. The augmented barrier (`penalty.py`)

### Inequalities

Each inequality $c \le 0$ has a multiplier $\lambda > 0$ and contributes

$$
P(c) = \lambda\, w\, \phi(c / w), \qquad w = \frac{\tau}{\max(1, \lambda)},
$$

$$
\phi(s) = \begin{cases} -\log(1 - s) & s \le s_0 \\[2pt]
-\log d + \dfrac{r}{d} + \dfrac12\Big(\dfrac{r}{d}\Big)^2,\quad d = 1 - s_0,\ r = s - s_0 & s > s_0 \end{cases}
\qquad (s_0 = 0.5)
$$

- $\phi$ is a **log barrier with its wall at** $c = w$, not at $c = 0$, so slightly
  infeasible points still have a finite value. Past $s_0$ it continues as the quadratic
  that matches value, slope and curvature ($C^2$), so any infeasible point, however far,
  is accepted. The guess may be infeasible.
- Because $\phi(0) = 0$ and $\phi'(0) = 1$, it is also an **augmented Lagrangian** term:
  $\partial P / \partial c = \lambda\, \phi'(c/w)$ equals $\lambda$ at $c = 0$.
- Derivatives used in the expansion: $P' = \lambda \phi'(c/w)$, $P'' = (\lambda / w)\, \phi''(c/w)$.

**Multiplier update** (first order, after each inner solve):

$$\lambda \leftarrow \max\big(\lambda\, \phi'(c / w),\ 10^{-10}\big)$$

With $w = \tau / \max(1, \lambda)$, a satisfied constraint ends with
$\lambda |c| < \tau$ after the update, so $\tau$ **bounds the complementarity error**, as
the barrier parameter does in an interior-point method, and it can shrink at every outer
iteration.

### Equalities

The terminal equality $e = h(x_N)$ uses a plain augmented Lagrangian,

$$P_{\mathrm{eq}}(e) = \lambda_{\mathrm{eq}}^\top e + \frac{\|e\|^2}{2\tau_{\mathrm{eq}}},\qquad \tau_{\mathrm{eq}} = \max(\tau, 10^{-4}),$$

with the update $\lambda_{\mathrm{eq}} \leftarrow \lambda_{\mathrm{eq}} + e / \tau_{\mathrm{eq}}$.

### Penalized objective

$$
\mathcal{J}(x, u) = \text{cost}(x,u) + \Delta t \sum_t \sum_i P\big(c_i(x_t,u_t)\big) + \sum_i P_{\mathrm{eq}}\big(h_i(x_N)\big)
$$

This replaces the separate augmented Lagrangian and relaxed-barrier stages of the old
MATLAB solvers.

## 5. Outer loop (`solver.py`, `solve`)

```
initialize: simulate each phase open loop from the guessed phase starts
            (the first phase starts at x0); λ = 1, λ_eq = 0, τ = τ0
for i = 1 .. max_outer:
    tol = max(tol_min, min(tol_early, tol_early · τ / τ0))   # inner tolerance tightens with τ
    (x, u) = inner DDP solve of 𝒥 with λ, τ fixed           # section 6
    if the inner solve stalled and merging is on: merge phases, solve again   # section 7
    update λ, λ_eq                                          # section 4
    viol = max(c, 0), term = |h(x_N)|, comp = max |λ c|
    if inner converged and max(viol, term, comp) < con_tol: return "converged"
    if max(viol, term) has not halved in `stall` iterations and is > stall_tol:
        return "infeasible"            # stuck at an infeasible point from this guess: restart
    τ ← max(τ_min, τ_scale · τ)
return "max_iterations"
```

**Restarts.** An infeasible result usually means that the guess took a wrong route, e.g.
between two obstacles that overlap. The solve then starts again from the original guess plus
a smooth random motion, up to `restarts` times, and returns the first converged result:

$$\delta q(s) = \sum_{k=1}^{3} \frac{a_k}{k} \sin(k \pi s),\qquad a_k \sim \sigma\,\mathcal N(0, 1)\ \text{for a random half of the joints},\qquad s = t / N,$$

with matching velocities and $\sigma$ log-uniform in `restart_scale`, since neither the size
nor the joints of a useful detour are known. Changes start from the guess and not from the
infeasible point, from which they lead back to it. Restarts use at least 30 phases, because
only the states at the phase starts carry the change. If all fail, the result with the
smallest violation is returned as "infeasible", which is no proof that there is no solution.

The returned `Result.penalty` holds $\lambda$, $\lambda_{\mathrm{eq}}$ and $\tau$, so a later
solve can continue from it, e.g. to polish a float32 (Warp) solution with float64 CPU
MuJoCo.

## 6. Inner loop: multiple-shooting DDP (`solver.py`, `_minimize`)

### Phases and gaps

The horizon of $N$ steps is split into $M$ **phases** (`Options.phases`) of equal length,
or differing by one step if $M$ does not divide $N$. Each phase is simulated from its own start state, so the trajectory
may have **gaps** at the phase boundaries:

$$g_t = f(x_t, u_t) \ominus x_{t+1},$$

which are nonzero only where $t+1$ is a phase start. All phases are simulated in one
batch, step by step, so $M$ phases of length $N/M$ cost $N/M$ batched calls instead of
$N$ sequential ones.

Each inner iteration does the following.

### 6.1 Linearize and expand

All $N$ steps are linearized in one batch (section 3). The penalized objective is
expanded to second order (Gauss-Newton):

$$
\begin{aligned}
\ell_x &= \Delta t\,\big(J^\top Q e_t + c_x^\top P'\big), &
\ell_u &= \Delta t\,\big(R(u_t - u^{\mathrm{ref}}_t) + c_u^\top P'\big), \\
\ell_{xx} &= \Delta t\,\big(J^\top Q J + c_x^\top \mathrm{diag}(P'') c_x\big), &
\ell_{uu} &= \Delta t\,\big(R + c_u^\top \mathrm{diag}(P'') c_u\big), \\
\ell_{ux} &= \Delta t\, c_u^\top \mathrm{diag}(P'') c_x, &
v_x^N &= J^\top Q_f e_N + h_x^\top P_{\mathrm{eq}}', \quad V_{xx}^N = J^\top Q_f J + h_x^\top \mathrm{diag}(P_{\mathrm{eq}}'') h_x,
\end{aligned}
$$

with $e_t = x_t \ominus x^f_t$ and $J$ the Jacobian of $\ominus$ (identity without rotations).

### 6.2 Backward pass with gaps (`riccati.py`, `backward`)

A Riccati recursion that accounts for the gap entering each node. For
$t = N-1, \dots, 0$:

$$
\begin{aligned}
\tilde v &= v_{t+1} + V_{t+1}\, g_t \\
Q_x &= \ell_x + A^\top \tilde v, \quad Q_u = \ell_u + B^\top \tilde v \\
Q_{xx} &= \ell_{xx} + A^\top V_{t+1} A, \quad Q_{uu} = \ell_{uu} + B^\top V_{t+1} B, \quad Q_{ux} = \ell_{ux} + B^\top V_{t+1} A \\
k_t &= -(Q_{uu} + \mu I)^{-1} Q_u, \qquad K_t = -(Q_{uu} + \mu I)^{-1} Q_{ux} \\
v_t &= Q_x + K_t^\top (Q_{uu} k_t + Q_u) + Q_{ux}^\top k_t \\
V_t &= Q_{xx} + K_t^\top (Q_{uu} K_t + Q_{ux}) + Q_{ux}^\top K_t \quad \text{(symmetrized)}
\end{aligned}
$$

The solve uses an in-place Cholesky factorization. If $Q_{uu} + \mu I$ is not positive
definite, the regularization grows, $\mu \leftarrow \max(10\mu, 10^{-6})$, and the pass is
repeated; the solve gives up above $\mu = 10^8$. After an accepted step $\mu$ shrinks by
10 (to 0 below $10^{-6}$). The loops over time are compiled with Numba; matrix products
use BLAS.

### 6.3 Linear rollout (`riccati.py`, `linear_rollout`)

The full step of the linearized problem:

$$\delta x_0 = 0,\qquad \delta u_t = k_t + K_t\,\delta x_t,\qquad \delta x_{t+1} = A_t\,\delta x_t + B_t\,\delta u_t + g_t.$$

Since the gaps enter linearly, the step for a step size $\alpha$ is $\alpha$ times this one.
It gives:

- the directional derivative $s = \sum_t (\ell_x \cdot \delta x_t + \ell_u \cdot \delta u_t) + v_x^N \cdot \delta x_N$;
- the new **phase starts** $x_{\mathrm{start}} \oplus \alpha\, \delta x_{\mathrm{start}}$. Taking
  them from the linear rollout, instead of keeping them fixed, makes every gap shrink by
  the factor $1 - \alpha$ (to first order).

**Stopping test:** the inner loop stops when $\max |g| < $ `gap_tol` and
$|s| < \text{tol}\,(1 + |\mathcal J|)$. On the first iteration the tolerance is at
rounding level, so at least one step is taken; otherwise a small multiplier change could
leave the iterate unchanged and the multipliers would cycle.

### 6.4 Forward pass: batched line search

Each phase is simulated in closed loop from its new start:

$$u_t = \bar u_t + \alpha\, k_t + K_t\,(x_t \ominus \bar x_t),\qquad x_{t+1} = f(x_t, u_t).$$

The step sizes are $\alpha \in \{1, \tfrac12, \dots, 2^{-11}\}$, simulated together in the
batch, in three groups: first $\{1\}$ alone, then $\{\tfrac12, \tfrac14, \tfrac18\}$, and
the rest only if those fail. The full step usually passes.

### 6.5 Merit function

A step is judged by the penalized objective **plus the predicted cost of closing the
remaining gaps**, taken from the quadratic model of the value function at each phase start
$j$:

$$
m(\alpha) = \mathcal J\big(x(\alpha), u(\alpha)\big) + \sum_j p_j^\top g_j(\alpha) + \frac{\gamma}{2}\sum_j g_j(\alpha)^\top V_j\, g_j(\alpha),
\qquad p_j = v_j + V_j\, \delta x_j,
$$

with $\gamma = $ `gap_factor` $= 10$. Here $p_j$ acts as the multiplier of the gap
constraint. The step is a descent direction for $m$, and unlike an $\ell_1$ penalty on the
gaps, $m$ does not reject good steps because of their second-order gaps. The quadratic term
is raised by $\gamma$ because the model hardly prices gaps in some directions; 10 and 100
work alike.

**Armijo test** with $c = 10^{-4}$ and a noise allowance at rounding level:

$$m(\alpha) \le m(0) + c\,\alpha\, \min\!\big(s - \textstyle\sum_j p_j^\top g_j - \gamma \sum_j g_j^\top V_j g_j,\ 0\big) + \text{noise}.$$

Among the step sizes that pass, the one with the **lowest merit** is taken. If none
passes, $\mu$ grows and the iteration is repeated.

### 6.6 Stall detection

If `max_small` (8) steps in a row have $\alpha < 0.1$ and there is more than one phase,
the inner loop stops early so the phases can be merged.

## 7. Merging the phases (`solver.py`, `_merge`)

With contacts, the kinks of the dynamics (touching, sticking, slipping) can make multiple
shooting zigzag forever with small gaps. When the inner loop stalls:

1. Simulate from $x_0$ as one phase with the latest feedback gains and no feedforward
   ($\alpha = 0$): $u_t = \bar u_t + K_t (x_t \ominus \bar x_t)$. This closes all gaps.
2. Accept if the objective rises by less than $0.1\,(1 + |\mathcal J|)$; otherwise keep
   the phases. A legged robot often falls in this simulation, and must not be accepted then.
3. Continue the inner solve with one phase (single shooting has no gaps to trade).

Merging is on by default only for float64 backends (`Options.merge = None`), because it
gives up batching over phases, which a GPU backend needs, and in float32 small steps are
often just rounding.

## 8. Tolerances and float32

Each backend reports its machine precision $r$ (`dyn.precision`). Floors derived from it
only matter for float32 (Warp):

| Quantity | Value |
| --- | --- |
| gap tolerance | $\max(10^{-8},\ 1000\,r)$ |
| inner tolerance | $\max(10^{-7},\ 32\,r)$ |
| constraint tolerance | $\max(10^{-6},\ 1000\,r)$ |
| minimum $\tau$ | $\max(5\cdot10^{-7},\ 500\,r)$ |
| line-search noise | $\max(10^{-12},\ 8\,r)\,(1 + |m|)$ |

The gap floor is far above the error of one step because feedback gains (up to about
$10^4$ near active constraints) amplify rounding within a phase. With Warp the solver
therefore reaches about $10^{-4}$; `--polish` continues with float64 to $10^{-6}$.

## 9. Model predictive control (`mpc.py`)

`MPC` tracks the reference of a long problem by solving a short window (`horizon` steps)
from the measured state, again and again:

- **One phase per time step** (the default). The difference between the measured state and
  the planned one is then just a gap, which the next step closes.
- **One DDP iteration** per plan (`max_outer = 1`, `max_inner = iterations = 1`) with only
  4 step sizes ($1$ to $\tfrac18$). If none helps, the shifted plan is kept, which bounds
  the planning time.
- **Warm start:** the previous plan, shifted in time; nodes past its end come from the
  reference.
- The terminal equality of the long problem is dropped and $Q_f$ is applied at the end of
  the window. A fresh penalty with $\tau = 10^{-2}$ is used for each plan; merging is off.
- The returned gains are scaled by `feedback` ($\le 1$ can be steadier when the real
  contacts differ from the planned ones). Between plans the robot applies
  $u = \bar u_t + K_t (x \ominus \bar x_t)$.

The examples build on this: ANYmal trotting (`examples/mpc_trot.py`) and the Unitree G1
(`examples/humanoid.py`), where a linear-inverted-pendulum capture-point rule moves the
footholds at every plan (`examples/stepping.py`) and capsule constraints keep the limbs
apart (`examples/limbs.py`). These are applications of the solver, not part of it.

## 10. Default options

| Option | Default | Meaning |
| --- | --- | --- |
| `phases` | 100 | number of shooting phases $M$ |
| `n_alphas` | 12 | step sizes $2^0 \dots 2^{-11}$ |
| `max_inner` / `max_outer` | 100 / 30 | iteration limits |
| `tol`, `tol_early` | 1e-7, 1e-4 | inner tolerance, final and initial |
| `gap_tol` | 1e-8 | largest gap at convergence |
| `con_tol` | 1e-6 | violation, terminal error and complementarity |
| `tau0`, `tau_scale`, `tau_min` | 0.1, 0.2, 5e-7 | barrier schedule |
| `armijo`, `gap_factor` | 1e-4, 10 | line search |
| `max_small` | 8 | small steps in a row before merging |
| `merge` | None | merge stalled phases; None means float64 backends only |
| `stall`, `stall_tol` | 5, 1e-3 | infeasibility detection |
| `restarts`, `restart_scale`, `seed` | 12, (0.1, 2), 0 | new tries from changed guesses |
