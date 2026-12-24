"""Walking references for G1 that adapt the footholds to the measured state.

The model behind it is the linear inverted pendulum. Its capture point
``xi = c + v / w`` (c, v: position and velocity of the centre of mass, w^2 = g / h)
moves away from the support point p as ``xi(t) = p + (xi(0) - p) exp(w t)``. A step
keeps the robot on its gait if the foot lands at the usual offset from the capture point
of that moment, so the foothold follows from the measured state. The step times are
fixed; adapting them as well did not help in tests with pushes.
"""

from dataclasses import dataclass

import mujoco
import numpy as np
from numba import njit
from scipy.linalg import solve_banded

from hm_ddp import MPC


def smooth(s):
    s = np.clip(s, 0, 1)
    return s**2 * (3 - 2 * s)


@njit(cache=True)
def _turn(R, axis, angle):
    """``R`` times the rotation about ``axis``, in place."""
    x, y, z = axis
    s, c = np.sin(angle), np.cos(angle)
    d = 1 - c
    for i in range(3):
        a, b, e = R[i, 0], R[i, 1], R[i, 2]
        R[i, 0] = a * (c + d * x * x) + b * (d * x * y + s * z) + e * (d * x * z - s * y)
        R[i, 1] = a * (d * x * y - s * z) + b * (c + d * y * y) + e * (d * y * z + s * x)
        R[i, 2] = a * (d * x * z + s * y) + b * (d * y * z - s * x) + e * (c + d * z * z)


@njit(cache=True)
def _forward(pos, rot, axis, tip, q):
    """Foot position and rotation, joint origins and axes for the angles ``q`` (6)."""
    p, R, S = np.zeros(3), np.eye(3), np.empty((3, 3))
    origin, direction = np.empty((6, 3)), np.empty((6, 3))
    for j in range(6):
        for i in range(3):
            p[i] += R[i, 0] * pos[j, 0] + R[i, 1] * pos[j, 1] + R[i, 2] * pos[j, 2]
            for k in range(3):
                S[i, k] = R[i, 0] * rot[j, 0, k] + R[i, 1] * rot[j, 1, k] + R[i, 2] * rot[j, 2, k]
        R[:] = S
        for i in range(3):
            origin[j, i] = p[i]
            direction[j, i] = R[i, 0] * axis[j, 0] + R[i, 1] * axis[j, 1] + R[i, 2] * axis[j, 2]
        _turn(R, axis[j], q[j])
    for i in range(3):
        p[i] += R[i, 0] * tip[0] + R[i, 1] * tip[1] + R[i, 2] * tip[2]
    return p, R, origin, direction


@njit(cache=True)
def _solve(pos, rot, axis, tip, limits, reach, targets, q0, iterations):
    out = np.empty((len(targets), 6))
    J, e, H = np.empty((6, 6)), np.empty(6), np.empty((6, 6))
    for n in range(len(targets)):
        q = q0.copy()
        for _ in range(iterations):
            p, R, origin, direction = _forward(pos, rot, axis, tip, q)
            # pull targets towards the hip that would need an almost straight leg
            length = 0.0
            for i in range(3):
                e[i] = targets[n, i] - tip[i] - origin[1, i]
                length += e[i] ** 2
            scale = min(1.0, reach / np.sqrt(length))
            for i in range(3):
                e[i] = origin[1, i] + e[i] * scale + tip[i] - p[i]
            # small-angle error of the rotation, exact at the solution
            e[3], e[4], e[5] = (R[1, 2] - R[2, 1]) / 2, (R[2, 0] - R[0, 2]) / 2, (R[0, 1] - R[1, 0]) / 2
            if np.abs(e).max() < 1e-9:
                break
            for j in range(6):
                a, b, c = direction[j]
                x, y, z = p[0] - origin[j, 0], p[1] - origin[j, 1], p[2] - origin[j, 2]
                J[0, j], J[1, j], J[2, j] = b * z - c * y, c * x - a * z, a * y - b * x
                J[3, j], J[4, j], J[5, j] = a, b, c
            # damped least squares: (J J' + d I) y = e by Cholesky, then dq = J' y
            for i in range(6):
                for j in range(i + 1):
                    v = 1e-5 if i == j else 0.0
                    for k in range(6):
                        v += J[i, k] * J[j, k]
                    for k in range(j):
                        v -= H[i, k] * H[j, k]
                    H[i, j] = np.sqrt(v) if i == j else v / H[j, j]
            for i in range(6):
                for k in range(i):
                    e[i] -= H[i, k] * e[k]
                e[i] /= H[i, i]
            for i in range(5, -1, -1):
                for k in range(i + 1, 6):
                    e[i] -= H[k, i] * e[k]
                e[i] /= H[i, i]
            for j in range(6):
                dq = 0.0
                for k in range(6):
                    dq += J[k, j] * e[k]
                q[j] = min(max(q[j] + min(max(dq, -0.4), 0.4), limits[j, 0]), limits[j, 1])
        out[n] = q
    return out


class LegKinematics:
    """Inverse kinematics of both legs for many poses (upright pelvis, flat feet)."""

    def __init__(self, model, sites):
        self.legs = []
        for leg, site in enumerate(sites):
            joints = list(range(1 + 6 * leg, 7 + 6 * leg))
            bodies = model.jnt_bodyid[joints]
            rot = np.empty((6, 9))
            for R, b in zip(rot, bodies):
                mujoco.mju_quat2Mat(R, model.body_quat[b])
            chain = (model.body_pos[bodies].copy(), rot.reshape(6, 3, 3), model.jnt_axis[joints].copy(),
                     model.site_pos[model.site(site).id].copy())
            limits, length = model.jnt_range[joints].copy(), 0.0
            for knee in np.linspace(*limits[3], 200):  # longest distance from hip to ankle
                origin = _forward(*chain, np.r_[0, 0, 0, knee, 0, 0])[2]
                length = max(length, np.linalg.norm(origin[4] - origin[1]))
            self.legs.append((*chain, limits, 0.98 * length))

    def forward(self, i, q):
        return _forward(*self.legs[i][:4], q)[0]

    def solve(self, feet, q, iterations=8):
        """Joint angles (n, 12) for foot positions (n, 2, 3) relative to the pelvis.

        Every pose starts from ``q`` (12), so that a bad solution cannot persist.
        """
        return np.hstack([_solve(*self.legs[i], feet[:, i].copy(), q[6 * i : 6 * i + 6].copy(), iterations)
                          for i in range(2)])


@dataclass
class Step:
    foot: int  # 0 left, 1 right
    start: float
    end: float
    goal: np.ndarray  # x, y where the foot lands


@dataclass
class Gait:
    length: float = 0.25
    swing: float = 0.4
    both: float = 0.12  # both feet on the ground between steps
    stand: float = 0.5  # standing before the first step
    lift: float = 0.06
    freeze: float = 0.06  # no changes this shortly before the foot lands
    ahead: tuple = (-0.35, 0.45)  # reach relative to the other foot
    aside: tuple = (0.17, 0.42)
    slack: float = 0.02  # capture point errors at landing that are ignored
    near: float = 0.08  # distance of the feet from the goal stance that is good enough
    max_steps: int = 40


class Stepper:
    """Reference states for a walk of ``steps`` steps, adapted to the measured state."""

    settle = 0.3  # time to move the weight to the middle at the end

    def __init__(self, model, x0, steps, sole, feet=("left_foot", "right_foot"), height=0.66,
                 gait=None, adapt=True):
        self.m, self.d, self.g = model, mujoco.MjData(model), gait or Gait()
        self.sites = [model.site(n).id for n in feet]
        self.ik, self.x0, self.dt, self.sole = LegKinematics(model, feet), x0, model.opt.timestep, np.r_[sole, 0]
        self.w, self.adapt = np.sqrt(9.81 / height), adapt
        com, _, self.home = self.measure(x0)
        self.offset = com - x0[:2]  # of the centre of mass from the pelvis
        g = self.g
        self.travel, self.width = (steps - 1) * g.length, self.home[0, 1] - self.home[1, 1]
        self.steps = []
        for k in range(steps):
            a = g.stand + k * (g.swing + g.both)
            self.steps.append(Step(k % 2, a, a + g.swing, None))
        self.goal = self.home[:, :2] + [self.travel, 0]
        self.current, self.lifted, self.swing = 0, None, None

    def measure(self, x):
        d = self.d
        d.qpos[:], d.qvel[:] = x[: self.m.nq], x[self.m.nq :]
        mujoco.mj_kinematics(self.m, d)
        mujoco.mj_comPos(self.m, d)
        mujoco.mj_comVel(self.m, d)
        mujoco.mj_subtreeVel(self.m, d)
        return d.subtree_com[1, :2].copy(), d.subtree_linvel[1, :2].copy(), d.site_xpos[self.sites].copy()

    # ---- footholds -------------------------------------------------------
    def usual(self, k, other):
        """Foothold of step ``k`` that leads back to the path, given the other foot."""
        s, side = self.steps[k], 1 - 2 * self.steps[k].foot
        x = min(self.g.length * (k + 1), self.travel)
        path = np.r_[self.home[s.foot, 0] + x, self.home[s.foot, 1]]
        d = path - other
        d[0] = np.clip(d[0], -0.15, min(1.4 * self.g.length, self.g.ahead[1]))
        d[1] = side * np.clip(side * d[1], 0.8 * self.width, min(1.6 * self.width, self.g.aside[1]))
        return other + d

    def rollout(self, k, feet):
        """Usual footholds from step ``k`` on: strides from one foot to the other, last stance."""
        place, strides = feet[:, :2].copy(), []
        for i in range(k, len(self.steps)):
            foot = self.steps[i].foot
            goal = self.usual(i, place[1 - foot])
            strides.append(goal - place[1 - foot])
            place[foot] = goal
        return strides, place

    def landing_offset(self, k, feet):
        """Capture point at the landing of step ``k`` relative to the new foothold, if the
        rest of the walk has the usual footholds.

        Backwards over the remaining steps: the support moves to the new foot in ``both``
        seconds and stays there for ``swing`` seconds, until the next landing.
        """
        g, w = self.g, self.w
        strides = self.rollout(k, feet)[0]
        T = w * self.settle  # finally the support moves to the middle of the feet
        b = -strides[-1] / 2 * (2 - (1 - np.exp(-T)) / T)
        T = w * g.both
        share = np.exp(T) - (np.exp(T) - 1) / T
        for now, after in zip(strides[-2::-1], strides[:0:-1]):
            b = ((after + b) * np.exp(-w * g.swing) - share * now) * np.exp(-T)
        return b

    def adjust(self, now, com, vel, feet):
        """Move the foothold of the current step so that it catches the capture point."""
        g, s = self.g, self.steps[self.current]
        other, side = feet[1 - s.foot, :2], 1 - 2 * s.foot
        support, xi, usual = other + self.sole, com + vel / self.w, self.usual(self.current, other)
        landing = support + (xi - support) * np.exp(self.w * (s.end - now))
        error = landing - self.landing_offset(self.current, feet) - self.sole - usual
        size = np.linalg.norm(error)
        rel = usual + error * max(0.0, 1 - g.slack / max(size, 1e-9)) - other
        s.goal = other + np.r_[np.clip(rel[0], *g.ahead), side * np.clip(side * rel[1], *g.aside)]

    def add_steps(self, now, feet, tolerance):
        """Append steps until the usual footholds lead to the goal stance."""
        g = self.g
        while len(self.steps) < g.max_steps:
            if np.abs(self.rollout(self.current, feet)[1] - self.goal).max() < tolerance:
                break
            last = self.steps[-1]
            start = max(now, last.end + g.both)
            self.steps.append(Step(1 - last.foot, start, start + g.swing, None))

    def update(self, now, x):
        """Measure the state and decide on the steps."""
        com, vel, feet = self.measure(x)
        g, eps = self.g, 1e-9
        while self.current < len(self.steps) and self.steps[self.current].end <= now + eps:
            self.current += 1  # landed
            self.lifted = None
        standing = self.current == len(self.steps)
        if self.adapt and self.lifted is None:
            if not standing:
                self.add_steps(now, feet, g.near / 2)
            elif now >= self.steps[-1].end + g.both - eps:
                away = np.abs(com + vel / self.w - feet[:, :2].mean(0) - self.sole)
                if (away > [0.07, 0.06]).any() and len(self.steps) < g.max_steps:
                    self.steps.append(Step(1 - self.steps[-1].foot, now, now + g.swing, None))
                self.add_steps(now, feet, g.near)
        if self.current < len(self.steps):
            s = self.steps[self.current]
            if s.start <= now + eps:
                if self.lifted is None:
                    self.lifted = now, feet[s.foot, :2].copy(), np.zeros(2)
                    s.goal = self.usual(self.current, feet[1 - s.foot, :2])
                if self.adapt and s.end - now > g.freeze + eps:
                    self.adjust(now, com, vel, feet)
        return com, feet

    def finished(self, now):
        return self.current == len(self.steps) and now > self.steps[-1].end + 0.8

    # ---- reference -------------------------------------------------------
    def reference(self, now, x, horizon):
        """States (horizon + 1, nx) to track from time ``now`` on."""
        g, dt = self.g, self.dt
        com, feet = self.update(now, x)
        end = max(now, self.steps[-1].end) + 0.8
        n = max(horizon + 2, int(np.ceil((end - now) / dt)) + 1)
        t = now + np.arange(n) * dt
        pos = np.tile(np.c_[feet[:, :2], self.home[:, 2]], (n, 1, 1))
        place = feet[:, :2].copy()
        knots, points = [], []

        def middle():
            return place.mean(0) + self.sole

        if self.current == 0 and self.lifted is None:
            begin = self.steps[0].start - 0.3
            knots, points = [now - 1, max(now - 0.5, begin)], [middle(), middle()]
            if now > begin:  # already shifting the weight
                knots, points = [begin], [middle()]
        elif self.lifted is None and self.current < len(self.steps):
            before = self.steps[self.current - 1]
            knots, points = [before.end], [place[1 - before.foot] + self.sole]
        elif self.current == len(self.steps):
            before = self.steps[-1]
            knots, points = [before.end], [place[1 - before.foot] + self.sole]
        for k in range(self.current, len(self.steps)):
            s = self.steps[k]
            if k == self.current and self.lifted is not None:
                goal = s.goal
                t0, p0, v0 = self.lifted  # cubic from the present reference to the goal
                T = max(s.end - t0, dt)
                u = np.clip((t - t0) / T, 0, 1)[:, None]
                xy = ((1 - u) ** 2 * (1 + 2 * u)) * p0 + (u * (1 - u) ** 2 * T) * v0 + (u**2 * (3 - 2 * u)) * goal
            else:
                goal = self.usual(k, place[1 - s.foot])
                xy = place[s.foot] + (goal - place[s.foot]) * smooth((t - s.start) / (s.end - s.start))[:, None]
            on = t >= s.start - 1e-9
            pos[on, s.foot, :2] = xy[on]
            u = np.clip((t - s.start) / (s.end - s.start), 0, 1)
            pos[:, s.foot, 2] += g.lift * np.sin(np.pi * u) ** 2
            support = place[1 - s.foot] + self.sole
            knots += [s.start, s.end]
            points += [support, support]
            place[s.foot] = goal
            if k == self.current and self.lifted is not None:
                self.swing = t, xy  # the next update continues from here
        knots += [knots[-1] + self.settle, knots[-1] + 10]
        points += [middle(), middle()]
        points = np.array(points)
        zmp = np.stack([np.interp(t, knots, points[:, c]) for c in range(2)], 1)
        path = self.pendulum(com, zmp)[: horizon + 2]
        pos = pos[: horizon + 2]

        pelvis = np.c_[path - self.offset, np.full(len(path), self.x0[2])]
        legs = self.ik.solve(pos - pelvis[:, None], self.x0[7:19])
        nq, nv = self.m.nq, self.m.nv
        xs = np.tile(self.x0, (horizon + 2, 1))
        xs[:, :3], xs[:, 7:19] = pelvis, legs
        xs[:-1, nq : nq + 3] = np.diff(pelvis, axis=0) / dt
        xs[:-1, nq + 6 : nq + 18] = np.diff(legs, axis=0) / dt
        return xs[:-1]

    def pendulum(self, com, zmp):
        """Pendulum path from ``com`` that stays bounded and ends over the support."""
        n, k = len(zmp), 1 / (self.w * self.dt) ** 2
        ab = np.zeros((3, n))
        ab[0, 2:], ab[1], ab[2, :-2] = -k, 1 + 2 * k, -k
        ab[1, 0] = ab[1, -1] = 1
        rhs = zmp.copy()
        rhs[0] = com
        return solve_banded((1, 1), ab, rhs)

    def advance(self, now):
        """Remember where the swing foot should be at ``now``, to go on smoothly."""
        if self.lifted is not None:
            t, xy = self.swing
            i = int(round((now - t[0]) / self.dt))
            if 0 < i < len(t) - 1:
                self.lifted = now, xy[i], (xy[i + 1] - xy[i - 1]) / (2 * self.dt)


class StepMPC:
    """``MPC`` whose reference comes from a ``Stepper``."""

    def __init__(self, mpc: MPC, stepper: Stepper):
        self.mpc, self.stepper, self.dyn = mpc, stepper, mpc.dyn

    def finished(self, t):
        return self.stepper.finished(t * self.dyn.dt)

    def plan(self, t, x):
        now = t * self.dyn.dt
        self.stepper.advance(now)
        return self.mpc.plan(t, x, self.stepper.reference(now, x, self.mpc.horizon))
