"""Solve the hm_ddp examples and export posed MuJoCo geoms for rendering in Blender.

    cd hm_ddp && uv run python tools/blender/export_scenes.py OUTDIR [system ...]

For each system, writes OUTDIR/<system>.json (posed geoms at a few strobe frames, the
camera of the example's video) and OUTDIR/<system>_meshes.npz (mesh vertices and faces).
Systems: the keys of STROBE. ``mpc_trot`` trots ANYmal C 1.2 m under MPC with a 40 N s push
sideways, and ``g1_mpc`` simulates the G1 walk under MPC with pushes of
40 N s, with planning times ignored so that the figure does not depend on the machine.
``anymal_push`` and ``g1_push`` show the same two runs around the pushes, seen from the
front (ANYmal from high on the side, since it is long): the poses at the times of ``PUSHED``,
each push as an arrow, and for G1 the path of the pelvis on the floor up to the last pose.
``g1_squat``, ``g1_reach_down``, ``g1_twist``, ``g1_golf``, ``g1_scoop``, ``g1_wash``, ``g1_lambada`` and ``g1_charleston`` plan a retargeted human motion and let the
robot perform it under MPC, also with planning times ignored; their poses are spread
sideways, since the robot stays in place, as are those of ``quadruped`` (stand up and twist).
"""

import json
import sys
from pathlib import Path

import mujoco
import numpy as np

from hm_ddp import HMDDP, MujocoCPU
from hm_ddp.examples import systems

# (number of strobe frames, frame fraction range) per system
STROBE = {
    "acrobot": (6, (0.25, 1.0)),
    "cart_double_pendulum": (6, (0.3, 1.0)),
    "ur5e": (5, (0.0, 1.0)),
    "quadrotor3d": (7, (0.0, 1.0)),
    "quadruped": (3, (0.0, 1.0)),
    "quadruped_trot": (4, (0.0, 1.0)),
    "mpc_trot": (5, (0.0, 1.0)),
    "mobile_manipulator": (5, (0.0, 1.0)),
    "sharpa_cube": (4, None),  # the cube turned by 0, 1/3, 2/3 of the way and at the end
    "g1_mpc": (5, (0.0, 1.0)),
    "anymal_push": (4, None),  # poses at the times of PUSHED
    "g1_push": (4, None),
    # retargeted clips: frames chosen by key_frames()
    "g1_squat": (5, None),
    "g1_reach_down": (5, None),
    "g1_twist": (5, None),
    "g1_golf": (5, None),
    "g1_scoop": (5, None),
    "g1_wash": (5, None),
    "g1_lambada": (5, None),
    "g1_charleston": (5, None),
}
CLIPS = {"g1_squat": "squat", "g1_reach_down": "reach_down", "g1_twist": "twist",
         "g1_golf": "golf", "g1_scoop": "scoop", "g1_wash": "wash",
         "g1_lambada": "lambada", "g1_charleston": "charleston"}
SPREAD = {name: 0.75 for name in CLIPS} | {"quadruped": 0.8}  # sideways distance between the poses [m]
SHIFT = {"sharpa_cube": (0.15, 0, 0)}  # the same for a robot fixed to the world, by moving its geoms [m]
# push-recovery scenes: (run, times of the poses [s], camera (lookat, distance, azimuth, elevation),
# whether to draw the path, which ANYmal's body would mostly hide)
PUSHED = {
    "anymal_push": ("mpc_trot", (0.4, 1.2, 2.4), ((0.75, 0.07, 0.15), 2.9, 90, -60), False),
    "g1_push": ("g1_mpc", (1.6, 2.4, 3.4, 4.6), ((1.1, 0.2, 0.55), 4.2, 180, -30), True),
}
PUSH_RGB, PATH_RGB = (0.93, 0.27, 0.28), (0.96, 0.45, 0.19)  # the red and orange (run with pushes) of the paper's plots


def solve(name):
    model, p, xs, us, options = systems.SYSTEMS[name]()
    dyn = MujocoCPU(model)
    r = HMDDP(dyn, p, options).solve(xs, us)
    print(f"{name}: {r.status} cost={r.cost:.4f} iterations={len(r.history)}", flush=True)
    closed = systems.replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
    # no goal pose: the twist ends where it stands, and the arms' goals are tool or cup positions
    goal = None if name in ("ur5e", "quadruped", "mobile_manipulator") else p.goal
    return model, closed, goal, systems.VIEWS[name]


def g1_walk():
    from hm_ddp.examples import humanoid as h

    model, p, xs, us = h.walk_problem(8, 0.25)
    robot = h.different_robot(h.g1(soft=False, timestep=0.002), "torso_link", 0, 1, 1)
    dt = model.opt.timestep
    pushes = [(round(t / dt), (-1) ** i * np.r_[0, 40, 0]) for i, t in enumerate((1.6, 3.4))]
    c = h.controller(model, p, None, 8, 0.25, 0.6)
    xs, _, _, up = h.walk(c, p, robot, pushes, extra_steps=800, latency=0.0)
    print(f"g1_mpc: {'walked' if up else 'FELL'} {xs[-1, 0] - xs[0, 0]:.2f} m", flush=True)
    view = (p.goal[0] / 2, 0, 0.65), 2 + 0.55 * p.goal[0], 125, -10
    return model, xs, p.goal, view, (dt, pushes)


def mpc_trot():
    from hm_ddp import MPC
    from hm_ddp.examples.mpc_trot import fine_plant, simulate

    model, p, *_ = systems.trot_problem(com=1.2, steps=6)
    dyn = MujocoCPU(model, central=False)
    pushes = [(round(1.0 / dyn.dt), np.r_[0, 40, 0])]
    xs, _, _, up = simulate(MPC(dyn, p, 40), fine_plant(model), p, pushes=pushes, latency=0.0)
    print(f"mpc_trot: {'walked' if up else 'FELL'} {xs[-1, 0] - xs[0, 0]:.2f} m", flush=True)
    return model, xs, p.goal, ((0.6, 0, 0.3), 3.3, 145, -20), (dyn.dt, pushes)


def sharpa_cube():
    from hm_ddp.examples import inhand

    r = inhand.solve(inhand.TARGETS["left"])[0]
    angle = r.errors[0]  # to the target [deg]
    print(f"sharpa_cube: {'placed' if r.success else 'FAILED'}, errors {angle[-1]:.1f} deg "
          f"{r.errors[1][-1]:.1f} mm", flush=True)
    idx = [0] + [int(np.argmax(angle <= angle[0] * (1 - f))) for f in (1 / 3, 2 / 3)] + [len(angle) - 1]
    return inhand.hand(stickers=True), r.xs, None, ((0, 0, 0.08), 0.95, 90, -35), np.array(idx)


def key_frames(model, xs, window=40, most=5, gap=0):
    """Start, each pose farthest from the start, the closest one between two of them, and end.

    With one farthest pose, the poses halfway to it and halfway back to the end are added. If that
    gives more than ``most`` poses, as in motions that do not return towards the start, the poses
    are picked instead one by one as far as possible from those picked, from the start and end.
    With ``gap`` > 0, as for dances, whose poses repeat, they are always picked this way and at
    least ``gap`` steps apart, so that they show the whole motion.
    """
    q = xs[:, 7 : model.nq]
    d = np.linalg.norm(q - q[0], axis=1)
    peaks = [t for t in range(len(d)) if d[t] > 0.5 * d.max() and d[t] == d[max(t - window, 0) : t + window + 1].max()]
    if len(peaks) == 1:
        t = peaks[0]
        down, up = np.abs(d[:t] - d[t] / 2), np.abs(d[t:] - (d[t] + d[-1]) / 2)
        return np.array([0, int(np.argmin(down)), t, t + int(np.argmin(up)), len(d) - 1])
    idx = [0, peaks[0]]
    for a, b in zip(peaks, peaks[1:]):
        idx += [a + int(np.argmin(d[a:b])), b]
    if len(idx) + 1 <= most and not gap:
        return np.array(idx + [len(d) - 1])
    idx, t = [0, len(d) - 1], np.arange(len(d))
    while len(idx) < most:
        far = np.min([np.linalg.norm(q - q[i], axis=1) for i in idx], axis=0)
        far[np.min([np.abs(t - i) for i in idx], axis=0) < gap] = -1
        idx.append(int(np.argmax(far)))
    return np.array(sorted(idx))


def g1_clip(clip):
    """G1 performs a retargeted clip of ``examples/retarget.py`` under MPC."""
    from hm_ddp.examples.humanoid import g1
    from hm_ddp.examples.retarget import DANCES, GRIP, errors, perform, plan, retarget_problem
    from hm_ddp.examples.uncertainty import different_robot

    model = different_robot(g1(), "torso_link", friction=GRIP)
    _, p, ref, _ = retarget_problem(clip, model=model)
    motion = plan(p, MujocoCPU(model), model.actuator_forcerange[:, 1])
    robot = g1(soft=False, timestep=0.002)
    xs, _, _, up = perform(p, MujocoCPU(model, central=False), motion, robot, latency=0.0)
    print(f"g1_{clip}: {'done' if up else 'FELL'}, joints off by {errors(model, xs, ref)[0]:.1f} deg (RMS)",
          flush=True)
    view = (xs[0, 0], xs[0, 1], 0.5), 5.0, 180, -4  # from the front
    return model, xs, None, view, key_frames(model, xs, gap=len(xs) // 6 if clip in DANCES else 0)


def x2_parts(model):
    """The Skydio X2 mesh of ``quadrotor3d`` in two parts, each with its own colour:
    {mesh: [(faces, rgba), ...]}. Its texture paints the propellers as opaque silver discs
    (motion blur); they are drawn see-through, the rest in the texture's dark grey."""
    from PIL import Image

    tex = np.asarray(Image.open(systems.X2 / "X2_lowpoly_texture_SpinningProps_1024.png").convert("RGB")) / 255
    h, w = tex.shape[:2]
    parts = {}
    for k in range(model.nmesh):
        if model.mesh_texcoordnum[k] == 0:
            continue
        f0, nf = model.mesh_faceadr[k], model.mesh_facenum[k]
        uv = model.mesh_texcoord[model.mesh_texcoordadr[k] + model.mesh_facetexcoord[f0 : f0 + nf]].mean(1)
        props = (uv[:, 0] > 0.78) & (uv[:, 1] > 0.78)  # the disc in a corner of the texture
        rgb = tex[np.minimum((uv[:, 1] * h).astype(int), h - 1), np.minimum((uv[:, 0] * w).astype(int), w - 1)]
        parts[k] = [(~props, [*rgb[~props].mean(0), 1.0]), (props, [0.8, 0.8, 0.82, 0.3])]
    return parts


def geom_color(model, g):
    m = model.geom_matid[g]
    if m < 0:
        return model.geom_rgba[g].tolist()
    rgba = model.mat_rgba[m].copy()
    tex = model.mat_texid[m]
    tex = tex[tex >= 0]
    if len(tex):  # textured: use the mean colour of the texture
        t = tex[0]
        a, n, c = model.tex_adr[t], model.tex_width[t] * model.tex_height[t], model.tex_nchannel[t]
        pix = model.tex_data[a : a + n * c].reshape(n, c)[:, :3] / 255.0
        rgba[:3] *= pix.mean(0)
    return rgba.tolist()


def pose(model, data, qpos, alpha, kind, skip_static=False):
    data.qpos[:] = qpos
    mujoco.mj_forward(model, data)
    out = []
    for g in range(model.ngeom):
        if model.geom_group[g] > 2:
            continue
        rgba = geom_color(model, g)
        if rgba[3] == 0:
            continue
        static = model.geom_bodyid[g] == 0
        if static and skip_static:
            continue
        out.append(dict(
            type=int(model.geom_type[g]), size=model.geom_size[g].tolist(),
            pos=data.geom_xpos[g].tolist(), mat=data.geom_xmat[g].tolist(),
            rgba=rgba, mesh=int(model.geom_dataid[g]), alpha=alpha, kind=kind, static=bool(static),
        ))
    return out


def push_arrows(xs, dt, pushes, length=0.45, gap=0.12):
    """An arrow towards the trunk at each push, at the trunk's position then."""
    arrows = []
    for t, f in pushes:
        d = np.asarray(f, float) / np.linalg.norm(f)
        end = xs[t, :3] - gap * d
        arrows.append(dict(start=(end - length * d).tolist(), end=end.tolist(), rgb=PUSH_RGB))
    return arrows


def export(name, outdir):
    path, arrows = [], []
    if name in CLIPS:
        model, xs, goal, view, idx = g1_clip(CLIPS[name])
    elif name == "sharpa_cube":
        model, xs, goal, view, idx = sharpa_cube()
    elif name in PUSHED:
        run, times, view, show_path = PUSHED[name]
        model, xs, goal, _, (dt, pushes) = {"g1_mpc": g1_walk, "mpc_trot": mpc_trot}[run]()
        idx = np.rint(np.array(times) / dt).astype(int)
        trunk = xs[: idx[-1] + 1 : 6, :2]
        path = np.c_[trunk, np.full(len(trunk), 0.02)].tolist() if show_path else []  # on the floor
        arrows, goal = push_arrows(xs, dt, pushes), None
    else:
        model, xs, goal, view, *_ = {"g1_mpc": g1_walk, "mpc_trot": mpc_trot}.get(name, lambda: solve(name))()
        n, (a, b) = STROBE[name]
        idx = np.rint(np.linspace(a, b, n) * (len(xs) - 1)).astype(int)
    data = mujoco.MjData(model)
    n, spread = len(idx), SPREAD.get(name, 0.0)
    geoms = []
    for i, t in enumerate(idx):
        alpha = 1.0 if i == n - 1 else 0.25 + 0.5 * i / max(n - 1, 1)
        q = xs[t, : model.nq].copy()
        q[1] += (i - (n - 1) / 2) * spread
        posed = pose(model, data, q, alpha, "robot", skip_static=i > 0)
        for g in posed:
            g["pos"] = (np.array(g["pos"]) + (i - (n - 1) / 2) * np.array(SHIFT.get(name, (0, 0, 0)))).tolist()
        geoms += posed
    if goal is not None:
        geoms += pose(model, data, goal[: model.nq], 0.3, "goal", skip_static=True)
    if name == "quadrotor3d":
        path = xs[::6, :3].tolist()
    parts = x2_parts(model) if name == "quadrotor3d" else {}
    geoms = [g if g["mesh"] not in parts else dict(g, mesh=f"{g['mesh']}_{j}", rgba=rgba)
             for g in geoms for j, (_, rgba) in enumerate(parts.get(g["mesh"], [(None, None)]))]
    meshes = {}
    for m in {g["mesh"] for g in geoms if g["type"] == mujoco.mjtGeom.mjGEOM_MESH}:
        k, j = map(int, m.split("_")) if isinstance(m, str) else (m, None)
        v0, nv = model.mesh_vertadr[k], model.mesh_vertnum[k]
        f0, nf = model.mesh_faceadr[k], model.mesh_facenum[k]
        meshes[f"v{m}"] = model.mesh_vert[v0 : v0 + nv]
        meshes[f"f{m}"] = model.mesh_face[f0 : f0 + nf][slice(None) if j is None else parts[k][j][0]]
    np.savez(outdir / f"{name}_meshes.npz", **meshes)
    lookat, distance, azimuth, elevation = view
    (outdir / f"{name}.json").write_text(json.dumps(dict(
        geoms=geoms, path=path, path_rgb=PATH_RGB if name in PUSHED else None, arrows=arrows,
        camera=dict(lookat=list(map(float, lookat)), distance=float(distance),
                                            azimuth=float(azimuth), elevation=float(elevation)))))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[2:] or STROBE:
        export(name, out)
