"""Render a trajectory to an mp4 in real time. Needs the ``ffmpeg`` command."""

import subprocess
from pathlib import Path

import mujoco
import numpy as np


def save_video(model, xs, filename, lookat, distance, azimuth=90, elevation=-15,
               decorate=None, goal=None, aside=(0, 0, 0), fps=50, hold=1.0, size=(720, 960)):
    """``decorate(scene, step)`` may add geoms, and ``goal`` is a state to show as a
    translucent green robot, or a trajectory of them. ``aside`` moves that robot. The last frame is held for ``hold`` seconds."""
    Path(filename).parent.mkdir(parents=True, exist_ok=True)
    height, width = size
    model.vis.global_.offheight, model.vis.global_.offwidth = height, width
    model.vis.headlight.ambient[:], model.vis.headlight.diffuse[:] = 0.35, 0.5
    cam = mujoco.MjvCamera()
    cam.lookat[:], cam.distance, cam.azimuth, cam.elevation = lookat, distance, azimuth, elevation
    dt = model.opt.timestep
    frames = np.rint(np.arange(0, (len(xs) - 1) * dt + 1e-9, 1 / fps) / dt).astype(int)
    frames = np.r_[frames, np.full(int(hold * fps), len(xs) - 1)]
    data, ghost = mujoco.MjData(model), mujoco.MjData(model)
    if goal is not None:
        goal = np.atleast_2d(goal)
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
           "-s", f"{width}x{height}", "-r", str(fps), "-i", "-", "-c:v", "libx264",
           "-pix_fmt", "yuv420p", "-crf", "18", "-movflags", "+faststart", str(filename)]
    with mujoco.Renderer(model, height, width) as r:
        with subprocess.Popen(cmd, stdin=subprocess.PIPE) as ff:
            for t in frames:
                data.qpos[:] = xs[t, : model.nq]
                mujoco.mj_forward(model, data)
                r.update_scene(data, camera=cam)
                if goal is not None:
                    ghost.qpos[:] = goal[min(t, len(goal) - 1), : model.nq]
                    ghost.qpos[:3] += aside  # zero unless the first joint is a free joint
                    mujoco.mj_forward(model, ghost)
                    add_ghost(r.scene, model, ghost)
                if decorate:
                    decorate(r.scene, t)
                ff.stdin.write(r.render().tobytes())
    if ff.returncode:
        raise RuntimeError(f"ffmpeg failed with code {ff.returncode}")


def add_ghost(scene, model, data, rgba=(0.1, 0.8, 0.2, 0.3), scale=1.15):
    """Add the moving bodies, a bit larger so they stay visible around the robot."""
    first = scene.ngeom
    mujoco.mjv_addGeoms(model, data, mujoco.MjvOption(), mujoco.MjvPerturb(),
                        mujoco.mjtCatBit.mjCAT_DYNAMIC, scene)
    for g in scene.geoms[first : scene.ngeom]:
        g.rgba[:], g.matid = rgba, -1  # no texture
        g.size[:] = g.size * scale


def add_arrow(scene, start, end, width=0.03, rgba=(0.9, 0.1, 0.1, 1)):
    add_geom(scene, mujoco.mjtGeom.mjGEOM_ARROW, [0] * 3, [0] * 3, rgba=rgba)
    mujoco.mjv_connector(scene.geoms[scene.ngeom - 1], mujoco.mjtGeom.mjGEOM_ARROW, width,
                         np.array(start, float), np.array(end, float))


def push_arrows(xs, pushes, height=0.1, steps=30):
    """A ``decorate`` function that shows each (step, impulse) for a moment."""
    def decorate(scene, t):
        for step, impulse in pushes:
            size = np.linalg.norm(impulse)
            if step <= t < step + steps and size:
                n = np.asarray(impulse) / size
                tip = xs[step, :3] + [0, 0, height] - 0.15 * n
                add_arrow(scene, tip - (0.15 + 0.01 * size) * n, tip)

    return decorate


def add_path(scene, points):
    for q in points:
        add_geom(scene, mujoco.mjtGeom.mjGEOM_SPHERE, [0.012] * 3, q, rgba=(0.8, 0.2, 0.2, 1))


def add_geom(scene, type, size, pos, mat=np.eye(3), rgba=(0.6, 0.6, 0.6, 1)):
    mujoco.mjv_initGeom(scene.geoms[scene.ngeom], type, np.array(size, float),
                        np.array(pos, float), np.array(mat, float).ravel(), np.array(rgba, np.float32))
    scene.ngeom += 1
