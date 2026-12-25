# Blender renders of the examples

Snapshot figures of the example motions, rendered with Cycles: white background,
three-point studio lighting, contact shadows, earlier poses lightened and the final
pose in full colour. Used for Figs. 1 and 2 of the paper.

Needs Blender (tested with 5.3; set `BLENDER` if it is not on the `PATH`).

```sh
cd hm_ddp
sh tools/blender/render_figures.sh /tmp/figs          # all systems, 128 samples
sh tools/blender/render_figures.sh /tmp/figs 32 ur5e  # quick preview of one system
```

| Step | Script | Runs in |
| --- | --- | --- |
| Solve each example and export the posed geoms, meshes and camera | `export_scenes.py` | `uv run python` |
| Build the scene and render a transparent PNG | `render_scene.py` | `blender -b -P` |
| Flatten onto white and crop | `finish.py` | `uv run python` |

Notes:

- Colours are MuJoCo's material colours; textured materials (ANYmal) use the mean
  colour of their texture. They are converted from sRGB to Blender's linear space.
- The camera is the one of the example's video (`VIEWS` in `examples/systems.py`); the
  retargeted motions are seen from the front.
- The G1 walk ignores planning times, so the figure does not depend on how busy the
  machine is. With measured planning times on a busy machine, the walk can fall.
- `quadruped` (stand up and twist) stays in place, so its poses are spread sideways.
  `mpc_trot` (not rendered by default) trots ANYmal 1.2 m under MPC with a 40 N s push
  sideways, also ignoring planning times.
- `anymal_push` and `g1_push` (not rendered by default) show the `mpc_trot` and `g1_mpc`
  runs around their pushes: poses at the times in `PUSHED`, each push as a red arrow at the
  trunk, and for G1 the path of the pelvis on the floor in the orange of the paper's plots.
  ANYmal is seen from high on the side, since seen from the front its poses hide each other.
- `sharpa_cube` (not rendered by default) lets the Sharpa Wave hand turn a cube by 90 degrees
  and shows it at 0, 1/3 and 2/3 of the turn and at the end, side by side (`SHIFT`, since the
  hand is fixed to the world). It needs `examples/inhand.py`.
- `g1_squat`, `g1_reach_down`, `g1_twist`, `g1_golf`, `g1_scoop`, `g1_wash`, `g1_lambada` and `g1_charleston` plan a retargeted human motion
  (`examples/retarget.py`) and let the robot perform it under MPC, also ignoring planning
  times. `key_frames` picks the poses: the start, each pose farthest from the start, the
  closest one between two of those, and the end (one farthest pose also gets the poses
  halfway to it and halfway back; with more than five poses, five are picked as far apart as
  possible instead, as for `g1_golf` and `g1_wash`; for the dances, always so and at least a sixth of
  the clip apart). The poses are spread sideways (`SPREAD`) because the
  robot stays in place.
- Strobe frames per system are set in `STROBE` in `export_scenes.py`.
