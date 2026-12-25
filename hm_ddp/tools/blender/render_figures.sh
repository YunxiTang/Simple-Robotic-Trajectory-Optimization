#!/bin/sh
# Render the example figures with Blender: solve, export, render, flatten onto white.
#
#   cd hm_ddp && sh tools/blender/render_figures.sh OUTDIR [samples] [system ...]
#
# Writes OUTDIR/<system>.png (cropped, white background) and the intermediate files.
set -e
here=$(cd "$(dirname "$0")" && pwd)
out=$(mkdir -p "$1" && cd "$1" && pwd)
samples=${2:-128}
shift 2 2>/dev/null || shift $#
systems=${*:-"acrobot cart_double_pendulum ur5e quadrotor3d quadruped quadruped_trot mobile_manipulator g1_mpc g1_squat g1_reach_down g1_twist g1_golf g1_scoop g1_wash g1_lambada g1_charleston"}
blender=${BLENDER:-blender}

uv run python "$here/export_scenes.py" "$out/scenes" $systems
pairs=""
for n in $systems; do
    "$blender" -b -P "$here/render_scene.py" -- "$out/scenes/$n.json" "$out/scenes/${n}_meshes.npz" \
        "$out/${n}_rgba.png" "$samples" 1600 1200 >"$out/$n.blender.log" 2>&1 \
        || { echo "blender failed for $n, see $out/$n.blender.log"; exit 1; }
    pairs="$pairs $out/${n}_rgba.png $out/$n.png"
done
uv run python "$here/finish.py" $pairs
