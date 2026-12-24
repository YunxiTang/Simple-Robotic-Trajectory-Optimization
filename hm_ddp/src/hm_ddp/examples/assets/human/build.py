"""Convert MakeHuman's base mesh and its CMU rig to ``human.npz``: python build.py FOLDER

This also dresses it: parts of the surface become a shirt, trousers and shoes, which are
smoothed so that they hang loosely, and moved outwards.

FOLDER holds base.obj, rig.cmu_mb.json and weights.cmu_mb.json, see SOURCE.md.
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags

BODY = 13380  # the first vertices are the body, the others are helpers
folder = Path(sys.argv[1])
rig = json.loads((folder / "rig.cmu_mb.json").read_text())
weights = json.loads((folder / "weights.cmu_mb.json").read_text())["weights"]
verts, quads = [], []
for line in (folder / "base.obj").read_text().splitlines():
    w = line.split()
    if w and w[0] == "v":
        verts.append([float(v) for v in w[1:4]])
    elif w and w[0] == "f":
        quads.append([int(v.split("/")[0]) - 1 for v in w[1:]])
v = np.array(verts[:BODY])
v = np.c_[v[:, 2], v[:, 0], v[:, 1]] / 10  # to metres, x forward, y left, z up
faces = [f for q in quads if max(q) < BODY for f in ([q[0], q[1], q[2]], [q[0], q[2], q[3]] if len(q) == 4 else None) if f]
names = []
while len(names) < len(rig):  # parents first
    names += [n for n in rig if n not in names and (not rig[n]["parent"] or rig[n]["parent"] in names)]
head = np.array([rig[n]["head"]["default_position"] for n in names])
W = np.zeros((BODY, len(names)))
for j, n in enumerate(names):
    for i, w in weights.get(n, []):
        if i < BODY:
            W[i, j] = w
order = np.argsort(-W, axis=1)[:, :4]
top = np.take_along_axis(W, order, 1)
faces = np.array(faces)

PARTS = ("skin", "shirt", "trousers", "shoes")
at = dict(zip(names, np.c_[-head[:, 1], head[:, 0], head[:, 2]]))
main = np.array(names)[order[:, 0]]
x, y, z = v.T
part = np.zeros(BODY, int)
limb = lambda *keys: np.array([any(k in n for k in keys) for n in main])
waist = at["LeftUpLeg"][2] + 0.09
arm, elbow = at["LeftArm"], at["LeftForeArm"]
along = ((np.c_[x, abs(y), z] - arm) @ (elbow - arm)) / ((elbow - arm) @ (elbow - arm))
trunk = limb("Hips", "Spine", "LowerBack", "Shoulder", "UpLeg", "HipJoint", "Neck") & (z < at["Neck"][2] - 0.02)
part[trunk & (z >= waist)] = 1
part[limb("LeftArm", "RightArm") & (along < 0.62)] = 1
part[(limb("UpLeg", "LeftLeg", "RightLeg") | trunk) & (z < waist)] = 2
part[limb("Foot", "Toe") | (z < at["LeftFoot"][2] + 0.03)] = 3

i, j = np.concatenate([faces[:, [a, b]] for a, b in ((0, 1), (1, 2), (2, 0), (1, 0), (2, 1), (0, 2))]).T
near = coo_matrix((np.ones(len(i)), (i, j)), (BODY, BODY)).tocsr()
near.data[:] = 1
near = diags(1 / np.asarray(near.sum(1)).ravel()) @ near
legs = (part == 2) & (z < at["LeftUpLeg"][2] - 0.12)
smooth = lambda where, by: v[where] + by * (near @ v - v)[where]
for i in range(300):
    if i < 60:
        v[part == 3] = smooth(part == 3, 0.5)
    v[(part > 0) & (part < 3) & ~legs] = smooth((part > 0) & (part < 3) & ~legs, 0.5)
    v[legs] = smooth(legs, 0.5)
    v[legs] = smooth(legs, -0.503)  # keeps the thickness of the legs
n = np.zeros_like(v)
a, b, c = v[faces.T]
for k in range(3):
    np.add.at(n, faces[:, k], np.cross(b - a, c - a))
n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)
v += n * np.array([0, 0.032, 0.02, 0.014])[part, None]
face_part = np.max(part[faces], axis=1)
hem = np.intersect1d(faces[face_part == 2], np.flatnonzero(part == 1))
v[hem, 2] = waist  # a straight one
np.savez_compressed(
    Path(__file__).parent / "human.npz", verts=v.astype(np.float32), faces=faces.astype(np.int32), names=names,
    parts=PARTS, face_part=face_part.astype(np.uint8),
    parent=[names.index(rig[n]["parent"]) if rig[n]["parent"] else -1 for n in names],
    head=np.c_[-head[:, 1], head[:, 0], head[:, 2]].astype(np.float32), bones=order.astype(np.uint8),
    weights=(top / top.sum(1, keepdims=True)).astype(np.float32))
print(f"{len(v)} vertices, {len(faces)} triangles, height {np.ptp(v[:, 2]):.2f} m, least weight kept {top.sum(1).min():.2f}")
