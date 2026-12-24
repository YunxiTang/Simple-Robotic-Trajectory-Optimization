"""A human body that moves like a recording, to show next to the robot in videos.

The surface is MakeHuman's base mesh with simple clothes. Every vertex follows up to four bones of a skeleton
with the joint names of the CMU recordings (linear blend skinning, as in SMPL).
"""

from pathlib import Path

import mujoco
import numpy as np

FILE = Path(__file__).parent / "assets" / "human" / "human.npz"
# The joint that each bone points to. Its direction differs between the rest poses of the
# mesh (arms down) and the recordings (arms out). Fingers turn with the hand, and the other
# bones keep their rest pose.
NEXT = {f"{S}{a}": f"{S}{b}" for S in ("Left", "Right") for a, b in (
    ("Arm", "ForeArm"), ("ForeArm", "Hand"), ("Hand", "HandFinger1"),
    ("UpLeg", "Leg"), ("Leg", "Foot"))}
# The mesh and the recordings use different names for the fingers
COLORS = {"skin": (0.80, 0.62, 0.50, 1), "shirt": (0.20, 0.42, 0.68, 1), "trousers": (0.24, 0.26, 0.30, 1),
          "shoes": (0.88, 0.88, 0.88, 1)}
SAME = {"LeftHandFinger1": "LeftHandIndex1", "RightHandFinger1": "RightHandIndex1"}


def between(a, b):
    """The smallest rotation that turns direction ``a`` into ``b``."""
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    v = np.cross(a, b)
    S = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + S + S @ S / (1 + a @ b)


class Human:
    """Vertices (N+1, nvert, 3) of the body for a clip, standing around the origin.

    ``pos`` and ``rot`` come from ``Bvh.clip`` and ``offset`` from ``Bvh``.
    """

    def __init__(self, pos, rot, offset, scale=1.0, shift=(0, 0, 0)):
        z = np.load(FILE)
        names, parent, head = list(z["names"]), z["parent"], z["head"].astype(float)
        self.faces, self.bones, self.weights = z["faces"], z["bones"], z["weights"]
        self.size, self.shift, self.verts = scale, np.array(shift, float), z["verts"]
        # one mesh per part, with only the vertices that it needs
        self.meshes = {}
        for i, part in enumerate(z["parts"]):
            used, faces = np.unique(self.faces[z["face_part"] == i], return_inverse=True)
            self.meshes[str(part)] = used, faces.reshape(-1, 3)
        align = []
        for j, n in enumerate(names):
            if n in NEXT:
                align.append(between(head[names.index(NEXT[n])] - head[j], offset[SAME.get(NEXT[n], NEXT[n])]))
            else:
                align.append(align[parent[j]] if "Finger" in n or "Thumb" in n else np.eye(3))
            if "Foot" in n or "ToeBase" in n:
                # Both feet stand on the floor for most of a clip, so they are flat there
                U, _, V = np.linalg.svd(np.median(rot[n], axis=0))
                mean = U @ V
                c, s = mean[:2, 0] / np.linalg.norm(mean[:2, 0])
                align[-1] = mean.T @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        length = lambda p, a, b: np.linalg.norm(p[a] - p[b], axis=-1)
        rest = dict(zip(names, head))
        legs = [length(p, "LeftUpLeg", "LeftLeg") + length(p, "LeftLeg", "LeftFoot") for p in (rest, pos)]
        ratio = legs[0] / np.mean(legs[1])
        middle = (np.median(pos["LeftFoot"], 0) + np.median(pos["RightFoot"], 0)) / 2 * [1, 1, 0]
        # the skeleton of the mesh, with the recorded joint rotations
        self.turn, self.origin = [], []
        for j, n in enumerate(names):
            self.turn.append(rot[SAME.get(n, n)] @ align[j])
            up = parent[j]
            self.origin.append((pos[n] - middle) * ratio if up < 0 else
                               self.origin[up] + self.turn[up] @ (head[j] - head[up]))
        self.turn, self.origin, self.head = np.array(self.turn), np.array(self.origin), head
        low = min(self.at(t)[:, 2].min() for t in range(0, len(pos["Hips"]), 20))
        self.shift[2] -= low  # on the floor

    def at(self, t):
        t = min(t, self.turn.shape[1] - 1)
        out = np.zeros(self.verts.shape)
        for k in range(self.bones.shape[1]):
            b = self.bones[:, k]
            v = np.einsum("nij,nj->ni", self.turn[b, t], self.verts - self.head[b]) + self.origin[b, t]
            out += self.weights[:, k, None] * v
        return out * self.size + self.shift

    def add_to(self, spec):
        """Add the body to a model for videos. ``update`` then moves it."""
        v = self.at(0)
        for part, (used, faces) in self.meshes.items():
            name = f"human_{part}"
            spec.add_mesh(name=name, uservert=v[used].ravel(), userface=faces.ravel(),
                          inertia=mujoco.mjtMeshInertia.mjMESH_INERTIA_SHELL)
            spec.worldbody.add_geom(name=name, type=mujoco.mjtGeom.mjGEOM_MESH, meshname=name,
                                    contype=0, conaffinity=0, rgba=COLORS[part])

    def update(self, model, renderer, t):
        """Show time step ``t``: replaces the vertices of the meshes in the renderer."""
        v = self.at(t)
        a, b, c = v[self.faces.T]
        n, face = np.zeros_like(v), np.cross(b - a, c - a)
        for k in range(3):
            np.add.at(n, self.faces[:, k], face)
        n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)
        renderer._gl_context.make_current()
        R = np.empty(9)
        for part, (used, _) in self.meshes.items():
            g, i = model.geom(f"human_{part}").id, model.mesh(f"human_{part}").id
            if model.mesh_vertnum[i] != len(used) or model.mesh_normalnum[i] != len(used):
                raise ValueError("the mesh changed when the model was compiled")
            mujoco.mju_quat2Mat(R, model.geom_quat[g])
            start, normals = model.mesh_vertadr[i], model.mesh_normaladr[i]
            model.mesh_vert[start : start + len(used)] = (v[used] - model.geom_pos[g]) @ R.reshape(3, 3)
            model.mesh_normal[normals : normals + len(used)] = n[used] @ R.reshape(3, 3)
            mujoco.mjr_uploadMesh(model, renderer._mjr_context, i)
