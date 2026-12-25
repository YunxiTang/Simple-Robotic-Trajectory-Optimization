"""Build a Blender scene from export_scenes.py output and render it with Cycles.

    blender -b -P render_scene.py -- SCENE.json MESHES.npz OUT.png [samples] [width] [height]

The film is transparent and the floor is a shadow catcher; finish.py flattens the
result onto white. Earlier poses are drawn lightened, the last pose in full colour.
Lighting is a three-point studio rig placed relative to the camera.
"""

import json
import math
import sys

import bmesh
import bpy
import numpy as np
from mathutils import Matrix, Vector

argv = sys.argv[sys.argv.index("--") + 1 :]
scene_file, mesh_file, out_file = argv[:3]
samples = int(argv[3]) if len(argv) > 3 else 128
width = int(argv[4]) if len(argv) > 4 else 1200
height = int(argv[5]) if len(argv) > 5 else 900

PLANE, HFIELD, SPHERE, CAPSULE, ELLIPSOID, CYLINDER, BOX, MESH = range(8)
GOAL_RGB = (0.15, 0.75, 0.3)

bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene
spec = json.loads(open(scene_file).read())
meshes = np.load(mesh_file)

def srgb_to_linear(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


# ---- materials ----------------------------------------------------------
_materials = {}


def material(rgb, alpha, kind, floor=False):
    key = (tuple(round(c, 3) for c in rgb), round(alpha, 3), kind, floor)
    if key in _materials:
        return _materials[key]
    m = bpy.data.materials.new(f"m{len(_materials)}")
    m.use_nodes = True
    bsdf = m.node_tree.nodes["Principled BSDF"]
    if floor:
        rgb = (0.82, 0.82, 0.84)
    bsdf.inputs["Base Color"].default_value = (*rgb, 1)
    bsdf.inputs["Roughness"].default_value = 0.9 if floor else 0.45
    if kind == "goal":
        bsdf.inputs["Emission Color"].default_value = (*GOAL_RGB, 1)
        bsdf.inputs["Emission Strength"].default_value = 0.4
    bsdf.inputs["Alpha"].default_value = alpha
    if alpha < 1:
        try:
            m.surface_render_method = "BLENDED"
        except AttributeError:
            m.blend_method = "BLEND"
    _materials[key] = m
    return m


# ---- geometry -------------------------------------------------------------
_shared = {}


def primitive_mesh(kind, size):
    bm = bmesh.new()
    if kind in (SPHERE, ELLIPSOID):
        bmesh.ops.create_uvsphere(bm, u_segments=48, v_segments=24, radius=1.0)
    elif kind == CAPSULE:
        r, h = size[0], size[1]
        bmesh.ops.create_cone(bm, cap_ends=False, segments=48, radius1=r, radius2=r, depth=2 * h)
        for z in (-h, h):
            bmesh.ops.create_uvsphere(bm, u_segments=48, v_segments=24, radius=r,
                                      matrix=Matrix.Translation((0, 0, z)))
    elif kind == CYLINDER:
        bmesh.ops.create_cone(bm, cap_ends=True, segments=48, radius1=size[0], radius2=size[0],
                              depth=2 * size[1])
    elif kind == BOX:
        bmesh.ops.create_cube(bm, size=2.0)
    elif kind == PLANE:
        bmesh.ops.create_grid(bm, x_segments=1, y_segments=1, size=1.0)
    me = bpy.data.meshes.new("prim")
    bm.to_mesh(me)
    bm.free()
    if kind != BOX and kind != PLANE:
        me.shade_smooth()
    return me


def mujoco_mesh(i):
    if i not in _shared:
        v, f = meshes[f"v{i}"], meshes[f"f{i}"]
        me = bpy.data.meshes.new(f"mesh{i}")
        me.from_pydata(v.tolist(), [], f.tolist())
        me.validate()
        _shared[i] = me
    return _shared[i]


def add_geom(g):
    kind, size = g["type"], g["size"]
    if kind == HFIELD:
        return
    floor = kind == PLANE
    if kind == MESH:
        me = mujoco_mesh(g["mesh"]).copy()  # own copy, so it can carry its own material
    else:
        me = primitive_mesh(kind, size)
    obj = bpy.data.objects.new("geom", me)
    sc.collection.objects.link(obj)
    R = Matrix([g["mat"][0:3], g["mat"][3:6], g["mat"][6:9]])
    M = Matrix.Translation(g["pos"]) @ R.to_4x4()
    if kind in (SPHERE,):
        M = M @ Matrix.Diagonal((size[0],) * 3 + (1,))
    elif kind == ELLIPSOID:
        M = M @ Matrix.Diagonal((*size, 1))
    elif kind == BOX:
        M = M @ Matrix.Diagonal((*size, 1))
    elif kind == PLANE:
        sx = size[0] if size[0] > 0 else 40
        sy = size[1] if size[1] > 0 else 40
        M = M @ Matrix.Diagonal((sx, sy, 1, 1))
    obj.matrix_world = M
    if g["kind"] == "goal":
        rgb, alpha = GOAL_RGB, g["alpha"]
    else:
        # earlier poses: opaque, lightened toward white; the last pose in full colour
        w = 1.0 if g["alpha"] >= 1 else 0.4 + 0.4 * (g["alpha"] - 0.25) / 0.75
        rgb = [srgb_to_linear(w * c + (1 - w) * 0.85) for c in g["rgba"][:3]]
        alpha = g["rgba"][3]
    me_mat = material(rgb, alpha, g["kind"], floor)
    obj.data.materials.append(me_mat)
    if floor:  # white background: the floor only catches shadows
        obj.is_shadow_catcher = True


has_floor = False
for g in spec["geoms"]:
    if g["kind"] == "goal":  # the last pose reaches the goal; a ghost there only hides it
        continue
    if g["type"] == PLANE:
        has_floor = True
    add_geom(g)

path_rgb = [srgb_to_linear(c) for c in spec["path_rgb"]] if spec.get("path_rgb") else (0.6, 0.03, 0.03)
for p in spec["path"]:
    me = primitive_mesh(SPHERE, [1])
    obj = bpy.data.objects.new("path", me)
    sc.collection.objects.link(obj)
    obj.matrix_world = Matrix.Translation(p) @ Matrix.Diagonal((0.025,) * 3 + (1,))
    obj.data.materials.append(material(path_rgb, 1.0, "path"))

# pushes: a shaft and a cone head, pointing from start to end
for a in spec.get("arrows", []):
    start, end = Vector(a["start"]), Vector(a["end"])
    d = end - start
    length, head, r = d.length, min(0.35 * d.length, 0.14), 0.022
    rot = d.normalized().to_track_quat("Z", "Y").to_matrix().to_4x4()
    mat = material([srgb_to_linear(c) for c in a["rgb"]], 1.0, "arrow")
    for kind, size, at in ((CYLINDER, [r, (length - head) / 2], start + d.normalized() * (length - head) / 2),
                           (None, None, end - d.normalized() * head / 2)):
        if kind is None:  # head
            bm = bmesh.new()
            bmesh.ops.create_cone(bm, cap_ends=True, segments=48, radius1=2.6 * r, radius2=0, depth=head)
            me = bpy.data.meshes.new("head")
            bm.to_mesh(me)
            bm.free()
            me.shade_smooth()
        else:
            me = primitive_mesh(kind, size)
        obj = bpy.data.objects.new("arrow", me)
        sc.collection.objects.link(obj)
        obj.matrix_world = Matrix.Translation(at) @ rot
        obj.data.materials.append(mat)

# ---- camera (MuJoCo free camera conventions, fovy 45) ----------------------
c = spec["camera"]
az, el = math.radians(c["azimuth"]), math.radians(c["elevation"])
forward = Vector((math.cos(el) * math.cos(az), math.sin(az) * math.cos(el), math.sin(el)))
lookat = Vector(c["lookat"])
cam_data = bpy.data.cameras.new("cam")
cam_data.sensor_fit = "VERTICAL"
cam_data.angle_y = math.radians(45)
cam = bpy.data.objects.new("cam", cam_data)
sc.collection.objects.link(cam)
cam.location = lookat - c["distance"] * forward
cam.rotation_euler = forward.to_track_quat("-Z", "Y").to_euler()
if abs(forward.z) > 0.99:  # looking straight down: keep +x to the right as in MuJoCo
    cam.rotation_euler = (0, 0, math.radians(c["azimuth"] - 90))
sc.camera = cam

# ---- lights and world: three-point studio rig -------------------------------
world = bpy.data.worlds.new("world")
sc.world = world
world.use_nodes = True
bg = world.node_tree.nodes["Background"]
bg.inputs["Color"].default_value = (1, 1, 1, 1)
bg.inputs["Strength"].default_value = 0.08  # soft ambient only; the film is transparent

d = c["distance"]


def area_light(name, azimuth_offset, elevation, dist, power, size, shadow=True, color=(1, 1, 1)):
    """Area light around the look-at point, relative to the camera direction."""
    a, e = az + math.radians(azimuth_offset), math.radians(elevation)
    light = bpy.data.lights.new(name, "AREA")
    light.shape = "DISK"
    light.size = size
    light.energy = power
    light.color = color
    light.use_shadow = shadow
    obj = bpy.data.objects.new(name, light)
    sc.collection.objects.link(obj)
    # MuJoCo azimuth points from the camera to the target: lights sit on the camera side
    obj.location = lookat - dist * Vector((math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), -math.sin(e)))
    obj.rotation_euler = (lookat - obj.location).to_track_quat("-Z", "Y").to_euler()
    return obj


r = 1.3 * d
top_down = c["elevation"] < -80
area_light("key", -45, 55 if not top_down else 70, r, 35 * r * r, 0.3 * d)
area_light("fill", 60, 20 if not top_down else 60, r, 5 * r * r, 1.2 * d, shadow=False, color=(0.95, 0.97, 1.0))
area_light("rim", 160, 45, r, 25 * r * r, 0.6 * d, shadow=False, color=(1.0, 0.98, 0.95))

# ---- render ------------------------------------------------------------------
sc.render.engine = "CYCLES"
prefs = bpy.context.preferences.addons["cycles"].preferences
for dev_type in ("METAL", "OPTIX", "CUDA"):
    try:
        prefs.compute_device_type = dev_type
        prefs.get_devices()
        if any(dev.type == dev_type for dev in prefs.devices):
            for dev in prefs.devices:
                dev.use = True
            sc.cycles.device = "GPU"
            break
    except TypeError:
        continue
sc.cycles.samples = samples
sc.cycles.use_denoising = True
sc.cycles.transparent_max_bounces = 32
sc.view_settings.view_transform = "AgX"
sc.view_settings.look = "AgX - Medium High Contrast"
sc.view_settings.exposure = -1.0
sc.render.resolution_x, sc.render.resolution_y = width, height
sc.render.resolution_percentage = 100
sc.render.film_transparent = True  # flattened onto white by finish.py
sc.render.image_settings.color_mode = "RGBA"
sc.render.image_settings.file_format = "PNG"
sc.render.filepath = out_file
bpy.ops.render.render(write_still=True)
print("rendered", out_file, "floor" if has_floor else "no floor")
