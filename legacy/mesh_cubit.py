#!python
"""
mesh_cubit.py  -  step 1b: tri surface mesh of the femur (and a reference hex mesh of the insert)
Coreform Cubit 2026.8.  Run it from the project folder, either
    Tools > Play Journal File...  (choose this file), or
    coreform_cubit -nographics -batch mesh_cubit.py
Reads   geometry/insert_<TAG>_meshready.step , geometry/femur_<TAG>.step
Writes  mesh/femur_<TAG>.inp  (used by build_model.py)
        mesh/insert_<TAG>_cubit.inp  (reference only; the insert mesh used is the one from make_mesh.py)
"""
import os
import cubit

# ----------------------------------------------------------------- settings
WORKDIR = os.getcwd()        # set an absolute path here if Cubit starts elsewhere
TAG = '020'
INSERT_SIZE = 0.60           # mm, in-plane element size of the insert. Keep this
                             # ABSOLUTE size the same for every implant size.
N_LAYERS_A = 3               # layers in the lower (filled, prismatic) volume
N_LAYERS_B = 6               # layers between the cut plane and the articular surface
FEMUR_SIZE = 0.60            # mm, femoral surface triangles
# ---------------------------------------------------------------------------

GEO = os.path.join(WORKDIR, 'geometry').replace('\\', '/')
OUT = os.path.join(WORKDIR, 'mesh').replace('\\', '/')
if not os.path.isdir(OUT):
    os.makedirs(OUT)


def run(command):
    before = cubit.get_error_count()
    cubit.cmd(command)
    if cubit.get_error_count() > before:
        raise RuntimeError('Cubit command failed: ' + command)


def ids(entity, selector):
    return list(cubit.parse_cubit_list(entity, selector))


def box(entity, i):
    # (xmin, xmax, xrange, ymin, ymax, yrange, zmin, zmax, zrange, diagonal)
    return cubit.get_bounding_box(entity, i)


def joined(id_list):
    return ' '.join(str(i) for i in id_list)


# =========================================================== 1. insert (hex)
run('reset')
run('import step "%s/insert_%s_meshready.step" heal' % (GEO, TAG))
vols = ids('volume', 'all')
if len(vols) != 2:
    raise RuntimeError('expected 2 volumes in the mesh-ready insert, got %d' % len(vols))
vols.sort(key=lambda v: box('volume', v)[7])          # sort by zmax
vol_a, vol_b = vols                                   # A = lower prism, B = top
z_bot = box('volume', vol_a)[6]
z_cut = box('volume', vol_a)[7]
tol = 1.0e-4

run('imprint volume all')
run('merge volume all')

# --- classify the surfaces
def flat_at(surface, z):
    b = box('surface', surface)
    return abs(b[6] - z) < tol and abs(b[7] - z) < tol

surf_a = ids('surface', 'in volume %d' % vol_a)
surf_b = ids('surface', 'in volume %d' % vol_b)
bottom = [s for s in surf_a if flat_at(s, z_bot)]
cut = [s for s in surf_b if flat_at(s, z_cut)]
if len(bottom) != 1 or len(cut) != 1:
    raise RuntimeError('could not identify the bottom / cut surfaces')
bottom, cut = bottom[0], cut[0]
if cut not in surf_a:
    raise RuntimeError('volumes A and B did not merge on the cut plane')

walls_b, top_b = [], []
for s in surf_b:
    if s == cut:
        continue
    b = box('surface', s)
    nz = cubit.get_surface_normal(s)[2]
    if abs(b[6] - z_cut) < tol and abs(nz) < 0.02:
        walls_b.append(s)          # vertical wall standing on the cut plane
    else:
        top_b.append(s)            # articular surface, rims, chamfers
print('insert: %d wall surfaces, %d top surfaces in volume B' % (len(walls_b), len(top_b)))

# --- one target surface for the sweep: composite of every top surface
if len(top_b) > 1:
    run('composite create surface %s' % joined(top_b))
surf_b = ids('surface', 'in volume %d' % vol_b)
top = [s for s in surf_b if s != cut and s not in walls_b]
if len(top) != 1:
    raise RuntimeError('top of volume B is not a single surface after compositing: %s' % top)
top = top[0]

# --- layer counts on the vertical curves
def vertical_curves(volume):
    out = []
    for c in ids('curve', 'in volume %d' % volume):
        b = box('curve', c)
        if b[2] < tol and b[5] < tol and b[8] > 10 * tol:
            out.append(c)
    return out

run('curve %s interval %d' % (joined(vertical_curves(vol_a)), N_LAYERS_A))
run('curve %s interval %d' % (joined(vertical_curves(vol_b)), N_LAYERS_B))

# --- mesh: pave the flat bottom, sweep A up to the cut plane, then B up to the top
run('surface %d size %g' % (bottom, INSERT_SIZE))
run('surface %d scheme pave' % bottom)
run('mesh surface %d' % bottom)
run('volume %d scheme sweep source surface %d target surface %d' % (vol_a, bottom, cut))
run('mesh volume %d' % vol_a)
run('volume %d scheme sweep source surface %d target surface %d' % (vol_b, cut, top))
run('mesh volume %d' % vol_b)

n_hex = cubit.get_hex_count()
if n_hex == 0:
    raise RuntimeError('the insert was not meshed')
print('insert: %d hexes, %d nodes' % (n_hex, cubit.get_node_count()))

run('block 1 add volume %d %d' % (vol_a, vol_b))
run('block 1 element type hex8')
run('block 1 name "INSERT"')
run('nodeset 1 add surface %d' % top)
run('nodeset 1 name "POLYWEAR"')
run('nodeset 2 add surface %d' % bottom)
run('nodeset 2 name "POLYBOTTOM"')
run('sideset 1 add surface %d' % top)
run('sideset 1 name "INSART"')
# written as *_cubit.inp so it never overwrites the mesh from make_mesh.py,
# which is the one build_model.py uses (mesh/insert_<TAG>.inp)
run('export abaqus "%s/insert_%s_cubit.inp" overwrite' % (OUT, TAG))
cubit.cmd('save cub5 "%s/insert_%s_cubit.cub5" overwrite' % (OUT, TAG))
cubit.cmd('quality volume all scaled jacobian global')      # printed in the log

# ===================================================== 2. femur (rigid surface)
run('reset')
run('import step "%s/femur_%s.step" heal' % (GEO, TAG))
run('surface all size %g' % FEMUR_SIZE)
run('surface all scheme trimesh')
run('mesh surface all')
n_tri = cubit.get_tri_count()
if n_tri == 0:
    raise RuntimeError('the femur was not meshed')
print('femur: %d triangles' % n_tri)
run('block 1 add surface all')
run('block 1 element type trishell3')
run('block 1 name "FEMUR"')
run('export abaqus "%s/femur_%s.inp" overwrite' % (OUT, TAG))
cubit.cmd('save cub5 "%s/femur_%s.cub5" overwrite' % (OUT, TAG))

print('mesh_cubit.py finished: files are in ' + OUT)
