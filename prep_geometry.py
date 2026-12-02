"""
prep_geometry.py  -  step 0 of the TKA wear pipeline (once per implant)

  python prep_geometry.py <insert.step> <femur.step> <size_tag> [left|right]

Reads the two CAD files exactly as supplied and writes, in ./geometry/ :

  insert_<tag>_meshready.step   insert split into two sweepable volumes:
                                  B = the CAD above the plane z = zc, unchanged
                                      (articular surface, rims, outer wall)
                                  A = the outline at z = zc extruded down to
                                      the backside plane (locking features
                                      filled in)
  femur_<tag>.step              copy of the femoral CAD (not modified)
  size_<tag>.json               every size-dependent number the other
                                scripts need, all derived from the CAD

Needs:  pip install cadquery-ocp numpy scipy
Required CAD frame (see README, "Preparing the CAD"): both parts in mm, X medial-lateral with
X = 0 on the implant mid-plane, Y anterior (+), Z superior (+), femoral component at 0 deg flexion.
The relative Y and Z position of the two parts does not matter: it is computed here.
"""
import sys, os, json, shutil
import numpy as np
from scipy.interpolate import griddata
from OCP.STEPControl import STEPControl_Reader, STEPControl_Writer, STEPControl_AsIs
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakePrism
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.gp import gp_Pnt, gp_Vec
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_REVERSED
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.TopLoc import TopLoc_Location
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface, BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.gp import gp_Pln, gp_Dir
from OCP.GCPnts import GCPnts_UniformAbscissa
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain

ISO_OFFSET_FRACTION = 0.07     # ISO 14243-1: axial force axis 0.07 x width, medial
INITIAL_GAP = 0.05             # mm between the parts before the first step
CUT_MARGIN = 0.2               # mm, cut plane above the highest backside pocket
RIGID_FRACTION_OF_A = 2.0/3.0  # rigid slab = lower 2/3 of volume A (see README)


def load(path):
    r = STEPControl_Reader(); r.ReadFile(path); r.TransferRoots()
    return r.OneShape()

def bbox(s):
    b = Bnd_Box(); BRepBndLib.AddOptimal_s(s, b)
    a, c = b.CornerMin(), b.CornerMax()
    return [a.X(), a.Y(), a.Z(), c.X(), c.Y(), c.Z()]

def volume(s):
    g = GProp_GProps(); BRepGProp.VolumeProperties_s(s, g); return g.Mass()

def faces(s):
    e = TopExp_Explorer(s, TopAbs_FACE); out = []
    while e.More():
        out.append(TopoDS.Face(e.Current())); e.Next()
    return out

def edges(f):
    e = TopExp_Explorer(f, TopAbs_EDGE); out = []
    while e.More():
        out.append(e.Current()); e.Next()
    return out

def face_info(f):
    a = BRepAdaptor_Surface(f)
    g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g)
    nz = []
    for iu in (0.1, 0.3, 0.5, 0.7, 0.9):
        for iv in (0.1, 0.3, 0.5, 0.7, 0.9):
            u = a.FirstUParameter() + iu*(a.LastUParameter() - a.FirstUParameter())
            v = a.FirstVParameter() + iv*(a.LastVParameter() - a.FirstVParameter())
            p = gp_Pnt(); d1 = gp_Vec(); d2 = gp_Vec(); a.D1(u, v, p, d1, d2)
            n = d1.Crossed(d2)
            if n.Magnitude() > 1e-12:
                n.Normalize()
                nz.append(-n.Z() if f.Orientation() == TopAbs_REVERSED else n.Z())
    bb = bbox(f)
    return dict(area=g.Mass(), nz_min=min(nz), nz_max=max(nz), zmin=bb[2], zmax=bb[5])

def triangulate(shape, defl=0.01):
    """nodes of a fine triangulation, per face"""
    BRepMesh_IncrementalMesh(shape, defl, False, 0.05, True)
    out, skipped = [], 0
    for f in faces(shape):
        loc = TopLoc_Location(); t = BRep_Tool.Triangulation_s(f, loc)
        if t is None:
            # sliver faces left by some CAD exporters (e.g. a 0.0002 mm2 face in a Fusion STEP) get no
            # triangulation; they carry no geometry the pipeline needs
            skipped += 1
            continue
        out.append(np.array([[t.Node(k).X(), t.Node(k).Y(), t.Node(k).Z()]
                             for k in range(1, t.NbNodes()+1)]))
    if skipped:
        print('note: %d face(s) could not be triangulated and were skipped (degenerate sliver faces)' % skipped)
    return out

# ---------------------------------------------------------------- insert
def prepare_insert(src, dst):
    s = load(src)
    assert BRepCheck_Analyzer(s).IsValid(), 'insert CAD is not a valid solid'
    bb = bbox(s); zb = bb[2]
    fs = faces(s); info = [face_info(f) for f in fs]
    art = int(np.argmax([d['area'] if d['nz_min'] > 0 else 0 for d in info]))
    A = triangulate(s)[art]                         # articular surface points
    dish = {}
    for side, name in ((-1, 'neg_x'), (1, 'pos_x')):
        P = A[side*A[:, 0] > 2.0]; dish[name] = P[P[:, 2].argmin()].tolist()
    dish_z = min(dish['neg_x'][2], dish['pos_x'][2])
    # highest downward-facing face below the dishes = top of the backside pockets
    pockets = [d['zmax'] for d in info if d['nz_max'] < -0.5 and d['zmax'] < dish_z]
    zc = max(pockets) + CUT_MARGIN
    assert zc < dish_z - 1.0, 'cut plane too close to the articular surface'

    box = BRepPrimAPI_MakeBox(gp_Pnt(bb[0]-5, bb[1]-5, zc),
                              gp_Pnt(bb[3]+5, bb[4]+5, bb[5]+5)).Shape()
    B = BRepAlgoAPI_Common(s, box).Shape()
    u = ShapeUpgrade_UnifySameDomain(B, True, True, False); u.Build(); B = u.Shape()
    fB = faces(B); iB = [face_info(f) for f in fB]
    bot = [i for i, d in enumerate(iB) if abs(d['zmax']-zc) < 1e-6 and abs(d['zmin']-zc) < 1e-6]
    assert len(bot) == 1, 'cut face is not a single face'
    Aprism = BRepPrimAPI_MakePrism(fB[bot[0]], gp_Vec(0, 0, zb-zc)).Shape()
    assert BRepCheck_Analyzer(B).IsValid() and BRepCheck_Analyzer(Aprism).IsValid()

    # sweepability check of B: every face is the cut face, a vertical wall that
    # touches the cut face, or an upward-facing top face
    be = edges(fB[bot[0]])
    n_wall = n_top = 0; steep = 1.0
    for i, (f, d) in enumerate(zip(fB, iB)):
        if i == bot[0]:
            continue
        vertical = abs(d['nz_min']) < 0.02 and abs(d['nz_max']) < 0.02
        touches = any(any(e.IsSame(b) for b in be) for e in edges(f))
        if vertical and touches:
            n_wall += 1
        elif d['nz_min'] > 1e-3:
            n_top += 1; steep = min(steep, d['nz_min'])
        else:
            raise RuntimeError('face %d of volume B blocks a Z sweep: %s' % (i, d))

    comp = TopoDS_Compound(); bd = BRep_Builder(); bd.MakeCompound(comp)
    bd.Add(comp, Aprism); bd.Add(comp, B)
    w = STEPControl_Writer(); w.Transfer(comp, STEPControl_AsIs); w.Write(dst)
    return dict(bbox=bb, z_bottom=zb, z_cut=zc, dish_low=dish,
                articular_area=info[art]['area'],
                volume_cad=volume(s), volume_meshready=volume(Aprism)+volume(B),
                n_wall_faces=n_wall, n_top_faces=n_top, steepest_top_nz=steep), A

# ----------------------------------------------------------------- femur
def fit_circle(y, z):
    M = np.c_[2*y, 2*z, np.ones(len(y))]
    c = np.linalg.lstsq(M, y*y+z*z, rcond=None)[0]
    return c[0], c[1], float(np.sqrt(c[2]+c[0]**2+c[1]**2))

def condyle_profile(F, x0, w=1.0):
    """outer sagittal outline of one condyle, ordered from anterior to posterior"""
    S = F[np.abs(F[:, 0]-x0) < w][:, 1:]
    c0 = np.array([np.median(S[:, 0]), S[:, 1].min() + 0.45*(S[:, 1].max()-S[:, 1].min())])
    d = S-c0; ang = np.degrees(np.arctan2(-d[:, 0], -d[:, 1])); r = np.hypot(d[:, 0], d[:, 1])
    out = []
    for a in np.arange(-60, 150, 1.0):
        m = np.abs(ang-a) < 0.75
        if m.any():
            out.append(S[np.where(m)[0][r[m].argmax()]])
    return np.array(out)

def section_points(shape, x0, step=0.05):
    """points every `step` mm along the exact CAD section of the shape with the plane X = x0"""
    sec = BRepAlgoAPI_Section(shape, gp_Pln(gp_Pnt(x0, 0, 0), gp_Dir(1, 0, 0))); sec.Build()
    ex = TopExp_Explorer(sec.Shape(), TopAbs_EDGE); P = []
    while ex.More():
        c = BRepAdaptor_Curve(TopoDS.Edge(ex.Current()))
        u = GCPnts_UniformAbscissa(c, step)
        if u.IsDone():
            for i in range(1, u.NbPoints()+1):
                p = c.Value(u.Parameter(i)); P.append((x0, p.Y(), p.Z()))
        ex.Next()
    return np.array(P)

def flexion_axis(F, xc, lo=30.0, hi=60.0, shape=None):
    """centre of the condyle arc whose outward normals point 30..60 deg behind
    straight-down, i.e. the arc in contact between 30 and 60 deg of flexion;
    mean of the two condyles (interpretation of the ISO 14243-1 construction).
    With `shape`, the profile is taken from the exact CAD section at X = +-xc (dense and exact);
    the tessellation nodes F alone can be too sparse on large femoral components, which moved
    the fitted centre by about 4 mm on a size H femur."""
    res = []
    for s in (-1, 1):
        P = condyle_profile(section_points(shape, s*xc) if shape is not None else F, s*xc)
        t = np.gradient(P, axis=0); ker = np.ones(5)/5
        ty = np.convolve(t[:, 0], ker, 'same'); tz = np.convolve(t[:, 1], ker, 'same')
        n = np.c_[tz, -ty]; n *= np.sign(((P-P.mean(0))*n).sum(1))[:, None]
        na = np.degrees(np.arctan2(-n[:, 0], -n[:, 1]))
        m = (na >= lo) & (na <= hi)
        res.append(fit_circle(P[m, 0], P[m, 1]))
    return res

def prepare_femur(src, ins, A):
    s = load(src)
    assert BRepCheck_Analyzer(s).IsValid(), 'femoral CAD is not a valid solid'
    F = np.vstack(triangulate(s, 0.02))
    low = {}
    for side, name in ((-1, 'neg_x'), (1, 'pos_x')):
        P = F[side*F[:, 0] > 4.0]; low[name] = P[P[:, 2].argmin()].tolist()
    xc = 0.5*(abs(low['neg_x'][0]) + abs(low['pos_x'][0]))
    ax = flexion_axis(F, xc, shape=s)
    ay = float(np.mean([a[0] for a in ax])); az = float(np.mean([a[1] for a in ax]))
    # 0 deg position: condyle low points over the dish low points, then lower
    # the femur until first contact (computed on a 0.25 mm grid)
    dy = 0.5*(ins['dish_low']['neg_x'][1]+ins['dish_low']['pos_x'][1]) \
        - 0.5*(low['neg_x'][1]+low['pos_x'][1])
    h = 0.25; env = {}
    for x, y, z in F:
        k = (round(x/h), round(y/h))
        if k not in env or z < env[k]:
            env[k] = z
    K = np.array([(kx*h, ky*h, z) for (kx, ky), z in env.items()])
    bb = ins['bbox']
    gx, gy = np.meshgrid(np.arange(bb[0], bb[3], h), np.arange(bb[1], bb[4], h))
    zi = griddata(A[:, :2], A[:, 2], (gx, gy), method='linear')
    zf = griddata(np.c_[K[:, 0], K[:, 1]+dy], K[:, 2], (gx, gy), method='linear')
    dz = float(-np.nanmin(zf-zi))
    return dict(bbox=bbox(s), volume_cad=volume(s), condyle_low=low,
                condyle_spacing_half=xc,
                flexion_axis_cad=dict(y=ay, z=az, per_condyle=[list(a) for a in ax]),
                shift=[0.0, float(dy), dz+INITIAL_GAP], dz_first_contact=dz)

# ------------------------------------------------------------------ main
if __name__ == '__main__':
    ins_src, fem_src, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    side = sys.argv[4].lower() if len(sys.argv) > 4 else 'left'
    os.makedirs('geometry', exist_ok=True)
    ins, A = prepare_insert(ins_src, 'geometry/insert_%s_meshready.step' % tag)
    fem = prepare_femur(fem_src, ins, A)
    shutil.copyfile(fem_src, 'geometry/femur_%s.step' % tag)

    width = ins['bbox'][3]-ins['bbox'][0]
    # Y anterior, Z up  =>  +X is the patient's right  =>  medial is +X on a left knee
    medial = 1.0 if side == 'left' else -1.0
    dish_y = 0.5*(ins['dish_low']['neg_x'][1]+ins['dish_low']['pos_x'][1])
    zb, zc = ins['z_bottom'], ins['z_cut']
    cfg = dict(
        size_tag=tag, side=side, units='mm, N, MPa',
        insert=ins, femur=fem,
        insert_width_ml=width,
        medial_sign_x=medial,
        load_offset_x=medial*ISO_OFFSET_FRACTION*width,
        rp_poly=[medial*ISO_OFFSET_FRACTION*width, dish_y, zb-0.5],
        rp_fem=[0.0, fem['flexion_axis_cad']['y']+fem['shift'][1],
                fem['flexion_axis_cad']['z']+fem['shift'][2]],
        rigid_top_z=zb+RIGID_FRACTION_OF_A*(zc-zb),
        initial_gap=INITIAL_GAP)
    with open('geometry/size_%s.json' % tag, 'w') as f:
        json.dump(cfg, f, indent=1)
    print(json.dumps(cfg, indent=1))
