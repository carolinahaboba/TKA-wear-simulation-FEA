"""
make_mesh.py  -  step 1: both meshes of the model, generated without Cubit
                 (hex mesh of the insert, triangle surface mesh of the femoral component)

    python make_mesh.py <insert.step> <size_tag>          production mesh
    python make_mesh.py <insert.step> <size_tag> quick    coarse insert mesh for fast test runs

Needs geometry/size_<tag>.json and geometry/femur_<tag>.step (both from prep_geometry.py) and:
    pip install cadquery-ocp numpy shapely gmsh
Writes mesh/insert_<tag>.inp (or insert_<tag>_quick.inp), mesh/femur_<tag>.inp and a quality report.
The femur mesh is the same in both modes; it is not rebuilt if mesh/femur_<tag>.inp already exists
(delete the file to force a new one).

Insert method

  1. The outline of the insert (it has vertical walls) is taken from the CAD at the cut plane.
  2. A square grid of pitch H, symmetric about X = 0, fills the outline up to about one
     element from the wall. Everything inside is perfectly regular, rows along X and Y.
  3. One ring of elements joins the grid to the outline; only that ring is irregular.
  4. Every node becomes a vertical column from the flat backside up to the CAD top surface.
     The top node of each column is placed on the CAD surface by intersecting a vertical
     line with the original solid, so the articular geometry is exact at every node.
  5. Layers: N_A uniform layers up to the cut plane, N_B uniform layers above it.
"""
import sys, os, json
import numpy as np
from shapely.geometry import Polygon, Point, LinearRing
from shapely import contains_xy
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepTools import BRepTools_WireExplorer, BRepTools
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GCPnts import GCPnts_QuasiUniformAbscissa
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
from OCP.TopoDS import TopoDS
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.gp import gp_Pnt, gp_Lin, gp_Dir
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector

H = 0.60          # mm, grid pitch. Keep the same absolute value for every implant size.
N_A = 3           # layers below the cut plane
N_B = 6           # layers above the cut plane
FEMUR_SIZE = 0.60 # mm, femoral surface triangles. Same value for every implant size.
GAP_MIN = 0.55    # grid nodes stay at least GAP_MIN*H from the wall
SMOOTH_ITERS = 60


def load(path):
    r = STEPControl_Reader(); r.ReadFile(path); r.TransferRoots(); return r.OneShape()


def zrange(s):
    b = Bnd_Box(); BRepBndLib.AddOptimal_s(s, b); return b.CornerMin().Z(), b.CornerMax().Z(), b


def outline_at(solid, zc, step=0.02):
    """outer boundary of the horizontal section at z = zc, as a closed polyline (CCW)"""
    _, _, b = zrange(solid)
    lo, hi = b.CornerMin(), b.CornerMax()
    box = BRepPrimAPI_MakeBox(gp_Pnt(lo.X()-5, lo.Y()-5, zc), gp_Pnt(hi.X()+5, hi.Y()+5, hi.Z()+5)).Shape()
    B = BRepAlgoAPI_Common(solid, box).Shape()
    face = None
    e = TopExp_Explorer(B, TopAbs_FACE)
    while e.More():
        f = TopoDS.Face(e.Current()); z0, z1, _ = zrange(f)
        if abs(z0-zc) < 1e-6 and abs(z1-zc) < 1e-6:
            face = f
        e.Next()
    if face is None:
        raise SystemExit('no flat section found at the cut plane')
    wire = BRepTools.OuterWire_s(face)
    pts = []; corners = []
    we = BRepTools_WireExplorer(wire, face)
    while we.More():
        edge = we.Current(); c = BRepAdaptor_Curve(edge)
        disc = GCPnts_QuasiUniformAbscissa(c, 400)
        seg = np.array([[c.Value(disc.Parameter(i)).X(), c.Value(disc.Parameter(i)).Y()]
                        for i in range(1, disc.NbPoints()+1)])
        if edge.Orientation() == TopAbs_REVERSED:
            seg = seg[::-1]
        pts.append(seg[:-1]); corners.append(seg[0])
        we.Next()
    P = np.vstack(pts)
    ring = LinearRing(P)
    if not ring.is_ccw:
        P = P[::-1]
    # resample at uniform arc length
    ring = LinearRing(P); n = int(ring.length/step)
    R = np.array([ring.interpolate(i*ring.length/n).coords[0] for i in range(n)])
    return R, np.array(corners)


class TopSurface:
    def __init__(self, solid):
        self.it = IntCurvesFace_ShapeIntersector(); self.it.Load(solid, 1e-6)

    def z(self, x, y):
        # a vertical ray that runs exactly through a CAD edge can make OCC throw
        # (seen on one insert); retry with offsets of 1e-5 mm, far below any mesh size
        for dx, dy in ((0, 0), (1e-5, 0), (0, 1e-5), (-1e-5, 1e-5)):
            try:
                self.it.Perform(gp_Lin(gp_Pnt(float(x)+dx, float(y)+dy, 0.0), gp_Dir(0, 0, 1)), -1e3, 1e3)
                break
            except Exception:
                continue
        else:
            return None
        if self.it.NbPnt() == 0:
            return None
        return max(self.it.Pnt(i).Z() for i in range(1, self.it.NbPnt()+1))


# ------------------------------------------------------------------ 2D mesh
def quad_quality(P, Q):
    """minimum over the four corners of sin(corner angle), negative if inverted"""
    X = P[Q]; q = np.full(len(Q), 9.0)
    for k in range(4):
        u = X[:, (k+1) % 4]-X[:, k]; w = X[:, (k-1) % 4]-X[:, k]
        c = (u[:, 0]*w[:, 1]-u[:, 1]*w[:, 0])/(np.linalg.norm(u, axis=1)*np.linalg.norm(w, axis=1)+1e-30)
        q = np.minimum(q, c)
    return q


def footprint_mesh(R, h=H, gap_min=GAP_MIN, y_anchor=0.0):
    poly = Polygon(R); ring = LinearRing(R); L = ring.length
    x0, y0, x1, y1 = poly.bounds
    ni = int(np.ceil(max(abs(x0), abs(x1))/h))+1
    j0 = int(np.floor((y0-y_anchor)/h))-1; j1 = int(np.ceil((y1-y_anchor)/h))+1
    I = np.arange(-ni, ni+1); J = np.arange(j0, j1+1)
    GX, GY = np.meshgrid(I*h, y_anchor+J*h, indexing='ij')
    inside = contains_xy(poly, GX, GY)
    ok = np.zeros_like(inside)
    for a, b in zip(*np.where(inside)):
        ok[a, b] = ring.distance(Point(GX[a, b], GY[a, b])) >= gap_min*h
    cell = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]

    # remove teeth (cells with 3 or 4 free sides) and corner-only connections
    changed = True
    while changed:
        changed = False
        c = np.pad(cell, 1)
        nb = c[:-2, 1:-1].astype(int)+c[2:, 1:-1]+c[1:-1, :-2]+c[1:-1, 2:]
        kill = cell & (nb <= 1)
        if kill.any():
            cell &= ~kill; changed = True; continue
        c = np.pad(cell, 1)
        for a, b in zip(*np.where(cell)):
            A, Bq = a+1, b+1
            for da, db in ((1, 1), (1, -1)):
                if c[A+da, Bq+db] and not c[A+da, Bq] and not c[A, Bq+db]:
                    cell[a, b] = False; changed = True
                    break
            if changed:
                break
    # largest connected block
    lab = -np.ones(cell.shape, int); n = 0
    for a, b in zip(*np.where(cell)):
        if lab[a, b] >= 0:
            continue
        st = [(a, b)]; lab[a, b] = n
        while st:
            u, v = st.pop()
            for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                p, q = u+du, v+dv
                if 0 <= p < cell.shape[0] and 0 <= q < cell.shape[1] and cell[p, q] and lab[p, q] < 0:
                    lab[p, q] = n; st.append((p, q))
        n += 1
    cell = lab == np.bincount(lab[lab >= 0]).argmax()

    nid = -np.ones(GX.shape, int); P = []; Q = []
    def node(a, b):
        if nid[a, b] < 0:
            nid[a, b] = len(P); P.append((GX[a, b], GY[a, b]))
        return nid[a, b]
    for a, b in zip(*np.where(cell)):
        Q.append([node(a, b), node(a+1, b), node(a+1, b+1), node(a, b+1)])
    n_grid_nodes = len(P); n_grid_quads = len(Q)

    # ordered staircase boundary (grid region on the left of each directed edge)
    nxt = {}
    for q in Q:
        for k in range(4):
            nxt.setdefault((q[k], q[(k+1) % 4]), 0)
    und = {}
    for (a, b) in nxt:
        und[(min(a, b), max(a, b))] = und.get((min(a, b), max(a, b)), 0)+1
    succ = {a: b for (a, b) in nxt if und[(min(a, b), max(a, b))] == 1}
    start = next(iter(succ)); loop = [start]
    while succ[loop[-1]] != start:
        loop.append(succ[loop[-1]])
    if len(loop) != len(succ):
        raise SystemExit('grid boundary is not a single loop')
    loop = np.array(loop); Pn = np.array(P)

    # partner of each staircase node on the outline: nearest point, then made monotonic and relaxed
    sarc = np.array([ring.project(Point(*Pn[i])) for i in loop])
    k0 = int(np.argmin(sarc)); loop = np.roll(loop, -k0); sarc = np.roll(sarc, -k0)
    sarc = np.unwrap(sarc, period=L)
    m = len(loop)
    for _ in range(200):
        prev = np.roll(sarc, 1); prev[0] -= L; nx = np.roll(sarc, -1); nx[-1] += L
        near = np.array([ring.project(Point(*Pn[i])) for i in loop]) if _ == 0 else near
        tgt = near + np.round((sarc-near)/L)*L
        sarc = 0.5*sarc + 0.25*(prev+nx)
        sarc = 0.7*sarc + 0.3*tgt
        d = np.diff(np.r_[sarc, sarc[0]+L])
        if d.min() > 0.25*h:
            pass
    d = np.diff(np.r_[sarc, sarc[0]+L])
    if d.min() <= 0:
        raise SystemExit('outline partners are not in order')
    out_ids = np.arange(len(P), len(P)+m)
    for sv in sarc:
        P.append(ring.interpolate(sv % L).coords[0])
    for k in range(m):
        k2 = (k+1) % m
        Q.append([loop[k2], loop[k], out_ids[k], out_ids[k2]])
    P = np.array(P); Q = np.array(Q)
    if quad_quality(P, Q[:n_grid_quads]).min() < 0.99:
        raise SystemExit('grid cells are not square')
    return P, Q, dict(loop=loop, out_ids=out_ids, sarc=sarc, ring=ring, L=L,
                      n_grid_nodes=n_grid_nodes, n_grid_quads=n_grid_quads)


def smooth(P, Q, info, free_rings=3, iters=SMOOTH_ITERS, keep=None):
    """Smooth the outline nodes (they slide along the outline) and the first rings of grid
    nodes next to it. A move is accepted only if it does not make the worst adjacent
    element worse, unless that element is already good. Nodes flagged in keep never move."""
    P = P.copy(); ring = info['ring']; L = info['L']
    n = len(P)
    nbr = [set() for _ in range(n)]; inc = [[] for _ in range(n)]
    for e, q in enumerate(Q):
        for k in range(4):
            nbr[q[k]].add(q[(k+1) % 4]); nbr[q[k]].add(q[(k-1) % 4]); inc[q[k]].append(e)
    is_out = np.zeros(n, bool); is_out[info['out_ids']] = True
    level = np.full(n, 99); level[info['out_ids']] = 0
    front = list(info['out_ids'])
    for lv in range(1, free_rings+1):
        new = []
        for i in front:
            for j in nbr[i]:
                if level[j] == 99:
                    level[j] = lv; new.append(j)
        front = new
    free = np.where(level <= free_rings)[0]
    if keep is not None:
        free = free[~keep[free]]
    nb = [np.array(sorted(s)) for s in nbr]

    def local_q(i):
        return quad_quality(P, Q[inc[i]]).min()
    for it in range(iters):
        moved = 0
        for i in free:
            old = P[i].copy(); q0 = local_q(i)
            c = P[nb[i]].mean(0)
            if is_out[i]:
                on = nb[i][is_out[nb[i]]]                    # slide: mean of the two outline neighbours
                c = 0.5*(P[on].mean(0)+old) if len(on) == 2 else old
                c = np.array(ring.interpolate(ring.project(Point(*c))).coords[0])
            P[i] = old + 0.6*(c-old)
            q1 = local_q(i)
            if q1 < q0 and q1 < 0.80:
                P[i] = old
            else:
                moved += 1
        if moved == 0:
            break
    return P, level


# ------------------------------------------------------------------ 3D mesh
def build_hexes(P, Q, info, top, zb, zc, n_a=N_A, n_b=N_B):
    n2 = len(P)
    inward = {}
    for k, o in enumerate(info['out_ids']):
        inward[o] = P[info['loop'][k]]
    zt = np.zeros(n2); nudge_max = 0.0
    for i in range(n2):
        x, y = P[i]
        z = None
        if i in inward:                               # wall node: look just inside the wall
            d = inward[i]-P[i]; d = d/np.linalg.norm(d)
            for eps in (2e-3, 0.01, 0.03, 0.06, 0.1, 0.2):
                z = top.z(*(P[i]+eps*d))
                if z is not None and z > zc:
                    break
            nudge_max = max(nudge_max, eps)
        else:
            z = top.z(x, y)
        if z is None or z <= zc:
            raise SystemExit('no CAD top surface above node (%.3f, %.3f)' % (x, y))
        zt[i] = z
    info['wall_nudge_max'] = nudge_max
    nl = n_a+n_b+1
    X = np.zeros((nl, n2, 3))
    for k in range(nl):
        X[k, :, :2] = P
        X[k, :, 2] = zb+(zc-zb)*k/n_a if k <= n_a else zc+(zt-zc)*(k-n_a)/float(n_b)
    X = X.reshape(-1, 3)
    Hx = np.vstack([np.hstack([Q+k*n2, Q+(k+1)*n2]) for k in range(nl-1)])
    return X, Hx, zt


def hex_quality(X, Hx):
    P = X[Hx]
    C = [(0, 1, 3, 4), (1, 2, 0, 5), (2, 3, 1, 6), (3, 0, 2, 7), (4, 7, 5, 0), (5, 4, 6, 1), (6, 5, 7, 2), (7, 6, 4, 3)]
    sj = np.full(len(Hx), 9.0)
    for c, a, b, d in C:
        e1 = P[:, a]-P[:, c]; e2 = P[:, b]-P[:, c]; e3 = P[:, d]-P[:, c]
        j = np.einsum('ij,ij->i', np.cross(e1, e2), e3) / \
            (np.linalg.norm(e1, axis=1)*np.linalg.norm(e2, axis=1)*np.linalg.norm(e3, axis=1))
        sj = np.minimum(sj, j)
    E = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
    L = np.stack([np.linalg.norm(P[:, a]-P[:, b], axis=1) for a, b in E], 1)
    return sj, L.max(1)/L.min(1)


def write_inp(path, X, Hx, tag):
    with open(path, 'w') as f:
        f.write('*HEADING\ninsert %s, hex mesh from make_mesh.py (mm)\n*NODE\n' % tag)
        f.write(''.join('%d, %.9g, %.9g, %.9g\n' % (i+1, x[0], x[1], x[2]) for i, x in enumerate(X)))
        f.write('*ELEMENT, TYPE=C3D8R, ELSET=INSERT\n')
        f.write(''.join('%d, ' % (i+1) + ', '.join(str(n+1) for n in h) + '\n' for i, h in enumerate(Hx)))


def _tri_quality(X, T):
    P = X[T]
    L2 = sum(((P[:, a]-P[:, b])**2).sum(1) for a, b in ((0, 1), (1, 2), (2, 0)))
    n = np.cross(P[:, 1]-P[:, 0], P[:, 2]-P[:, 0])
    return 2*np.sqrt(3)*np.linalg.norm(n, axis=1)/(L2+1e-300), n          # 1 = equilateral


def clean_tris(X, T, short, q_min=0.3):
    """Remove the thin triangles that tiny CAD edges leave in the surface mesh:
    1. edges shorter than `short` are collapsed to their midpoint,
    2. remaining flat (cap) triangles are fixed by flipping their longest edge.
    X (n,3) coordinates, T (m,3) 0-based triangles. Returns X, T, counts."""
    X = X.copy(); n_col = n_flip = 0
    for _ in range(50):
        E = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); E = np.unique(np.sort(E, axis=1), axis=0)
        L = np.linalg.norm(X[E[:, 0]]-X[E[:, 1]], axis=1)
        idx = np.where(L < short)[0]
        if len(idx) == 0:
            break
        rep = np.arange(len(X)); busy = np.zeros(len(X), bool)
        for k in idx[np.argsort(L[idx])]:
            a, b = E[k]
            if busy[a] or busy[b]:
                continue
            busy[a] = busy[b] = True; X[a] = 0.5*(X[a]+X[b]); rep[b] = a; n_col += 1
        T = rep[T]
        T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])]
    for _ in range(10):
        q, nrm = _tri_quality(X, T)
        bad = np.where(q < q_min)[0]
        if len(bad) == 0:
            break
        edge = {}
        for i, t in enumerate(T):
            for k in range(3):
                edge[(t[k], t[(k+1) % 3])] = (i, t[(k+2) % 3])
        done = set(); flipped = 0
        for i in bad:
            if i in done:
                continue
            t = T[i]; P = X[t]
            k = int(np.argmax([np.linalg.norm(P[(j+1) % 3]-P[j]) for j in range(3)]))
            a, b, c = t[k], t[(k+1) % 3], t[(k+2) % 3]
            if (b, a) not in edge:
                continue
            j, d = edge[(b, a)]
            if j in done or d == c:
                continue
            new = np.array([[c, a, d], [c, d, b]])
            qn, nn = _tri_quality(X, new)
            # accept only if it improves the worse triangle and keeps the surface orientation
            ref = nrm[j]/(np.linalg.norm(nrm[j])+1e-300)
            if qn.min() > q[i]+0.05 and qn.min() > 0.1 and (nn @ ref > 0).all():
                T[i], T[j] = new[0], new[1]; done.update((i, j)); flipped += 1
        n_flip += flipped
        if flipped == 0:
            break
    used = np.unique(T); remap = -np.ones(len(X), int); remap[used] = np.arange(len(used))
    return X[used], remap[T], n_col, n_flip


def mesh_femur(step_path, out, size=FEMUR_SIZE):
    """triangle surface mesh of the femoral component (closed shell), written as an Abaqus file"""
    import gmsh
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0)
    try:
        gmsh.model.occ.importShapes(step_path); gmsh.model.occ.synchronize()
        gmsh.option.setNumber('Mesh.MeshSizeMin', size); gmsh.option.setNumber('Mesh.MeshSizeMax', size)
        gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)
        gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 0)
        gmsh.option.setNumber('Mesh.Algorithm', 6)            # frontal-Delaunay: even triangles
        gmsh.model.mesh.generate(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        X = dict(zip(tags.astype(int), xyz.reshape(-1, 3)))
        T = []
        for et, _, conn in zip(*gmsh.model.mesh.getElements(2)):
            if et != 2:
                raise SystemExit('femur mesh contains elements that are not 3-node triangles')
            T.append(conn.reshape(-1, 3).astype(int))
        T = np.vstack(T)
    finally:
        gmsh.finalize()
    used = np.unique(T); remap = -np.ones(int(T.max())+1, int); remap[used] = np.arange(len(used))
    Xa = np.array([X[o] for o in used]); T = remap[T]
    Xa, T, n_col, n_flip = clean_tris(Xa, T, short=0.25*size)
    with open(out, 'w') as f:
        f.write('*HEADING\nfemoral component, triangle surface mesh from make_mesh.py (mm)\n*NODE\n')
        f.write(''.join('%d, %.9g, %.9g, %.9g\n' % (i+1, x[0], x[1], x[2]) for i, x in enumerate(Xa)))
        f.write('*ELEMENT, TYPE=S3, ELSET=FEMUR\n')
        f.write(''.join('%d, %d, %d, %d\n' % (i+1, t[0]+1, t[1]+1, t[2]+1) for i, t in enumerate(T)))
    # checks: closed shell, triangle shape
    P = Xa[T]
    e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    _, cnt = np.unique(e, axis=0, return_counts=True)
    L = np.stack([np.linalg.norm(P[:, a]-P[:, b], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))], 1)
    q, _ = _tri_quality(Xa, T)
    print('femur: %d nodes, %d triangles (%d short edges collapsed, %d edges flipped)' % (len(Xa), len(T), n_col, n_flip))
    print('femur: edges not shared by exactly two triangles: %d (must be 0)' % int((cnt != 2).sum()))
    print('femur: edge length mean %.2f mm (min %.2f, max %.2f); triangle quality min %.2f, below 0.3: %d'
          % (L.mean(), L.min(), L.max(), q.min(), int((q < 0.3).sum())))


def make(step_path, tag, h=H, n_a=N_A, n_b=N_B, name=None):
    cfg = json.load(open('geometry/size_%s.json' % tag))
    zb, zc = cfg['insert']['z_bottom'], cfg['insert']['z_cut']
    solid = load(step_path)
    R, _ = outline_at(solid, zc)
    P0, Q, info = footprint_mesh(R, h=h, y_anchor=0.0)
    P, level = smooth(P0, Q, info, free_rings=2, iters=200)
    X, Hx, zt = build_hexes(P, Q, info, TopSurface(solid), zb, zc, n_a, n_b)
    os.makedirs('mesh', exist_ok=True)
    out = 'mesh/insert_%s%s.inp' % (tag, '_'+name if name else '')
    write_inp(out, X, Hx, tag)
    return dict(P=P, P0=P0, Q=Q, X=X, Hx=Hx, zt=zt, info=info, R=R, cfg=cfg, out=out)


if __name__ == '__main__':
    # python make_mesh.py insert.step 020            production mesh (0.6 mm, 3 + 6 layers)
    # python make_mesh.py insert.step 020 quick      coarse test mesh (1.0 mm, 3 + 4 layers)
    # python make_mesh.py insert.step 020 h=0.45           other element size, written as insert_020_h045.inp
    #                                      (optional: nb=8 layers above the cut plane, na=4 below; femur=0.4
    #                                       writes femur_020_s040.inp with 0.4 mm triangles)
    kv = dict(a.split('=', 1) for a in sys.argv[3:] if '=' in a)
    quick = 'quick' in sys.argv[3:]
    if 'femur' in kv and not quick and not ({'h', 'nb', 'na'} & set(kv)):
        # femur only: the insert mesh is left untouched
        fem_out = 'mesh/femur_%s_s%03d.inp' % (sys.argv[2], round(100*float(kv['femur'])))
        os.makedirs('mesh', exist_ok=True)
        mesh_femur('geometry/femur_%s.step' % sys.argv[2], fem_out, size=float(kv['femur'])); print('written ' + fem_out)
        sys.exit(0)
    if quick:
        m = make(sys.argv[1], sys.argv[2], h=1.0, n_b=4, name='quick')
    elif 'h' in kv or 'nb' in kv or 'na' in kv:
        hh = float(kv.get('h', H)); nb = int(kv.get('nb', N_B)); na = int(kv.get('na', N_A))
        nm = 'h%03d' % round(100*hh) + ('' if (nb, na) == (N_B, N_A) else '_l%d%d' % (na, nb))
        m = make(sys.argv[1], sys.argv[2], h=hh, n_a=na, n_b=nb, name=nm)
    else:
        m = make(sys.argv[1], sys.argv[2])
    sj, asp = hex_quality(m['X'], m['Hx']); q2 = quad_quality(m['P'], m['Q'])
    print('nodes %d, hexes %d, surface quads %d' % (len(m['X']), len(m['Hx']), len(m['Q'])))
    print('surface quads: worst corner quality %.2f (1 = square)' % q2.min())
    print('hexes: scaled Jacobian min %.3f, below 0.2: %d, below 0.5: %d; aspect ratio median %.2f, max %.1f'
          % (sj.min(), (sj < 0.2).sum(), (sj < 0.5).sum(), np.median(asp), asp.max()))
    print('written ' + m['out'])
    fem_step, fem_out = 'geometry/femur_%s.step' % sys.argv[2], 'mesh/femur_%s.inp' % sys.argv[2]
    if 'femur' in kv:
        fem_out = 'mesh/femur_%s_s%03d.inp' % (sys.argv[2], round(100*float(kv['femur'])))
        mesh_femur(fem_step, fem_out, size=float(kv['femur'])); print('written ' + fem_out)
    elif os.path.isfile(fem_out):
        print('femur: %s already exists, kept as it is' % fem_out)
    elif os.path.isfile(fem_step):
        mesh_femur(fem_step, fem_out); print('written ' + fem_out)
    else:
        raise SystemExit('%s not found: run prep_geometry.py first' % fem_step)
