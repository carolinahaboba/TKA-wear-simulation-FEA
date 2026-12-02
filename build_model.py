"""
build_model.py  -  step 2: write the Abaqus input deck for one implant (tag)

    abq2024 python build_model.py 020          production run
    abq2024 python build_model.py 020 quick    fast test run (coarse mesh, 2 wear cycles)
    abq2024 python build_model.py 020 name:h045 insert:mesh/insert_020_h045.inp steps:1    variants, see build()

Reads   geometry/size_<TAG>.json     (from prep_geometry.py)
        mesh/insert_<TAG>.inp        (from make_mesh.py, hex mesh)
        mesh/femur_<TAG>.inp         (from make_mesh.py, triangle surface mesh)
        amplitudes.inp               (the four ISO waveforms, unchanged)
Writes  run_<TAG>/tka_<TAG>.inp , run_<TAG>/wear_params.txt , run_<TAG>/amplitudes.inp ,
        run_<TAG>/model_info.json (how the run was built), and a copy of the wear subroutine

Only the node and element tables of the mesh files are used. The contact
surface, the wear node set and the fixed node set are found here from the mesh
itself, so nothing depends on set names or ids chosen in the mesher.

Loading and restraints follow ISO 14243-1:2009 (force control). Four setup steps
are followed by one orientation cycle (no wear: the polymer orientation is
measured) and N_WEAR_STEPS wear cycles. See docs/MODEL.md and docs/ISO_14243.md.
"""
import sys, os, json, shutil
import numpy as np

# ------------------------------------------------------------------ settings
N_WEAR_STEPS = 10            # wear cycle steps
CYCLES_PER_STEP = 1.0e6      # cycles represented by one simulated cycle
DT_MAX = 0.01                # largest increment, as a fraction of a gait cycle
# quick test mode:  abq2024 python build_model.py 020 quick   (uses mesh/insert_<tag>_quick.inp)
QUICK_WEAR_STEPS = 2         # two wear cycles ...
QUICK_CYCLES_PER_STEP = 5.0e6    # ... of 5 million cycles each, so the total is still 10 million
QUICK_DT_MAX = 0.02          # twice the production increment
DWORKX = 35740000.0          # work to remove 1 mm3, cross-shear (mJ/mm3)
DWORKY = 385500005.55        # work to remove 1 mm3, along the orientation (mJ/mm3)
KPMO = 1                     # 1: orientation follows the last cycle; 0: frozen
KDIR = 1                     # 1: normal-equivalent depth; 0: legacy, along -Z
FVSCALE = 2.0                # FV is output at element centroids, where the surface
                             # value is averaged with the zero nodes below: x2 restores it
FRICTION = 0.046
OUTPUT_INTERVAL = 0.05       # field output interval within a cycle (old: 0.01)
TRIM_FEMUR = True            # keep only the femoral triangles that can face the insert
MAX_FLEXION_DEG = 62.0       # the waveform peaks at 58 deg
TRIM_MARGIN_Z = 4.0          # mm above the highest point of the insert
TRIM_MARGIN_XY = 8.0         # mm around the insert footprint
OVERCONSTRAINT_CHECKS = False  # the checks cost minutes per step in the pre-processor
TOP_NZ_MIN = 0.01            # free faces with outward nz above this = top surface
# -----------------------------------------------------------------------------

HEX_FACES = np.array([[0, 1, 2, 3], [4, 7, 6, 5], [0, 4, 5, 1],
                      [1, 5, 6, 2], [2, 6, 7, 3], [3, 7, 4, 0]])   # Abaqus S1..S6


def read_mesh(path):
    """nodes {id: xyz} and elements [(n_nodes_per_element, [ids...])] of an Abaqus file"""
    nodes, elems = {}, []
    mode, pending = None, []
    with open(path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith('**'):
                continue
            if line.startswith('*'):
                key = line.split(',')[0].strip().upper()
                mode = 'node' if key == '*NODE' else 'elem' if key == '*ELEMENT' else None
                pending = []
                continue
            if mode == 'node':
                p = line.split(',')
                nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]) if len(p) > 3 and p[3].strip() else 0.0)
            elif mode == 'elem':
                p = [x for x in line.replace(' ', '').split(',') if x != '']
                pending += [int(x) for x in p]
                if not line.endswith(','):
                    elems.append(pending[1:]); pending = []
    return nodes, elems


def fmt_ids(ids, per_line=16):
    ids = list(ids)
    return '\n'.join(', '.join(str(i) for i in ids[k:k+per_line]) for k in range(0, len(ids), per_line))


def prepare_insert(path, rigid_top_z):
    nodes, elems = read_mesh(path)
    hexes = np.array([e for e in elems if len(e) == 8])
    if len(hexes) == 0 or len(hexes) != len(elems):
        raise SystemExit('%s: expected only 8-node hexes, found %d of %d elements'
                         % (path, len(hexes), len(elems)))
    old = np.array(sorted(nodes)); new = {o: i+1 for i, o in enumerate(old)}
    X = np.array([nodes[o] for o in old])
    H = np.vectorize(new.get)(hexes)                       # 1-based new labels
    P = X[H-1]                                             # (ne, 8, 3)
    # positive volume: (2-1) x (4-1) . (5-1) > 0 ; flip the element if not
    det = np.einsum('ij,ij->i', np.cross(P[:, 1]-P[:, 0], P[:, 3]-P[:, 0]), P[:, 4]-P[:, 0])
    flip = det < 0
    if flip.any():
        H[flip] = H[flip][:, [4, 5, 6, 7, 0, 1, 2, 3]]; P = X[H-1]
    # free faces
    F = H[:, HEX_FACES]                                    # (ne, 6, 4)
    key = np.sort(F.reshape(-1, 4), axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    free = (cnt[inv.ravel()] == 1).reshape(-1, 6)
    FP = X[F-1]                                            # (ne, 6, 4, 3)
    nrm = np.cross(FP[:, :, 2]-FP[:, :, 0], FP[:, :, 3]-FP[:, :, 1])
    cen = FP.mean(2); out = cen - P.mean(1)[:, None, :]
    nrm *= np.sign(np.einsum('ijk,ijk->ij', nrm, out))[:, :, None]
    area = 0.5*np.linalg.norm(nrm, axis=2)
    nz = nrm[:, :, 2]/(np.linalg.norm(nrm, axis=2)+1e-30)
    zmin = X[:, 2].min()
    top = free & (nz > TOP_NZ_MIN)
    bottom = free & (nz < -0.9) & (np.abs(cen[:, :, 2]-zmin) < 1e-3)
    top_nodes = np.unique(F[top]); bottom_nodes = np.unique(F[bottom])
    rigid_nodes = np.where(X[:, 2] <= rigid_top_z + 1e-2)[0] + 1
    info = dict(n_nodes=len(X), n_elems=len(H), flipped=int(flip.sum()),
                top_area=float(area[top].sum()), bottom_area=float(area[bottom].sum()),
                n_top_nodes=len(top_nodes), n_rigid_nodes=len(rigid_nodes),
                zmin=float(zmin), zmax=float(X[:, 2].max()))
    return X, H, top, top_nodes, bottom_nodes, rigid_nodes, info


def prepare_femur(path, shift, axis_yz, ins_box):
    nodes, elems = read_mesh(path)
    tris = []
    for e in elems:
        if len(e) == 3:
            tris.append(e)
        elif len(e) == 4:
            tris += [[e[0], e[1], e[2]], [e[0], e[2], e[3]]]
        else:
            raise SystemExit('%s: unexpected %d-node element in the femur mesh' % (path, len(e)))
    used = sorted({n for t in tris for n in t}); new = {o: i for i, o in enumerate(used)}
    X = np.array([nodes[o] for o in used]) + np.asarray(shift)
    T = np.array([[new[n] for n in t] for t in tris])      # 0-based
    # consistent orientation by walking across shared edges
    edge = {}
    for i, t in enumerate(T):
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            edge.setdefault((min(a, b), max(a, b)), []).append(i)
    open_edges = sum(1 for v in edge.values() if len(v) != 2)
    seen = np.zeros(len(T), bool); n_comp = 0
    for seed in range(len(T)):
        if seen[seed]:
            continue
        n_comp += 1; seen[seed] = True; stack = [seed]
        while stack:
            i = stack.pop(); t = T[i]
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                for j in edge[(min(a, b), max(a, b))]:
                    if seen[j]:
                        continue
                    u = T[j]; same = any((u[k] == a and u[(k+1) % 3] == b) for k in range(3))
                    if same:                                 # same edge direction = opposite winding
                        T[j] = u[[0, 2, 1]]
                    seen[j] = True; stack.append(j)
    vol = np.einsum('ij,ij->i', X[T[:, 0]], np.cross(X[T[:, 1]], X[T[:, 2]])).sum()/6.0
    if vol < 0:
        T = T[:, [0, 2, 1]]; vol = -vol
    info = dict(n_nodes=len(X), n_tris=len(T), open_edges=open_edges, components=n_comp,
                enclosed_volume=float(vol), zmin=float(X[:, 2].min()))
    if TRIM_FEMUR:
        keep = reachable(X, T, axis_yz, ins_box)
        T = T[keep]
        used = np.unique(T); remap = np.zeros(len(X), int); remap[used] = np.arange(len(used))
        X = X[used]; T = remap[T]
        info.update(n_nodes=len(X), n_tris_kept=len(T))
    return X, T+1, info


def reachable(X, T, axis_yz, ins_box):
    """triangles of the femur that can face the insert at some flexion angle.
    A triangle is kept if, at any angle of the cycle, it is low enough to reach
    the insert, lies over the insert footprint, and faces downwards."""
    y0, z0 = axis_yz
    P = X[T]                                               # (nt, 3, 3)
    nrm = np.cross(P[:, 1]-P[:, 0], P[:, 2]-P[:, 0])
    nrm /= (np.linalg.norm(nrm, axis=1)[:, None] + 1e-30)
    cx = P[:, :, 0].mean(1)
    in_x = (cx > ins_box[0]-TRIM_MARGIN_XY) & (cx < ins_box[3]+TRIM_MARGIN_XY)
    keep = np.zeros(len(T), bool)
    for deg in np.arange(0.0, MAX_FLEXION_DEG+0.1, 2.0):
        c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
        y = y0 + (P[:, :, 1]-y0)*c - (P[:, :, 2]-z0)*s
        z = z0 + (P[:, :, 1]-y0)*s + (P[:, :, 2]-z0)*c
        nz = nrm[:, 1]*s + nrm[:, 2]*c
        cy = y.mean(1)
        keep |= (in_x & (z.min(1) < ins_box[5]+TRIM_MARGIN_Z) & (nz < 0.3)
                 & (cy > ins_box[1]-TRIM_MARGIN_XY) & (cy < ins_box[4]+TRIM_MARGIN_XY))
    return keep


def build(tag, quick=False, **opt):
    """opt (all optional, used for the verification runs; on the command line written key:value):
         name     suffix of the run folder and input file (run_<tag>_<name>/tka_<tag>_<name>.inp)
         steps    number of wear cycles            cycles   cycles represented by each
         dtmax    largest increment (fraction of a cycle)
         insert   insert mesh file                 femur    femur mesh file
         friction friction coefficient             sliptol  friction slip tolerance
         stab     stabilization factor
         sub      wear subroutine copied into the run folder (default wear_v2_1.for)"""
    cfg = json.load(open('geometry/size_%s.json' % tag))
    name = tag + '_quick' if quick else tag
    n_wear, cyc, dt_max = (QUICK_WEAR_STEPS, QUICK_CYCLES_PER_STEP, QUICK_DT_MAX) if quick else (N_WEAR_STEPS, CYCLES_PER_STEP, DT_MAX)
    insert_file, femur_file = 'mesh/insert_%s.inp' % name, 'mesh/femur_%s.inp' % tag
    if opt.get('name'): name = name + '_' + opt['name']
    n_wear = int(float(opt.get('steps', n_wear))); cyc = float(opt.get('cycles', cyc)); dt_max = float(opt.get('dtmax', dt_max))
    insert_file = opt.get('insert', insert_file); femur_file = opt.get('femur', femur_file)
    friction = float(opt.get('friction', FRICTION)); sliptol = float(opt.get('sliptol', 0.005)); stab = float(opt.get('stab', 0.00001))
    Xi, H, top, top_nodes, bottom_nodes, rigid_nodes, ii = prepare_insert(insert_file, cfg['rigid_top_z'])
    Xf, T, fi = prepare_femur(femur_file, cfg['femur']['shift'],
                              cfg['rp_fem'][1:], cfg['insert']['bbox'])
    print('insert:', ii); print('femur :', fi)
    warn = []
    if abs(fi['enclosed_volume']-cfg['femur']['volume_cad']) > 0.02*cfg['femur']['volume_cad']:
        warn.append('femur mesh volume %.0f differs from CAD %.0f' % (fi['enclosed_volume'], cfg['femur']['volume_cad']))
    if fi['open_edges'] or fi['components'] != 1:
        warn.append('femur surface mesh is not one closed shell (open edges %d, components %d): '
                    'check the contact side of surface FEMART' % (fi['open_edges'], fi['components']))
    if np.intersect1d(top_nodes, rigid_nodes).size:
        warn.append('some wear-surface nodes are inside the fixed slab: lower rigid_top_z')
    gap = fi['zmin'] - min(d[2] for d in cfg['insert']['dish_low'].values())
    ni, ne = len(Xi), len(H); nf, nt = len(Xf), len(T)
    n_rpfem, n_rppoly = ni+nf+1, ni+nf+2
    e_ap, e_ie = ne+nt+1, ne+nt+2
    if n_rppoly > 1000000:
        raise SystemExit('more than 1,000,000 nodes: raise maxn in the wear subroutine')
    rpf, rpp = cfg['rp_fem'], cfg['rp_poly']
    run = 'run_%s' % name
    os.makedirs(run, exist_ok=True)
    L = []; w = L.append
    w('*Heading')
    w('** TKA wear, size %s (%s knee). Units mm, N, MPa. Written by build_model.py' % (tag, cfg['side']))
    w('*Preprint, echo=NO, model=NO, history=NO, contact=NO')
    w('**\n** ---- insert: nodes 1..%d, elements 1..%d' % (ni, ne))
    w('*Node, nset=INSNODES')
    L.extend('%d, %.9g, %.9g, %.9g' % (i+1, x[0], x[1], x[2]) for i, x in enumerate(Xi))
    w('*Element, type=C3D8R, elset=INSALL')
    L.extend('%d, ' % (i+1) + ', '.join(str(n) for n in h) for i, h in enumerate(H))
    w('**\n** ---- femur (rigid): nodes %d..%d, elements %d..%d' % (ni+1, ni+nf, ne+1, ne+nt))
    w('*Node, nset=FEMNODES')
    L.extend('%d, %.9g, %.9g, %.9g' % (ni+i+1, x[0], x[1], x[2]) for i, x in enumerate(Xf))
    w('*Element, type=R3D3, elset=FEMUR')
    L.extend('%d, %d, %d, %d' % (ne+i+1, t[0]+ni, t[1]+ni, t[2]+ni) for i, t in enumerate(T))
    w('**\n** ---- reference nodes')
    w('*Node, nset=RPFEM\n%d, %.9g, %.9g, %.9g' % (n_rpfem, rpf[0], rpf[1], rpf[2]))
    w('*Node, nset=RPPOLY\n%d, %.9g, %.9g, %.9g' % (n_rppoly, rpp[0], rpp[1], rpp[2]))
    w('**\n** ---- sets and surfaces')
    w('*Nset, nset=POLYWEAR\n' + fmt_ids(top_nodes))
    w('*Nset, nset=POLYBOTTOM\n' + fmt_ids(bottom_nodes))
    w('*Nset, nset=FIXPE\n' + fmt_ids(rigid_nodes))
    names = []
    for k in range(6):
        el = np.where(top[:, k])[0] + 1
        if len(el):
            w('*Elset, elset=_INSART_S%d\n' % (k+1) + fmt_ids(el)); names.append(k+1)
    w('*Surface, type=ELEMENT, name=INSART')
    L.extend('_INSART_S%d, S%d' % (k, k) for k in names)
    w('*Surface, type=ELEMENT, name=FEMART\nFEMUR, SPOS')
    w('*Surface, type=NODE, name=FIXPE_CNS\nFIXPE, 1.')
    w('**\n** ---- sections and constraints')
    w('*Section Controls, name=EC-1, hourglass=ENHANCED')
    w('*Solid Section, elset=INSALL, controls=EC-1, material=UHMWPE\n,')
    w('*Coupling, constraint name=polyBottom, ref node=RPPOLY, surface=FIXPE_CNS\n*Kinematic')
    w('*Rigid Body, ref node=RPFEM, elset=FEMUR')
    if not OVERCONSTRAINT_CHECKS:
        w('*Constraint Controls, no checks')
    w('**\n** ---- soft tissue restraints (ISO 14243-1:2009, CR), ground to RPPOLY')
    w('*Element, type=CONN3D2, elset=RPPolyWireAP\n%d, , %d' % (e_ap, n_rppoly))
    w('*Element, type=CONN3D2, elset=RPPolyWireIE\n%d, , %d' % (e_ie, n_rppoly))
    w('*Connector Section, elset=RPPolyWireAP, behavior=RestraintsAP\nCartesian,')
    w('*Connector Section, elset=RPPolyWireIE, behavior=RestraintsIE\nRotation,')
    w('''*Connector Behavior, name=RestraintsAP
*Connector Elasticity, nonlinear, component=2
-43890,-1000
-4290,-100
-330,-10
-22,-3
-4.4,-2.6
0,-2.5
0,0
0,2.5
0.93,2.6
4.65,3
69.75,10
906.75,100
9276.75,1000
*Connector Constitutive Reference
,0.0,,,,
*Connector Behavior, name=RestraintsIE
*Connector Elasticity, nonlinear, component=6
-357840,-17.45329252
-33840,-1.745329252
-1440,-0.174532925
-36,-0.106465084
0,-0.104719755
0,0
0,0.104719755
36,0.106465084
1440,0.174532925
33840,1.745329252
357840,17.45329252
*Connector Constitutive Reference
,,,,,0''')
    # ISO 14243-1: positive torque = internal rotation of the tibia. With Y anterior and Z up,
    # internal rotation is about -Z on a left knee and about +Z on a right knee.
    ie_scale = -1000.0*cfg.get('medial_sign_x', 1.0)       # N m -> N mm, with the side's sign
    w('**\n*Include, input=amplitudes.inp')
    w('''**
*Material, name=UHMWPE
*Density
 9.36e-07,
*Elastic
1051., 0.46
*Plastic
 12.1,   0.
 21.4, 0.03
 23.8, 0.11
  44., 0.55
 92.4, 0.98
 135., 1.09
 515., 1.34
*Surface Interaction, name=IntProp-1
1.,
*Friction, slip tolerance=%g
 %g,
*Surface Behavior, penalty
*Contact Pair, interaction=IntProp-1, type=SURFACE TO SURFACE
INSART, FEMART''' % (sliptol, friction))
    fix_fem = '*Boundary, op=NEW\nRPFEM, 1, 6'
    w('''**
** ================= STEP 1: initContact
*Step, name=initContact, nlgeom=YES, unsymm=YES
*Static
0.1, 1., 1e-05, 1.
%s
*Boundary, op=NEW
RPPOLY, 1, 2
RPPOLY, 3, 3, %g
RPPOLY, 4, 6
*Output, field, variable=PRESELECT, frequency=99999
*Output, history, variable=PRESELECT, frequency=99999
*End Step
** ================= STEP 2: load
*Step, name=load, nlgeom=YES
*Static
0.2, 1., 1e-05, 1.
%s
*Boundary, op=NEW
RPPOLY, 1, 2
RPPOLY, 4, 6
*Cload
RPPOLY, 3, 500.
*Output, field, variable=PRESELECT, frequency=99999
*Output, history, variable=PRESELECT, frequency=99999
*End Step
** ================= STEP 3: freeComponents
*Step, name=freeComponents, nlgeom=YES
*Static
0.1, 1., 1e-05, 1.
%s
*Boundary, op=NEW
RPPOLY, 4, 4
*End Step
** ================= STEP 4: initPosition
*Step, name=initPosition, nlgeom=YES, inc=1000
*Static
0.1, 1., 1e-5, 0.2
%s
*Boundary, op=NEW
RPPOLY, 4, 4
*Cload, op=NEW
RPPOLY, 3, 380.
*End Step''' % (fix_fem, 2.0*cfg['initial_gap'], fix_fem, fix_fem, fix_fem))
    for k in range(n_wear+1):
        sname = 'cycle0_orientation' if k == 0 else 'cycle%d' % k
        w('''** ================= STEP %d: %s
*Step, name=%s, nlgeom=YES, inc=1000, unsymm=YES
*Static, stabilize, factor=%g, allsdtol=0, continue=NO
%g, 1, 1e-05, %g
*Field, user, variable=1
POLYWEAR
*Field, user, variable=2
POLYWEAR
%s*Adaptive Mesh, elset=INSALL, frequency=1, mesh sweeps=2, controls=wearControls, op=NEW
*Adaptive Mesh Constraint, user
POLYWEAR
*Boundary, op=NEW
RPPOLY, 4, 4
*Boundary, op=NEW
RPFEM, 1, 3
RPFEM, 5, 6
*Boundary, op=NEW, type=VELOCITY, amplitude=flex_newIso
RPFEM, 4, 4, 1
*Cload, op=NEW, amplitude=force_newIso
RPPOLY, 3, 1.
*Cload, op=NEW, amplitude=ap_newIso
RPPOLY, 2, 1.
*Cload, op=NEW, amplitude=irot_newIso
RPPOLY, 6, %g
*Output, field, time interval=%g
*Node Output
U, COORD
*Element Output, elset=INSALL, directions=YES
PEEQ, S, FV, EVOL
*Contact Output
CSTRESS, CDISP
*Output, history, time interval=%g
*Element Output, elset=INSALL
VOLC
*Node Output, nset=RPPOLY
U1, U2, U3, UR1, UR2, UR3
*Node Output, nset=RPFEM
UR1, RF1, RF2, RF3, RM1
*Energy Output
ALLIE, ALLSD, ALLAE, ALLFD, ALLWK
*End Step''' % (5+k, sname, sname, stab, min(0.01, dt_max), dt_max,
               '*Adaptive Mesh Controls, name=wearControls\n' if k == 0 else '', ie_scale, OUTPUT_INTERVAL,
               max(0.01, dt_max)))   # history interval >= largest increment, or Abaqus caps the increment at it
    with open(os.path.join(run, 'tka_%s.inp' % name), 'w') as f:
        f.write('\n'.join(L) + '\n')
    with open(os.path.join(run, 'wear_params.txt'), 'w') as f:
        f.write('%.6e   cycles represented by one cycle step\n' % cyc)
        f.write('%.10e   dworkx (work to wear, across the orientation)\n' % DWORKX)
        f.write('%.10e   dworky (work to wear, along the orientation)\n' % DWORKY)
        f.write('6   first step with wear (step 5 measures the orientation only)\n')
        f.write('%d   kpmo: 1 orientation follows the last cycle, 0 frozen after step 5\n' % KPMO)
        f.write('%d   kdir: 1 normal-equivalent depth, 0 legacy along -Z\n' % KDIR)
        f.write('%.3f   scale of field variables FV1, FV2 (wear.for used 2)\n' % FVSCALE)
    if os.path.isfile('amplitudes.inp'):
        shutil.copyfile('amplitudes.inp', os.path.join(run, 'amplitudes.inp'))
    else:
        warn.append('amplitudes.inp not found here: copy it into %s before running' % run)
    sub = opt.get('sub', 'wear_v2_1.for')
    if os.path.isfile(sub):
        shutil.copyfile(sub, os.path.join(run, os.path.basename(sub)))
    else:
        warn.append('%s not found here: copy the wear subroutine into %s before running' % (sub, run))
    # record of how this run was built, read by the post-processing scripts
    with open(os.path.join(run, 'model_info.json'), 'w') as f:
        json.dump(dict(tag=tag, side=cfg['side'], ie_torque_scale=ie_scale, name=name, input='tka_%s.inp' % name, insert_mesh=insert_file, femur_mesh=femur_file,
                       wear_cycles=n_wear, cycles_per_step=cyc, dt_max=dt_max, friction=friction, slip_tolerance=sliptol,
                       stabilization=stab, subroutine=os.path.basename(sub), first_wear_step=6,
                       steps={'1-4': 'setup', '5': 'cycle0_orientation (no wear)', '6..%d' % (5+n_wear): 'cycle1..cycle%d (wear)' % n_wear},
                       field_output_interval=OUTPUT_INTERVAL), f, indent=1)
    print('nodes %d, elements %d, wear nodes %d, fixed nodes %d' % (n_rppoly, e_ie, len(top_nodes), len(rigid_nodes)))
    print('contact surface area %.1f mm2 (CAD articular face %.1f mm2)' % (ii['top_area'], cfg['insert']['articular_area']))
    print('initial femur-insert gap at the dish %.3f mm' % gap)
    for m in warn:
        print('WARNING:', m)
    print('wear cycles %d x %.3g cycles each = %.3g cycles in total; largest increment %g of a cycle' % (n_wear, cyc, n_wear*cyc, dt_max))
    print('meshes: %s, %s; friction %g, slip tolerance %g, stabilization %g' % (insert_file, femur_file, friction, sliptol, stab))
    print('written %s/tka_%s.inp' % (run, name))
    print('run:  python run_jobs.py %s:<job name>   (or: cd %s, then abq2024 job=<job name> input=tka_%s user=%s cpus=8 mp_mode=threads interactive)'
          % (run, run, name, os.path.basename(sub)))
    return ii, fi


if __name__ == '__main__':
    # abq2024 python build_model.py 020 [quick] [key:value ...]   keys: see build()
    # Options are written key:value (for example name:upd05 steps:4 cycles:5e5). The form key=value
    # cannot be used with "abq2024 python": the Abaqus launcher takes those words for itself.
    import re
    args = sys.argv[1:]; kv = {}; pos = []
    for a in args:
        m = re.match(r'^([a-z]+)[:=](.+)$', a)
        if m and m.group(1) in ('name', 'steps', 'cycles', 'dtmax', 'insert', 'femur', 'friction', 'sliptol', 'stab', 'sub'):
            kv[m.group(1)] = m.group(2)
        else:
            pos.append(a)
    unknown = [a for a in pos[1:] if a != 'quick']
    if unknown:
        raise SystemExit('build_model.py: argument not understood: %s' % ' '.join(unknown))
    if not pos:
        raise SystemExit(__doc__)
    build(pos[0], quick='quick' in pos[1:], **kv)
