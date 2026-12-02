"""
contact_results.py  -  step 4c: contact pressure and contact area of one run, frame by frame

    abq2024 python contact_results.py <run folder> <job> [insert mesh]      for example: run_020 run3

Run it from the project folder, in the Abaqus Command window. The insert mesh is read from
<run folder>/model_info.json; give it explicitly for older run folders (for example mesh/insert_020.inp).
The .odb is opened read-only.

For every cycle step (cycle0_orientation, cycle1, cycle2, ...) and every saved frame (every 5% of the
gait cycle, 21 frames) it reads CPRESS on the insert articular surface (slave surface INSART) and writes
<run folder>/<job>_contact_frames.csv:

  cpress_max_MPa        highest nodal contact pressure (one node: mesh-sensitive, use with care)
  p95_MPa               pressure exceeded on only the most loaded 5% of the contact area
  area_nodes_mm2        sum of the areas of the nodes with CPRESS > 0.01 MPa (includes a one-element
                        ring at the patch edge, so it shrinks as the mesh is refined)
  area_faces_mm2        area of the top element faces whose four nodes are all in contact
  area_above5_mm2       area of the nodes with CPRESS >= 5 MPa (the load-carrying contact)
  force_N               sum of CPRESS x node area (check: close to the applied axial force)
  pmean_nodes_MPa, pmean_faces_MPa   force / area_nodes, force / area_faces
and <run folder>/<job>_contact_summary.csv with, per step, the highest cpress_max and p95 over the
cycle (and when) and all the values at 15% and 45% of the cycle (the two axial load peaks).
Node area = a quarter of the area of every top face around the node, on the unworn mesh.
"""
import os, sys, json
import numpy as np
from odbAccess import openOdb
sys.path.insert(0, os.path.join(os.getcwd(), 'verification')); sys.path.insert(0, os.getcwd())
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
import build_model as bm
sys.argv = _a
PMIN = 0.01
COLS = ['cpress_max_MPa', 'p95_MPa', 'area_nodes_mm2', 'area_faces_mm2', 'area_above5_mm2', 'force_N', 'pmean_nodes_MPa', 'pmean_faces_MPa']


def frame_measures(fr, A, faces, fa, nmax):
    p = np.zeros(nmax)
    for key in fr.fieldOutputs.keys():
        if key.startswith('CPRESS'):
            for b in fr.fieldOutputs[key].bulkDataBlocks:
                if b.data.size:
                    lab = np.array(b.nodeLabels).reshape(-1); v = np.array(b.data).reshape(-1); ok = lab < nmax
                    p[lab[ok]] = v[ok]
    c = p > PMIN
    if not c.any():
        return [0.0]*len(COLS)
    pc = p[c]; ac = A[c]
    o = np.argsort(pc)[::-1]; cum = np.cumsum(ac[o]); i = int(np.searchsorted(cum, 0.05*cum[-1]))
    force = float((pc*ac).sum()); an = float(ac.sum()); af = float(fa[c[faces].all(1)].sum())
    return [float(pc.max()), float(pc[o][min(i, len(o)-1)]), an, af, float(A[p >= 5.0].sum()), force,
            force/max(an, 1e-12), force/max(af, 1e-12)]


def main(folder, job, mesh=None):
    info = {}
    if os.path.isfile(os.path.join(folder, 'model_info.json')):
        info = json.load(open(os.path.join(folder, 'model_info.json')))
    mesh = mesh or info.get('insert_mesh')
    if not mesh:
        raise SystemExit('insert mesh not known: abq2024 python contact_results.py %s %s mesh/insert_<tag>.inp' % (folder, job))
    X, A = cr.node_areas(mesh)
    Xi, H, top, _, _, _, _ = bm.prepare_insert(mesh, -1e9)
    faces = H[:, bm.HEX_FACES][top]; P = Xi[faces-1]
    fa = 0.5*np.linalg.norm(np.cross(P[:, 2]-P[:, 0], P[:, 3]-P[:, 1]), axis=1)
    odb = openOdb(os.path.join(folder, job + '.odb'), readOnly=True)
    steps = [s for s in odb.steps.keys() if s.startswith('cycle')]
    fout = os.path.join(folder, job + '_contact_frames.csv'); sout = os.path.join(folder, job + '_contact_summary.csv')
    summ = []
    with open(fout, 'w') as f:
        f.write('step,frame,cycle_time,' + ','.join(COLS) + '\n')
        for s in steps:
            rows = []
            for k, fr in enumerate(odb.steps[s].frames):
                m = frame_measures(fr, A, faces, fa, len(A)); rows.append((fr.frameValue, m))
                f.write('%s,%d,%.4f,' % (s, k, fr.frameValue) + ','.join('%.5g' % v for v in m) + '\n')
            near = lambda t: min(rows, key=lambda r: abs(r[0]-t))[1]
            ipk = max(range(len(rows)), key=lambda j: rows[j][1][0]); i95 = max(range(len(rows)), key=lambda j: rows[j][1][1])
            summ.append([s, rows[ipk][1][0], rows[ipk][0], rows[i95][1][1], rows[i95][0]] + near(0.15) + near(0.45))
            print('%-20s CPRESS max %6.2f MPa at %.2f, p95 max %6.2f MPa; at 15%%: area nodes %6.1f, faces %6.1f, >5 MPa %6.1f mm2, force %5.0f N'
                  % (s, summ[-1][1], summ[-1][2], summ[-1][3], near(0.15)[2], near(0.15)[3], near(0.15)[4], near(0.15)[5]))
    odb.close()
    with open(sout, 'w') as f:
        f.write('step,cpress_max_cycle_MPa,at_time,p95_max_cycle_MPa,at_time,' + ','.join(c + '_15' for c in COLS) + ',' + ','.join(c + '_45' for c in COLS) + '\n')
        for r in summ:
            f.write(r[0] + ',' + ','.join('%.5g' % v for v in r[1:]) + '\n')
    print('written %s and %s' % (fout, sout))


if __name__ == '__main__':
    if len(sys.argv) < 3:
        print(__doc__); sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
