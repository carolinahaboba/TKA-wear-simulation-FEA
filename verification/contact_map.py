"""
contact_map.py  -  export the contact pressure of every insert surface node, to see where the contact is

Run from the project folder, in the Abaqus Command window:

    abq2024 python verification\\contact_map.py

For each mesh it writes contact_map_<job>.csv in the project folder with, for every node of the
insert articular surface: label, x, y, z (unworn), node area, pressure at 15% and at 45% of the
orientation cycle (0 where not in contact), and the surface slope in degrees (0 = flat, 90 = vertical
wall), so the dish, the rim and the walls can be told apart. The .odb files are opened read-only.
Send the five csv files back for the maps.
"""
import os, sys
import numpy as np
from odbAccess import openOdb
sys.path.insert(0, os.path.join(os.getcwd(), 'verification'))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
import build_model as bm
sys.argv = _a

RUNS = [('run_020_h107', 'h107', 'mesh/insert_020_h107.inp'), ('run_020_h080', 'h080', 'mesh/insert_020_h080.inp'),
        ('run_020', 'run3', 'mesh/insert_020.inp'), ('run_020_h045', 'h045', 'mesh/insert_020_h045.inp'),
        ('run_020_h034', 'h034', 'mesh/insert_020_h034.inp')]


def node_slope(mesh):
    X, H, top, top_nodes, _, _, _ = bm.prepare_insert(mesh, -1e9)
    F = H[:, bm.HEX_FACES][top]; P = X[F-1]
    n = np.cross(P[:, 2]-P[:, 0], P[:, 3]-P[:, 1]); n /= np.linalg.norm(n, axis=1)[:, None]
    N = np.zeros((len(X)+1, 3)); np.add.at(N, F.ravel(), np.repeat(n, 4, axis=0))
    nz = N[:, 2]/np.maximum(np.linalg.norm(N, axis=1), 1e-30)
    return np.degrees(np.arccos(np.clip(np.abs(nz), 0, 1))), np.unique(F)


for folder, job, mesh in RUNS:
    f = os.path.join(folder, job + '.odb')
    if not os.path.isfile(f):
        print('%s not found, skipped' % f); continue
    X, A = cr.node_areas(mesh); slope, nodes = node_slope(mesh)
    odb = openOdb(f, readOnly=True); st = odb.steps['cycle0_orientation']; cols = {}
    for t in (0.15, 0.45):
        fr = min(st.frames, key=lambda q: abs(q.frameValue - t)); p = np.zeros(len(A))
        for key in fr.fieldOutputs.keys():
            if key.startswith('CPRESS'):
                for b in fr.fieldOutputs[key].bulkDataBlocks:
                    if b.data.size:
                        lab = np.array(b.nodeLabels).reshape(-1); v = np.array(b.data).reshape(-1); ok = lab < len(A)
                        p[lab[ok]] = v[ok]
        cols[t] = p
    odb.close()
    out = 'contact_map_%s.csv' % job
    with open(out, 'w') as g:
        g.write('label,x,y,z,area,p15,p45,slope_deg\n')
        for n in nodes:
            g.write('%d,%.4f,%.4f,%.4f,%.5f,%.4f,%.4f,%.2f\n' % (n, X[n-1, 0], X[n-1, 1], X[n-1, 2], A[n],
                                                                cols[0.15][n], cols[0.45][n], slope[n]))
    print('written %s (%d surface nodes)' % (out, len(nodes)))
