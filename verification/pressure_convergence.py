"""
pressure_convergence.py  -  contact pressure for the insert mesh study (activity C1)

    abq2024 python verification\\pressure_convergence.py [reference folder] [reference job]

Run it from the project folder. Defaults: reference folder run_020, reference job run3
(the 0.6 mm production mesh). Reads the results file (.odb) of every finished mesh level:
    1.07 mm  run_020_h107\\h107.odb      0.80 mm  run_020_h080\\h080.odb     0.60 mm  <reference>
    0.45 mm  run_020_h045\\h045.odb      0.34 mm  run_020_h034\\h034.odb
and, as extra columns when present, the 9-layer mesh (l39) and the time increment runs (dt02, dt005).

For the orientation cycle (unworn surface, so pure contact mechanics) and for the first wear cycle
it prints, per run, the two pressure convergence measures:
    p95             pressure exceeded on only 5% of the contact area: highest over the cycle, and at
                    15% and 45% of the cycle (the two axial load peaks)
    area > 5 MPa    contact area carrying more than 5 MPa (the load-carrying contact), at 15% and 45%
The wear measures (wear volume, scar area) are in mesh_convergence.py. CPRESS max, total contact area
and mean pressure are not used for convergence: they depend on single nodes or on the one-element
ring at the edge of the contact.
Writes pressure_convergence.txt as well.
"""
import os, sys
import numpy as np
from odbAccess import openOdb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
sys.argv = _a
# all paths are taken from the project folder (the parent of this script's folder), wherever the script is started
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
ref = sys.argv[1] if len(sys.argv) > 1 else 'run_020'
refjob = sys.argv[2] if len(sys.argv) > 2 else 'run3'
RUNS = [('1.07 mm', 'run_020_h107', 'h107', 'mesh/insert_020_h107.inp'), ('0.80 mm', 'run_020_h080', 'h080', 'mesh/insert_020_h080.inp'),
        ('0.60 mm', ref, refjob, 'mesh/insert_020.inp'), ('0.45 mm', 'run_020_h045', 'h045', 'mesh/insert_020_h045.inp'),
        ('0.34 mm', 'run_020_h034', 'h034', 'mesh/insert_020_h034.inp'), ('9 layers', 'run_020_l39', 'l39', 'mesh/insert_020_h060_l39.inp'),
        ('dt 0.02', 'run_020_dt02', 'dt02', 'mesh/insert_020.inp'), ('dt 0.005', 'run_020_dt005', 'dt005', 'mesh/insert_020.inp')]
STEPS = [('cycle0_orientation', 'orientation cycle (unworn surface)'), ('cycle1', 'first wear cycle')]
PMIN = 0.01
P_AREA = 5.0    # MPa: contact area above this pressure is the converged area measure
out = []
def say(s):
    print(s); out.append(s)


def frame_measures(fr, A):
    """p95 by area and contact area above 5 MPa for one frame"""
    P = []; LAB = []
    for key in fr.fieldOutputs.keys():
        if key.startswith('CPRESS'):
            for b in fr.fieldOutputs[key].bulkDataBlocks:
                if b.data.size:
                    P.append(np.array(b.data).reshape(-1)); LAB.append(np.array(b.nodeLabels).reshape(-1))
    if not P: return None
    p = np.concatenate(P); lab = np.concatenate(LAB)
    ok = lab < len(A); p = p[ok]; lab = lab[ok]
    c = p > PMIN
    if not c.any(): return dict(p95=0.0, area5=0.0)
    pc = p[c]; ac = A[lab[c]]
    o = np.argsort(pc)[::-1]; cum = np.cumsum(ac[o]); i = int(np.searchsorted(cum, 0.05*cum[-1]))
    return dict(p95=float(pc[o][min(i, len(o)-1)]), area5=float(ac[pc > P_AREA].sum()))


say('project folder: %s' % ROOT)
res = {}
for lab, folder, job, mesh in RUNS:
    odbfile = os.path.join(folder, job + '.odb')
    if not os.path.isfile(odbfile):
        say('%-9s results file %s not found, skipped' % (lab, odbfile)); continue
    if not os.path.isfile(mesh):
        say('%-9s mesh file %s not found, skipped' % (lab, mesh)); continue
    if os.path.isfile(os.path.join(folder, job + '.lck')):
        say('%-9s %s is still running (lock file present), skipped' % (lab, odbfile)); continue
    X, A = cr.node_areas(mesh)
    odb = openOdb(odbfile, readOnly=True); res[lab] = {}
    for sname, _ in STEPS:
        if sname not in odb.steps.keys(): continue
        rows = []
        for fr in odb.steps[sname].frames:
            m = frame_measures(fr, A)
            if m is not None: m['t'] = float(fr.frameValue); rows.append(m)
        res[lab][sname] = rows
    odb.close()

for sname, title in STEPS:
    labs = [r[0] for r in RUNS if r[0] in res and sname in res[r[0]] and res[r[0]][sname]]
    if not labs: continue
    say('\n==== %s' % title)
    say('%-34s' % 'quantity' + ''.join('%11s' % l for l in labs))
    def line(name, fn, fmt='%11.2f'):
        say('%-34s' % name + ''.join(fmt % fn(res[l][sname]) for l in labs))
    near = lambda rows, t: min(rows, key=lambda r: abs(r['t']-t))
    line('p95 max over the cycle (MPa)', lambda rows: max(r['p95'] for r in rows))
    for t in (0.15, 0.45):
        say('at %d%% of the cycle' % round(100*t))
        line('   p95 (MPa)', lambda rows: near(rows, t)['p95'])
        line('   contact area above 5 MPa (mm2)', lambda rows: near(rows, t)['area5'], '%11.1f')
say('\nFrames are saved every 5% of the cycle, so a peak falling between two frames can be missed.')
open('pressure_convergence.txt', 'w').write('\n'.join(out) + '\n')
