"""
pressure_update.py  -  contact pressure and area for the wear update interval runs

Run from the project folder, in the Abaqus Command window:

    abq2024 python verification\\pressure_update.py

Compares the three update intervals in the first simulated cycle that starts after 1 million cycles,
so the surface already carries 1 M cycles of wear in all three:
    1 M    run_020\\run3.odb            step cycle2
    0.5 M  run_020_upd05\\upd05.odb     step cycle3
    0.25 M run_020_upd025\\upd025.odb   step cycle5
Same measures as pressure_convergence.py: p95 pressure and contact area above 5 MPa.
Writes pressure_update.txt in the project folder. The .odb files are opened read-only.
"""
import os, sys
import numpy as np
from odbAccess import openOdb
sys.path.insert(0, os.path.join(os.getcwd(), 'verification'))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
sys.argv = _a

RUNS = [('1 M', 'run_020', 'run3', 'cycle2'), ('0.5 M', 'run_020_upd05', 'upd05', 'cycle3'),
        ('0.25 M', 'run_020_upd025', 'upd025', 'cycle5')]
MESH = os.path.join('mesh', 'insert_020.inp')
PMIN = 0.01
P_AREA = 5.0    # MPa: contact area above this pressure is the converged area measure
out = []
def say(s):
    print(s); out.append(s)


def frame_measures(fr, A):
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


say('project folder: %s' % os.getcwd())
X, A = cr.node_areas(MESH)
res = {}
for lab, folder, job, step in RUNS:
    f = os.path.join(folder, job + '.odb')
    if not os.path.isfile(f):
        say('%-7s %s not found, skipped' % (lab, f)); continue
    odb = openOdb(f, readOnly=True)
    if step not in odb.steps.keys():
        say('%-7s step %s not in %s (steps: %s), skipped' % (lab, step, f, ', '.join(odb.steps.keys())))
        odb.close(); continue
    rows = []
    for fr in odb.steps[step].frames:
        m = frame_measures(fr, A)
        if m is not None: m['t'] = float(fr.frameValue); rows.append(m)
    odb.close(); res[lab] = rows
    say('%-7s %s, step %s: %d frames read' % (lab, f, step, len(rows)))

labs = [r[0] for r in RUNS if r[0] in res]
near = lambda rows, t: min(rows, key=lambda r: abs(r['t']-t))
def line(name, fn, fmt='%11.2f'):
    say('%-34s' % name + ''.join(fmt % fn(res[l]) for l in labs))
say('\n==== first cycle after 1 million cycles (worn surface)')
say('%-34s' % 'update interval' + ''.join('%11s' % l for l in labs))
line('p95 max over the cycle (MPa)', lambda rows: max(r['p95'] for r in rows))
for t in (0.15, 0.45):
    say('at %d%% of the cycle' % round(100*t))
    line('   p95 (MPa)', lambda rows: near(rows, t)['p95'])
    line('   contact area above 5 MPa (mm2)', lambda rows: near(rows, t)['area5'], '%11.1f')
say('\nNode areas are taken from the unworn mesh. Within each cycle wear keeps being applied, scaled by N,'
    '\nso part of any difference here is the update interval effect itself.')
open('pressure_update.txt', 'w').write('\n'.join(out) + '\n')
