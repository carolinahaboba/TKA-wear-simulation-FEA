"""
contact_checks.py  -  two checks that the contact and wear code behave correctly across the meshes

Run from the project folder, in the Abaqus Command window:

    abq2024 python verification\\contact_checks.py

Check 1  Contact area above a pressure threshold (orientation cycle, unworn surface, 15% and 45%).
         If the area change between meshes sits in the low-pressure fringe at the edge of the patch,
         the area above 5 or 10 MPa should change much less than the total area, and the fringe
         should carry only a small share of the load.
Check 2  Frictional work of the first wear cycle: the subroutine's own total (from the wear csv,
         as on the slides) against Abaqus's frictional dissipation ALLFD for the same step.
         They are computed independently, so agreement checks the tau x slip sum in the wear subroutine.
Writes contact_checks.txt in the project folder. The .odb files are opened read-only.
"""
import os, sys
import numpy as np
from odbAccess import openOdb
sys.path.insert(0, os.path.join(os.getcwd(), 'verification'))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
sys.argv = _a

RUNS = [('1.07 mm', 'run_020_h107', 'h107', 'mesh/insert_020_h107.inp'),
        ('0.80 mm', 'run_020_h080', 'h080', 'mesh/insert_020_h080.inp'),
        ('0.60 mm', 'run_020', 'run3', 'mesh/insert_020.inp'),
        ('0.45 mm', 'run_020_h045', 'h045', 'mesh/insert_020_h045.inp'),
        ('0.34 mm', 'run_020_h034', 'h034', 'mesh/insert_020_h034.inp')]
THR = [0.01, 1.0, 2.0, 5.0, 10.0, 20.0]
out = []
def say(s):
    print(s); out.append(s)


def pressures(fr, A):
    P = []; LAB = []
    for key in fr.fieldOutputs.keys():
        if key.startswith('CPRESS'):
            for b in fr.fieldOutputs[key].bulkDataBlocks:
                if b.data.size:
                    P.append(np.array(b.data).reshape(-1)); LAB.append(np.array(b.nodeLabels).reshape(-1))
    p = np.concatenate(P); lab = np.concatenate(LAB); ok = lab < len(A)
    return p[ok], A[lab[ok]]


def allfd(step):
    for name, reg in step.historyRegions.items():
        if 'ALLFD' in reg.historyOutputs.keys():
            d = reg.historyOutputs['ALLFD'].data
            return d[-1][1] - d[0][1]
    return None


say('project folder: %s' % os.getcwd())
res = {}
for lab, folder, job, mesh in RUNS:
    f = os.path.join(folder, job + '.odb')
    if not os.path.isfile(f):
        say('%-8s %s not found, skipped' % (lab, f)); continue
    X, A = cr.node_areas(mesh)
    odb = openOdb(f, readOnly=True); r = {}
    st = odb.steps['cycle0_orientation']
    for t in (0.15, 0.45):
        fr = min(st.frames, key=lambda q: abs(q.frameValue - t))
        p, a = pressures(fr, A); F = (p*a)[p > 0.01].sum()
        r[t] = [(a[p > th].sum(), (p*a)[p > th].sum()/F) for th in THR]
    r['allfd0'] = allfd(st)
    r['allfd1'] = allfd(odb.steps['cycle1']) if 'cycle1' in odb.steps.keys() else None
    odb.close()
    csv = os.path.join(folder, 'wear_state_step006.csv')
    r['W'] = cr.measures(X, A, csv)['total']['fwork'] if os.path.isfile(csv) else None
    res[lab] = r
    say('%-8s read' % lab)

labs = [l for l, _, _, _ in RUNS if l in res]
for t in (0.15, 0.45):
    say('\n==== Check 1, orientation cycle at %d%%: contact area (mm2) above each pressure' % round(100*t))
    say('%-22s' % 'pressure above' + ''.join('%10s' % l for l in labs) + '   change 1.07 -> 0.34')
    for k, th in enumerate(THR):
        v = [res[l][t][k][0] for l in labs]
        say('%-22s' % ('%g MPa' % th) + ''.join('%10.1f' % x for x in v) + '   %+6.1f%%' % (100*(v[-1]/v[0]-1) if v[0] else 0))
    say('%-22s' % 'load share above 5 MPa' + ''.join('%9.1f%%' % (100*res[l][t][THR.index(5.0)][1]) for l in labs))

say('\n==== Check 2, frictional work of one cycle (N mm)')
say('%-34s' % '' + ''.join('%10s' % l for l in labs))
f = lambda x: '%10.1f' % x if x is not None else '%10s' % '-'
say('%-34s' % 'subroutine, first wear cycle' + ''.join(f(res[l]['W']) for l in labs))
say('%-34s' % 'Abaqus ALLFD, first wear cycle' + ''.join(f(res[l]['allfd1']) for l in labs))
say('%-34s' % 'difference' + ''.join(('%9.1f%%' % (100*(res[l]['W']/res[l]['allfd1']-1)) if res[l]['W'] and res[l]['allfd1'] else '%10s' % '-') for l in labs))
say('%-34s' % 'Abaqus ALLFD, orientation cycle' + ''.join(f(res[l]['allfd0']) for l in labs))
say('\nALLFD is the whole-model frictional dissipation; the only frictional contact is femur on insert.'
    '\nA "-" means ALLFD was not written for that run (energy output added after it was built).')
open('contact_checks.txt', 'w').write('\n'.join(out) + '\n')
