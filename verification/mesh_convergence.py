"""
mesh_convergence.py  -  table and error estimate for the insert mesh study (activity C1)

    abq2024 python verification\\mesh_convergence.py [step] [reference run folder]

Run it from the project folder. Default step is 006 (state after the first wear cycle) and the
default reference folder for the 0.6 mm production mesh is run_020 (run3).
Looks for the wear files of the five mesh levels:
    1.07 mm  run_020_h107     0.80 mm  run_020_h080     0.60 mm  <reference folder>
    0.45 mm  run_020_h045     0.34 mm  run_020_h034
Convergence is judged on four measures only: wear volume and wear scar area (this script) and
p95 pressure and contact area above 5 MPa (pressure_convergence.py).
For each quantity it fits  f(h) = f0 + C h^p  through the available levels (at least three) and
reports the observed order p, the extrapolated value f0 and the error of the 0.6 mm mesh.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
sys.argv = _a
step = sys.argv[1] if len(sys.argv) > 1 else '006'
ref = sys.argv[2] if len(sys.argv) > 2 else 'run_020'
LEV = [(1.0667, 'run_020_h107', 'mesh/insert_020_h107.inp'), (0.8, 'run_020_h080', 'mesh/insert_020_h080.inp'),
       (0.6, ref, 'mesh/insert_020.inp'), (0.45, 'run_020_h045', 'mesh/insert_020_h045.inp'), (0.3375, 'run_020_h034', 'mesh/insert_020_h034.inp')]
# convergence measures (wear part): total wear volume and wear scar area only.
# p95 pressure and contact area above 5 MPa come from the .odb: see pressure_convergence.py
Q = [('wear volume, total (mm3)', 'total', 'volume'), ('scar area, total (mm2)', 'total', 'scar_area')]
rows = []
for h, folder, mesh in LEV:
    fn = os.path.join(folder, 'wear_state_step%s.csv' % step)
    if not (os.path.isfile(fn) and os.path.isfile(mesh)):
        print('%.2f mm: %s not found, level skipped' % (h, fn)); continue
    X, A = cr.node_areas(mesh); m = cr.measures(X, A, fn)
    rows.append((h, [m[g][k] for _, g, k in Q]))
if not rows: raise SystemExit('no results found')
print('\nstate at step %s' % step)
print('%-40s' % 'quantity' + ''.join('%11.2f mm' % r[0] for r in rows))
for i, (lab, _, _) in enumerate(Q):
    print('%-40s' % lab + ''.join('%14.4f' % r[1][i] for r in rows))
hs = np.array([r[0] for r in rows])
if len(rows) >= 3:
    print('\nfit f(h) = f0 + C h^p')
    print('%-40s %8s %12s %12s %16s' % ('quantity', 'order p', 'f0 (h -> 0)', 'value at 0.6', 'error of 0.6 mm'))
    for i, (lab, _, _) in enumerate(Q):
        f = np.array([r[1][i] for r in rows]); best = None
        for p in np.arange(0.3, 4.01, 0.01):
            M = np.c_[np.ones(len(hs)), hs**p]; c, res = np.linalg.lstsq(M, f, rcond=None)[:2]
            sse = float(((M.dot(c)-f)**2).sum())
            if best is None or sse < best[0]: best = (sse, p, c)
        sse, p, c = best; f06 = c[0]+c[1]*0.6**p
        note = '' if 0.31 < p < 3.99 else '  (order at the limit of the search: not converging monotonically)'
        print('%-40s %8.2f %12.4f %12.4f %+15.2f%%%s' % (lab, p, c[0], f06, 100*(f06-c[0])/c[0], note))
    print('\nA positive error means the 0.6 mm mesh overestimates. The fit is only meaningful if the values change')
    print('monotonically with h; look at the table first.')
