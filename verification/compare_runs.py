"""
compare_runs.py  -  compare the wear of two runs (calculation verification, activities C1 to C5)

    python verification/compare_runs.py  <mesh A> <wear csv A>  <mesh B> <wear csv B>
    python verification/compare_runs.py  <mesh> <run folder>          table of every cycle of one run

Run it from the project folder (the one with build_model.py), with plain Python or "abq2024 python".
<mesh> is the insert mesh file the run was built from (for example mesh/insert_020.inp);
<wear csv> is a wear_state_stepNNN.csv. The two runs may use different meshes: only integrated
quantities are compared (volume, deepest wear, scar area, scar position).
Volume = sum over the surface nodes of wear depth x node area on the unworn surface.
Frictional work = sum over the nodes of (work across + work along the orientation) x node area,
for the one gait cycle that the wear file belongs to. Cross-shear share = work across / total work.
"""
import os, sys, glob
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
_argv = sys.argv; sys.argv = sys.argv[:1]
import build_model as bm
sys.argv = _argv
SCAR_MM = 0.005          # a node belongs to the wear scar above this depth


def node_areas(mesh):
    X, H, top, top_nodes, _, _, _ = bm.prepare_insert(mesh, -1e9)
    F = H[:, bm.HEX_FACES][top]                      # (nf, 4) node labels of the top faces
    P = X[F-1]; a = 0.5*np.linalg.norm(np.cross(P[:, 2]-P[:, 0], P[:, 3]-P[:, 1]), axis=1)
    A = np.zeros(len(X)+1); np.add.at(A, F.ravel(), np.repeat(a/4.0, 4))
    return X, A


def measures(X, A, csv):
    w = np.zeros(len(X)+1); work = np.zeros((len(X)+1, 2))
    for l in open(csv).read().strip().split('\n')[1:]:
        p = l.split(','); n = int(p[0]); w[n] = float(p[1]); work[n] = float(p[3]), float(p[4])
    x = np.r_[0, X[:, 0]]; y = np.r_[0, X[:, 1]]; out = {}
    def depth_p99(m):
        # depth exceeded on only 1% of the scar area (a robust stand-in for the single deepest node)
        idx = np.where(m & (w > SCAR_MM))[0]
        if len(idx) == 0: return 0.0
        o = idx[np.argsort(w[idx])[::-1]]; cum = np.cumsum(A[o])
        return float(w[o][min(int(np.searchsorted(cum, 0.01*cum[-1])), len(o)-1)])
    for name, m in (('medial', x > 0), ('lateral', x < 0)):
        v = w*A*m; s = m & (w > SCAR_MM)
        fw = (work.sum(1)*A*m).sum(); fp = (work[:, 0]*A*m).sum()
        out[name] = dict(volume=v.sum(), deepest=(w*m).max(), scar_area=A[s].sum(),
                         depth_mean=v[s].sum()/max(A[s].sum(), 1e-30), depth_p99=depth_p99(m),
                         fwork=fw, cross_shear=fp/max(fw, 1e-30),
                         cx=(v*x).sum()/max(v.sum(), 1e-30), cy=(v*y).sum()/max(v.sum(), 1e-30))
    fw = (work.sum(1)*A).sum()
    out['total'] = dict(volume=out['medial']['volume']+out['lateral']['volume'], deepest=w.max(),
                        scar_area=out['medial']['scar_area']+out['lateral']['scar_area'],
                        fwork=fw, cross_shear=(work[:, 0]*A).sum()/max(fw, 1e-30))
    return out


def pct(a, b): return 100.0*(b-a)/a if a else float('nan')


if __name__ == '__main__':
    if len(sys.argv) == 3:                                  # one run, every cycle
        X, A = node_areas(sys.argv[1]); prev = 0.0
        print('step   volume mm3   in this step   medial   lateral   deepest mm   scar mm2   cross-shear of the step')
        for fn in sorted(glob.glob(os.path.join(sys.argv[2], 'wear_state_step*.csv'))):
            m = measures(X, A, fn); t = m['total']
            print('%s   %9.3f   %11.3f   %7.3f   %7.3f   %9.4f   %8.1f   %8.4f' % (os.path.basename(fn)[15:18], t['volume'], t['volume']-prev,
                  m['medial']['volume'], m['lateral']['volume'], t['deepest'], t['scar_area'], t['cross_shear']))
            prev = t['volume']
    elif len(sys.argv) == 5:
        Xa, Aa = node_areas(sys.argv[1]); a = measures(Xa, Aa, sys.argv[2])
        Xb, Ab = (Xa, Aa) if sys.argv[3] == sys.argv[1] else node_areas(sys.argv[3]); b = measures(Xb, Ab, sys.argv[4])
        print('A: %s\nB: %s\n' % (sys.argv[2], sys.argv[4]))
        print('%-40s %12s %12s %10s' % ('quantity', 'A', 'B', 'B vs A'))
        rows = [('wear volume, total (mm3)', 'total', 'volume'), ('wear volume, medial (mm3)', 'medial', 'volume'), ('wear volume, lateral (mm3)', 'lateral', 'volume'),
                ('deepest wear, medial (mm)', 'medial', 'deepest'), ('deepest wear, lateral (mm)', 'lateral', 'deepest'),
                ('depth on top 1% of scar, medial (mm)', 'medial', 'depth_p99'), ('depth on top 1% of scar, lateral (mm)', 'lateral', 'depth_p99'),
                ('mean depth in scar, medial (mm)', 'medial', 'depth_mean'), ('mean depth in scar, lateral (mm)', 'lateral', 'depth_mean'),
                ('scar area, medial (mm2)', 'medial', 'scar_area'), ('scar area, lateral (mm2)', 'lateral', 'scar_area'),
                ('frictional work of the cycle (N mm)', 'total', 'fwork'), ('cross-shear share of the work', 'total', 'cross_shear'),
                ('cross-shear share, medial', 'medial', 'cross_shear'), ('cross-shear share, lateral', 'lateral', 'cross_shear')]
        for lab, g, k in rows:
            print('%-40s %12.4f %12.4f %+9.2f%%' % (lab, a[g][k], b[g][k], pct(a[g][k], b[g][k])))
        for g in ('medial', 'lateral'):
            print('%-40s %12s %12s %7.2f mm' % ('scar centre shift, %s' % g, '(%.1f, %.1f)' % (a[g]['cx'], a[g]['cy']), '(%.1f, %.1f)' % (b[g]['cx'], b[g]['cy']),
                  np.hypot(b[g]['cx']-a[g]['cx'], b[g]['cy']-a[g]['cy'])))
    else:
        print(__doc__)
