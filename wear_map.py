"""
wear_map.py  -  step 4d: wear maps of one run (volume per unit area and wear depth, top view)

    python wear_map.py <run folder> [cycle] [insert mesh] [size json]

    python wear_map.py run_050_10_h080                 last wear cycle (for example 10 M cycles)
    python wear_map.py run_050_10_h080 5               after 5 million cycles
    python wear_map.py run_050_10_h080 10 mesh/insert_050_10_h080.inp geometry/size_050_10.json

Run it from the project folder with plain Python (numpy, matplotlib). The insert mesh and the size
file are found from <run folder>/model_info.json and the tag in the run folder name; give them
explicitly if they are not found.

Two panels, seen from above (anterior up, left knee medial on the right):
  left   wear volume removed per unit area, mm3 per cm2 (= wear depth in mm x 100)
  right  wear depth, micron, with the deepest node of each compartment marked
Under each panel: wear volume and share per compartment, wear rate of the first and last wear
step, deepest wear, scar area (depth > 0.005 mm) and mean depth inside the scar. All numbers are
computed as in wear_results.py (verification/compare_runs.py). The cross marks the dish low point.

Writes <run folder>/wear_map_stepNNN.png (and .pdf).
"""
import os, re, sys, glob, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'verification'))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
import build_model as bm
sys.argv = _a
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.tri import Triangulation

INK, INK2, EDGE = '#1d2b36', '#5b6670', '#24404f'
CMAP = LinearSegmentedColormap.from_list('wear', ['#fbf4ef', '#f0c2a8', '#e0794f', '#b9431f', '#7a2510', '#2e0f06'])


def read_depth(csv, n):
    w = np.zeros(n + 1)
    for l in open(csv).read().strip().split('\n')[1:]:
        p = l.split(','); w[int(p[0])] = float(p[1])
    return w


def outline_loops(F):
    """Boundary edges of the top faces (used by one face only), chained into closed loops."""
    cnt = {}
    for f in F:
        for a, b in zip(f, np.roll(f, -1)):
            k = (min(a, b), max(a, b)); cnt[k] = cnt.get(k, 0) + 1
    nb = {}
    for (a, b), c in cnt.items():
        if c == 1:
            nb.setdefault(a, []).append(b); nb.setdefault(b, []).append(a)
    loops, seen = [], set()
    for s in nb:
        if s in seen: continue
        loop, prev, cur = [s], None, s; seen.add(s)
        while True:
            nxt = [v for v in nb[cur] if v != prev and v not in seen]
            if not nxt: break
            prev, cur = cur, nxt[0]; loop.append(cur); seen.add(cur)
        loops.append(loop)
    return loops


def nice_max(v):
    for s in (1, 2, 2.5, 3, 4, 5, 6, 8, 10):
        m = s * 10 ** np.floor(np.log10(max(v, 1e-12)))
        if m >= v: return m
    return v


def main(folder, step=None, mesh=None, size=None):
    info = {}
    if os.path.isfile(os.path.join(folder, 'model_info.json')):
        info = json.load(open(os.path.join(folder, 'model_info.json')))
    mesh = mesh or info.get('insert_mesh')
    if not mesh:
        raise SystemExit('insert mesh not known: python wear_map.py %s <step> mesh/insert_<tag>.inp' % folder)
    if size is None:
        m = re.match(r'run_(.+?)(_h\d+)?$', os.path.basename(os.path.normpath(folder)))
        cand = os.path.join('geometry', 'size_%s.json' % m.group(1)) if m else ''
        size = cand if os.path.isfile(cand) else None
    first = int(info.get('first_wear_step', 6)); cyc = float(info.get('cycles_per_step', 1e6))
    files = sorted(glob.glob(os.path.join(folder, 'wear_state_step*.csv')))
    wear_files = [f for f in files if int(os.path.basename(f)[15:18]) >= first]
    if not wear_files:
        raise SystemExit('no wear_state_step*.csv from step %d on in %s' % (first, folder))
    # <step> is the wear cycle number: 1 = after the first wear step (step 6 of the job), 10 = step 15
    fn = wear_files[-1] if step is None else os.path.join(folder, 'wear_state_step%03d.csv' % (first - 1 + int(step)))
    if not os.path.isfile(fn):
        raise SystemExit('not found: %s' % fn)
    k = int(os.path.basename(fn)[15:18]); mcyc = (k - first + 1) * cyc / 1e6

    X, H, top, _, _, _, _ = bm.prepare_insert(mesh, -1e9)
    F = H[:, bm.HEX_FACES][top]
    A = np.zeros(len(X) + 1); P = X[F - 1]
    a = 0.5 * np.linalg.norm(np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]), axis=1)
    np.add.at(A, F.ravel(), np.repeat(a / 4.0, 4))
    w = read_depth(fn, len(X))
    m = cr.measures(X, A, fn)
    # wear rate of the first and of this wear step (mm3 per million cycles)
    v_first = cr.measures(X, A, wear_files[0])['total']['volume']
    prev = os.path.join(folder, 'wear_state_step%03d.csv' % (k - 1))
    v_prev = cr.measures(X, A, prev)['total']['volume'] if (k > first and os.path.isfile(prev)) else 0.0
    rate0 = v_first / (cyc / 1e6)
    rate1 = (m['total']['volume'] - v_prev) / (cyc / 1e6)

    # triangulate the top faces in plan view (node labels are 1-based)
    tri = Triangulation(X[:, 0], X[:, 1], np.vstack([F[:, [0, 1, 2]], F[:, [0, 2, 3]]]) - 1)
    wd = w[1:]
    lows = []
    if size:
        d = json.load(open(size))['insert']['dish_low']
        lows = [d['pos_x'][:2], d['neg_x'][:2]]
    sgn = 1.0
    if size:
        sgn = json.load(open(size)).get('medial_sign_x', 1.0)
    med, lat = (X[:, 0] * sgn > 0), (X[:, 0] * sgn < 0)
    mk = 'medial' if sgn > 0 else 'lateral'      # compare_runs calls x > 0 "medial"
    lk = 'lateral' if sgn > 0 else 'medial'
    loops = outline_loops(F)
    x0, x1 = X[:, 0].min(), X[:, 0].max(); y0, y1 = X[:, 1].min(), X[:, 1].max()

    fig = plt.figure(figsize=(16, 7.6), facecolor='white')
    panels = [
        ('volume', wd * 100.0, 'volume removed per unit area (mm³ per cm²)'),
        ('depth', wd * 1000.0, 'wear depth (micron)'),
    ]
    for i, (kind, val, lab) in enumerate(panels):
        ax = fig.add_axes([0.03 + 0.5 * i, 0.36, 0.44, 0.60])
        vmax = nice_max(val.max())
        ax.tripcolor(tri, val, cmap=CMAP, vmin=0, vmax=vmax, shading='gouraud', rasterized=True)
        ax.triplot(tri, color='#d8dee3', lw=0.15, alpha=0.5)
        for lp in loops:
            q = X[np.r_[lp, lp[0]] - 1]
            ax.plot(q[:, 0], q[:, 1], color=EDGE, lw=1.4)
        for p in lows:
            ax.plot(*p, marker='+', ms=12, mew=1.3, color=INK)
        ax.text((x0 + x1) / 2, y1 + 1.0, 'anterior', ha='center', va='bottom', style='italic', color=INK2, fontsize=11)
        for side, msk in (('medial', med), ('lateral', lat)):
            xs = X[msk, 0].mean()
            ax.text(xs, y0 - 1.0, side, ha='center', va='top', style='italic', color=INK2, fontsize=11)
            if kind == 'volume':
                v = m[mk if side == 'medial' else lk]['volume']
                ax.text(xs, y1 - 0.12 * (y1 - y0), '%.1f mm³' % v, ha='center', va='center',
                        fontsize=14, fontweight='bold', color=INK)
            else:
                j = np.where(msk)[0][np.argmax(wd[msk])]
                px, py = X[j, 0], X[j, 1]
                ty = y1 - 0.08 * (y1 - y0) if py < (y0 + y1) / 2 + 0.25 * (y1 - y0) and side == 'medial' else y0 + 0.02 * (y1 - y0)
                if side == 'lateral': ty = y0 + 0.09 * (y1 - y0)
                tx = px - 0.12 * (x1 - x0) if side == 'medial' else px
                ax.annotate('%.0f micron' % val[j], xy=(px, py), xytext=(tx, ty), ha='center', va='center',
                            fontsize=13, fontweight='bold', color=INK,
                            arrowprops=dict(arrowstyle='-', color=INK, lw=1.0, shrinkA=8, shrinkB=0))
        ax.set_aspect('equal'); ax.axis('off')
        ax.set_xlim(x0 - 2, x1 + 2); ax.set_ylim(y0 - 4, y1 + 4)
        cax = fig.add_axes([0.03 + 0.5 * i + 0.11, 0.315, 0.22, 0.022])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, vmax)), cax=cax, orientation='horizontal')
        cb.outline.set_visible(False); cb.ax.tick_params(labelsize=9, colors=INK2, length=2)
        cb.set_label(lab, fontsize=10, color=INK)

    # tables under the panels
    M, L, T = m[mk], m[lk], m['total']
    def table(x, rows, foot):
        cols = [x + 0.0, x + 0.20, x + 0.28, x + 0.36]
        for c, h in zip(cols[1:], ('Lateral', 'Medial', 'Total')):
            fig.text(c, 0.225, h, fontsize=11, color=INK2)
        fig.lines.append(plt.Line2D([x, x + 0.42], [0.21, 0.21], transform=fig.transFigure, color='#b8c0c6', lw=0.8))
        for r, (lab, vals) in enumerate(rows):
            yy = 0.165 - 0.05 * r
            fig.text(cols[0], yy, lab, fontsize=12, color=INK)
            for c, v in zip(cols[1:], vals):
                if v: fig.text(c, yy, v, fontsize=12, fontweight='bold', color=INK)
        fig.text(cols[0], 0.045, foot, fontsize=11, color=INK)
    table(0.06, [('Wear volume', ['%.1f mm³' % L['volume'], '%.1f mm³' % M['volume'], '%.1f mm³' % T['volume']]),
                 ('Share of the total', ['%.0f%%' % (100 * L['volume'] / T['volume']), '%.0f%%' % (100 * M['volume'] / T['volume']), ''])],
          'Wear rate: %.1f mm³ per million cycles at the start, %.1f at the end' % (rate0, rate1))
    table(0.56, [('Deepest wear', ['%.3f mm' % L['deepest'], '%.3f mm' % M['deepest'], '']),
                 ('Wear scar area', ['%.0f mm²' % L['scar_area'], '%.0f mm²' % M['scar_area'], '%.0f mm²' % T['scar_area']])],
          'Mean depth inside the scar: %.2f mm lateral, %.2f mm medial' % (L['depth_mean'], M['depth_mean']))
    fig.text(0.5, 0.985, '%s  -  %g million cycles (step %d)' % (os.path.basename(os.path.normpath(folder)), mcyc, k),
             ha='center', va='top', fontsize=10, color=INK2)
    fig.lines.append(plt.Line2D([0.5, 0.5], [0.08, 0.95], transform=fig.transFigure, color='#d5dadf', lw=0.8))
    out = os.path.join(folder, 'wear_map_step%03d' % k)
    fig.savefig(out + '.png', dpi=200); fig.savefig(out + '.pdf'); plt.close(fig)
    print('%s, step %d (%g M cycles): volume %.1f mm3 (lateral %.1f, medial %.1f), deepest %.3f / %.3f mm, scar %.0f mm2'
          % (folder, k, mcyc, T['volume'], L['volume'], M['volume'], L['deepest'], M['deepest'], T['scar_area']))
    print('written %s.png and .pdf' % out)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    a = sys.argv[1:] + [None] * 3
    main(a[0], a[1], a[2], a[3])
