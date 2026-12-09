"""
wear_map.py  -  step 4d: wear maps (volume per unit area and wear depth, seen from above)

One run, volume and depth side by side:
    python wear_map.py <run folder> [cycle] [options]
    python wear_map.py run_050_10_h080                 after the last wear cycle (for example 10 M)
    python wear_map.py run_050_10_h080 5               after 5 million cycles

Two runs, one figure for volume (run A | run B) and one for depth (run A | run B), drawn with the
same colour scale and at the same size in mm, so the maps can be compared directly:
    python wear_map.py compare <run folder A> <run folder B> [cycle] [options]
    python wear_map.py compare run_020_10_h080 run_050_10_h080

Options (key=value, anywhere after the folders):
    max=0.31        top of the depth scale in mm (volume scale = 100 x this, mm3 per cm2); default:
                    rounded up from the deepest node (of both runs in compare mode)
    min=0.005       depth in mm below which the surface is drawn as unworn (grey); default 0.005 mm,
                    the wear scar definition used for the scar area. min=0.026 looks like the
                    first band of the default Abaqus legend (0 to 0.31 mm in 12 bands)
    mesh=...  size=...   insert mesh and size json (one run only), if not found automatically
    out=...         output name (compare mode; default compare_<A>_vs_<B> in the current folder)

Run it from the project folder with plain Python (numpy, matplotlib), not abq2024 python. The insert
mesh and the size file are found from <run folder>/model_info.json and the tag in the run folder name.

Maps, anterior up, left knee medial on the right; the cross marks the dish low point:
  volume  wear volume removed per unit area, mm3 per cm2 (= wear depth in mm x 100)
  depth   wear depth, micron, with the deepest node of each compartment marked
Under each map: wear volume and share per compartment and the wear rate of the first and last wear
step (volume), or deepest wear, scar area (depth > 0.005 mm) and mean depth inside the scar (depth).
All numbers are computed as in wear_results.py (verification/compare_runs.py).

Writes <run folder>/wear_map_stepNNN.png and .pdf (one run), or <out>_volume.png/.pdf and
<out>_depth.png/.pdf (compare).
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
UNWORN = '#eef1f3'
CMAP = LinearSegmentedColormap.from_list('wear', ['#f9e3d6', '#f0c2a8', '#e0794f', '#b9431f', '#7a2510', '#2e0f06'])
CMAP.set_under(UNWORN)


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



def load_run(folder, step=None, mesh=None, size=None):
    info = {}
    if os.path.isfile(os.path.join(folder, 'model_info.json')):
        info = json.load(open(os.path.join(folder, 'model_info.json')))
    mesh = mesh or info.get('insert_mesh')
    if not mesh:
        raise SystemExit('insert mesh not known for %s: add mesh=mesh/insert_<tag>.inp' % folder)
    name = os.path.basename(os.path.normpath(folder))
    tag = re.match(r'run_(.+?)(_h\d+)?$', name)
    tag = tag.group(1) if tag else name
    if size is None:
        cand = os.path.join('geometry', 'size_%s.json' % tag)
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
    k = int(os.path.basename(fn)[15:18])

    X, H, top, _, _, _, _ = bm.prepare_insert(mesh, -1e9)
    F = H[:, bm.HEX_FACES][top]
    A = np.zeros(len(X) + 1); P = X[F - 1]
    a = 0.5 * np.linalg.norm(np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]), axis=1)
    np.add.at(A, F.ravel(), np.repeat(a / 4.0, 4))
    m = cr.measures(X, A, fn)
    v_first = cr.measures(X, A, wear_files[0])['total']['volume']
    prev = os.path.join(folder, 'wear_state_step%03d.csv' % (k - 1))
    v_prev = cr.measures(X, A, prev)['total']['volume'] if (k > first and os.path.isfile(prev)) else 0.0
    lows, sgn = [], 1.0
    if size:
        sj = json.load(open(size)); d = sj['insert']['dish_low']
        lows = [d['pos_x'][:2], d['neg_x'][:2]]; sgn = sj.get('medial_sign_x', 1.0)
    mk, lk = ('medial', 'lateral') if sgn > 0 else ('lateral', 'medial')   # compare_runs calls x > 0 "medial"
    size_lab = tag.split('_')
    label = 'Size %s' % size_lab[0] + (', %s mm insert' % size_lab[1] if len(size_lab) > 1 and size_lab[1].isdigit() else '')
    return dict(folder=folder, name=name, tag=tag, label=label, k=k, mcyc=(k - first + 1) * cyc / 1e6,
                X=X, F=F, w=read_depth(fn, len(X))[1:], lows=lows,
                med=X[:, 0] * sgn > 0, lat=X[:, 0] * sgn < 0, loops=outline_loops(F),
                M=m[mk], L=m[lk], T=m['total'],
                rate0=v_first / (cyc / 1e6), rate1=(m['total']['volume'] - v_prev) / (cyc / 1e6))


def draw_map(fig, rect, R, kind, dmax, dmin, box=None):
    """One map. kind 'volume' or 'depth'; dmax, dmin in mm; box = (x0, x1, y0, y1) to share the mm scale."""
    X, F = R['X'], R['F']
    f = 100.0 if kind == 'volume' else 1000.0
    val = R['w'] * f
    tri = Triangulation(X[:, 0], X[:, 1], np.vstack([F[:, [0, 1, 2]], F[:, [0, 2, 3]]]) - 1)
    x0, x1, y0, y1 = X[:, 0].min(), X[:, 0].max(), X[:, 1].min(), X[:, 1].max()
    ax = fig.add_axes(rect)
    ax.tripcolor(tri, val, cmap=CMAP, norm=plt.Normalize(dmin * f, dmax * f), shading='gouraud', rasterized=True)
    ax.triplot(tri, color='#d8dee3', lw=0.15, alpha=0.5)
    for lp in R['loops']:
        q = X[np.r_[lp, lp[0]] - 1]
        ax.plot(q[:, 0], q[:, 1], color=EDGE, lw=1.4)
    for p in R['lows']:
        ax.plot(*p, marker='+', ms=12, mew=1.3, color=INK)
    ax.text((x0 + x1) / 2, y1 + 1.0, 'anterior', ha='center', va='bottom', style='italic', color=INK2, fontsize=11)
    for side, msk in (('medial', R['med']), ('lateral', R['lat'])):
        xs = X[msk, 0].mean()
        ax.text(xs, y0 - 1.0, side, ha='center', va='top', style='italic', color=INK2, fontsize=11)
        if kind == 'volume':
            v = (R['M'] if side == 'medial' else R['L'])['volume']
            ax.text(xs, y1 - 0.12 * (y1 - y0), '%.1f mm³' % v, ha='center', va='center',
                    fontsize=14, fontweight='bold', color=INK)
        else:
            j = np.where(msk)[0][np.argmax(val[msk])]
            px, py = X[j, 0], X[j, 1]
            if side == 'medial':
                tx, ty = px - 0.12 * (x1 - x0), y1 - 0.08 * (y1 - y0)
            else:
                tx, ty = px, y0 + 0.09 * (y1 - y0)
            ax.annotate('%.0f micron' % val[j], xy=(px, py), xytext=(tx, ty), ha='center', va='center',
                        fontsize=13, fontweight='bold', color=INK,
                        arrowprops=dict(arrowstyle='-', color=INK, lw=1.0, shrinkA=8, shrinkB=0))
    ax.set_aspect('equal'); ax.axis('off')
    bx = box or (x0, x1, y0, y1)
    ax.set_xlim(bx[0] - 2, bx[1] + 2); ax.set_ylim(bx[2] - 4, bx[3] + 4)
    return ax


def colorbar(fig, rect, kind, dmax, dmin):
    f = 100.0 if kind == 'volume' else 1000.0
    cax = fig.add_axes(rect)
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(dmin * f, dmax * f)), cax=cax,
                      orientation='horizontal', extend='min' if dmin > 0 else 'neither', extendfrac=0.04)
    cb.outline.set_visible(False); cb.ax.tick_params(labelsize=9, colors=INK2, length=2)
    if dmin > 0:
        t = [v for v in cb.get_ticks() if v > dmin * f * 1.5 and v <= dmax * f * 1.0001]
        cb.set_ticks([dmin * f] + t)
        cb.set_ticklabels(['%g' % (dmin * f)] + ['%g' % v for v in t])
    lab = 'volume removed per unit area (mm³ per cm²)' if kind == 'volume' else 'wear depth (micron)'
    if dmin > 0:
        lab += ';  grey: below %g %s' % (dmin * f, 'mm³ per cm²' if kind == 'volume' else 'micron')
    cb.set_label(lab, fontsize=10, color=INK)


def table(fig, x, R, kind, y=0.225):
    M, L, T = R['M'], R['L'], R['T']
    if kind == 'volume':
        rows = [('Wear volume', ['%.1f mm³' % L['volume'], '%.1f mm³' % M['volume'], '%.1f mm³' % T['volume']]),
                ('Share of the total', ['%.0f%%' % (100 * L['volume'] / T['volume']), '%.0f%%' % (100 * M['volume'] / T['volume']), ''])]
        foot = 'Wear rate: %.1f mm³ per million cycles at the start, %.1f at the end' % (R['rate0'], R['rate1'])
    else:
        rows = [('Deepest wear', ['%.3f mm' % L['deepest'], '%.3f mm' % M['deepest'], '']),
                ('Wear scar area', ['%.0f mm²' % L['scar_area'], '%.0f mm²' % M['scar_area'], '%.0f mm²' % T['scar_area']])]
        foot = 'Mean depth inside the scar: %.2f mm lateral, %.2f mm medial' % (L['depth_mean'], M['depth_mean'])
    cols = [x, x + 0.20, x + 0.28, x + 0.36]
    for c, h in zip(cols[1:], ('Lateral', 'Medial', 'Total')):
        fig.text(c, y, h, fontsize=11, color=INK2)
    fig.lines.append(plt.Line2D([x, x + 0.42], [y - 0.015, y - 0.015], transform=fig.transFigure, color='#b8c0c6', lw=0.8))
    for r, (lab, vals) in enumerate(rows):
        yy = y - 0.06 - 0.05 * r
        fig.text(cols[0], yy, lab, fontsize=12, color=INK)
        for c, v in zip(cols[1:], vals):
            if v: fig.text(c, yy, v, fontsize=12, fontweight='bold', color=INK)
    fig.text(cols[0], y - 0.18, foot, fontsize=11, color=INK)


def save(fig, out):
    fig.savefig(out + '.png', dpi=200); fig.savefig(out + '.pdf'); plt.close(fig)
    print('written %s.png and .pdf' % out)


def main(folder, step=None, mesh=None, size=None, dmax=None, dmin=0.005):
    R = load_run(folder, step, mesh, size)
    dmax = dmax or nice_max(R['w'].max())
    fig = plt.figure(figsize=(16, 7.6), facecolor='white')
    for i, kind in enumerate(('volume', 'depth')):
        draw_map(fig, [0.03 + 0.5 * i, 0.36, 0.44, 0.60], R, kind, dmax, dmin)
        colorbar(fig, [0.03 + 0.5 * i + 0.11, 0.315, 0.22, 0.022], kind, dmax, dmin)
        table(fig, 0.06 + 0.5 * i, R, kind)
    fig.text(0.5, 0.985, '%s  -  %g million cycles (step %d)' % (R['name'], R['mcyc'], R['k']),
             ha='center', va='top', fontsize=10, color=INK2)
    fig.lines.append(plt.Line2D([0.5, 0.5], [0.08, 0.95], transform=fig.transFigure, color='#d5dadf', lw=0.8))
    report(R)
    save(fig, os.path.join(folder, 'wear_map_step%03d' % R['k']))


def compare(folder_a, folder_b, step=None, dmax=None, dmin=0.005, out=None):
    runs = [load_run(folder_a, step), load_run(folder_b, step)]
    dmax = dmax or nice_max(max(R['w'].max() for R in runs))
    # same mm per inch in both maps: one box that holds both inserts
    box = (min(R['X'][:, 0].min() for R in runs), max(R['X'][:, 0].max() for R in runs),
           min(R['X'][:, 1].min() for R in runs), max(R['X'][:, 1].max() for R in runs))
    out = out or 'compare_%s_vs_%s' % (runs[0]['tag'], runs[1]['tag'])
    for kind, title in (('volume', 'Wear volume'), ('depth', 'Wear depth')):
        fig = plt.figure(figsize=(16, 7.8), facecolor='white')
        for i, R in enumerate(runs):
            fig.text(0.03 + 0.5 * i + 0.22, 0.965, R['label'], ha='center', va='top', fontsize=15, fontweight='bold', color=INK)
            draw_map(fig, [0.03 + 0.5 * i, 0.36, 0.44, 0.56], R, kind, dmax, dmin, box)
            table(fig, 0.06 + 0.5 * i, R, kind, y=0.2)
        colorbar(fig, [0.39, 0.30, 0.22, 0.022], kind, dmax, dmin)
        cyc = runs[0]['mcyc']
        fig.text(0.5, 0.995, '%s after %g million cycles, same colour scale and same scale in mm' % (title, cyc),
                 ha='center', va='top', fontsize=10, color=INK2)
        fig.lines.append(plt.Line2D([0.5, 0.5], [0.36, 0.93], transform=fig.transFigure, color='#d5dadf', lw=0.8))
        save(fig, '%s_%s' % (out, kind))
    for R in runs: report(R)


def report(R):
    print('%s, step %d (%g M cycles): volume %.1f mm3 (lateral %.1f, medial %.1f), deepest %.3f / %.3f mm, scar %.0f mm2'
          % (R['name'], R['k'], R['mcyc'], R['T']['volume'], R['L']['volume'], R['M']['volume'],
             R['L']['deepest'], R['M']['deepest'], R['T']['scar_area']))


if __name__ == '__main__':
    args = sys.argv[1:]
    opt = dict(a.split('=', 1) for a in args if '=' in a)
    pos = [a for a in args if '=' not in a]
    if not pos:
        print(__doc__); sys.exit(1)
    dmax = float(opt['max']) if 'max' in opt else None
    dmin = float(opt.get('min', 0.005))
    if pos[0] == 'compare':
        if len(pos) < 3:
            print(__doc__); sys.exit(1)
        compare(pos[1], pos[2], pos[3] if len(pos) > 3 else None, dmax, dmin, opt.get('out'))
    else:
        main(pos[0], pos[1] if len(pos) > 1 else None, opt.get('mesh'), opt.get('size'), dmax, dmin)
