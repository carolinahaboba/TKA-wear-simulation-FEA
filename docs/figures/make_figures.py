"""
make_figures.py  -  draws every figure of the documentation (docs/img/)

    python docs/figures/make_figures.py

Run from the repository root. Needs numpy, matplotlib and pillow. The loading figures are drawn
from amplitudes.inp (the ISO 14243-1 waveforms used by the model); the implant drawings are
generic schematics, not CAD.
"""
import os, re, io
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch, Rectangle, Circle, Arc, FancyBboxPatch
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, 'docs', 'img')
os.makedirs(OUT, exist_ok=True)

# palette (validated categorical order) and text inks
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = ('#257de0', '#f47230', '#00b894', '#f2a600',
                                                         '#ee7fac', '#008a17', '#6a4ce2', '#ec4647')
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
METAL, METAL_EDGE = '#c9ced6', '#7d8590'
PE, PE_EDGE = '#f3efe2', '#9a8f6a'
SERUM = '#dcecf9'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#999999', 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titleweight': 'bold',
                     'axes.titlesize': 10, 'axes.titlecolor': INK, 'text.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False})


# ----------------------------------------------------------------------------- ISO waveforms
def read_amplitudes(path=os.path.join(ROOT, 'amplitudes.inp')):
    s = open(path).read(); out = {}
    for blk in s.split('*Amplitude')[1:]:
        name = re.search(r'name=(\w+)', blk).group(1)
        v = np.array([[float(x) for x in l.split(',')[:2]] for l in blk.split('\n')[1:]
                      if re.match(r'^\s*[-\d.]', l)])
        out[name] = v
    t = out['force_newIso'][:, 0]
    w = out['flex_newIso']                                     # flexion velocity, rad/s
    ang = np.degrees(np.r_[0, np.cumsum(0.5*(w[1:, 1]+w[:-1, 1])*np.diff(w[:, 0]))])
    return dict(t=t, axial=out['force_newIso'][:, 1], ap=out['ap_newIso'][:, 1],
                ie=out['irot_newIso'][:, 1], flex=ang)


ISO = read_amplitudes()
def iso_at(t):
    return {k: float(np.interp(t, ISO['t'], ISO[k])) for k in ('axial', 'ap', 'ie', 'flex')}


SERIES = [('axial', 'Axial force (N)', BLUE), ('flex', 'Flexion angle (deg)', VIOLET),
          ('ap', 'AP force (N)', ORANGE), ('ie', 'IE torque (N m)', AQUA)]


def style(ax):
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.tick_params(length=0)


def fig_waveforms():
    fig, axs = plt.subplots(2, 2, figsize=(9, 5.4), sharex=True)
    def ext(k, lo=0.0, hi=1.0, fn=np.argmax):
        m = (ISO['t'] >= lo) & (ISO['t'] <= hi); i = np.where(m)[0][fn(ISO[k][m])]
        return ISO['t'][i], ISO[k][i]
    marks = {'axial': [(ext('axial', 0, 0.3), 'peak %.0f N at %.0f%%', (8, -14)), (ext('axial', 0.3, 0.6), '%.0f N at %.0f%%', (8, -14))],
             'flex': [(ext('flex'), 'max %.0f deg at %.0f%%', (8, -14))],
             'ap': [(ext('ap', fn=np.argmin), '%.0f N at %.0f%%', (8, -4)), (ext('ap', 0, 0.3), '%+.0f N at %.0f%%', (8, -14))],
             'ie': [(ext('ie'), '%+.0f N m at %.0f%%', (8, -14)), (ext('ie', fn=np.argmin), '%.0f N m at %.0f%%', (8, -4))]}
    for ax, (k, lab, c) in zip(axs.ravel(), SERIES):
        style(ax); ax.plot(100*ISO['t'], ISO[k], color=c, lw=2)
        ax.axhline(0, color='#999999', lw=0.8)
        ax.set_title(lab, loc='left', pad=8); ax.set_xlim(0, 100)
        lo, hi = ISO[k].min(), ISO[k].max(); ax.set_ylim(lo-0.12*(hi-lo), hi+0.12*(hi-lo))
        for (t, y), txt, off in marks[k]:
            ax.plot(100*t, y, 'o', ms=6, color=c, mec='white', mew=1.5)
            ax.annotate(txt % (y, 100*t), (100*t, y), xytext=off, textcoords='offset points', fontsize=8, color=INK2)
    for ax in axs[1]:
        ax.set_xlabel('gait cycle (%)')
    fig.suptitle('ISO 14243-1:2009 force-controlled gait cycle (1 cycle = 1 s at 1 Hz)', fontweight='bold')
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(OUT, 'iso_waveforms.png'), dpi=150, facecolor='white'); plt.close(fig)


# ----------------------------------------------------------------------------- schematic parts
def rot(P, c, deg):
    a = np.radians(deg); R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return (P-c) @ R.T + c


def femur_outline(c=(0.0, 20.0), R=20.0, t=5.0):
    """sagittal J-shaped femoral component (Y anterior to the right, Z up), at 0 deg flexion"""
    c = np.asarray(c)
    a = np.radians(np.linspace(-35, 112, 80))                  # from anterior-distal round to posterior
    outer = c + R*np.c_[-np.sin(a), -np.cos(a)]
    inner = c + (R-t)*np.c_[-np.sin(a[::-1]), -np.cos(a[::-1])]
    fl_o = outer[0] + np.array([4.0, 24.0]); fl_i = inner[-1] + np.array([4.0, 22.0])
    return np.vstack([fl_o, outer, inner, fl_i])


def insert_profile(y0=-20, y1=20, zb=-8.0):
    y = np.linspace(y0, y1, 60); z = 0.011*y**2
    return np.vstack([[y0, zb], np.c_[y, z], [y1, zb]])


def arrow(ax, p, d, color, lw=2.2, ms=14, **kw):
    ax.add_patch(FancyArrowPatch(p, (p[0]+d[0], p[1]+d[1]), arrowstyle='-|>', mutation_scale=ms,
                                 color=color, lw=lw, shrinkA=0, shrinkB=0, **kw))


def spring(ax, p0, p1, n=6, amp=1.2, color=INK2):
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    d = p1-p0; L = np.linalg.norm(d); u = d/L; v = np.array([-u[1], u[0]])
    s = np.linspace(0.2, 0.8, 2*n+1); pts = [p0, p0+0.2*d]
    for i, si in enumerate(s[1:-1]):
        pts.append(p0+si*d+(amp if i % 2 else -amp)*v)
    pts += [p0+0.8*d, p1]; P = np.array(pts)
    ax.plot(P[:, 0], P[:, 1], color=color, lw=1.3)


def ground(ax, x, y, w=6, vertical=False, color=INK2):
    if vertical:
        ax.plot([x, x], [y-w/2, y+w/2], color=color, lw=1.5)
        for k in np.linspace(-w/2, w/2, 6):
            ax.plot([x, x-1.2], [y+k, y+k-1.2], color=color, lw=0.8)
    else:
        ax.plot([x-w/2, x+w/2], [y, y], color=color, lw=1.5)
        for k in np.linspace(-w/2, w/2, 6):
            ax.plot([x+k, x+k-1.2], [y, y-1.2], color=color, lw=0.8)


def curved_arrow(ax, c, r, a0, a1, color, lw=2.2):
    a = np.radians(np.linspace(a0, a1, 40)); P = np.c_[c[0]+r*np.cos(a), c[1]+r*np.sin(a)]
    ax.plot(P[:-2, 0], P[:-2, 1], color=color, lw=lw)
    ax.add_patch(FancyArrowPatch(P[-3], P[-1], arrowstyle='-|>', mutation_scale=13, color=color, lw=lw))


# ----------------------------------------------------------------------------- model + BC figure
def draw_sagittal(ax, t, labels=True):
    v = iso_at(t); fc = np.array([0.0, 20.0])
    ax.set_xlim(-38, 38); ax.set_ylim(-24, 52); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title('Sagittal view (medial side)', loc='left')
    # insert and fixed slab
    ax.add_patch(Polygon(insert_profile(), closed=True, fc=PE, ec=PE_EDGE, lw=1.2))
    ax.add_patch(Rectangle((-20, -8), 40, 2.6, fc='none', ec=PE_EDGE, lw=0, hatch='////', alpha=0.6))
    ax.plot(0, -8.6, 'o', ms=7, color=INK, zorder=5)
    # femoral component rotated by the flexion angle
    F = rot(femur_outline(fc), fc, v['flex'])
    ax.add_patch(Polygon(F, closed=True, fc=METAL, ec=METAL_EDGE, lw=1.2))
    shaft = rot(np.array([fc, fc+[0, 28]]), fc, v['flex'])
    ax.plot(shaft[:, 0], shaft[:, 1], ls='--', color=INK2, lw=1.2)
    ax.plot(*fc, 'o', ms=7, color=INK, zorder=5)
    curved_arrow(ax, fc, 9, 80, 80+max(v['flex'], 8)*1.6, VIOLET)
    # loads on the tibial side (RPPOLY)
    p = np.array([0.0, -8.6])
    arrow(ax, (0, -22.5), (0, 13.0*v['axial']/2600+0.5), BLUE)
    if abs(v['ap']) > 3:
        arrow(ax, p+[0, -2.5], (14*v['ap']/265, 0), ORANGE)
    spring(ax, (-33, -8.6), (-1, -8.6)); ground(ax, -33, -8.6, vertical=True)
    ax.text(-36, 50, 'flexion %4.1f deg' % v['flex'], color=VIOLET, fontsize=9, fontweight='bold')
    ax.text(-36, 46, 'axial  %5.0f N' % v['axial'], color=BLUE, fontsize=9, fontweight='bold')
    ax.text(-36, 42, 'AP     %+5.0f N' % v['ap'], color=ORANGE, fontsize=9, fontweight='bold')
    if labels:
        ax.annotate('RPFEM (flexion axis):\nflexion prescribed,\nother 5 DOF fixed', fc, xytext=(19, 30), fontsize=7.5,
                    color=INK2, arrowprops=dict(arrowstyle='-', color=INK2, lw=0.8))
        ax.text(4, -13.2, 'RPPOLY', fontsize=7.5, color=INK2)
        ax.text(-34, -19.5, 'AP restraint (CR):\n+-2.5 mm free, then\n44 / 9.3 N/mm', fontsize=7.5, color=INK2)
        ax.text(21, -7.5, 'fixed slab\n(kinematic\ncoupling)', fontsize=7.5, color=INK2)
        ax.text(21, 2.5, 'UHMWPE\ninsert', fontsize=7.5, color=PE_EDGE)
        ax.text(-37, 28, 'CoCr femoral\ncomponent\n(rigid)', fontsize=7.5, color=METAL_EDGE)
        ax.text(1.5, -21.5, 'axial force', fontsize=7.5, color=BLUE)
        ax.annotate('anterior', (37, -23), (27, -23), fontsize=7.5, color=INK2, va='center',
                    arrowprops=dict(arrowstyle='->', color=INK2))


def insert_footprint(w=58.0, d=40.0):
    a = np.linspace(0, 2*np.pi, 200)
    x = 0.5*w*np.sign(np.cos(a))*np.abs(np.cos(a))**0.55
    y = 5 + 0.5*d*np.sign(np.sin(a))*np.abs(np.sin(a))**0.7
    notch = (y < -8) & (np.abs(x) < 7)                           # posterior notch (CR)
    y[notch] = -8 + 0.2*(np.abs(x[notch]))
    return np.c_[x, y]


def draw_top(ax, t, labels=True):
    v = iso_at(t); W = 58.0; xo = 0.07*W
    ax.set_xlim(-38, 38); ax.set_ylim(-24, 40); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title('Top view (left knee, medial = +X)', loc='left')
    ax.add_patch(Polygon(insert_footprint(W), closed=True, fc=PE, ec=PE_EDGE, lw=1.2))
    for s in (-1, 1):
        ax.add_patch(Circle((s*18, 1), 8, fc='#ebe5d0', ec='none'))
    ax.plot([0, 0], [-20, 32], ls=':', color=INK2, lw=1)
    ax.plot([-33, 33], [1, 1], ls='--', color=VIOLET, lw=1)
    ax.plot(xo, 1, 'o', ms=7, color=INK, zorder=5)
    r = 3 + 5*abs(v['ie'])/6
    if abs(v['ie']) > 0.15:
        a0, a1 = (60, 300) if v['ie'] < 0 else (300, 60)       # +ie: internal rotation, about -Z on a left knee
        curved_arrow(ax, (xo, 1), r, a0, a1, AQUA)
    if abs(v['ap']) > 3:
        arrow(ax, (xo, 1), (0, 12*v['ap']/265), ORANGE)
    ax.text(-36, 36, 'IE torque %+4.1f N m' % v['ie'], color=AQUA, fontsize=9, fontweight='bold')
    if labels:
        ax.annotate('', (0, -15), (xo, -15), arrowprops=dict(arrowstyle='<->', color=INK2, lw=1))
        ax.text(xo+1, -17.5, 'axial load line 0.07 x W medial', fontsize=7.5, color=INK2)
        ax.text(-36, 3.5, 'flexion axis', fontsize=7.5, color=VIOLET)
        ax.text(-36, -21, 'IE restraint: +-6 deg free, then 0.36 N m/deg', fontsize=7.5, color=INK2)
        ax.text(-2, 33, 'anterior', fontsize=7.5, color=INK2)


def draw_traces(axs, t):
    for ax, (k, lab, c) in zip(axs, SERIES):
        ax.cla(); style(ax)
        ax.plot(100*ISO['t'], ISO[k], color=c, lw=1.8)
        y = np.interp(t, ISO['t'], ISO[k])
        ax.axvline(100*t, color=INK2, lw=1)
        ax.plot(100*t, y, 'o', ms=7, color=c, mec='white', mew=1.5, zorder=5)
        ax.set_xlim(0, 100); ax.set_ylabel(lab, fontsize=8)
        ax.tick_params(labelsize=7.5)
        if k != 'ie':
            ax.set_xticklabels([])
    axs[-1].set_xlabel('gait cycle (%)', fontsize=8)
    axs[0].set_title('ISO 14243-1 inputs', loc='left')


def bc_figure(t, dpi):
    fig = plt.figure(figsize=(12.5, 5.6))
    gs = fig.add_gridspec(4, 3, width_ratios=[1.15, 1.0, 0.95], wspace=0.12, hspace=0.25,
                          left=0.01, right=0.985, top=0.9, bottom=0.08)
    a1 = fig.add_subplot(gs[:, 0]); a2 = fig.add_subplot(gs[:, 1])
    tr = [fig.add_subplot(gs[i, 2]) for i in range(4)]
    draw_sagittal(a1, t); draw_top(a2, t); draw_traces(tr, t)
    fig.suptitle('Finite element model: boundary conditions and ISO 14243-1 loads   (t = %2d%% of the gait cycle)'
                 % round(100*t), fontweight='bold', x=0.01, ha='left')
    buf = io.BytesIO(); fig.savefig(buf, dpi=dpi, facecolor='white'); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert('RGB')


def save_gif(frames, path, ms):
    pal = [f.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for f in frames]
    pal[0].save(path, save_all=True, append_images=pal[1:], duration=ms, loop=0, optimize=True)


def fig_bcs():
    bc_figure(0.13, 150).save(os.path.join(OUT, 'model_bcs.png'))
    frames = [bc_figure(t, 72) for t in np.arange(0, 1.0, 0.02)]
    save_gif(frames, os.path.join(OUT, 'model_bcs.gif'), 120)


# ----------------------------------------------------------------------------- simulator -> FEA
SIM_DAYS_RUN = 1e7/86400.0           # 10 M cycles at 1 Hz, continuous
SIM_DAYS_TOTAL = 140.0               # with a stop every 0.5 M cycles (cleaning, weighing, new serum)
FEA_SETUP_H, FEA_CYCLE_H = 2.5, 2.0  # reference implant, 0.60 mm mesh, 8 cores (about 22.5 h in total)


def draw_simulator(ax, phase, cycles):
    v = iso_at(phase % 1.0)
    ax.set_xlim(-50, 50); ax.set_ylim(-48, 62); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title('Knee wear simulator (one station)', loc='left')
    # frame
    for x in (-42, 42):
        ax.add_patch(Rectangle((x-2, -44), 4, 100, fc='#e3e6ea', ec=METAL_EDGE, lw=1))
    ax.add_patch(Rectangle((-44, 52), 88, 5, fc='#e3e6ea', ec=METAL_EDGE, lw=1))
    ax.add_patch(Rectangle((-44, -46), 88, 4, fc='#e3e6ea', ec=METAL_EDGE, lw=1))
    # flexion arm with the femoral component
    fc = np.array([0.0, 20.0])
    arm = rot(np.array([[-3, 20], [3, 20], [3, 52], [-3, 52]]), fc, v['flex'])
    ax.add_patch(Polygon(arm, closed=True, fc='#d5d9df', ec=METAL_EDGE, lw=1))
    ax.add_patch(Polygon(rot(femur_outline(fc), fc, v['flex']), closed=True, fc=METAL, ec=METAL_EDGE, lw=1.2))
    ax.plot(*fc, 'o', ms=6, color=INK)
    curved_arrow(ax, fc, 10, 80, 80+max(v['flex'], 8)*1.6, VIOLET)
    # chamber with serum
    ax.add_patch(Rectangle((-30, -16), 60, 20, fc=SERUM, ec='#8db8de', lw=1.2))
    ax.add_patch(Polygon(insert_profile(), closed=True, fc=PE, ec=PE_EDGE, lw=1.2))
    ax.add_patch(Rectangle((-22, -12), 44, 4, fc=METAL, ec=METAL_EDGE, lw=1))
    # carriage and actuators
    ax.add_patch(Rectangle((-24, -20), 48, 4, fc='#e3e6ea', ec=METAL_EDGE, lw=1))
    ax.add_patch(Rectangle((-4, -42), 8, 22, fc='#d5d9df', ec=METAL_EDGE, lw=1))
    arrow(ax, (9, -40), (0, 16*v['axial']/2600+0.5), BLUE)
    if abs(v['ap']) > 3:
        arrow(ax, (-24 if v['ap'] > 0 else 24, -18), (14*v['ap']/265, 0), ORANGE)
    if abs(v['ie']) > 0.15:
        ax.add_patch(Arc((0, -24), 26, 6, theta1=200, theta2=340, color=AQUA, lw=2.2))
    spring(ax, (-40, -18), (-24, -18), n=4, amp=1.0)
    ax.text(-38, -26, 'soft-tissue\nrestraint', fontsize=7.5, color=INK2)
    ax.text(12, -38, 'axial force', fontsize=7.5, color=BLUE)
    ax.text(16, -27, 'IE torque', fontsize=7.5, color=AQUA)
    ax.text(-28, 6, 'serum, 37 C', fontsize=7.5, color='#4a7fb0')
    ax.text(5, 40, 'flexion arm', fontsize=7.5, color=VIOLET)
    ax.text(-48, 59.5, '1 Hz  |  cycles %s' % format(int(cycles), ','), fontsize=9, fontweight='bold')


def sim_fea_frame(stage, g, phase, dpi=72):
    """stage 'setup' (g = fraction of the FEA setup) or 'run' (g = fraction of 10 M cycles)"""
    fig = plt.figure(figsize=(12.5, 5.8))
    gs = fig.add_gridspec(3, 2, width_ratios=[0.9, 1.35], height_ratios=[1.0, 1.0, 1.25],
                          left=0.01, right=0.98, top=0.9, bottom=0.08, wspace=0.12, hspace=0.6)
    a = fig.add_subplot(gs[:, 0])
    cycles = 0 if stage == 'setup' else 1e7*g
    draw_simulator(a, phase, cycles)
    # --- FEA step bar
    b = fig.add_subplot(gs[0, 1]); b.set_xlim(0, 15); b.set_ylim(0, 1); b.axis('off')
    b.set_title('Finite element model: 15 steps', loc='left')
    fea_h = FEA_SETUP_H*g if stage == 'setup' else FEA_SETUP_H + FEA_CYCLE_H*10*g
    cur = (1 + int(min(g, 0.999)*5)) if stage == 'setup' else 6 + min(int(g*10), 9)
    for k in range(1, 16):
        c = '#d0d4da' if k <= 4 else VIOLET if k == 5 else BLUE
        done = k < cur or (stage == 'run' and g >= 1)
        alpha = 1.0 if (k == cur and not (stage == 'run' and g >= 1)) else 0.85 if done else 0.25
        b.add_patch(Rectangle((k-1+0.04, 0.25), 0.92, 0.45, fc=c, alpha=alpha, ec='white', lw=2))
        b.text(k-0.5, 0.05, ('%d' % k) if k <= 5 else '%dM' % (k-5), ha='center', fontsize=7.5, color=INK2)
    b.text(0.0, 0.85, 'setup 1-4', fontsize=7.5, color=INK2)
    b.text(4.0, 0.85, 'orient.', fontsize=7.5, color=VIOLET)
    b.text(5.1, 0.85, 'wear cycles: 1 simulated gait cycle (1 s, >= 100 increments) = 1 M simulator cycles',
           fontsize=7.5, color=BLUE)
    # --- elapsed time bars
    c = fig.add_subplot(gs[1, 1]); c.set_xlim(0, 1); c.set_ylim(0, 2); c.axis('off')
    c.set_title('Time to reach 10 million cycles', loc='left')
    sim_days = 0 if stage == 'setup' else SIM_DAYS_TOTAL*g
    for y, frac, col, txt in ((1.15, sim_days/SIM_DAYS_TOTAL, ORANGE,
                               'Simulator: %5.1f days   (10 M cycles at 1 Hz = 116 days of running, ~4-5 months with stops)' % sim_days),
                              (0.15, fea_h/(FEA_SETUP_H+10*FEA_CYCLE_H), BLUE,
                               'FEA: %4.1f h   (~23 h on 8 CPU cores for the whole 10 M cycles)' % fea_h)):
        c.add_patch(Rectangle((0, y), 1, 0.38, fc='#eeeeee', ec='none'))
        c.add_patch(Rectangle((0, y), max(frac, 0.002), 0.38, fc=col, ec='none'))
        c.text(0, y+0.48, txt, fontsize=8.5, color=INK)
    # --- wear vs cycles
    d = fig.add_subplot(gs[2, 1]); style(d)
    d.set_xlim(0, 10.2); d.set_ylim(0, 1.08); d.set_xlabel('million cycles', fontsize=8)
    d.set_ylabel('wear volume\n(illustrative)', fontsize=8); d.set_yticklabels([])
    d.set_title('Measured / computed wear', loc='left')
    mc = 0 if stage == 'setup' else 10*g
    xs = np.arange(0.5, mc+1e-9, 0.5); xf = np.arange(1, mc+1e-9, 1.0)
    d.plot(xs, xs/10 + 0.012*np.sin(3*xs), 's', ms=6, mfc='white', mec=ORANGE, mew=1.6,
           label='simulator: gravimetric, every 0.5 M cycles (ISO 14243-2)')
    d.plot(xf, xf/10*0.985, 'o', ms=6, color=BLUE, mec='white', mew=1.2, label='FEA: end of every wear step (1 M cycles)')
    d.legend(loc='upper left', fontsize=7.5, frameon=False)
    stage_txt = 'FEA setup and orientation cycle (no wear)' if stage == 'setup' else \
        'running: %.1f million cycles' % (10*g)
    fig.suptitle('From the ISO 14243 knee simulator to the finite element model   |   %s' % stage_txt,
                 fontweight='bold', x=0.01, ha='left')
    buf = io.BytesIO(); fig.savefig(buf, dpi=dpi, facecolor='white'); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert('RGB')


def fig_simulator():
    frames = []; ph = 0.0
    for g in np.linspace(0, 1, 8):
        frames.append(sim_fea_frame('setup', g, ph)); ph += 0.11
    for g in np.linspace(0, 1, 61):
        frames.append(sim_fea_frame('run', g, ph)); ph += 0.11
    for _ in range(10):
        frames.append(sim_fea_frame('run', 1.0, ph)); ph += 0.11
    save_gif(frames, os.path.join(OUT, 'simulator_to_fea.gif'), 140)
    sim_fea_frame('run', 0.45, 0.13, dpi=130).save(os.path.join(OUT, 'simulator_to_fea.png'))


# ----------------------------------------------------------------------------- wear law figure
def fig_wear_law():
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.0), gridspec_kw=dict(width_ratios=[1, 1, 1.25]))
    # (a) decomposition of the frictional work
    ax = axs[0]; ax.set_xlim(-1.3, 1.5); ax.set_ylim(-1.1, 1.35); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title('(a) Work along / across the orientation', loc='left')
    th, ph = np.radians(20), np.radians(65)
    u = np.array([np.cos(th), np.sin(th)]); s = np.array([np.cos(ph), np.sin(ph)])
    ax.plot([-1.2*u[0], 1.2*u[0]], [-1.2*u[1], 1.2*u[1]], color=VIOLET, lw=3, alpha=0.6, solid_capstyle='round')
    ax.text(1.2*u[0]+0.02, 1.2*u[1]-0.12, 'molecular\norientation theta', color=VIOLET, fontsize=8)
    arrow(ax, (0, 0), s*1.0, BLUE, ms=16)
    ax.text(s[0]*1.02-0.25, s[1]*1.05+0.05, 'sliding direction phi\n(from CSHEAR1, CSHEAR2)', color=BLUE, fontsize=8)
    par = (s @ u)*u
    ax.plot([0, par[0]], [0, par[1]], color=GREEN, lw=2.5)
    ax.plot([par[0], s[0]], [par[1], s[1]], color=RED, lw=2.5)
    ax.add_patch(Arc((0, 0), 0.6, 0.6, theta1=20, theta2=65, color=INK2, lw=1))
    ax.text(0.22, 0.36, 'phi-theta', fontsize=7.5, color=INK2)
    ax.text(-1.25, -0.75, 'dW = tau x ds   (shear stress x slip, mJ/mm2)\n'
            'dW_par  = dW cos^2(phi - theta)\n'
            'dW_perp = dW sin^2(phi - theta)   (cross-shear)', fontsize=8.5, color=INK, family='monospace')
    ax.plot([], [], color=GREEN, lw=2.5, label='along (dW_par)'); ax.plot([], [], color=RED, lw=2.5, label='across (dW_perp)')
    ax.legend(loc='upper left', fontsize=8, frameon=False)
    # (b) orientation from one cycle of sliding
    ax = axs[1]; ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.25, 1.35)
    ax.set_title('(b) Orientation from one cycle of sliding', loc='left')
    tt = np.linspace(0, 2*np.pi, 241)
    x = np.cos(tt); y = 0.35*np.sin(2*tt) + 0.25*np.sin(tt)
    ax.plot(x, y, color=INK2, lw=1)
    dx, dy = np.gradient(x), np.gradient(y); w = np.hypot(dx, dy)*(1+0.8*np.cos(tt)**2)
    phi = np.arctan2(dy, dx)
    for i in range(0, 240, 12):
        d = 0.16*np.array([np.cos(phi[i]), np.sin(phi[i])])
        ax.add_patch(FancyArrowPatch((x[i], y[i]), (x[i]+d[0], y[i]+d[1]), arrowstyle='-|>', mutation_scale=9, color=BLUE, lw=1.2))
    thc = 0.5*np.arctan2((w*np.sin(2*phi)).sum(), (w*np.cos(2*phi)).sum())
    u = np.array([np.cos(thc), np.sin(thc)])
    ax.plot([-1.35*u[0], 1.35*u[0]], [-1.35*u[1], 1.35*u[1]], color=VIOLET, lw=3, alpha=0.6)
    ax.text(-1.45, -1.18, 'theta = 1/2 atan2( sum dW sin 2phi , sum dW cos 2phi )\n'
            'work-weighted principal sliding direction,\nupdated at the end of every cycle step',
            fontsize=8, family='monospace')
    ax.text(0.55, 0.62, 'path of a contact point\non the insert surface', fontsize=8, color=INK2)
    # (c) surface update and ALE smoothing
    ax = axs[2]; ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-0.3, 6.6); ax.set_ylim(-0.6, 4.6)
    ax.set_title('(c) Surface recession and mesh update (ALE)', loc='left')
    xs = np.arange(0, 6.01, 1.0); top0 = 3.0 + 0.12*(xs-3)**2*0.3
    h = 0.55*np.exp(-((xs-2.6)/1.4)**2)
    nz = 1/np.sqrt(1+(0.072*(xs-3))**2)
    top1 = top0 - h/nz
    layers = 4
    for j in range(layers+1):
        z0 = top0*j/layers; z1 = top1*j/layers                 # interior nodes follow the smoothing
        ax.plot(xs, z0, color='#bbbbbb', lw=0.8, ls='--')
        ax.plot(xs, z1, color=INK2 if j < layers else BLUE, lw=1.0 if j < layers else 2.2)
    for i, xi in enumerate(xs):
        ax.plot([xi, xi], [0, top0[i]], color='#bbbbbb', lw=0.8, ls='--')
        ax.plot([xi, xi], [0, top1[i]], color=INK2, lw=1.0)
        if h[i] > 0.12:
            ax.add_patch(FancyArrowPatch((xi, top0[i]), (xi, top1[i]), arrowstyle='-|>', mutation_scale=10, color=RED, lw=1.4))
    ax.plot(xs, top0, 'o', ms=5, mfc='white', mec='#999999')
    ax.plot(xs, top1, 'o', ms=5, color=BLUE)
    ax.text(4.1, 3.55, 'unworn surface (dashed)', fontsize=8, color=INK2)
    ax.text(0.0, 4.05, 'worn surface: each surface node moved by -Z x dh / n_z\n(normal recession = dh)', fontsize=8, color=BLUE)
    ax.text(0, -0.5, 'UMESHMOTION moves the POLYWEAR nodes; Abaqus adaptive meshing then smooths the\n'
            'interior nodes (2 sweeps) and remaps stresses and strains to the new mesh, every increment.',
            fontsize=8, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'wear_law.png'), dpi=150, facecolor='white'); plt.close(fig)


if __name__ == '__main__':
    fig_waveforms(); print('iso_waveforms.png')
    fig_wear_law(); print('wear_law.png')
    fig_bcs(); print('model_bcs.png / .gif')
    fig_simulator(); print('simulator_to_fea.png / .gif')
