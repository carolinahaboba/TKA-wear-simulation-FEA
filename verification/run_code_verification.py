"""
run_code_verification.py  -  code verification of the wear subroutine (activities B2, B3)

    python run_code_verification.py [path/to/wear_v2_1.for]

Compiles the subroutine with gfortran together with driver.f90 (stubs for the Abaqus
utility routines), feeds it prescribed contact histories at one node, and compares the
result with (a) an independent Python implementation of the wear law and (b) closed-form
hand calculations. No Abaqus is needed. Writes code_verification_report.txt.
"""
import os, sys, subprocess, tempfile, shutil, math, random

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, '..', 'wear_v2_1.for')
QX, QY = 3.574e7, 3.855e8                      # wear constants used in the knee model (MPa)


def build(work):
    exe = os.path.join(work, 'verify.exe')
    shutil.copy(os.path.join(HERE, 'aba_param.inc'), work)
    cmd = ['gfortran', '-O0', '-fno-automatic', '-ffixed-line-length-none', '-I', work,
           SRC, os.path.join(HERE, 'driver.f90'), '-J', work, '-o', exe]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=work)
    if r.returncode:
        # driver is free form, subroutine fixed form: compile separately
        o = os.path.join(work, 'w.o')
        subprocess.run(['gfortran', '-O0', '-c', '-I', work, SRC, '-o', o], check=True, cwd=work)
        subprocess.run(['gfortran', '-O0', '-J', work, os.path.join(HERE, 'driver.f90'), o, '-o', exe], check=True, cwd=work)
    return exe


def run_case(exe, hist, tilt=0.0, N=1e6, kfirst=6, kpmo=1, kdir=1, fvs=2.0, qx=QX, qy=QY):
    """hist = list of (kstep, kinc, cs1, cs2, slip1, slip2). Returns per-step dict and per-inc list."""
    d = tempfile.mkdtemp()
    with open(os.path.join(d, 'wear_params.txt'), 'w') as f:
        f.write('%r\n%r\n%r\n%d\n%d\n%d\n%r\n' % (N, qx, qy, kfirst, kpmo, kdir, fvs))
    with open(os.path.join(d, 'case.in'), 'w') as f:
        f.write('%r %r\n' % (tilt, fvs))
        for h in hist:
            f.write('%d %d %r %r %r %r\n' % h)
    subprocess.run([exe], cwd=d, check=True, capture_output=True)
    steps, incs = {}, []
    for l in open(os.path.join(d, 'case.out')):
        p = l.split()
        if p[0] == 'STEP':
            steps[int(p[1])] = dict(wear=float(p[2])/fvs, fv2=float(p[3])/fvs)
        else:
            incs.append((int(p[0]), int(p[1]), float(p[2]), float(p[3]), float(p[4])))
    for k in steps:                                  # work sums from the csv the subroutine writes
        fn = os.path.join(d, 'wear_state_step%03d.csv' % k)
        if os.path.isfile(fn):
            rows = open(fn).read().strip().split('\n')[1:]
            if rows:
                c = rows[0].split(',')
                steps[k].update(theta_used=float(c[2]), wperp=float(c[3]), wpar=float(c[4]))
    shutil.rmtree(d)
    return steps, incs


def reference(hist, N=1e6, kfirst=6, kpmo=1, qx=QX, qy=QY, count_setup_work=False):
    """Independent implementation of the wear law (written from the equations, not from the Fortran).
    Returns per-step dict with wear (cumulative), theta used in the step (deg), wperp, wpar."""
    out = {}
    theta = math.pi/2
    wear = 0.0
    A = B = wp = wa = 0.0
    prev = None
    steps = sorted(set(h[0] for h in hist))
    for ks in steps:
        used = theta
        for (k, ki, c1, c2, s1, s2) in [h for h in hist if h[0] == ks]:
            if prev is not None and ((k == prev[0] and ki == prev[1]+1) or (k == prev[0]+1 and ki == 1)):
                ds = math.hypot(s1-prev[2], s2-prev[3]); tau = math.hypot(c1, c2); dw = tau*ds
                if dw > 0 and (count_setup_work or k >= kfirst-1):
                    phi = math.atan2(c2, c1)
                    pe = dw*math.sin(phi-theta)**2; pa = dw*math.cos(phi-theta)**2
                    wp += pe; wa += pa; A += dw*math.cos(2*phi); B += dw*math.sin(2*phi)
                    if k >= kfirst:
                        wear += N*(pe/qx + pa/qy)
            prev = (k, ki, s1, s2)
        out[ks] = dict(wear=wear, theta_used=math.degrees(used), wperp=wp, wpar=wa)
        if ks >= kfirst-1:
            if (kpmo == 1 or ks == kfirst-1) and math.hypot(A, B) > 1e-12:
                theta = 0.5*math.atan2(B, A)
                if theta < 0: theta += math.pi
            A = B = wp = wa = 0.0
    return out


def path_history(points, tau, steps=range(5, 9), pre=None):
    """Closed slip path given as a list of points (mm), walked once per step at constant shear tau.
    Shear direction = sliding direction. pre = optional list of extra (kstep,kinc,c1,c2,s1,s2) first."""
    hist = list(pre or [])
    sx = sy = 0.0
    if hist: sx, sy = hist[-1][4], hist[-1][5]
    for ks in steps:
        ki = 0
        for i in range(len(points)):
            a, b = points[i], points[(i+1) % len(points)]
            dx, dy = b[0]-a[0], b[1]-a[1]; L = math.hypot(dx, dy)
            sx += dx; sy += dy; ki += 1
            hist.append((ks, ki, tau*dx/L, tau*dy/L, sx, sy))
    return hist


def subdivide(points, n):
    out = []
    for i in range(len(points)):
        a, b = points[i], points[(i+1) % len(points)]
        for j in range(n): out.append((a[0]+(b[0]-a[0])*j/n, a[1]+(b[1]-a[1])*j/n))
    return out


RES = []
def check(name, what, got, exp, tol, angle=False):
    if angle:                                   # orientations are equal modulo 180 degrees
        got = (got-exp+90.0) % 180.0 - 90.0 + exp
    err = abs(got-exp)/max(abs(exp), 1e-300) if exp != 0 else abs(got)
    ok = err <= tol
    RES.append((name, what, got, exp, err, tol, ok))
    return ok


def main():
    work = tempfile.mkdtemp(); exe = build(work)

    # ---- T1: random histories against the independent implementation
    random.seed(20261120); worst = 0.0; n_cmp = 0
    for case in range(25):
        kfirst = random.choice([4, 6]); N = random.choice([1e6, 5e5, 2.5e5]); tilt = random.uniform(0, 40)
        hist = []; sx = sy = 0.0
        for ks in range(kfirst-1, kfirst+4):
            for ki in range(1, random.randint(30, 120)):
                sx += random.gauss(0, 0.3); sy += random.gauss(0, 0.3)
                hist.append((ks, ki, random.gauss(0, 1.5), random.gauss(0, 1.5), sx, sy))
        st, _ = run_case(exe, hist, tilt=tilt, N=N, kfirst=kfirst)
        ref = reference(hist, N=N, kfirst=kfirst)
        for ks in st:
            for key in ('wear', 'wperp', 'wpar'):
                e = abs(st[ks][key]-ref[ks][key])/max(abs(ref[ks][key]), 1e-300) if ref[ks][key] else abs(st[ks][key])
                worst = max(worst, e if key == 'wear' else min(e, 1.0) if e < 1e-6 else e); n_cmp += 1
    RES.append(('T1', '25 random histories, %d values: worst relative difference' % n_cmp, worst, 0.0, worst, 1e-7, worst <= 1e-7))

    tau, L = 0.92, 10.0                           # 0.046 x 20 MPa, 10 mm stroke
    # ---- T2: straight reciprocating sliding (no cross-shear once the orientation is set)
    st, incs = run_case(exe, path_history(subdivide([(0, 0), (L, 0)], 20), tau))
    for ks in (6, 7, 8):
        check('T2', 'straight line: cumulative wear after step %d (mm)' % ks, st[ks]['wear'], (ks-5)*1e6*tau*2*L/QY, 1e-9)
    check('T2', 'straight line: wear in the orientation cycle (step 5)', st[5]['wear'], 0.0, 0.0)
    check('T2', 'straight line: orientation after the cycle (deg)', st[6]['theta_used'], 0.0, 1e-9, angle=True)
    # ---- T3: square path (half of the work is across the orientation, whatever the orientation)
    st, _ = run_case(exe, path_history(subdivide([(0, 0), (L, 0), (L, L), (0, L)], 10), tau))
    check('T3', 'square path: wear per cycle (mm)', st[7]['wear']-st[6]['wear'], 1e6*tau*4*L*(0.5/QX+0.5/QY), 1e-9)
    # ---- T4: rectangle 3:1 (orientation along the long side; short sides are pure cross-shear)
    a, b = 12.0, 4.0
    st, _ = run_case(exe, path_history(subdivide([(0, 0), (a, 0), (a, b), (0, b)], 8), tau))
    check('T4', 'rectangle 12 x 4: wear per cycle (mm)', st[7]['wear']-st[6]['wear'], 1e6*tau*(2*b/QX+2*a/QY), 1e-9)
    check('T4', 'rectangle 12 x 4: orientation (deg)', st[7]['theta_used'], 0.0, 1e-9, angle=True)
    check('T4', 'rectangle 12 x 4: cross-shear ratio', st[7]['wperp']/(st[7]['wperp']+st[7]['wpar']), b/(a+b), 1e-9)
    # ---- T5: circle (72-sided polygon): half of the work across
    n = 72; r = 5.0; pts = [(r*math.cos(2*math.pi*i/n), r*math.sin(2*math.pi*i/n)) for i in range(n)]
    per = n*2*r*math.sin(math.pi/n)
    st, _ = run_case(exe, path_history(pts, tau))
    check('T5', 'circle r = 5: wear per cycle (mm)', st[7]['wear']-st[6]['wear'], 1e6*tau*per*(0.5/QX+0.5/QY), 1e-9)
    # ---- T6: orientation recovered for a line at 37 degrees
    c, s = math.cos(math.radians(37)), math.sin(math.radians(37))
    st, _ = run_case(exe, path_history(subdivide([(0, 0), (L*c, L*s)], 20), tau))
    check('T6', 'line at 37 deg: orientation found (deg)', st[6]['theta_used'], 37.0, 1e-9, angle=True)
    check('T6', 'line at 37 deg: wear per cycle (mm)', st[7]['wear']-st[6]['wear'], 1e6*tau*2*L/QY, 1e-9)
    # ---- T7: wear direction on a tilted surface
    for tilt in (0.0, 20.0, 60.0):
        hist = path_history(subdivide([(0, 0), (L, 0)], 20), tau)
        st, incs = run_case(exe, hist, tilt=tilt)
        z = sum(i[2] for i in incs)
        check('T7', 'tilt %2.0f deg: vertical motion = -wear / nz (mm)' % tilt, z, -st[8]['wear']/math.cos(math.radians(tilt)), 1e-9)
        check('T7', 'tilt %2.0f deg: largest sideways motion (mm)' % tilt, max(i[4] for i in incs), 0.0, 1e-15)
    st, incs = run_case(exe, path_history(subdivide([(0, 0), (L, 0)], 20), tau), tilt=80.0)
    check('T7', 'tilt 80 deg (nz < 0.2, correction switched off): vertical motion = -wear', sum(i[2] for i in incs), -st[8]['wear'], 1e-9)
    # ---- T8: second mesh sweep adds nothing
    check('T8', 'second mesh sweep: largest motion added (mm)', max(abs(i[3]) for i in incs), 0.0, 0.0)
    # ---- T9: wear only from the first wear step on
    st, _ = run_case(exe, path_history(subdivide([(0, 0), (L, 0), (L, L), (0, L)], 10), tau, steps=range(3, 8)), kfirst=6)
    check('T9', 'steps before the first wear step: wear (mm)', st[5]['wear'], 0.0, 0.0)
    # ---- T10: scaling
    base = path_history(subdivide([(0, 0), (a, 0), (a, b), (0, b)], 8), tau)
    w0 = run_case(exe, base)[0][8]['wear']
    check('T10', 'cycles per step halved: wear ratio', run_case(exe, base, N=5e5)[0][8]['wear']/w0, 0.5, 1e-12)
    check('T10', 'shear stress doubled: wear ratio', run_case(exe, path_history(subdivide([(0, 0), (a, 0), (a, b), (0, b)], 8), 2*tau))[0][8]['wear']/w0, 2.0, 1e-12)
    check('T10', 'both constants doubled: wear ratio', run_case(exe, base, qx=2*QX, qy=2*QY)[0][8]['wear']/w0, 0.5, 1e-12)
    fine = path_history(subdivide([(0, 0), (a, 0), (a, b), (0, b)], 80), tau)
    check('T10', 'ten times more increments on the same path: wear ratio', run_case(exe, fine)[0][8]['wear']/w0, 1.0, 1e-9)
    # ---- T11: slip already present at the first call is not counted
    hist = [(h[0], h[1], h[2], h[3], h[4]+7.3, h[5]-2.1) for h in base]
    check('T11', 'slip already accumulated before the first call: wear ratio', run_case(exe, hist)[0][8]['wear']/w0, 1.0, 1e-12)
    # ---- T12: work done in the setup steps must not enter the orientation
    pre = []; sy = 0.0
    for ks in (3, 4):
        for ki in range(1, 21):
            sy += 1.0; pre.append((ks, ki, 0.0, tau, 0.0, sy))          # 40 mm of sliding along Y during setup
    hist = path_history(subdivide([(0, 0), (L, 0)], 20), tau, pre=pre)     # gait cycles slide along X
    st, _ = run_case(exe, hist)
    check('T12', 'setup-step sliding along Y, cycle sliding along X: orientation after step 5 (deg)', st[6]['theta_used'], 0.0, 1e-9, angle=True)
    check('T12', 'same case: wear in the first wear cycle (mm)', st[6]['wear'], 1e6*tau*2*L/QY, 1e-9)

    lines = ['Code verification of the wear subroutine', 'source: %s' % os.path.basename(SRC), '']
    lines.append('%-4s %-78s %16s %16s %10s %8s  %s' % ('test', 'quantity', 'subroutine', 'expected', 'error', 'allowed', 'result'))
    for (nm, what, got, exp, err, tol, ok) in RES:
        lines.append('%-4s %-78s %16.9e %16.9e %10.1e %8.0e  %s' % (nm, what, got, exp, err, tol, 'PASS' if ok else 'FAIL'))
    npass = sum(r[6] for r in RES)
    lines += ['', '%d of %d checks passed' % (npass, len(RES))]
    txt = '\n'.join(lines); print(txt)
    open(os.path.join(HERE, 'code_verification_report_%s.txt' % os.path.splitext(os.path.basename(SRC))[0]), 'w').write(txt+'\n')
    shutil.rmtree(work)
    return npass == len(RES)


if __name__ == '__main__':
    sys.exit(0 if main() else 1)
