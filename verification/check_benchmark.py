"""
check_benchmark.py  -  compare the Abaqus benchmarks with the analytical answer (B4, B5)

    python check_benchmark.py        (plain Python or "abq2024 python"; run it in the verification folder)

Reads wear_state_stepNNN.csv written by the subroutine in bench_line/ and bench_square/.
Volume = sum over the surface nodes of wear depth x node area (flat 1 mm grid: interior 1,
edge 0.5, corner 0.25 mm2). For the Abaqus-side volume (VOLC), run
    abq2024 python ..\\..\\extract_results.py bench
inside each bench folder and compare the last VOLC value with the numbers printed here.
"""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 0.01
res = {}
for case in ('bench_line', 'bench_square'):
    d = os.path.join(HERE, case); E = json.load(open(os.path.join(d, 'expected.json')))
    nx, ny, nz, h = E['nx'], E['ny'], E['nz'], E['h']; first = (nx+1)*(ny+1)*nz + 1
    print('\n%s' % case)
    prev = 0.0; ok_all = True; got_any = False
    for c in range(1, E['n_wear_cycles']+1):
        fn = os.path.join(d, 'wear_state_step%03d.csv' % (3+c))
        if not os.path.isfile(fn):
            print('  %s not found: run the job first' % os.path.basename(fn)); ok_all = False; continue
        got_any = True; vol = 0.0; wc = None; ws = []
        for l in open(fn).read().strip().split('\n')[1:]:
            p = l.split(','); n = int(p[0]) - first
            if n < 0: continue
            i, j = n % (nx+1), n // (nx+1)
            a = h*h*(0.5 if i in (0, nx) else 1.0)*(0.5 if j in (0, ny) else 1.0)
            w = float(p[1]); vol += w*a; ws.append(w)
            if i == nx//2 and j == ny//2: wc = w
        dv = vol - prev; prev = vol; err = dv/E['volume_per_cycle'] - 1
        ok = abs(err) <= TOL; ok_all = ok_all and ok
        print('  wear cycle %d: volume %.5f mm3, analytical %.5f, difference %+.2f%%  %s   (depth: centre %.5f, min %.5f, max %.5f mm; uniform value %.5f per cycle)'
              % (c, dv, E['volume_per_cycle'], 100*err, 'PASS' if ok else 'FAIL', wc if wc is not None else float('nan'), min(ws), max(ws), E['depth_per_cycle_uniform']))
    res[case] = (prev/E['n_wear_cycles'] if got_any else None, E['volume_per_cycle'])
    print('  result: %s' % ('PASS' if ok_all else 'FAIL'))
if res['bench_line'][0] and res['bench_square'][0]:
    r = res['bench_square'][0]/res['bench_line'][0]; ra = res['bench_square'][1]/res['bench_line'][1]
    print('\ncross-shear ratio square / line: Abaqus %.4f, analytical %.4f, difference %+.2f%%  %s' % (r, ra, 100*(r/ra-1), 'PASS' if abs(r/ra-1) <= TOL else 'FAIL'))
