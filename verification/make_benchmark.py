"""
make_benchmark.py  -  Abaqus benchmarks with a known answer (activities B4, B5)

    python make_benchmark.py            (plain Python or "abq2024 python", no extra packages)

Writes two small jobs, each with the same wear subroutine, material, friction, contact,
adaptive-mesh and step settings as the knee model:

    bench_line/    flat block under a flat rigid plate, plate slides back and forth along X
    bench_square/  same block, plate follows a 5 mm square path (cross-shear)

Run each one (about a minute):
    cd bench_line
    abq2024 job=bench input=bench user=wear_v2.for cpus=4 mp_mode=threads interactive
then, from the verification folder:
    python check_benchmark.py

Analytical answer. The plate presses with force F and slides a total distance S per cycle.
Summed over the surface, friction force = mu*F whatever the pressure distribution, so
    V per cycle = N * mu * F * S * ( f_across / q_across + f_along / q_along )
with f_across = 0 for the line and 0.5 for the square.
"""
import os, shutil, json
HERE = os.path.dirname(os.path.abspath(__file__))
LX = LY = 20.0; LZ = 6.0; H = 1.0                 # block size and element size, mm
MU = 0.046; F = 2000.0                            # friction, plate force in N (5 MPa mean pressure)
N = 1.0e6; QX, QY = 3.574e7, 3.855e8
NWEAR = 3                                         # wear cycles after the orientation cycle
SUB = os.path.join(HERE, '..', 'wear_v2.for')
CASES = {'bench_line':   dict(path=[(0, 0), (5, 0), (-5, 0), (0, 0)], f_across=0.0),
         'bench_square': dict(path=[(0, 0), (5, 0), (5, 5), (0, 5), (0, 0)], f_across=0.5)}


def amplitude(name, pts, k):
    import math
    L = [0.0]
    for a, b in zip(pts[:-1], pts[1:]): L.append(L[-1]+math.hypot(b[0]-a[0], b[1]-a[1]))
    s = '*Amplitude, name=%s, time=STEP TIME\n' % name
    s += ''.join('%.6f, %.6f,\n' % (round(l/L[-1], 2), p[k]) for l, p in zip(L, pts))
    return s, L[-1]


def write(case, spec):
    d = os.path.join(HERE, case)
    if not os.path.isdir(d): os.makedirs(d)
    nx, ny, nz = int(LX/H), int(LY/H), int(LZ/H)
    nid = lambda i, j, k: 1 + i + (nx+1)*j + (nx+1)*(ny+1)*k
    o = ['*Heading', '** wear benchmark %s. Units mm, N, MPa. Written by make_benchmark.py' % case,
         '*Preprint, echo=NO, model=NO, history=NO, contact=NO', '*Node, nset=BLKNODES']
    for k in range(nz+1):
        for j in range(ny+1):
            for i in range(nx+1): o.append('%d, %.6f, %.6f, %.6f' % (nid(i, j, k), i*H, j*H, k*H))
    o.append('*Element, type=C3D8R, elset=BLK'); e = 0; top = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                e += 1
                o.append('%d, %d, %d, %d, %d, %d, %d, %d, %d' % (e, nid(i, j, k), nid(i+1, j, k), nid(i+1, j+1, k), nid(i, j+1, k),
                                                               nid(i, j, k+1), nid(i+1, j, k+1), nid(i+1, j+1, k+1), nid(i, j+1, k+1)))
                if k == nz-1: top.append(e)
    nblk = (nx+1)*(ny+1)*(nz+1)
    # rigid plate, 60 x 60 mm, 5 mm squares split in two triangles, normal pointing down
    m = 12; p0 = nblk; pid = lambda i, j: p0 + 1 + i + (m+1)*j
    o.append('*Node, nset=PLNODES')
    for j in range(m+1):
        for i in range(m+1): o.append('%d, %.6f, %.6f, %.6f' % (pid(i, j), -20+5.0*i, -20+5.0*j, LZ))
    o.append('*Element, type=R3D3, elset=PLATE')
    for j in range(m):
        for i in range(m):
            e += 1; o.append('%d, %d, %d, %d' % (e, pid(i, j), pid(i, j+1), pid(i+1, j)))
            e += 1; o.append('%d, %d, %d, %d' % (e, pid(i+1, j), pid(i, j+1), pid(i+1, j+1)))
    rp = p0 + (m+1)*(m+1) + 1
    o += ['*Node, nset=RPPL', '%d, %.3f, %.3f, %.3f' % (rp, LX/2, LY/2, LZ+5)]
    def nset(name, ids):
        o.append('*Nset, nset=%s' % name)
        for a in range(0, len(ids), 12): o.append(', '.join(str(v) for v in ids[a:a+12]))
    nset('POLYWEAR', [nid(i, j, nz) for j in range(ny+1) for i in range(nx+1)])
    nset('BOTTOM', [nid(i, j, 0) for j in range(ny+1) for i in range(nx+1)])
    o.append('*Elset, elset=_TOP_S2')
    for a in range(0, len(top), 12): o.append(', '.join(str(v) for v in top[a:a+12]))
    o += ['*Surface, type=ELEMENT, name=BLKTOP', '_TOP_S2, S2', '*Surface, type=ELEMENT, name=PLSURF', 'PLATE, SPOS',
          '*Section Controls, name=EC-1, hourglass=ENHANCED', '*Solid Section, elset=BLK, controls=EC-1, material=UHMWPE', ',',
          '*Rigid Body, ref node=RPPL, elset=PLATE']
    ax, S = amplitude('PATHX', spec['path'], 0); ay, _ = amplitude('PATHY', spec['path'], 1)
    o += [ax.rstrip(), ay.rstrip(),
          '*Material, name=UHMWPE', '*Density', ' 9.36e-07,', '*Elastic', '1051., 0.46', '*Plastic',
          ' 12.1,   0.', ' 21.4, 0.03', ' 23.8, 0.11', '  44., 0.55', ' 92.4, 0.98', ' 135., 1.09', ' 515., 1.34',
          '*Surface Interaction, name=IntProp-1', '1.,', '*Friction, slip tolerance=0.005', ' %g,' % MU, '*Surface Behavior, penalty',
          '*Contact Pair, interaction=IntProp-1, type=SURFACE TO SURFACE', 'BLKTOP, PLSURF',
          '** ================= STEP 1: initContact', '*Step, name=initContact, nlgeom=YES, unsymm=YES', '*Static', '0.1, 1., 1e-05, 1.',
          '*Boundary, op=NEW', 'BOTTOM, 1, 3', 'RPPL, 1, 2', 'RPPL, 3, 3, -0.005', 'RPPL, 4, 6',
          '*Output, field, variable=PRESELECT, frequency=99999', '*Output, history, variable=PRESELECT, frequency=99999', '*End Step',
          '** ================= STEP 2: load', '*Step, name=load, nlgeom=YES', '*Static', '0.2, 1., 1e-05, 1.',
          '*Boundary, op=NEW', 'BOTTOM, 1, 3', 'RPPL, 1, 2', 'RPPL, 4, 6', '*Cload', 'RPPL, 3, -%g' % F, '*End Step']
    out = ['*Output, field, time interval=0.05', '*Node Output', 'U, COORD', '*Element Output, elset=BLK, directions=YES', 'PEEQ, S, FV, EVOL',
           '*Contact Output', 'CSTRESS, CDISP', '*Output, history, time interval=0.01', '*Element Output, elset=BLK', 'VOLC',
           '*Node Output, nset=RPPL', 'U1, U2, U3, RF1, RF2, RF3']
    for c in range(NWEAR+1):
        name = 'cycle0_orientation' if c == 0 else 'cycle%d' % c
        o += ['** ================= STEP %d: %s' % (3+c, name), '*Step, name=%s, nlgeom=YES, inc=1000, unsymm=YES' % name,
              '*Static, stabilize, factor=0.00001, allsdtol=0, continue=NO', '0.01, 1, 1e-05, 0.01',
              '*Field, user, variable=1', 'POLYWEAR', '*Field, user, variable=2', 'POLYWEAR']
        if c == 0: o.append('*Adaptive Mesh Controls, name=wearControls')
        o += ['*Adaptive Mesh, elset=BLK, frequency=1, mesh sweeps=2, controls=wearControls, op=NEW', '*Adaptive Mesh Constraint, user', 'POLYWEAR',
              '*Boundary, op=NEW', 'BOTTOM, 1, 3', 'RPPL, 4, 6',
              '*Boundary, op=NEW, amplitude=PATHX', 'RPPL, 1, 1, 1.', '*Boundary, op=NEW, amplitude=PATHY', 'RPPL, 2, 2, 1.',
              '*Cload, op=NEW', 'RPPL, 3, -%g' % F] + out + ['*End Step']
    open(os.path.join(d, 'bench.inp'), 'w').write('\n'.join(o)+'\n')
    open(os.path.join(d, 'wear_params.txt'), 'w').write(
        '%.6e   cycles represented by one cycle step\n%.10e   dworkx\n%.10e   dworky\n4   first step with wear (step 3 measures the orientation only)\n'
        '1   kpmo\n1   kdir\n2.000   scale of field variables\n' % (N, QX, QY))
    if os.path.isfile(SUB): shutil.copy(SUB, os.path.join(d, 'wear_v2.for'))
    V = N*MU*F*S*(spec['f_across']/QX + (1-spec['f_across'])/QY)
    json.dump(dict(case=case, N=N, mu=MU, F=F, slide_per_cycle=S, f_across=spec['f_across'], qx=QX, qy=QY, n_wear_cycles=NWEAR,
                   volume_per_cycle=V, depth_per_cycle_uniform=V/(LX*LY), nx=nx, ny=ny, nz=nz, h=H, last_step=3+NWEAR),
              open(os.path.join(d, 'expected.json'), 'w'), indent=1)
    print('%-13s %d block elements, slide %.0f mm per cycle, expected %.4f mm3 per cycle (%.4f mm mean depth)' % (case, nx*ny*nz, S, V, V/(LX*LY)))


if __name__ == '__main__':
    for c, s in CASES.items(): write(c, s)
