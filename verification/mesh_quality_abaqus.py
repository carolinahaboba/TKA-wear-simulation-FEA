"""
mesh_quality_abaqus.py  -  Abaqus "Verify Mesh" for every insert mesh, without opening the GUI

Run it from the project folder, in the Abaqus Command window:

    abq2024 cae noGUI=verification\\mesh_quality_abaqus.py

It imports each mesh\\insert_*.inp (nodes + C3D8R elements) as an orphan mesh and runs the same
checks as Mesh > Verify in Abaqus/CAE:
    ANALYSIS_CHECKS   elements Abaqus would reject (errors) or warn about in the analysis
    ASPECT_RATIO      longest / shortest edge                (1 = cube; Abaqus warns above 10)
    SMALL_ANGLE       smallest face corner angle, degrees    (90 = cube; Abaqus warns below 10)
    LARGE_ANGLE       largest face corner angle, degrees     (90 = cube; Abaqus warns above 160)
    SHORTEST_EDGE / LONGEST_EDGE   in mm
Writes mesh_quality_abaqus.txt and mesh_quality_abaqus.cae in the project folder. In the .cae each mesh
has element sets BAD_SHAPE and ANALYSIS_WARNINGS so the bad elements can be shown. Mesh files are not changed.
"""
import os, glob
import numpy as np
from abaqus import mdb
from mesh import MeshElementArray
from abaqusConstants import (ANALYSIS_CHECKS, ASPECT_RATIO, SMALL_ANGLE, LARGE_ANGLE,
                             SHORTEST_EDGE, LONGEST_EDGE)

ROOT = os.getcwd()   # run it from the project folder
os.chdir(ROOT)
files = sorted(glob.glob(os.path.join('mesh', 'insert_*.inp')))   # or one file, e.g. 'insert_020_h107.inp'
CRIT = [('aspect ratio', ASPECT_RATIO, '%.2f'), ('smallest angle (deg)', SMALL_ANGLE, '%.1f'),
        ('largest angle (deg)', LARGE_ANGLE, '%.1f'), ('shortest edge (mm)', SHORTEST_EDGE, '%.3f'),
        ('longest edge (mm)', LONGEST_EDGE, '%.3f')]
out = []
def say(s):
    out.append(s); print(s)

def get(d, *keys):
    for k in keys:
        if k in d: return d[k]
    return None

say('Abaqus mesh verification, project folder %s' % ROOT)
for f in files:
    name = os.path.splitext(os.path.basename(f))[0]
    say('\n==== %s' % f)
    try:
        m = mdb.ModelFromInputFile(name=name, inputFileName=f)
    except Exception as e:
        say('   could not import: %s' % e); continue
    for pname, p in m.parts.items():
        say('   part %s: %d nodes, %d elements' % (pname, len(p.nodes), len(p.elements)))
        try:
            r = p.verifyMeshQuality(criterion=ANALYSIS_CHECKS)
            fe = get(r, 'failedElements'); we = get(r, 'warningElements')
            say('   analysis checks: %d errors, %d warnings' % (len(fe) if fe else 0, len(we) if we else 0))
            if we: p.Set(elements=MeshElementArray(list(we)), name='ANALYSIS_WARNINGS')
            if fe: p.Set(elements=MeshElementArray(list(fe)), name='ANALYSIS_ERRORS')
        except Exception as e:
            say('   analysis checks: not available (%s)' % e)
        say('   %-22s %10s %10s %10s %10s' % ('criterion', 'average', 'worst', 'warnings', 'failed'))
        for lab, c, fmt in CRIT:
            try:
                r = p.verifyMeshQuality(criterion=c)
                av = get(r, 'average'); wo = get(r, 'worst')
                fe = get(r, 'failedElements'); we = get(r, 'warningElements')
                say('   %-22s %10s %10s %10d %10d' % (lab, fmt % av if av is not None else '-', fmt % wo if wo is not None else '-',
                                                     len(we) if we else 0, len(fe) if fe else 0))
            except Exception as e:
                say('   %-22s not available (%s)' % (lab, e))
        # own count of elements beyond the usual limits (verifyMeshQuality gives worst and average only)
        X = np.array([n.coordinates for n in p.nodes])
        C = np.array([e.connectivity for e in p.elements]); lab = np.array([e.label for e in p.elements])
        P = X[C]
        ed = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
        Le = np.stack([np.linalg.norm(P[:, a]-P[:, b], axis=1) for a, b in ed], 1); ar = Le.max(1)/Le.min(1)
        ang = []
        for fc in [(0,1,2,3),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)]:
            for k in range(4):
                u = P[:, fc[(k+1) % 4]]-P[:, fc[k]]; v = P[:, fc[k-1]]-P[:, fc[k]]
                ang.append(np.degrees(np.arccos(np.clip((u*v).sum(1)/np.linalg.norm(u, axis=1)/np.linalg.norm(v, axis=1), -1, 1))))
        ang = np.stack(ang, 1); amin = ang.min(1); amax = ang.max(1)
        bad = (ar > 10) | (amin < 20) | (amax > 160)
        say('   elements beyond the limits: aspect ratio > 10: %d,  smallest angle < 20 deg: %d,  largest angle > 160 deg: %d'
            % ((ar > 10).sum(), (amin < 20).sum(), (amax > 160).sum()))
        say('   together %d of %d elements (%.2f%%)' % (bad.sum(), len(lab), 100.0*bad.sum()/len(lab)))
        if bad.any():
            c = P[bad].mean(1)
            say('   where: x %.1f to %.1f, y %.1f to %.1f, z %.1f to %.1f mm (element centres)'
                % (c[:, 0].min(), c[:, 0].max(), c[:, 1].min(), c[:, 1].max(), c[:, 2].min(), c[:, 2].max()))
            p.Set(elements=p.elements.sequenceFromLabels([int(x) for x in lab[bad]]), name='BAD_SHAPE')
say('\nA good hex mesh here: 0 errors in the analysis checks, aspect ratio well below 10 (thin surface layers'
    '\nraise it), smallest angle well above 10 deg and largest well below 160 deg.')
open('mesh_quality_abaqus.txt', 'w').write('\n'.join(out) + '\n')
mdb.saveAs(pathName='mesh_quality_abaqus.cae')
print('written mesh_quality_abaqus.txt and mesh_quality_abaqus.cae (open it, element sets BAD_SHAPE and ANALYSIS_WARNINGS)')
