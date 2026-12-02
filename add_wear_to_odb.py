"""
add_wear_to_odb.py  -  step 5 (optional): put the exact per-node wear results into a results file

    abq2024 python add_wear_to_odb.py <run folder> <job>        for example: run_020 run3

Run it from the project folder (or, as before, inside the run folder with only <job>).
It copies <job>.odb to <job>_wear.odb (the original is not touched) and adds,
on the LAST frame of every cycle step, three nodal fields on the wear surface:

    WEAR_MM     cumulative wear depth, mm
    PMO_DEG     polymer orientation angle used in that cycle, degrees
    CROSS_SHEAR share of that cycle's frictional work across the orientation
"""
import sys, os, shutil
from odbAccess import openOdb
from abaqusConstants import NODAL, SCALAR

if len(sys.argv) > 2:
    os.chdir(sys.argv[1]); job = sys.argv[2]
else:
    job = sys.argv[1] if len(sys.argv) > 1 else 'run3'
src, dst = job + '.odb', job + '_wear.odb'
shutil.copyfile(src, dst)
odb = openOdb(dst, readOnly=False)
inst = odb.rootAssembly.instances[odb.rootAssembly.instances.keys()[0]]

# every node of the wear surface gets a value (zero where there was no contact)
surface = None
for holder in (inst, odb.rootAssembly):
    for key in holder.nodeSets.keys():
        if key.upper().endswith('POLYWEAR'):
            ns = holder.nodeSets[key]
            nodes = ns.nodes if holder is inst else ns.nodes[0]
            surface = sorted(n.label for n in nodes)
            break
    if surface:
        break
if not surface:
    raise SystemExit('node set POLYWEAR not found in the results file')
print('wear surface: %d nodes' % len(surface))

done = 0
for k, sname in enumerate(odb.steps.keys(), 1):
    fname = 'wear_state_step%03d.csv' % k
    if not os.path.isfile(fname):
        continue
    wear, pmo, cs = {}, {}, {}
    f = open(fname); f.readline()
    for line in f:
        p = line.split(',')
        if len(p) < 5:
            continue
        n = int(p[0]); wp = float(p[3]); wa = float(p[4])
        wear[n] = float(p[1]); pmo[n] = float(p[2])
        cs[n] = wp / (wp + wa) if wp + wa > 0.0 else 0.0
    f.close()
    frame = odb.steps[sname].frames[-1]
    for name, desc, d in (('WEAR_MM', 'Cumulative wear depth (mm)', wear),
                          ('PMO_DEG', 'Polymer orientation angle (deg)', pmo),
                          ('CROSS_SHEAR', 'Cross-shear ratio of this cycle', cs)):
        fo = frame.FieldOutput(name=name, description=desc, type=SCALAR)
        fo.addData(position=NODAL, instance=inst, labels=tuple(surface),
                   data=tuple((d.get(n, 0.0),) for n in surface))
    done += 1
    print('%s: added from %s (max wear %.4f mm)' % (sname, fname, max(wear.values()) if wear else 0.0))

odb.save(); odb.close()
print('written %s with wear fields on %d steps' % (dst, done))
