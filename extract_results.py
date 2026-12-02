"""
extract_results.py  -  step 4a: pull the raw numbers out of the results file (.odb)

    abq2024 python extract_results.py <run folder> <job>        for example: run_020 run3

Run it from the project folder (or, as before, inside the run folder with only <job>).
Writes three small text files in the run folder:
    run2_history.csv   every history output (VOLC, tibial motions, reactions)
    run2_evol.csv      total insert volume at the first and last frame of each step
    run2_cpress.csv    peak contact pressure in every saved frame
Each part is independent: if one fails, the others are still written.
"""
import sys, traceback
from odbAccess import openOdb

import os
if len(sys.argv) > 2:
    os.chdir(sys.argv[1]); job = sys.argv[2]
else:
    job = sys.argv[1] if len(sys.argv) > 1 else 'run3'
odb = openOdb(job + '.odb', readOnly=True)

# ---- 1. history output
try:
    f = open(job + '_history.csv', 'w')
    f.write('step,region,variable,step_time,value\n')
    for sname in odb.steps.keys():
        step = odb.steps[sname]
        for rname in step.historyRegions.keys():
            reg = step.historyRegions[rname]
            for key in reg.historyOutputs.keys():
                for t, v in reg.historyOutputs[key].data:
                    f.write('%s,%s,%s,%.6g,%.9g\n' % (sname, rname.replace(',', ';'), key, t, v))
    f.close()
    print('written ' + job + '_history.csv')
except Exception:
    traceback.print_exc()


def total(field):
    s = 0.0; n = 0
    for b in field.bulkDataBlocks:
        s += float(b.data.sum()); n += b.data.shape[0]
    return s, n


# ---- 2. insert volume from EVOL
try:
    f = open(job + '_evol.csv', 'w')
    f.write('step,frame,step_time,n_values,volume_mm3\n')
    for sname in odb.steps.keys():
        frames = odb.steps[sname].frames
        if len(frames) == 0:
            continue
        for idx in sorted(set([0, len(frames) - 1])):
            fr = frames[idx]
            if 'EVOL' in fr.fieldOutputs.keys():
                s, n = total(fr.fieldOutputs['EVOL'])
                f.write('%s,%d,%.6g,%d,%.6f\n' % (sname, idx, fr.frameValue, n, s))
    f.close()
    print('written ' + job + '_evol.csv')
except Exception:
    traceback.print_exc()

# ---- 3. peak contact pressure per frame
try:
    f = open(job + '_cpress.csv', 'w')
    f.write('step,frame,step_time,field,max_cpress_MPa,n_values_above_0.01\n')
    for sname in odb.steps.keys():
        for idx, fr in enumerate(odb.steps[sname].frames):
            for key in fr.fieldOutputs.keys():
                if key.startswith('CPRESS'):
                    mx = 0.0; cnt = 0
                    for b in fr.fieldOutputs[key].bulkDataBlocks:
                        if b.data.size:
                            mx = max(mx, float(b.data.max())); cnt += int((b.data > 0.01).sum())
                    f.write('%s,%d,%.6g,%s,%.6g,%d\n' % (sname, idx, fr.frameValue, key.replace(',', ';'), mx, cnt))
    f.close()
    print('written ' + job + '_cpress.csv')
except Exception:
    traceback.print_exc()

odb.close()
