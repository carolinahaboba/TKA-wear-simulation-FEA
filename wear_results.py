"""
wear_results.py  -  step 4b: wear results of one run, cycle by cycle

    python wear_results.py <run folder> [insert mesh]          for example: python wear_results.py run_020

Run it from the project folder, with plain Python (numpy) or "abq2024 python".
The insert mesh is read from <run folder>/model_info.json (written by build_model.py); give it
explicitly for run folders built before that file existed (for example mesh/insert_020.inp).

Reads every <run folder>/wear_state_stepNNN.csv (written by the subroutine at the end of each step:
node, cumulative wear depth, orientation, frictional work across and along the orientation in that step)
and writes <run folder>/wear_results.csv with one line per step:

  step, million_cycles               state at the end of the step (step 5 = orientation cycle, no wear)
  volume_total/medial/lateral_mm3    cumulative wear volume = sum of depth x node area (unworn surface)
  volume_step_mm3                    wear volume added in this step
  scar_area_total/medial/lateral     area of the surface with depth > 0.005 mm
  depth_mean_medial/lateral_mm       wear volume in the scar / scar area
  depth_top1_medial/lateral_mm       depth exceeded on only 1% of the scar area (robust max linear wear)
  deepest_mm                         deepest single node
  fwork_Nmm                          frictional work of this step = sum (work across + along) x node area
  cross_shear                        share of that work across the orientation
  scar_centre_medial/lateral_x/y     wear-volume-weighted centre of each scar (mm)
Node area = a quarter of the area of every top face around the node, on the unworn mesh.
Medial is x > 0 (left knee). The same numbers are used in verification/compare_runs.py.
"""
import os, sys, glob, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'verification'))
_a = sys.argv; sys.argv = sys.argv[:1]
import compare_runs as cr
sys.argv = _a


def main(folder, mesh=None):
    info = {}
    if os.path.isfile(os.path.join(folder, 'model_info.json')):
        info = json.load(open(os.path.join(folder, 'model_info.json')))
    mesh = mesh or info.get('insert_mesh')
    if not mesh:
        raise SystemExit('insert mesh not known: python wear_results.py %s mesh/insert_<tag>.inp' % folder)
    cyc = float(info.get('cycles_per_step', 1e6)); first = int(info.get('first_wear_step', 6))
    files = sorted(glob.glob(os.path.join(folder, 'wear_state_step*.csv')))
    if not files:
        raise SystemExit('no wear_state_step*.csv in %s' % folder)
    X, A = cr.node_areas(mesh)
    cols = ['step', 'million_cycles', 'volume_total_mm3', 'volume_medial_mm3', 'volume_lateral_mm3', 'volume_step_mm3',
            'scar_area_total_mm2', 'scar_area_medial_mm2', 'scar_area_lateral_mm2', 'depth_mean_medial_mm', 'depth_mean_lateral_mm',
            'depth_top1_medial_mm', 'depth_top1_lateral_mm', 'deepest_mm', 'fwork_Nmm', 'cross_shear',
            'scar_centre_medial_x', 'scar_centre_medial_y', 'scar_centre_lateral_x', 'scar_centre_lateral_y']
    rows = []; prev = 0.0
    for fn in files:
        k = int(os.path.basename(fn)[15:18]); m = cr.measures(X, A, fn); t, me, la = m['total'], m['medial'], m['lateral']
        rows.append([k, max(0, k-first+1)*cyc/1e6, t['volume'], me['volume'], la['volume'], t['volume']-prev,
                     t['scar_area'], me['scar_area'], la['scar_area'], me['depth_mean'], la['depth_mean'],
                     me['depth_p99'], la['depth_p99'], t['deepest'], t['fwork'], t['cross_shear'],
                     me['cx'], me['cy'], la['cx'], la['cy']])
        prev = t['volume']
    out = os.path.join(folder, 'wear_results.csv')
    with open(out, 'w') as f:
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write('%d,%g,' % (r[0], r[1]) + ','.join('%.6g' % v for v in r[2:]) + '\n')
    print('%s (insert mesh %s)' % (folder, mesh))
    print(' step  M cycles  volume mm3  medial  lateral  this step  scar mm2  top1% med mm  fwork N mm  cross-shear')
    for r in rows:
        print('  %03d  %7.2f  %9.3f  %7.3f  %7.3f  %8.3f  %8.1f  %10.4f  %10.1f  %8.4f'
              % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[11], r[14], r[15]))
    print('written %s' % out)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
