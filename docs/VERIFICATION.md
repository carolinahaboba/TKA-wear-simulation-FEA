# Verification

Planned and reported following ASME V&V 40-2018 and the FDA guidance on computational modelling
credibility (2023). Activity A (planning) and B (code verification) are complete, C (calculation
verification) is complete for the reference implant (tag 020), validation is not done yet.

## Tools (verification/)

All run from the project folder.

| Script | Purpose | Command |
|---|---|---|
| `run_code_verification.py` (+ `driver.f90`, `aba_param.inc`) | tests the wear subroutine without Abaqus against independent calculations (needs gfortran) | `python verification\run_code_verification.py wear_v2_1.for` |
| `make_benchmark.py`, `check_benchmark.py` | two small Abaqus jobs with a known wear answer (not run yet) | see the scripts |
| `make_manifest.py` | SHA-256 of every framework file (record of the frozen version) | `python verification\make_manifest.py` |
| `compare_runs.py` | compares the wear of two runs, or lists every cycle of one run | `python verification\compare_runs.py <mesh A> <csv A> <mesh B> <csv B>` |
| `mesh_convergence.py` | wear volume and scar area of the five mesh levels, with a Richardson-type fit f = f0 + C h^p | `abq2024 python verification\mesh_convergence.py 006 run_020` |
| `pressure_convergence.py` | p95 pressure and contact area above 5 MPa of the mesh, layer and time increment runs | `abq2024 python verification\pressure_convergence.py run_020 run3` |
| `pressure_update.py` | p95 pressure and contact area above 5 MPa of the update interval runs | `abq2024 python verification\pressure_update.py` |
| `contact_checks.py` | contact area above pressure thresholds, and subroutine work against Abaqus ALLFD | `abq2024 python verification\contact_checks.py` |
| `contact_map.py` | per-node pressure maps (csv) for the five meshes | `abq2024 python verification\contact_map.py` |
| `mesh_quality_abaqus.py` | Abaqus Verify Mesh for the insert meshes, saves a .cae with the poor elements as sets | `abq2024 cae noGUI=verification\mesh_quality_abaqus.py` |

The run folder and job names of the reference-implant studies are written at the top of each script
(run_020_h107/h107, run_020_h080/h080, run_020/run3, run_020_h045/h045, run_020_h034/h034,
run_020_l39, run_020_dt02, run_020_dt005, run_020_upd05/upd05, run_020_upd025/upd025).

## Reference implant results (calculation verification)

Production settings: insert 0.60 mm with 9 layers, largest increment 1% of the cycle, wear update
every 1 M cycles.

**Convergence measures.** Convergence is judged on four quantities only:

| Measure | Source | Script |
|---|---|---|
| Wear volume (mm3) | wear_state csv | `mesh_convergence.py`, `compare_runs.py` |
| Wear scar area (mm2), depth > 5 um | wear_state csv | `mesh_convergence.py`, `compare_runs.py` |
| p95 contact pressure (MPa) | .odb | `pressure_convergence.py`, `pressure_update.py` |
| Contact area above 5 MPa (mm2) | .odb | `pressure_convergence.py`, `pressure_update.py` |

Peak CPRESS (one node), total contact area and mean pressure (both set by the one-element ring at
the edge of the contact) and the peak or top-1% depth are mesh-dependent by nature and are not used
to judge convergence.

### Mesh (wear at 1 M cycles; contact on the unworn surface)

| Element size (mm) | 1.07 | 0.80 | 0.60 | 0.45 | 0.34 |
|---|---|---|---|---|---|
| Wear volume (mm3) | 4.5724 | 4.5485 | 4.5302 | 4.5399 | 4.5600 |
| Scar area (mm2) | 207.4 | 209.7 | 212.3 | 212.6 | 213.8 |
| p95 pressure (MPa) | 39.22 | 40.45 | 41.66 | 42.30 | 42.57 |
| Contact area above 5 MPa, 15% (mm2) | 91.6 | 88.2 | 85.9 | 86.0 | 84.0 |

All four are converged at 0.60 mm: against the 0.34 mm mesh, wear volume -0.7%, scar area -0.7%,
p95 pressure -2.1%, area above 5 MPa +2.3%.

### Layers (0.60 mm, 9 against 12 layers)

Wear volume +0.53%, scar area +1.2%, p95 pressure and area above 5 MPa within 1%.

### Time increment (0.60 mm)

1% against 0.5% of the cycle: wear volume +1.65%, p95 pressure and area above 5 MPa within 1.5%.
The "2%" run (dt02) was in fact limited to 1% increments by the history output interval (fixed in
build_model.py on 23 Nov 2026); it repeats the 1% run to within 0.18%.

### Wear update interval (2 M cycles)

| Update every | 1 M | 0.5 M | 0.25 M |
|---|---|---|---|
| Wear volume (mm3) | 9.0492 | 8.9724 | 8.9280 |
| Scar area (mm2) | 299.4 | 296.4 | 293.5 |

Extrapolated wear volume about 8.87 mm3: 1 M updates overestimate volume by about 2%.
p95 pressure and area above 5 MPa for these runs: `pressure_update.py`.

### Code checks on contact

- Sum of CPRESS x node area = 2457 N in every mesh (applied axial 2471 N at 15%).
- Subroutine frictional work against Abaqus ALLFD (first wear cycle): within 1.9 to 2.3% (4.8% at
  1.07 mm); the subroutine is slightly higher because it also counts elastic (stick) slip.
- The mesh-dependent part of the contact area is a ring one element wide at the edge of each patch,
  carrying 6% (1.07 mm) to 2% (0.34 mm) of the load; no contact on the rim or walls.

### Mesh quality

0 errors in the Abaqus analysis checks for all five meshes; 0.2 to 0.6% of elements with aspect
ratio above 10 or a corner angle outside 20 to 160 deg, all at the thin anterior rim, at least 19 mm
from the wear scars.

### Error budget for wear volume at the production settings

Mesh about 0.5%, time increment about 1.7% (underestimate), update interval about 2% (overestimate).
These errors act the same way for every implant run with the same settings, so they largely cancel in
comparisons between implants or sizes.
