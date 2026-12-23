# TKA wear simulation (FEA)

[![verification](https://github.com/carolinahaboba/TKA-wear-simulation-FEA/actions/workflows/verification.yml/badge.svg)](https://github.com/carolinahaboba/TKA-wear-simulation-FEA/actions/workflows/verification.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-green)](LICENSE)
![Abaqus](https://img.shields.io/badge/Abaqus-2024-blue)
![python](https://img.shields.io/badge/python-3.10--3.12-blue)

**Finite element simulation of polyethylene wear in total knee replacements, from the implant CAD to
10 million cycles of ISO 14243-1 knee simulator testing.**

Give the pipeline the STEP files of a tibial insert and its femoral component. It prepares the
geometry, meshes both parts, builds an Abaqus/Standard model loaded with the ISO 14243-1:2009
force-controlled gait cycle, runs it with a Fortran wear subroutine that removes material from the
insert as it wears, and extracts wear volume, wear scar, wear depth maps and contact pressures for
every million cycles. Every implant is processed with the same settings, so designs and sizes can be
compared directly.

![From the ISO 14243 knee simulator to the finite element model](docs/img/simulator_to_fea.gif)

## Contents

- [Highlights](#highlights)
- [How it works](#how-it-works)
- [Requirements](#requirements)
- [Preparing the CAD](#preparing-the-cad)
- [Quick start](#quick-start)
- [The pipeline step by step](#the-pipeline-step-by-step)
- [Results](#results)
- [Verification and convergence](#verification-and-convergence)
- [Options for studies](#options-for-studies)
- [Settings](#settings)
- [Troubleshooting](#troubleshooting)
- [Reference implant](#reference-implant)
- [Repository layout](#repository-layout)
- [Documentation](#documentation)
- [Related repositories](#related-repositories)
- [Citation and contact](#citation-and-contact)

## Highlights

- **Any tibial insert**: geometry, load line, flexion axis and start position are derived from the
  CAD; no manual positioning, no commercial mesher.
- **ISO 14243-1:2009 force control**: flexion prescribed; axial force, AP force and IE torque applied
  to the tibial component with the cruciate-retaining soft-tissue restraint; axial load line 0.07 x
  insert width medial.
- **Cross-shear wear law**: frictional work at every surface node, split into work along and across
  the local polymer orientation; the surface recedes in every increment (Abaqus ALE adaptive meshing),
  so contact always acts on the worn shape.
- **10 million cycles in about a day**: one simulated gait cycle stands for one million simulator
  cycles; about 23 hours on 8 cores, against 4 to 5 months of simulator testing.
- **Verified**: subroutine tested against independent calculations; mesh, layer, time increment and
  wear update interval studies, with the tools to repeat them for any implant.

## How it works

```mermaid
flowchart LR
  A["cad/insert.step<br/>cad/femur.step"] -->|"0 prep_geometry.py"| B["geometry/size_TAG.json<br/>mesh-ready STEP"]
  B -->|"1 make_mesh.py"| C["mesh/insert_TAG.inp (hex)<br/>mesh/femur_TAG.inp (rigid tri)"]
  C -->|"2 build_model.py"| D["run_TAG/tka_TAG.inp<br/>amplitudes, wear_params.txt,<br/>wear_v2_1.for, model_info.json"]
  D -->|"3 run_jobs.py<br/>Abaqus + wear subroutine"| E["run_TAG/JOB.odb<br/>wear_state_stepNNN.csv"]
  E -->|"4 extract / wear / contact results"| F["result tables (.csv)"]
  E -->|"5 add_wear_to_odb.py"| G["JOB_wear.odb<br/>wear maps"]
```

**The model.** The insert is meshed with hexahedra whose top nodes lie exactly on the CAD articular
surface; the femoral component is a rigid surface. The femur rotates through the ISO flexion
waveform about its flexion axis; the insert is pushed up by the axial force and moved by the AP
force and IE torque, restrained by springs that stand for the ligaments. Details:
[docs/MODEL.md](docs/MODEL.md), [docs/ISO_14243.md](docs/ISO_14243.md).

![Model boundary conditions and ISO 14243-1 loads](docs/img/model_bcs.gif)

**The wear.** In every increment, at every node of the articular surface, the subroutine computes the
frictional work `dW = tau x ds` (shear stress x slip), splits it into work along and across the
polymer orientation of that node, and converts it to a wear depth

```
dh = N * ( dW_perp / K_perp + dW_par / K_par )      N = 1e6 cycles, K_perp = 3.574e7, K_par = 3.855e8 mJ/mm3
```

The surface node is then moved down by `dh / n_z` (a recession of `dh` normal to the surface) and
Abaqus smooths the mesh underneath and remaps stresses. The polymer orientation of each node is the
principal direction of the sliding in the previous cycle. Full explanation, with where each part runs
in the Abaqus solution sequence: [docs/WEAR_SUBROUTINE.md](docs/WEAR_SUBROUTINE.md).

![Wear law and surface update](docs/img/wear_law.png)

## Requirements

| Tool | Used in | Notes |
|---|---|---|
| Python 3.10 to 3.12 | steps 0 and 1 | `pip install -r requirements.txt` (cadquery-ocp, numpy, scipy, shapely, gmsh) |
| Abaqus/Standard (tested: 2024) | steps 2 to 5 | the commands use `abq2024`; set `ABAQUS` in `run_jobs.py` or `--abaqus` for another version |
| Intel Fortran compiler supported by your Abaqus release | step 3 | compiles the wear subroutine at run time (tested: Parallel Studio XE 2020 on Windows) |

All commands run from the repository root. On Windows, steps 2 to 5 run in the Abaqus Command window
(cmd, not PowerShell). On Linux, load the Intel compiler environment before step 3.

## Preparing the CAD

You need two STEP files: the **tibial insert** (polyethylene) and the **femoral component** that
articulates with it. Both must be valid solids and share one coordinate frame:

| Requirement | Why |
|---|---|
| Units: millimetres | all settings are in mm |
| **X** medial-lateral, with X = 0 on the implant mid-plane | the two condyles and dishes are found on either side of X = 0 |
| **Y** anterior (+) | AP force, restraint and flexion direction |
| **Z** superior (+), insert backside flat and horizontal | axial load and wear direction |
| Femoral component at **0 deg flexion** | the flexion axis and start position are found at 0 deg |
| Insert outer wall vertical; articular surface facing up | the insert is meshed by sweeping along Z; `prep_geometry.py` stops with a message if a face blocks the sweep |
| Articular surface: the largest upward-facing face of the insert | used to find the dish low points |

The relative position of the two parts in Y and Z does not matter: `prep_geometry.py` places the
femur on the insert. Left and right knees are both supported (the side sets the medial direction for
the load line and the sign of the IE torque). Backside locking features are removed automatically
(the insert below a plane just above them is replaced by its extruded outline).

## Quick start

Example: implant tag `s5`, left knee. The tag is any short name you choose; it names every file of
that implant.

```bash
# steps 0-1, normal Python
pip install -r requirements.txt
python prep_geometry.py cad/insert_s5.step cad/femur_s5.step s5 left
python make_mesh.py cad/insert_s5.step s5

# steps 2-5, Abaqus Command window
abq2024 python build_model.py s5
python run_jobs.py run_s5:job1
abq2024 python extract_results.py run_s5 job1
python wear_results.py run_s5
python wear_map.py run_s5
abq2024 python contact_results.py run_s5 job1
abq2024 python add_wear_to_odb.py run_s5 job1
```

Windows paths use `\` (`cad\insert_s5.step`). A fast test of the whole chain:
`python make_mesh.py cad/insert_s5.step s5 quick` then `abq2024 python build_model.py s5 quick`
(coarse mesh, two wear steps of 5 million cycles).

## The pipeline step by step

### Step 0. Geometry (`prep_geometry.py`, once per implant)

```
python prep_geometry.py <insert.step> <femur.step> <tag> <left|right>
```

Writes to `geometry/`: `insert_<tag>_meshready.step` (insert with the locking features removed),
`femur_<tag>.step` (copy) and `size_<tag>.json` with every implant-dependent number: dish low points,
cut plane, femur start position (0.05 mm gap), flexion axis (centre of the condylar arc in contact
from 30 to 60 deg), ISO load line (0.07 x width, medial), fixed slab height, insert width, areas and
volumes. **Check this file for every new implant.**

### Step 1. Meshes (`make_mesh.py`)

```
python make_mesh.py <insert.step> <tag>
```

- `mesh/insert_<tag>.inp`: C3D8R hex mesh of the insert. A square 0.60 mm grid, symmetric about
  X = 0, fills the outline; each node column ends exactly on the CAD articular surface; 3 layers below
  the cut plane and 6 above.
- `mesh/femur_<tag>.inp`: 0.60 mm triangle surface mesh of the femoral component (gmsh). An existing
  file is kept; delete it to rebuild.
- Printed: mesh quality (minimum scaled Jacobian, elements below 0.2 and 0.5, aspect ratio). Poor
  elements should only be at the thin rim, away from the contact.

### Step 2. Abaqus model (`build_model.py`)

```
abq2024 python build_model.py <tag> [key:value ...]
```

Writes `run_<tag>/` with the input deck `tka_<tag>.inp` (meshes, material, contact, ISO loads,
restraints, 15 steps), `amplitudes.inp`, `wear_params.txt` (wear settings read by the subroutine),
the wear subroutine `wear_v2_1.for` and `model_info.json` (how the run was built). It prints the
model size, the contact surface area against the CAD, the initial gap (about 0.05 mm) and any warning.
Options are written `key:value` (never `key=value`: `abq2024 python` takes those for itself), see
[Options for studies](#options-for-studies).

### Step 3. Run (`run_jobs.py`)

```
python run_jobs.py run_<tag>:<job> [run_<tag2>:<job2> ...] [--cpus 8] [--force] [--dry]
```

Loads the Intel compiler (Windows: `IFORTVARS` at the top of the script, or `--ifort <path>`), runs

```
abq2024 job=<job> input=tka_<tag> user=wear_v2_1.for cpus=8 mp_mode=threads interactive ask_delete=OFF
```

inside the run folder, checks that the analysis completed, logs start, end and duration to
`run_jobs_log.txt`, and keeps Windows awake. Several arguments form a queue. `mp_mode=threads` is
required (the subroutine keeps its data in shared memory). Use a new job name for every run.

Run time for the reference implant on 8 cores: pre-processing about 25 min (looks frozen but is
working), whole run about 22 to 23 h. Progress: `run_<tag>/<job>.sta`, 15 steps.
The run writes `<job>.odb` and `wear_state_step005.csv` to `wear_state_step015.csv`.

### Step 4. Results

| Command | Writes (in the run folder) |
|---|---|
| `abq2024 python extract_results.py run_<tag> <job>` | `<job>_history.csv` (VOLC, insert motions, reactions, energies), `<job>_evol.csv` (insert volume per step), `<job>_cpress.csv` (peak pressure per frame) |
| `python wear_results.py run_<tag>` | `wear_results.csv`: per million cycles, wear volume (total, medial, lateral, added), scar area, mean and top-1% depth, deepest node, frictional work, cross-shear share, scar centres |
| `python wear_map.py compare run_<A> run_<B> [cycle] [max=0.31] [min=0.005]` | `compare_<A>_vs_<B>_volume.png` and `_depth.png` (and `.pdf`): the two runs side by side, with the same colour scale and the same size in mm |
| `python wear_map.py run_<tag> [cycle]` | `wear_map_stepNNN.png` and `.pdf`: top-view maps of wear volume per unit area and wear depth, with wear volume and share, wear rate at the start and end, deepest wear, scar area and mean depth per compartment, after the last (or the given) million-cycle step |
| `abq2024 python contact_results.py run_<tag> <job>` | `<job>_contact_frames.csv` (every 5% of every cycle: p95 and peak pressure, contact area, force) and `<job>_contact_summary.csv` (per cycle) |

`wear_results.py` needs only numpy and `wear_map.py` numpy and matplotlib (plain Python, not `abq2024 python`); both run anywhere the csv files and the mesh are.

### Step 5. Wear maps (`add_wear_to_odb.py`, optional)

```
abq2024 python add_wear_to_odb.py run_<tag> <job>
```

Copies `<job>.odb` to `<job>_wear.odb` with nodal fields `WEAR_MM` (cumulative wear depth), `PMO_DEG`
(polymer orientation) and `CROSS_SHEAR` on the last frame of every cycle step; contour `WEAR_MM` in
Abaqus/Viewer.

### Checks after every run

1. `<job>.sta` ends with "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" after 15 steps.
2. There are 11 files `wear_state_step005.csv` to `wear_state_step015.csv`.
3. The wear volume agrees three ways: last line of `wear_results.csv`, VOLC in `<job>_history.csv`,
   and the volume loss in `<job>_evol.csv`.
4. Flexion returns to zero each cycle and the contact force follows the applied axial force
   (`force_N` in `<job>_contact_frames.csv`).
5. Wear per million cycles is steady or falls slowly.

## Results

| Quantity | Definition |
|---|---|
| **Wear volume** (mm3) | sum over surface nodes of wear depth x node area; compare with gravimetric simulator wear (mass loss / density) |
| **Wear scar area** (mm2) | surface area where the depth exceeds 5 um |
| Mean depth, depth on the top 1% of the scar (mm) | average and robust maximum linear wear |
| Frictional work (N mm per cycle), cross-shear share | the drivers of wear in the model |
| **p95 contact pressure** (MPa) | pressure exceeded on only 5% of the contact area (robust peak pressure) |
| **Contact area above 5 MPa** (mm2) | the load-carrying contact area |
| Peak pressure, total contact area, mean pressure | reported, but mesh-dependent by nature |

Which step and frame each value comes from: [docs/OUTPUTS.md](docs/OUTPUTS.md).

## Verification and convergence

Verification follows ASME V&V 40-2018. Convergence is judged on four measures only: **wear volume,
wear scar area, p95 contact pressure and contact area above 5 MPa**. For the reference implant at the
production settings (0.60 mm, 9 layers, 1% increment, 1 M cycles per wear update):

| Study | Wear volume | Scar area | p95 pressure | Area > 5 MPa |
|---|---|---|---|---|
| Mesh 0.60 mm against 0.34 mm | -0.7% | -0.7% | -2.1% | +2.3% |
| 9 against 12 layers | +0.5% | +1.2% | < 1% | < 1% |
| 1% against 0.5% increment | +1.7% | - | < 1.5% | < 1.5% |
| Update every 1 M against every 0.25 M cycles | +1.4% (about +2% against the extrapolated value) | +2.0% | - | - |

The subroutine is also tested on its own against independent calculations
(`verification/run_code_verification.py`, needs gfortran; it runs automatically on every push,
see the badge at the top). For a new implant, run the smallest and
largest size once more with a 0.45 mm insert mesh for one wear cycle and check the four measures.
Tools and full results: [docs/VERIFICATION.md](docs/VERIFICATION.md).

## Options for studies

`build_model.py` (all optional, `key:value`):

| Option | Meaning | Example |
|---|---|---|
| `name:` | suffix of the run folder and input file | `name:h045` gives `run_<tag>_h045/tka_<tag>_h045.inp` |
| `steps:` | number of wear cycles | `steps:1` |
| `cycles:` | simulator cycles represented by each simulated cycle | `cycles:5e5` |
| `dtmax:` | largest increment, as a fraction of the cycle | `dtmax:0.005` |
| `insert:` / `femur:` | mesh files | `insert:mesh/insert_<tag>_h045.inp` |
| `friction:` / `sliptol:` / `stab:` | friction coefficient, slip tolerance, stabilisation factor | `friction:0.04` |
| `sub:` | wear subroutine copied into the run folder | `sub:wear_v2_1.for` (default) |
| `quick` | coarse test model (needs `mesh/insert_<tag>_quick.inp`) | `abq2024 python build_model.py <tag> quick` |

`make_mesh.py`: `h=0.45` (other element size, written as `insert_<tag>_h045.inp`), `nb=` / `na=`
(layers above / below the cut plane), `femur=0.4` (femur triangle size), `quick`.

Example, mesh check with a 0.45 mm insert mesh and one wear cycle:

```
python make_mesh.py cad/insert_s5.step s5 h=0.45
abq2024 python build_model.py s5 name:h045 steps:1 insert:mesh/insert_s5_h045.inp
python run_jobs.py run_s5_h045:h045
python verification/compare_runs.py mesh/insert_s5.inp run_s5/wear_state_step006.csv mesh/insert_s5_h045.inp run_s5_h045/wear_state_step006.csv
```

## Settings

| File | Setting | Default |
|---|---|---|
| `build_model.py` | `N_WEAR_STEPS`, `CYCLES_PER_STEP` | 10, 1e6 |
| | `DT_MAX` (largest increment, fraction of a cycle) | 0.01 |
| | `FRICTION` | 0.046 |
| | `DWORKX`, `DWORKY` (wear constants `K_perp`, `K_par`, mJ/mm3) | 3.574e7, 3.855e8 |
| | `OUTPUT_INTERVAL` (field output, fraction of a cycle) | 0.05 |
| | material, restraints (`RestraintsAP`, `RestraintsIE`) | UHMWPE, ISO 14243-1 CR |
| `make_mesh.py` | `H` (insert grid), `N_A`, `N_B` (layers), `FEMUR_SIZE` | 0.60 mm, 3, 6, 0.60 mm |
| `prep_geometry.py` | `ISO_OFFSET_FRACTION`, `INITIAL_GAP`, `RIGID_FRACTION_OF_A` | 0.07, 0.05 mm, 2/3 |
| `run_jobs.py` | `IFORTVARS`, `ABAQUS`, `CPUS` | Intel 2020 path, `abq2024`, 8 |

Keep element sizes, layers, increment and update interval identical for all implants of one study.

## Troubleshooting

| Problem | Cause and fix |
|---|---|
| `prep_geometry.py`: "face ... blocks a Z sweep" | the insert has an undercut or a non-vertical wall above the cut plane; check the CAD frame (Z up) |
| `prep_geometry.py`: "cut plane too close to the articular surface" | locking features reach close to the dishes, or the frame is wrong |
| Initial gap printed by `build_model.py` far from 0.05 mm | check `size_<tag>.json` (dish and condyle low points) and that X = 0 is the mid-plane of both parts |
| `'ifort' is not recognized` | compiler not loaded: check `IFORTVARS` in `run_jobs.py` or load the compiler environment by hand |
| `build_model.py: argument not understood` | options are `key:value`, not `key=value` |
| A run is skipped with ".lck exists" | another job uses that name, or a run crashed: delete the `.lck` if nothing is running |
| The run seems frozen at the start | the pre-processor takes about 25 minutes on a 0.60 mm model |
| The run stops in the middle | read the end of `<job>.msg` and `<job>.dat` |
| Commands fail in PowerShell | use the Abaqus Command window (cmd) |
| `datacheck` then `continue` fails | known Abaqus behaviour with this model: run the full job in one go |
| `make_mesh.py` says the femur mesh already exists | it keeps `mesh/femur_<tag>.inp`; delete it to rebuild |

## Reference implant

The pipeline was developed and verified with a commercial cruciate-retaining knee: the Zimmer Biomet
NexGen CR (tibial insert size 020, left knee). That CAD is proprietary and is not included in this
repository, nor is any file derived from it. Nothing in the code is specific to that design: any
tibial insert and femoral component supplied as STEP solids in the frame described in
[Preparing the CAD](#preparing-the-cad) can be run in the same way.

## Repository layout

```
prep_geometry.py        step 0  CAD -> implant-dependent numbers + mesh-ready geometry
make_mesh.py            step 1  insert hex mesh and femoral triangle mesh
build_model.py          step 2  Abaqus input deck for one implant
amplitudes.inp          ISO 14243-1 waveforms (axial force, AP force, IE torque, flexion)
wear_v2_1.for           wear subroutine (UMESHMOTION, UEXTERNALDB, UFIELD)
run_jobs.py             step 3  runs one job or a queue of jobs
extract_results.py      step 4a raw history, volume and peak pressure tables
wear_results.py         step 4b wear results per million cycles
wear_map.py             step 4d wear volume and depth maps with their numbers (png, pdf)
contact_results.py      step 4c contact pressure and area per frame
add_wear_to_odb.py      step 5  wear depth, orientation and cross-shear fields in a copy of the .odb
verification/           code and calculation verification tools
docs/                   documentation and figures (docs/figures/make_figures.py redraws them)
cad/  geometry/  mesh/  run_<tag>/      inputs and outputs, not committed (.gitignore)
```

Implant CAD and every file derived from it (geometry, meshes, run folders) are excluded by
`.gitignore`, because manufacturer CAD is usually confidential. Keep it that way when you commit.

## Documentation

| Document | Content |
|---|---|
| [docs/SOP_size_study.md](docs/SOP_size_study.md) | step-by-step procedure for the size study (0.80 mm mesh, six models) on the Abaqus computer |
| [docs/ISO_14243.md](docs/ISO_14243.md) | the standard, the test conditions, how a knee simulator works, simulator against model, timing |
| [docs/MODEL.md](docs/MODEL.md) | geometry preparation, mesh, material, contact, loads, boundary conditions, steps |
| [docs/WEAR_SUBROUTINE.md](docs/WEAR_SUBROUTINE.md) | the wear law and the Fortran subroutine in detail |
| [docs/OUTPUTS.md](docs/OUTPUTS.md) | every output, and at which step and frame it is taken |
| [docs/VERIFICATION.md](docs/VERIFICATION.md) | verification tools and results for the reference implant |

## Related repositories

- [Patellofemoral-Joint-FEA](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA)
  (PFJ-FEA): automated patient-specific finite element models of the patellofemoral joint.
- [PFJ-FEA-GridPostProcessing](https://github.com/carolinahaboba/PFJ-FEA-GridPostProcessing):
  grid-based post-processing of the PFJ-FEA contact results.

## Citation and contact

If you use this pipeline, please cite it (see [CITATION.cff](CITATION.cff); GitHub shows a
"Cite this repository" button).

Questions, errors or suggestions: please contact the author, Carolina Haboba
(carolina.haboba@hotmail.com), or open an issue on GitHub. Please do not attach proprietary
implant CAD or files derived from it.

## Licence

MIT, see [LICENSE](LICENSE). Third-party software used by the pipeline (e.g. Abaqus, the Intel Fortran compiler) keeps its own licence.
