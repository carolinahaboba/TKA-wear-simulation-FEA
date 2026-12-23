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

- [How it works](#how-it-works)
- [Requirements](#requirements)
- [Runbook](docs/RUNBOOK.md)
- [Documentation](#documentation)
- [Related repositories](#related-repositories)
- [Citation and contact](#citation-and-contact)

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

* Python 3.10–3.12 with `requirements.txt` (steps 0–1)
* Abaqus/Standard 2024 (steps 2–5) and an Intel Fortran compiler supported by it (step 3)

How to run it, step by step: **[RUNBOOK](docs/RUNBOOK.md)**.

## Documentation

- [RUNBOOK](docs/RUNBOOK.md): CAD preparation, every step, results, checks, options, troubleshooting
- [MODEL](docs/MODEL.md): geometry, mesh, material, contact, loads, steps
- [WEAR_SUBROUTINE](docs/WEAR_SUBROUTINE.md): the wear law and the Fortran subroutine
- [ISO_14243](docs/ISO_14243.md): the standard and the knee simulator
- [OUTPUTS](docs/OUTPUTS.md): every output and where it is taken
- [VERIFICATION](docs/VERIFICATION.md): verification tools and results
- [SOP_size_study](docs/SOP_size_study.md): procedure for the size study

## Related repositories

- [Patellofemoral-Joint-FEA](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA)
  (PFJ-FEA): automated patient-specific finite element models of the patellofemoral joint.
- PFJ-FEA-GridPostProcessing (private, internal lab use): grid-based post-processing of the
  PFJ-FEA contact results.

## Citation and contact

If you use this pipeline, please cite it (see [CITATION.cff](CITATION.cff); GitHub shows a
"Cite this repository" button).

Questions, errors or suggestions: please contact the author, Carolina Haboba
(carolina.haboba@hotmail.com), or open an issue on GitHub. Please do not attach proprietary
implant CAD or files derived from it.

## Licence

MIT, see [LICENSE](LICENSE). Third-party software used by the pipeline (e.g. Abaqus, the Intel Fortran compiler) keeps its own licence.
