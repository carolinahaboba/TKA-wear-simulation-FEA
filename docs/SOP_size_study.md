# SOP: implant size study with the 0.80 mm insert mesh

Step-by-step procedure for the Abaqus computer (Windows). It builds and runs the six models of the
size study with one fixed set of settings, so the results can be compared directly. Every command is
written out; copy them in the order given.

| Setting (same for every model) | Value |
|---|---|
| Insert hex mesh (grid pitch) | **0.80 mm**, 9 layers (3 below the cut plane, 6 above) |
| Femoral surface mesh | 0.60 mm triangles (default, unchanged) |
| Load | ISO 14243-1:2009 force control, left knee |
| Wear | 10 wear cycles x 1 M = 10 M cycles, largest increment 1% of a cycle |
| Run folder / job name | `run_<tag>_h080` / `wear` |

Why 0.80 mm: in the mesh study of the reference implant (docs/VERIFICATION.md) the 0.80 mm mesh
differs from the finest mesh (0.34 mm) by -0.3% in wear volume, -1.9% in scar area, -5.0% in p95
pressure and +5.0% in contact area above 5 MPa. These errors act the same way on every model run with
the same mesh, so they largely cancel when sizes are compared. Report them with the results.

## 1. The six models

The **tag** names every file of a model: `<insert size>_<insert thickness>`.

| Tag | Insert STEP (in `cad\`) | Femoral STEP (in `cad\`) |
|---|---|---|
| `020_10` | `insert_020_10.step` | `femur_011.step` (smallest femoral size) |
| `030_10` | `insert_030_10.step` | `femur_018.step` (size H) |
| `030_12` | `insert_030_12.step` | `femur_018.step` |
| `040_10` | `insert_040_10.step` | `femur_018.step` |
| `040_12` | `insert_040_12.step` | `femur_018.step` |
| `050_10` | `insert_050_10.step` | `femur_018.step` |

Inserts 030, 040 and 050 share one articular surface; only the footprint differs. With the same
femur, their wear results differ only through the footprint and rim. 030_12 and 040_12 differ from
the 10 mm inserts only by 2 mm more polyethylene under the same articular surface.

## 2. One-time setup

All commands run in the project folder, called `<project>` below (for example `C:\AbaqusTemp\TKA`).

1. **Get or update the code.** First time:
   ```
   cd C:\AbaqusTemp
   git clone https://github.com/carolinahaboba/TKA-wear-simulation-FEA.git TKA
   ```
   If `<project>` is already a clone: `cd <project>` then `git pull`. If git is not installed,
   download the ZIP from GitHub (Code > Download ZIP) and copy the files over the old ones.
   The code must be the version of 2 Dec 2026 or later. That version fixes the flexion axis of large
   femoral components and handles the femur 018 and insert 040_12 CAD (see section 9).
2. **Python for steps 0 and 1** (Python 3.10 to 3.12 from python.org; this is not the Abaqus Python).
   In a normal Command Prompt:
   ```
   cd <project>
   py -3.12 -m venv .venv
   .venv\Scripts\activate
   pip install -r requirements.txt
   ```
   Later sessions only need `cd <project>` and `.venv\Scripts\activate`.
3. **Abaqus and the compiler.** In the Abaqus Command window, `abq2024 information=release` must
   answer. Open `run_jobs.py` and check that `IFORTVARS` points to your `ifortvars.bat`.

## 3. Put the CAD in `cad\`

`cad\` holds the input CAD. `geometry\` and `mesh\` are **outputs**: the scripts write them, and they
are rebuilt on every run.

1. Move the new STEP files from `geometry\` to `cad\`, keeping their names: `femur_011.step`,
   `femur_018.step`, `insert_030_10.step`, `insert_030_12.step`, `insert_040_10.step`,
   `insert_040_12.step`, `insert_050_10.step`.
2. Add the size 020 insert as `cad\insert_020_10.step`: a copy of the original 020 insert CAD (the
   file used to build the verified model, for example `cad\insert_020.step`).
3. Leave `geometry\femur_020.step`, `geometry\insert_020_meshready.step` and
   `geometry\size_020.json` where they are. They belong to the verified 0.60 mm model (tag `020`), and
   this study does not use them.

`cad\` must then contain exactly the eight files of section 1. The STEP files must be in mm, with X
medial-lateral and X = 0 on the mid-plane, Y anterior, Z up, and the femur at 0 deg flexion. The
Fusion exports already are.

## 4. Step 0: geometry (normal Command Prompt, `.venv` active)

```
python prep_geometry.py cad\insert_020_10.step cad\femur_011.step 020_10 left
python prep_geometry.py cad\insert_030_10.step cad\femur_018.step 030_10 left
python prep_geometry.py cad\insert_030_12.step cad\femur_018.step 030_12 left
python prep_geometry.py cad\insert_040_10.step cad\femur_018.step 040_10 left
python prep_geometry.py cad\insert_040_12.step cad\femur_018.step 040_12 left
python prep_geometry.py cad\insert_050_10.step cad\femur_018.step 050_10 left
```

About 1 minute each. Each writes `geometry\size_<tag>.json`, `geometry\insert_<tag>_meshready.step`
and `geometry\femur_<tag>.step`, and prints the json.

**Check:**
- No traceback. With femur 018, the line `note: 1 face(s) could not be triangulated and were skipped`
  is expected (a 0.0002 mm2 sliver face from the CAD export).
- In each json, `dish_low` has one point at negative X and one at positive X, about symmetric.
- `flexion_axis_cad` is the same for all five femur 018 models.

## 5. Step 1: meshes at 0.80 mm (same window)

```
python make_mesh.py cad\insert_020_10.step 020_10 h=0.8
python make_mesh.py cad\insert_030_10.step 030_10 h=0.8
python make_mesh.py cad\insert_030_12.step 030_12 h=0.8
python make_mesh.py cad\insert_040_10.step 040_10 h=0.8
python make_mesh.py cad\insert_040_12.step 040_12 h=0.8
python make_mesh.py cad\insert_050_10.step 050_10 h=0.8
```

Under 1 minute each. They write `mesh\insert_<tag>_h080.inp` (insert, 0.80 mm) and
`mesh\femur_<tag>.inp` (femur, 0.60 mm). An existing femur mesh is kept, so after a change to the
femur CAD, delete `mesh\femur_<tag>.inp` first.

**Check:**
- `femur: edges not shared by exactly two triangles: 0 (must be 0)`.
- With femur 018: `triangle quality min 0.01, below 0.3: 22` is expected. These triangles are on the
  side walls of the intercondylar notch, away from the contact.
- Insert hexes: a few elements with scaled Jacobian below 0.2 (6 to 18) are expected. They are at
  the thin rim, as in the reference mesh.

## 6. Step 2: Abaqus models (Abaqus Command window)

```
cd <project>
abq2024 python build_model.py 020_10 name:h080 insert:mesh/insert_020_10_h080.inp
abq2024 python build_model.py 030_10 name:h080 insert:mesh/insert_030_10_h080.inp
abq2024 python build_model.py 030_12 name:h080 insert:mesh/insert_030_12_h080.inp
abq2024 python build_model.py 040_10 name:h080 insert:mesh/insert_040_10_h080.inp
abq2024 python build_model.py 040_12 name:h080 insert:mesh/insert_040_12_h080.inp
abq2024 python build_model.py 050_10 name:h080 insert:mesh/insert_050_10_h080.inp
```

Options are `key:value` with a colon, never `=`. Each writes `run_<tag>_h080\` with
`tka_<tag>_h080.inp`, `amplitudes.inp`, `wear_params.txt`, `wear_v2_1.for` and `model_info.json`.

**Check** the printed lines against these values (from a test build of the same files on 2 Dec 2026):

| Tag | Nodes | Elements | Wear nodes | Initial gap at the dish |
|---|---|---|---|---|
| 020_10 | 46,478 | 55,592 | 3,124 | 0.068 mm |
| 030_10 | 62,437 | 79,958 | 3,760 | 0.059 mm |
| 030_12 | 62,165 | 79,451 | 3,760 | 0.122 mm |
| 040_10 | 71,705 | 90,480 | 4,475 | 0.062 mm |
| 040_12 | 71,634 | 90,357 | 4,475 | 0.054 mm |
| 050_10 | 83,108 | 102,553 | 5,417 | 0.057 mm |

No line may start with `WARNING`. A gap far from about 0.05 to 0.12 mm means the CAD frame is wrong
(Troubleshooting in the README).

## 7. Step 3: run (Abaqus Command window)

Run one model first and check that it starts and gets through the first steps:

```
python run_jobs.py run_050_10_h080:wear
```

Then queue the rest. Completed jobs are skipped, so you can always give the full list:

```
python run_jobs.py run_020_10_h080:wear run_030_10_h080:wear run_030_12_h080:wear run_040_10_h080:wear run_040_12_h080:wear run_050_10_h080:wear
```

- The pre-processor takes several minutes before the first increment and looks frozen. It is working.
- Progress: `run_<tag>_h080\wear.sta`. There are 15 steps: 4 setup, 1 orientation cycle, 10 wear cycles.
- Start, end and duration of every job go to `run_jobs_log.txt`. For run times, use the 0.80 mm mesh
  study run (`run_020_h080`) in that log. The larger inserts have up to about 80% more nodes than
  020_10 and take longer.
- To stop: close the window or press Ctrl+C, then delete `run_<tag>_h080\wear.lck`. To rerun a
  finished job, add `--force`.
- Leave the computer on. `run_jobs.py` keeps Windows awake while the queue runs.

## 8. Step 4 and 5: results (Abaqus Command window)

For one model, for example 030_10:

```
abq2024 python extract_results.py run_030_10_h080 wear
python wear_results.py run_030_10_h080
python wear_map.py run_030_10_h080
abq2024 python contact_results.py run_030_10_h080 wear
abq2024 python add_wear_to_odb.py run_030_10_h080 wear
```

For all six in one go (type at the prompt; in a .bat file write `%%t` instead of `%t` and put `call`
before `abq2024`):

```
for %t in (020_10 030_10 030_12 040_10 040_12 050_10) do abq2024 python extract_results.py run_%t_h080 wear
for %t in (020_10 030_10 030_12 040_10 040_12 050_10) do python wear_results.py run_%t_h080
for %t in (020_10 030_10 030_12 040_10 040_12 050_10) do python wear_map.py run_%t_h080
python wear_map.py compare run_020_10_h080 run_050_10_h080
for %t in (020_10 030_10 030_12 040_10 040_12 050_10) do abq2024 python contact_results.py run_%t_h080 wear
for %t in (020_10 030_10 030_12 040_10 040_12 050_10) do abq2024 python add_wear_to_odb.py run_%t_h080 wear
```

Outputs, all in `run_<tag>_h080\`:

| File | Use |
|---|---|
| `wear_results.csv` | wear volume, scar area, depths per million cycles: the main result |
| `wear_map_step015.png`, `.pdf` | wear volume and depth maps after 10 million cycles, with their numbers (`python wear_map.py run_<tag>_h080 5` for 5 million) |
| `wear_contact_summary.csv`, `wear_contact_frames.csv` | p95 pressure, contact area above 5 MPa |
| `wear_history.csv`, `wear_evol.csv`, `wear_cpress.csv` | kinematics, reactions, volume checks |
| `wear_wear.odb` | wear depth maps (`WEAR_MM`) for Abaqus/Viewer |

Compare models on the four converged measures only: **wear volume, wear scar area, p95 contact
pressure, contact area above 5 MPa**. Peak pressure, total contact area and peak depth are
mesh-dependent and are not used.

**Check every run** (README, "Checks after every run"):
1. `wear.sta` ends with `THE ANALYSIS HAS COMPLETED SUCCESSFULLY` after 15 steps.
2. There are 11 files `wear_state_step005.csv` to `wear_state_step015.csv`.
3. The wear volume agrees three ways: last line of `wear_results.csv`, VOLC in `wear_history.csv`,
   and the volume loss in `wear_evol.csv`.
4. Flexion returns to zero each cycle, and the contact force follows the axial force (`force_N` in
   `wear_contact_frames.csv`).
5. Wear per million cycles is steady or falls slowly.

## 9. Notes for the record

- **020_10 is not the verified model `020`.** It is the same implant, rebuilt with the 0.80 mm mesh
  and the code of 2 Dec 2026. The verified 0.60 mm results (`run_020`) stay as they are, and their
  folders and files are not touched by this SOP.
- **Code changes of 2 Dec 2026**, needed for the new CAD:
  - `prep_geometry.py` fits the flexion axis on the exact CAD section through each condyle. Before,
    it used the tessellation nodes, which were too sparse on femur 018 and moved its axis by about
    4 mm. For femur 011 the axis moves by less than 0.1 mm; every other number in `size_020.json` is
    unchanged.
  - `prep_geometry.py` skips CAD faces that cannot be triangulated (the sliver face in femur 018).
  - `make_mesh.py` retries a ray cast with a 1e-5 mm offset when the CAD kernel fails on a ray
    through an edge (insert 040_12). Meshes that built before are bit-for-bit identical.
- The femur 018 + insert pairs are geometric matches: condyle spacing equals dish spacing, and the
  femur seats in both dishes at 0 deg. Confirm them against the manufacturer's size-compatibility
  chart before publishing.
- Never commit anything from `cad\`, `geometry\`, `mesh\` or `run_*\`. `.gitignore` already excludes
  them.
