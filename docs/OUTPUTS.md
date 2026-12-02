# Outputs: what each value is and where it comes from

Steps 1 to 4 are setup, step 5 is `cycle0_orientation` (no wear), wear cycle k is step 5 + k
(`cycle1` = step 6 = state after 1 M cycles, ..., `cycle10` = step 15 = 10 M cycles).
Field output is saved every 5% of the cycle: 21 frames per cycle step, frame 0 = 0%, frame 3 = 15%,
frame 9 = 45%, frame 20 = 100%.

## Files written by a run (in the run folder)

| File | Written by | Content |
|---|---|---|
| `<job>.odb` | Abaqus | all field and history output |
| `<job>.sta`, `.msg`, `.dat` | Abaqus | progress (one line per increment), messages, data check output |
| `wear_state_stepNNN.csv` | wear subroutine, end of step NNN | per surface node: `node, wear_mm` (cumulative), `pmo_deg` (orientation), `work_perp`, `work_par` (frictional work across and along the orientation in that step, mJ/mm2) |
| `model_info.json` | build_model.py | meshes, cycles per step, largest increment, friction, subroutine |

## Wear results (wear_results.py, from the wear_state csv files, end of each step)

| Value | Definition |
|---|---|
| Wear volume (total, medial x > 0, lateral x < 0) | sum over surface nodes of wear depth x node area |
| Wear scar area | area of the nodes with depth > 0.005 mm |
| Mean depth in the scar | scar wear volume / scar area |
| Depth on the top 1% of the scar | depth exceeded on only 1% of the scar area (robust maximum linear wear) |
| Deepest node | single largest depth (mesh-sensitive) |
| Frictional work of the cycle | sum over nodes of (work_perp + work_par) x node area (N mm); work of that step only |
| Cross-shear share | sum(work_perp x area) / frictional work |
| Scar centre | wear-volume-weighted x, y of each compartment |

Node area = a quarter of the area of each top element face around the node, on the unworn mesh.

## Contact results (contact_results.py, from the .odb, every frame of every cycle step)

Nodes of the insert articular surface (slave surface INSART); "in contact" = CPRESS > 0.01 MPa.

| Value | Definition |
|---|---|
| CPRESS max | highest nodal pressure in the frame. A single node at the edge of the contact: diverges with mesh refinement, report with care |
| p95 | pressure exceeded on only the most loaded 5% of the contact area: robust peak pressure |
| Contact area, nodes | sum of the node areas of the nodes in contact. Includes a ring one element wide at the edge of each contact patch (about 70 mm x element size for the reference implant), so it shrinks as the mesh is refined |
| Contact area, faces | area of the top element faces whose four nodes are all in contact (removes most of the edge ring) |
| Contact area above 5 MPa | the load-carrying contact; converged at 0.60 mm |
| Contact force | sum of CPRESS x node area (check: about 2457 N at 15% for an applied 2471 N axial force) |
| Mean pressure | contact force / contact area (nodes or faces) |

The summary file gives, per cycle step, the highest CPRESS max and p95 over the 21 frames (and when),
and every value at 15% (just after the first axial peak, 2598 N at 13%) and 45% (second peak).
Because frames are 5% apart, a peak falling between two frames can be missed.

## Which step and frame were used in the verification of the reference implant (tag 020)

| Value | Mesh, layers, time increment studies | Update interval study |
|---|---|---|
| Wear volume, scar area, depths | step 6 (after 1 M cycles) | last step (after 2 M cycles): step 7 (1 M updates), 9 (0.5 M), 13 (0.25 M) |
| Frictional work, cross-shear | work of step 6 | work of the last step |
| CPRESS max, p95 | step 5 (unworn surface), highest over the 21 frames | first cycle after 1 M cycles: step 7 (1 M), 8 (0.5 M), 10 (0.25 M); highest over the frames |
| Contact area, mean pressure | step 5, frame at 15% | same steps as above, frame at 15% |

## Raw tables (extract_results.py)

| File | Content |
|---|---|
| `<job>_history.csv` | every history output of every step: VOLC (volume change of the insert), U and UR of RPPOLY (insert motions), UR1 and reactions at RPFEM (flexion), energies including ALLFD (frictional dissipation) |
| `<job>_evol.csv` | total insert volume (sum of EVOL) at the first and last frame of each step |
| `<job>_cpress.csv` | highest CPRESS and number of nodes in contact in every saved frame |

## Wear fields for viewing (add_wear_to_odb.py)

`<job>_wear.odb`: copy of the .odb with nodal fields WEAR_MM, PMO_DEG and CROSS_SHEAR on the last
frame of every cycle step, from the wear_state csv files.
