# The finite element model

Units: mm, N, MPa, s (one gait cycle = 1 s of step time). Everything that depends on the implant
comes from `geometry/size_<tag>.json`, computed from the CAD by `prep_geometry.py`. Numbers quoted for
the reference implant (tag `020`) are examples.

![Model boundary conditions and loads](img/model_bcs.png)

## 1. Geometry preparation (`prep_geometry.py`)

| Quantity | How it is obtained from the CAD |
|---|---|
| Articular surface | the largest upward-facing face of the insert |
| Dish low points | lowest point of the articular surface on each side of X = 0 |
| Cut plane `z_cut` | 0.2 mm above the highest downward-facing face below the dishes (top of the backside locking features). Above the plane the CAD is kept unchanged; below it the outline is extruded down to the backside, which removes the locking features |
| Fixed slab | lower 2/3 of the extruded part; its nodes (`FIXPE`) are tied to `RPPOLY` by a kinematic coupling (rigid tibial tray) |
| Femur start position | condyle low points placed over the dish low points (Y), then lowered until first contact, minus a 0.05 mm gap (Z) |
| Flexion axis (`RPFEM`) | centre of the condylar arc in contact between 30 and 60 deg of flexion: a circle is fitted to the sagittal condyle profile on each side, and the two centres are averaged |
| Load point (`RPPOLY`) | 0.07 x insert width on the medial side (ISO 14243-1), at the AP position of the dishes, 0.5 mm below the backside |

## 2. Parts and mesh (`make_mesh.py`)

| Part | Elements | Notes |
|---|---|---|
| Tibial insert (UHMWPE) | C3D8R hexahedra, 0.60 mm square grid, 9 layers (3 below the cut plane, 6 above); 47,790 elements for the reference implant | a regular grid, symmetric about X = 0, fills the outline; one ring of elements joins it to the wall; every node column ends exactly on the CAD articular surface |
| Femoral component (CoCr) | R3D3 rigid triangles, 0.60 mm (gmsh), rigid body on `RPFEM` | only the triangles that can face the insert between 0 and 62 deg of flexion are kept |

Node numbers in the deck are those of the mesh files: insert 1 to N, femur from N + 1. The contact
surface, wear node set and fixed node set are found by `build_model.py` from the mesh itself.

## 3. Material (UHMWPE)

Density 9.36e-7 t/mm3, E = 1051 MPa, nu = 0.46, isotropic hardening:

| Stress (MPa) | 12.1 | 21.4 | 23.8 | 44 | 92.4 | 135 | 515 |
|---|---|---|---|---|---|---|---|
| Plastic strain | 0 | 0.03 | 0.11 | 0.55 | 0.98 | 1.09 | 1.34 |

## 4. Contact

`*Contact Pair, type=SURFACE TO SURFACE`: slave `INSART` (insert articular surface), master `FEMART`
(femur). Penalty normal behaviour (Abaqus default stiffness), Coulomb friction 0.046 with slip
tolerance 0.005. Contact output `CSTRESS` (CPRESS, CSHEAR1, CSHEAR2) and `CDISP` (COPEN, CSLIP1,
CSLIP2), which the wear subroutine reads.

## 5. Loading and boundary conditions (ISO 14243-1:2009, force control)

| Input | Applied at | Range |
|---|---|---|
| Flexion angle (the only prescribed motion) | `RPFEM`, rotation about X (velocity amplitude `flex_newIso`); the other 5 DOF of the femur are fixed | 0 to 58 deg |
| Axial force | `RPPOLY`, +Z (amplitude `force_newIso`) | 168 to 2600 N |
| Anterior-posterior force | `RPPOLY`, Y (amplitude `ap_newIso`) | -265 to +110 N |
| Internal-external torque | `RPPOLY`, rotation about Z (amplitude `irot_newIso`, x -1000 for a left knee, x +1000 for a right knee: N m to N mm, positive = internal tibial rotation) | -1 to +6 N m |
| Flexion-extension rotation of the insert | `RPPOLY`, rotation about X fixed | - |

Soft-tissue restraint (cruciate-retaining), connector elements from ground to `RPPOLY`:

- AP: free within +-2.5 mm, then 9.3 N/mm (anterior) and 44 N/mm (posterior).
- IE rotation: free within +-6 deg, then 0.36 N m/deg.

The insert translates (X, Y, Z) and rotates about Y and Z freely, in response to the loads. More on
the standard, the simulator and the timing: [ISO_14243.md](ISO_14243.md).

## 6. Steps

| Step | Name | What happens |
|---|---|---|
| 1 | initContact | insert moved up by twice the initial gap, into contact |
| 2 | load | 500 N axial |
| 3 | freeComponents | insert free to move (except rotation about X) |
| 4 | initPosition | 380 N axial, settles to the start position |
| 5 | cycle0_orientation | one full gait cycle with **no wear**: records the sliding at each node to set the polymer orientation |
| 6 to 15 | cycle1 to cycle10 | ten wear cycles; each stands for 1 million simulator cycles (10 million in total) |

Cycle steps: `*Static, stabilize, factor=1e-5`, nlgeom, first increment 1% of the cycle, largest
increment `DT_MAX` (1% of the cycle), field output every 5% (21 frames per cycle), history output
every max(1%, `DT_MAX`), energy output (ALLIE, ALLSD, ALLAE, ALLFD, ALLWK).
Wear moves the surface through `*Adaptive Mesh` (ALE, every increment, 2 mesh sweeps) with
`*Adaptive Mesh Constraint, user` on the wear node set `POLYWEAR`.

## 7. Wear

Wear is computed by the user subroutine `wear_v2_1.for` (UMESHMOTION + UEXTERNALDB + UFIELD), from
the frictional work at every surface node, split into work along and across the local polymer
orientation:

```
dh = N * ( dW_perp / K_perp + dW_par / K_par ),   dW = tau * ds
N = 1e6 cycles,  K_perp = 3.574e7 mJ/mm3,  K_par = 3.855e8 mJ/mm3
```

The full description (wear law, orientation, where the computation runs, surface motion, mesh
update, outputs) is in [WEAR_SUBROUTINE.md](WEAR_SUBROUTINE.md).

## 8. Modelling choices to review for a new study

Flexion axis definition, fixed slab height, polyethylene type (wear constants and material curve),
soft-tissue restraint (knee type), friction coefficient, and the cross-shear wear constant
(3.574e7 against 3.547e7 mJ/mm3 found in some sources). Keep them identical across the implants of
one comparison.
