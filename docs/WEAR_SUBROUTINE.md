# The wear subroutine (`wear_v2_1.for`)

This page explains, line by line where it matters, how the Fortran user subroutine computes
polyethylene wear and changes the shape of the insert during an Abaqus/Standard analysis: the wear
law, where in the Abaqus solution sequence each part runs, how the surface moves, how the mesh
follows, and what is written out.

![Wear law and surface update](img/wear_law.png)

## Contents

1. [Summary](#1-summary)
2. [The wear law](#2-the-wear-law)
3. [Where the computation happens in an Abaqus analysis](#3-where-the-computation-happens-in-an-abaqus-analysis)
4. [UMESHMOTION: wear increment and surface motion](#4-umeshmotion-wear-increment-and-surface-motion)
5. [Mesh update: Abaqus adaptive meshing (ALE)](#5-mesh-update-abaqus-adaptive-meshing-ale)
6. [UEXTERNALDB: start of analysis and end of every step](#6-uexternaldb-start-of-analysis-and-end-of-every-step)
7. [UFIELD: wear maps in the results file](#7-ufield-wear-maps-in-the-results-file)
8. [Time scaling: one simulated cycle = one million cycles](#8-time-scaling-one-simulated-cycle--one-million-cycles)
9. [Step sequence and what the subroutine does in each step](#9-step-sequence-and-what-the-subroutine-does-in-each-step)
10. [Settings file `wear_params.txt`](#10-settings-file-wear_paramstxt)
11. [Requirements and limits](#11-requirements-and-limits)
12. [Version history](#12-version-history)

## 1. Summary

| What | Where |
|---|---|
| Wear law (frictional work split into along / across the polymer orientation) | `UMESHMOTION` |
| Contact shear stress and slip at every surface node | `UMESHMOTION`, through the Abaqus utility `GETVRMAVGATNODE` |
| Wear depth of the increment, and the node displacement that removes it | `UMESHMOTION` (returned in `ULOCAL`) |
| Smoothing of the interior mesh and remapping of stresses and strains | Abaqus adaptive meshing (`*Adaptive Mesh`), right after `UMESHMOTION` |
| Polymer orientation (principal molecular orientation) of every node | `UEXTERNALDB`, at the end of every cycle step |
| Per-node wear table `wear_state_stepNNN.csv` | `UEXTERNALDB`, at the end of every cycle step |
| Wear depth and orientation as contour plots (FV1, FV2) | `UFIELD` |

The three routines share their data through Fortran `COMMON` blocks (per-node arrays of up to
1,000,000 node labels), which is why the job must run with `mp_mode=threads`.

## 2. The wear law

### 2.1 Frictional work per unit area

At every node of the insert articular surface and in every increment:

```
tau   = sqrt(CSHEAR1^2 + CSHEAR2^2)                    contact shear stress (MPa = N/mm2)
ds    = sqrt(dCSLIP1^2 + dCSLIP2^2)                    slip in this increment (mm)
dW    = tau * ds                                       frictional work per unit area (N/mm = mJ/mm2)
```

`CSHEAR1/2` are the frictional shear stresses and `CSLIP1/2` the accumulated slip in the two local
tangent directions of the contact surface. The increment of slip is the difference between the
accumulated slip now and the value stored at the end of the previous increment for that node.

### 2.2 Cross-shear: splitting the work by direction

UHMWPE molecules align with the main sliding direction, which strengthens the surface along that
direction and weakens it across it. Sliding across the aligned molecules (cross-shear) wears the
polymer much faster. The model gives every node an orientation angle `theta` (the principal molecular
orientation, PMO) and splits the work of each increment according to the angle between the sliding
direction `phi` and `theta`:

```
phi     = atan2(CSHEAR2, CSHEAR1)                      sliding direction (from the shear traction)
dW_perp = dW * sin^2(phi - theta)                      work across the orientation (cross-shear)
dW_par  = dW * cos^2(phi - theta)                      work along the orientation
```

Only `sin^2` and `cos^2` are used, so the sign of the direction does not matter: sliding forwards and
backwards along the same line is the same direction for the polymer.

### 2.3 Wear depth

```
dh = N * ( dW_perp / K_perp + dW_par / K_par )         wear depth of this increment (mm)
```

| Symbol | Value | Meaning |
|---|---|---|
| `N` | 1e6 | simulator cycles represented by one simulated gait cycle (see [section 8](#8-time-scaling-one-simulated-cycle--one-million-cycles)) |
| `K_perp` (`dworkx`) | 3.574e7 mJ/mm3 | frictional work needed to remove 1 mm3 of polyethylene by cross-shear |
| `K_par` (`dworky`) | 3.855e8 mJ/mm3 | frictional work needed to remove 1 mm3 along the orientation |

Units check: (mJ/mm2) / (mJ/mm3) = mm. Cross-shear is `K_par / K_perp` = 10.8 times more damaging.
The two constants are the inverse of energy-based (Archard-type) wear factors:
`1/K_perp` = 2.80e-8 mm3/(N mm) = 2.80e-5 mm3/(N m) and `1/K_par` = 2.59e-9 mm3/(N mm) = 2.59e-6 mm3/(N m).

Summed over a cycle and over the surface, the wear volume of one simulated cycle is

```
V = N * sum over nodes [ A_i * ( W_perp,i / K_perp + W_par,i / K_par ) ]
```

with `A_i` the area belonging to node `i`. For the reference implant (first wear cycle): total
frictional work 1321.5 N mm, cross-shear share 0.0329, so
1321.5 x (0.0329 / 3.574e7 + 0.9671 / 3.855e8) x 1e6 = 4.53 mm3, equal to the wear volume the model
reports after 1 million cycles.

### 2.4 Polymer orientation

The orientation of a node is the work-weighted principal direction of the sliding it saw in the
previous cycle:

```
theta = 1/2 * atan2( sum dW sin(2 phi) , sum dW cos(2 phi) )      (sums over the increments of one cycle step)
```

Doubling the angle treats directions as lines (phi and phi + 180 deg are the same), weighting by `dW`
makes the direction where most frictional work is done dominate. `theta` starts at 90 deg, is first
computed from the orientation cycle (step 5, no wear) and is then updated at the end of every cycle
step (`kpmo = 1`), so the cross-shear in wear cycle k always uses the orientation produced by cycle
k - 1. With `kpmo = 0` the orientation is frozen after the orientation cycle.

## 3. Where the computation happens in an Abaqus analysis

```mermaid
flowchart TD
    S0["Analysis start<br/>UEXTERNALDB (LOP = 0): read wear_params.txt,<br/>set every node array to zero, theta = 90 deg"] --> INC
    INC["Increment n of step k<br/>Newton iterations: equilibrium, contact pressure,<br/>friction shear CSHEAR, slip CSLIP"] --> CONV{"converged?"}
    CONV -- "no: smaller increment" --> INC
    CONV -- yes --> UM["Adaptive meshing, sweep 1<br/>UMESHMOTION is called once for every node of POLYWEAR"]
    UM --> W["at each node: slip increment, frictional work,<br/>split by theta, wear depth dh,<br/>node moved by dh (ULOCAL)"]
    W --> ALE["Abaqus: smooth the interior mesh (2 sweeps),<br/>remap stresses and plastic strain to the new mesh"]
    ALE --> END{"end of step?"}
    END -- no --> INC
    END -- yes --> X6["UEXTERNALDB (LOP = 6)<br/>write wear_state_stepNNN.csv,<br/>update theta from the cycle's work, reset work sums"]
    X6 --> NEXT["next step"]
```

In words: the wear of an increment is computed **after** that increment has converged, from the
contact solution of that increment, and the surface is moved **before** the next increment starts.
The next increment therefore solves contact on the worn shape. Wear and shape are updated together,
in every increment (`*Adaptive Mesh, frequency=1`), with no separate remeshing or restart step.

## 4. UMESHMOTION: wear increment and surface motion

`*Adaptive Mesh Constraint, user` on the node set `POLYWEAR` (all nodes of the insert articular
surface) makes Abaqus call `UMESHMOTION` for each of those nodes during adaptive meshing. In order,
the routine:

1. **Acts on the first mesh sweep only** (`kmeshsweep = 0`). Later sweeps return at once, so the
   wear of an increment is applied exactly once.
2. **Checks the node label** against the array size (`maxn`); a larger model stops with a message.
3. **Reads the contact solution at the node.** `GETNODETOELEMCONN` lists the elements around the node,
   then `GETVRMAVGATNODE` returns `CSTRESS` (`array(2)`, `array(3)` = CSHEAR1, CSHEAR2) and `CDISP`
   (`array2(2)`, `array2(3)` = CSLIP1, CSLIP2) averaged at the node. If the values cannot be read
   (node not in contact output), shear is set to zero and the stored slip is kept, so no wear is added.
4. **Checks that the stored slip is from the previous increment.** The slip increment is formed only
   if the stored values come from the increment just before (same step, increment n - 1; or the first
   increment of the next step). Otherwise, as on the very first call, the routine only stores the slip.
   This keeps slip accumulated while the routine was not running (setup steps, cut-back increments)
   from being counted as one large slip.
5. **Computes the work and splits it** (sections 2.1 and 2.2) and adds `dW_perp`, `dW_par` to the
   step sums of the node, and `dW cos 2phi`, `dW sin 2phi` to the orientation sums (section 2.4).
   Work done before the orientation cycle (`kstep < kfirst - 1`) is ignored.
6. **Computes the wear depth** `dh` (section 2.3), only in the wear steps (`kstep >= kfirst`, i.e.
   from step 6).
7. **Moves the node.** The depth is applied as a displacement along global -Z (the direction the
   femoral load presses into the insert). `ALOCAL` is the local system at the node: its third axis is
   the surface normal, and `ALOCAL(3, k)` is the global Z component of local axis k. The routine adds
   the global vector (0, 0, -dh * fac) to `ULOCAL` in local components:

   ```
   ULOCAL(k) = ULOCAL(k) - ALOCAL(3, k) * dh * fac          k = 1..3
   fac       = 1 / n_z  if n_z = ALOCAL(3, 3) > 0.2, else 1  (kdir = 1)
   ```

   Moving a node by `dh / n_z` vertically recedes the surface by exactly `dh` along its normal, so the
   wear depth is the same on flat and on sloped parts of the dish. The guard `n_z > 0.2` stops very
   steep faces from getting large vertical motions. With `kdir = 0` the depth is applied vertically
   without the `1/n_z` factor.
8. **Adds `dh` to the cumulative depth** of the node (`weartot`) and stores slip, step and increment
   for the next call.

Because the node is moved relative to the material, the boundary of the solid recedes: material
crossing the old surface is removed from the model. The insert volume decreases, as seen in the
history output `VOLC` and in the sum of `EVOL`.

## 5. Mesh update: Abaqus adaptive meshing (ALE)

Only the surface nodes are moved by the subroutine. Every increment Abaqus then:

1. **smooths** the positions of the interior nodes of `INSALL` (`mesh sweeps=2`), so the elements under the scar do not become distorted;
2. **remaps** (advects) the solution, including stresses and plastic strains, from the old to the
   new mesh, so the stress state stays consistent with the worn geometry.

The node and element numbering does not change, so wear depth, contact output and the per-node
tables stay on the same nodes for the whole analysis. Because the interior nodes are redistributed
under the scar, the elements of the surface layer keep a usable shape even when the local wear depth
becomes a large part of their original height.

## 6. UEXTERNALDB: start of analysis and end of every step

**Start of the analysis (LOP = 0).** Default settings are set, then `wear_params.txt` is read from
the job folder (a missing file gives a warning and the defaults, a malformed one stops the job). Every
node array is set to zero and `theta` to 90 deg. The settings in use are written to the `.msg` file
(lines starting with `WEAR_V2`).

**Restart (LOP = 4)** stops the job: the node arrays are not saved in restart files.

**End of every step from the orientation cycle on (LOP = 6, step >= kfirst - 1):**

1. writes `wear_state_stepNNN.csv` in the job folder, one line per node that has wear or work:

   | Column | Meaning |
   |---|---|
   | `node` | node label (same as in the mesh file) |
   | `wear_mm` | cumulative wear depth (mm, normal to the surface) |
   | `theta_deg` | orientation used in this step (deg) |
   | `work_perp`, `work_par` | frictional work of this step across / along the orientation (mJ/mm2) |

2. computes the new orientation of every node from that step's sums (section 2.4);
3. resets the work and orientation sums to zero for the next step.

## 7. UFIELD: wear maps in the results file

`*Field, user` on `POLYWEAR` makes Abaqus call `UFIELD` for the surface nodes; FV1 is the cumulative
wear depth and FV2 the orientation in degrees, both multiplied by `fvscal`. Field variables are
written at element centroids, where the surface value is averaged with the interior nodes (zero), so
`fvscal = 2` brings the value back to about the surface value. For exact nodal values use
`add_wear_to_odb.py`, which writes `WEAR_MM`, `PMO_DEG` and `CROSS_SHEAR` from the csv tables into a
copy of the `.odb`.

## 8. Time scaling: one simulated cycle = one million cycles

Simulating 10 million gait cycles one by one is not possible, and not needed: wear changes the shape
very slowly. Each simulated gait cycle therefore stands for `N` = 1,000,000 simulator cycles: in every
increment, the wear of that instant of the gait is multiplied by `N`. Ten wear steps give 10 million
cycles.

The shape is still updated in every increment, but each update is the wear of a million repetitions
of that instant. The cost is a small bias, studied in the verification (wear update interval
`N` = 1 M, 0.5 M, 0.25 M cycles): with 1 M cycles per step the wear volume is overestimated by about 2%
against the extrapolated value. Fewer cycles per step (`cycles:` and `steps:` options of
`build_model.py`) reduce the bias and increase the run time in proportion.

## 9. Step sequence and what the subroutine does in each step

| Step | Name | Adaptive mesh / UMESHMOTION | Work summed | Wear applied | csv written | theta updated |
|---|---|---|---|---|---|---|
| 1-4 | setup (contact, preload, release, start position) | no | no | no | no | no |
| 5 | `cycle0_orientation` | yes | yes | no | `wear_state_step005.csv` (no wear) | yes: first orientation |
| 6 | `cycle1` | yes | yes | yes, N cycles | `wear_state_step006.csv` (1 M cycles) | yes |
| ... | ... | ... | ... | ... | ... | ... |
| 15 | `cycle10` | yes | yes | yes | `wear_state_step015.csv` (10 M cycles) | yes |

## 10. Settings file `wear_params.txt`

Written by `build_model.py` into the run folder; one value per line, the text after the value is a
comment:

| Line | Variable | Default | Meaning |
|---|---|---|---|
| 1 | `cycstep` | 1.0e6 | cycles represented by one cycle step (`N`) |
| 2 | `dworkx` | 3.574e7 | `K_perp`, work to wear across the orientation (mJ/mm3) |
| 3 | `dworky` | 3.855e8 | `K_par`, work to wear along the orientation (mJ/mm3) |
| 4 | `kfirst` | 6 | first step with wear (the step before it is the orientation cycle) |
| 5 | `kpmo` | 1 | 1: orientation updated every cycle; 0: frozen after the orientation cycle |
| 6 | `kdir` | 1 | 1: normal-equivalent depth (vertical motion `dh / n_z`); 0: vertical motion `dh` |
| 7 | `fvscal` | 2.0 | scale factor of FV1 and FV2 |

The wear constants of a different polyethylene (for example a highly cross-linked UHMWPE) are changed
here, through `DWORKX` and `DWORKY` at the top of `build_model.py`.

## 11. Requirements and limits

- **Threads, not MPI**: `cpus=N mp_mode=threads`. With MPI each process would hold its own copy of
  the node arrays and the results would be wrong.
- **No restart**: the node arrays are not written to restart files.
- **Node labels up to 1,000,000** (`maxn`); `build_model.py` checks this.
- **Wear direction**: the surface recedes against +Z, the direction of the axial load. This is correct
  for the articular surface of a tibial insert in the frame used here (Z superior).
- **Fortran compiler**: compiled by Abaqus at run time (`user=wear_v2_1.for`); needs the Intel Fortran
  compiler version supported by the Abaqus release in use.

## 12. Version history

- `wear_v2.for`: rewrite of an earlier wear routine with the same wear law and constants: orientation
  computed per node from the frictional work, bounds-checked arrays, slip continuity check, normal
  equivalent wear depth, settings file, per-node csv tables, double precision.
- `wear_v2_1.for` (current): frictional work done before the orientation cycle (setup steps) no
  longer enters the orientation (found by code verification test T12). Use this version for all new
  runs; it is the default of `build_model.py`.
