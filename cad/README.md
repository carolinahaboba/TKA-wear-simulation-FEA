# cad/

Input CAD: the STEP files of the tibial inserts and femoral components. Name them
`insert_<size>_<thickness>.step` and `femur_<femoral size>.step`. The files of the size study
([docs/SOP_size_study.md](../docs/SOP_size_study.md)) are:

```
femur_011.step        femur_018.step
insert_020_10.step    insert_030_10.step    insert_030_12.step
insert_040_10.step    insert_040_12.step    insert_050_10.step
```

Required frame: millimetres, X medial-lateral with X = 0 on the implant mid-plane, Y anterior,
Z superior, femoral component at 0 deg flexion (see the main README, "Preparing the CAD").
`geometry/` and `mesh/` are outputs of the scripts; do not put input CAD there.
Manufacturer CAD is usually confidential: everything in this folder except this file is excluded by
`.gitignore`.
