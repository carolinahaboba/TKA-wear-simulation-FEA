# Changelog

## Unreleased

* MIT licence (LICENSE, README, CITATION.cff).
* Automatic code verification of the wear subroutine on every push (gfortran, no Abaqus);
  `verification/run_code_verification.py` now exits with an error if a check fails.
* README: badges, related repositories, citation and contact; CITATION.cff added.
* Code clean-up in `make_mesh.py` and the figure script: unused names removed, the
  nearest-outline positions computed once before the relaxation loop (same result).

## 2026-12-02

* Size study SOP (0.80 mm insert mesh) and CAD robustness fixes.
* First public version: geometry preparation, meshing, Abaqus model, wear subroutine,
  result extraction and verification tools.
