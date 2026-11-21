# Changelog

## 1.1.0 (2026-11-22)

Accuracy studies of the accompanying article, now titled "Orifice resolution and numerical uncertainty in segmented
multi-mesh simulations of large-stroke gas-filled piston–cylinder dampers".

- `numerics.ddt_scheme`: time scheme, `Euler` (default, first order) or `backward` (second order).
- `mesh.orifice_wall_splits` and `mesh.orifice_wall_edge_fraction`: grade the orifice cross-sections towards the
  wall by splitting the wall-adjacent cells with `refineWallLayer` (experimental; off by default).
- `examples/paper/18_accuracy_ref.yaml`: outer correctors, time step and time scheme, axial cells at a fixed time
  step and sub-meshes per stroke on the reference mesh.
- `examples/paper/analysis/accuracy_numbers.py`: numbers of these studies and the uncertainty budget of the damping
  force; `verification_numbers.py` adds the in-plane uncertainty with the safety factor 3 (`fs3`) and the
  fixed-time-step rows of the mesh-study table.
- The defaults of the existing keys and all earlier results are unchanged.

## 1.0.0 (2026-11-07)

First public release, accompanying the article "An open-source multi-mesh OpenFOAM framework for the automated
simulation of large-stroke gas-filled piston–cylinder dampers with multiple orifices".

- Configuration-driven driver (`run.sh`: `check`, `run`, `sweep`, `collect`) with restartable stages
  (mesh, solve, post, render) and a sweep runner under a core budget.
- Parametric SALOME/Gmsh generator for `N >= 1` equally spaced orifices: one quasi-structured quadrilateral
  cross-section swept into hexahedral sub-meshes; optional local refinement of the orifices and preservation of
  the orifice area.
- Segmented multi-mesh scheme for large strokes with field transfer by consistent interpolation or by the
  volume-weighted, mass-conserving `mapFieldsPar` transfer; gas mass and volume checked at every time step.
- Post-processing into time series, segment tables and a force and energy summary; headless pvbatch renderings.
- Tutorial case, unit tests, the configuration files of all studies of the article, the single-orifice benchmark
  and the analysis and plotting scripts of the article.
