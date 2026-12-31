# Pressure transfer across moving fluid–solid interfaces reconstructed from material points

Jian Wang, Jiankun Gu, Qigang Wu, Mingzhun Lei and Gang Shen

## Version 1.1.0

The [data and code guide](moving_faces/README.md) relates the results to the nine tables and fifteen figures. The new calculations compare the distribution of pressure during a time step and the separation of the central pebble. To check the new data without starting a simulation, run the following command from the repository root.

    python3 -B moving_faces/check.py

The [version history on Zenodo](https://doi.org/10.5281/zenodo.25367235) includes the [original release](https://doi.org/10.5281/zenodo.25367236). Access is public for inspection. The authors reserve all rights.

## Original calculations

The numbering in the following instructions and in data/README.txt refers to version 1.0.0.

A moving face can transfer pressure to different material points within one time step. The rod problem compares the resulting impulses with an independent wave solution. The three spheres provide a second test in which bonds fail, new surfaces appear and helium enters the gaps.

The archive includes the solver sources for these two coupled problems and the selected results described in [the original data guide](data/README.txt). The steel plate and single pebble comparisons are supplied as numerical histories. The full three-dimensional fields, the manuscript and experimental curves from other publications are excluded.

## Check the archived results

From the root directory, run the following command with Python 3. It checks the data files, pressure work, errors in impulse, crushing forces, connected mass and unloading impulses. It does not advance the solvers.

    (cd data && python3 check.py)

## Computational environment

The numerical examples use Python 3.9, NumPy, SciPy, pandas and a C++17 compiler on macOS. Use a separate Python environment and install the versions in requirements.txt. The compilation scripts use clang++ on macOS and g++ on Linux. Set CXX to select another compiler. Run with Python assertions enabled and use a fresh output directory. Use a single thread for BLAS operations. Platform and library differences can affect the sequence of bond failure. A full simulation can produce large output files.

## Rod and gas column

    python3 rod/reproduce.py
    python3 rod/reproduce.py --all

The first command compares all five methods with the wave solution for 640 elements and 3200 steps per unit time. The second runs all 55 combinations in data/T2_rod_errors.csv. The reference solution is computed in reference.py. The explicit update in solve.py uses the pressure transfer routines in transfer.cpp. The midpoint update is in midpoint.py. To isolate propagation in the rod with prescribed contact force, run the following in a fresh working directory with the path adjusted to the repository.

    (cd rod && python3 propagation.py)

The output rod.csv corresponds to data/rod_propagation.csv.

## Three spheres

The central sphere has 4224 or 7208 material points. The gas uses cell pressure (cell) or a pressure wave at the wall (wave). ED uses explicit integration with duration weights. MI and MD use midpoint integration with initial and duration weights, respectively.

For the original mesh of 1311 elements per neighbour, the explicit solver includes base, fine, grid and time. Each has two pressure models. The check compares the first three steps and two more steps after restart with saved histories. It uses exact comparisons for the original environment.

    python3 explicit/reproduce.py --check
    mkdir -p results
    python3 explicit/reproduce.py --case base --law cell --steps 2 --output results/base_cell

Omitting --steps in the explicit driver runs the full case. For a complete history, use explicit/measure.py with the case name, pressure model and output directory as positional arguments.

The other configurations are listed in three_spheres/cases.json. Each entry identifies the source files, the mesh and the number of steps. Identical files are shared. The driver stages a self-contained calculation in a temporary directory.

    python3 three_spheres/run_case.py MD wave results/MD_wave --steps 2
    python3 three_spheres/run_case.py ED_7208_10488 cell results/ED_cell --steps 2

Replace --steps 2 with --full to advance to 3 microseconds. The initial state is at step 1. MD and MI use 1311 elements per neighbour, MD_refined and MI_refined use 10488. The time step is 62.5 ps except for MD_half, which uses 31.25 ps in midsolid.py. Its inputs.json is the original mesh description used in the restart fingerprint. Explicit cases named ED_points_elements use 10488 or 83904 elements per neighbour. Table 4 uses the original mesh and Table 5 the second mesh. Figure 8 compares three mesh levels for explicit integration. The largest connected mass and separation time depend on the spatial resolution.

## Rights

Public access for inspection. All rights reserved. See [LICENSE.txt](LICENSE.txt).
