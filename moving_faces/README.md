# Moving surfaces and the distribution of pressure

A moving gas face can follow one material point or several points during a single time step. MS samples the weights at the middle of the step. MD integrates the weights over the intervals on which each set of points determines the surface position. Both use midpoint integration of the motion. The rod solution provides an independent comparison. In the three-dimensional problem both neighbours are deformable finite element solids and the central pebble can fracture.

## Saved results

Use the versions in the repository requirements file. Work from the root of the extracted repository with Python assertions enabled. The first two commands use the archived data only.

    (cd data && python3 -B check.py)
    python3 -B moving_faces/check.py

The second command reads all fourteen complete contact force histories, rebuilds the connected components from the recorded bond end times and checks the largest pieces. It also compares the independent wave solution, the impulse on a material point, the elastic contact forces and the weights used in 17 selected steps. The checksum file covers the files in this directory.

To draw Figure 15 in a new working directory, run the following command there, with the path adjusted to this repository. It requires Matplotlib (tested with 3.9.4) and a C++17 compiler. It writes Figure15.pdf. Fonts may differ across systems.

    python3 -B /path/to/repository/moving_faces/figure15.py

## Guide to the comparisons

The original data directory retains its original numbering. Use the following correspondence for the article on pressure transfer across moving interfaces.

- Tables 1 to 3 and Figure 4. The directory wave contains the intervals for prescribed motion, the impulse records and the two coupled calculations. The files comparison.csv and crossings.csv use the same 18 changes at six resolutions. The file errors.csv lists completed runs. C, J and R are relative errors, before multiplication by 100. The five cases in ambiguity.csv have no consistent sampled load at the recorded step. The two possible distributions are tested in confirm.py. The original rod directory contains the wave reference, initial weights and explicit methods. The original data directory contains T2_rod_errors.csv and rod_propagation.csv.
- Figures 1 to 3, 5 and 6. See the original geometry arrays, steel plate and wall data in data. Table 4 uses the single pebble force results in T3_plate_force.csv. Literature measurements and figures are not redistributed.
- Figures 7 to 9. The contact directory contains four combinations of end shape and mesh, three spacings at the rounded ends, and the three corresponding contact calculations with the local correction. The files starting with patch use the disk. Distances in the tables are in micrometres, forces in newtons. The Hertz column is a reference, not a solver input.
- Table 5 and Figures 10 to 12. See T1_face_work.csv, the original F7, F8 and F9 records and the original explicit solver. The original T4 and T5 results together with point/paired.csv give the time and mesh comparisons in Tables 6 and 7.
- Figure 13 and the local pressure comparisons. The point and disk24 directories give the individual updates in update_passes.csv, update_weights.csv, update_lines.csv and update_timing.csv. Identify a step by elements, gas and event_step. In the passes and weights files ms=1 is MS and ms=0 is MD. The first fourteen steps are in point/local_detail.csv and the other three in disk24/local12.csv. The file point/same_motion.csv holds the six checks with pressure and motion held fixed.
- Table 8 and Figure 14. The disk14 directory compares point contact with distributed contact at 14 micrometres. MD and cell pressure are used for both.
- Table 9 and Figure 15. See disk24/table9.csv, the four energy tables and separation. At 24 micrometres the loading time is unchanged. The last row and column in final_10488.csv and final_1311.csv collect all ranks below the first eight. Rows correspond to MS and columns to MD. Rank 1 is the largest piece. The denominator of 1873/1966 is the number of points in the eight largest MS pieces on the finer mesh. These pieces account for only part of the pebble.

## Arrays and units

The file histories/initial.npz contains the initial positions x_m in metres and the zero-based point indices of all 412968 bonds in pairs. A case name gives contact and total approach in micrometres, elements per neighbour, gas pressure law and weights. The gas cell width is 31.25 micrometres. The time step is 62.5 ps. The initial state is step 1. Entry zero of each force history is the step ending at k=2. Forces are assigned to the middle of each step.

- top_N and bottom_N are signed forces. The axial contact force is the mean of the two absolute values. The unloading impulse uses steps ending after 1.2 and up to 1.9 microseconds. The first failure is the first loss of one bond end. An edge disappears when both ends have failed. The two columns of end_step give the first output step with each end lost. The value 48001 marks an end still present at step 48000. For step k retain edges with max(end_step, axis=1) greater than k. The largest decrease in connected mass is timed at the end of the step.
- boxes_um contains the lower and upper corners of the final material boxes in micrometres. Initial boxes are in data/F1_geometry.npz. Ranks in separation/figure15_ranks.csv follow the original order of the 4224 points. For equal mass the first point index determines the order.
- gas_J is the signed gas energy difference per step. passes counts gas updates. Where saved, signedJ gives the pressure work difference on the same motion, absJ sums magnitudes over faces, absN sums absolute pressure forces and changedN and flipN select affected faces. deltaN weights the magnitude by the sum of the absolute coefficient changes. To obtain an impulse multiply the force by the step duration. The sums in same_motion.csv start at the first failure for the impulse fractions and span the full history for the energy differences. The ten energy intervals use microjoules in diff_total. The sum of its absolute values times 1000 gives S in nJ.
- Disk histories include the work supplied during compression in joules. The other contact arrays are indexed by contact_step and contact_side. The two sides are numbered 0 and 1. The names give the units of displacement, radius, force and sliding distance.

## Calculation from the source

The following commands are separate from the checks above. Use an empty directory for each group of rod output files. Run replay.py in that directory for prescribed motion. For both coupled calculations run diagnostic.py without arguments and then confirm.py in the same directory. All three scripts are in moving_faces/wave. Use absolute paths to the scripts. The wave reference is included in rod/ref0.npy.

Run the following examples from the root of the repository. The first command builds the libraries and imports the modules without advancing the simulation. Each calculation needs a new output path. The choices in cases.json identify the exact source and input files, including common files in three_spheres. Set CXX if needed.

    python3 -B moving_faces/run.py disk24_10488_cell_MS --build-only
    python3 -B moving_faces/run.py disk24_10488_cell_MD results/disk_MD --steps 2
    python3 -B moving_faces/run.py disk24_10488_cell_MS results/disk_MS --full
    python3 -B moving_faces/run.py round1311 results/rounded --full
    python3 -B moving_faces/run.py refine2 results/finer --full
    python3 -B moving_faces/run.py patch2 results/local --full

The static cases are round1311, flat1311, round10488, flat10488, refine1, refine2, refine4, patch1, patch2 and patch4. The patch driver takes only the prescribed approaches from the corresponding n10488 table. A full dynamic run advances 47999 steps. It can require substantial time and disk space. Numerical precision and the ordering of operations can affect the sequence of bond failure. Complete gas fields at every step and restart files are not included.

Public access for inspection. All rights reserved. See the repository license.
