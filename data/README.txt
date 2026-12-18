Pressure work at moving interfaces in coupled simulations of pebble fracture and compressible flow
Jian Wang, Jiankun Gu, Qigang Wu, Mingzhun Lei and Gang Shen

Numerical results for Tables 1 to 5 and Figures 1 to 4 and 6 to 9.
Run python3 check.py in this directory to check the files and selected results.
CSV files use a decimal point. NumPy reads the arrays listed in arrays.txt.
The files contain selected numerical results. Full solver histories, the source code of the solvers and curves from other publications are excluded.

T1 gives nine samples per calculation. n counts material points. base uses a gas cell width of 31.25 µm and a step of 62.5 ps. grid uses 25 µm and time uses 31.25 ps. patches counts parts of faces and changed_patches counts changes in weights. one, start and weighted give relative differences in pressure work for one point, initial weights and duration weights.

T2 and F4 use the dimensionless rod and gas problem. N counts steps per unit time. V, C, J and R are relative errors in face velocity, contact force, impulse on point j and reaction. Multiply by 100 for percentages. start and duration use explicit integration (EI and ED). mid_start and mid_duration use midpoint integration (MI and MD). one applies the entire force to one point. F4_wave is the independent solution. In rod_propagation the contact force is prescribed, L counts elements and mid is 1 for midpoint integration. Pressure variation uses the mean force over a step. In wall_shear delta denotes D, dt is in seconds and returned is the calculated shear ratio.

T3 contains four earlier single pebble calculations. WC denotes tungsten carbide and BK7 glass. cart and shell denote regular and concentric arrangements. The peak is the maximum of the mean force. Figure 5 shows test configurations. F6 gives the calculated tip displacement (positive downstream) and wall pressure for plates 40 and 50 mm long. For measurements and other numerical solutions see the papers cited in the manuscript.

T4 and T5 use 4224 points and 1311 and 10488 tetrahedral elements per neighbour, respectively. cell uses cell pressure and wave includes the pressure wave. dt_ps is the time step. tenth_ns is the first crossing of one tenth of peak force during unloading. drop_ns is the time of the largest decrease in connected mass. unloading_uNs is the impulse in µN s. S_nJ sums absolute differences in energy over ten intervals. largest_end and largest_at_tenth are fractions. F9 gives the largest connected fraction and cumulative energy differences. File names give the wall model, integration and weights, and step in ps.

F7 reports force in N and fractions for direct bond loss, loss of the last path and mass of the largest piece. F8 gives the explicit mesh comparison. N counts points, elements counts tetrahedral elements per neighbour. The pieces file contains point indices for each loading case. In explicit_resolution fine uses 7208 points. Speeds are in m/s and temperatures in K. In hot_cells alpha is the gas volume fraction and T and P are in K and Pa. The energy fraction uses the selected steps over the complete interface.

F1 to F3 contain geometry arrays for the sections and faces in the manuscript. See arrays.txt for names, dimensions and data types. The check script uses the Python standard library.
