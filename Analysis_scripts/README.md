# Analysis scripts

This directory contains the scripts used to analyze the monolayered nanotube system.

**The analysis was done on trajectories with water excluded.**

**Some of these scripts include specific atom names, file paths and coordinates that are unique to this system. For another system you will have to alter them.**

## 1) Stacking index calculation and plotting

- `init_1000_frames.py`: stacking index over the initial 10 ns. Writes `first_test0-si.dat`.
- `final_1000_frames.py`: stacking index over the final 10 ns. Writes `test0-si.dat`.
- `V2_violinmultiple.py`: reads the stacking index files of each run and plots the first 10 ns and last 10 ns as split violins. Set the paths to your files at the top of the script. This was originally written to plot 3 separate runs at once but can be modified to analyze a single run. 

## 2) g(r) calculation and plotting

- `initial_gr_radial_cpptraj.in`: cpptraj input for the CPT-CPT g(r) over the initial 10 ns. Writes `initial_cpt_npt2.dat`.
- `final_gr_radial_cpptraj.in`: cpptraj input for the CPT-CPT g(r) over the final 10 ns. Writes `final_cpt_npt2.dat`.
- `initial_gr_tube.py`: plots the normalized g(r) of three runs for the initial 10 ns.
- `final_gr_tube.py`: plots the normalized g(r) of three runs for the final 10 ns.

Run each cpptraj input with `cpptraj -i <file>`. Set the paths to the three g(r) files at the top of each plotting script.

## 3) Cylindrical density calculation and plotting

- `reference.pdb`: a PDB of the initial configuration of the monolayered system. It is needed to run `center.py`.
- `center.py`: takes the `.nc` trajectory without water and re-centers the nanotube in the XY plane. Writes `centered_trajectory.nc`.
- `Cylindrical_density_all.py`: calculates the cylindrical density of the CPT, linker and PEG/OEG portions and of the whole molecule from `centered_trajectory.nc`, and plots it when it is done.
