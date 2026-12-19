import MDAnalysis as mda
from MDAnalysis.transformations import fit_rot_trans# Load your topology and trajectory
u = mda.Universe("/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/npt2/npt2_nowat.prmtop", "/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/npt2/npt3_another_250/SI/npt3_nowat.nc")# Select the <<!nav>>AtomGroup<<!/nav>> you want to center (e.g., protein)
# Ensure it has a reference structure to align to
DA = u.select_atoms("resname ***")
reference = mda.Universe("reference.pdb") # Load a reference PDB or select an AtomGroup# Create the transformation to align and center in the XY plane
transform = fit_rot_trans(DA, reference, plane="xy")# Apply the transformation to the trajectory (this will modify coordinates for each frame)
u.trajectory.add_transformations(transform)# Now, iterate through the trajectory to see the centered coordinates
for ts in u.trajectory:
    # The coordinates of the protein within the 'u' object are now centered in the XY plane
    # You can now run your desired analysis on ts or the protein AtomGroup
    print(f"Frame {ts.frame} XY-centered coordinates are available.")
    
    # Write the transformed trajectory to a new file
with mda.Writer("centered_trajectory.nc", u.atoms.n_atoms) as W:
    for ts in u.trajectory:
        W.write(u.atoms)
