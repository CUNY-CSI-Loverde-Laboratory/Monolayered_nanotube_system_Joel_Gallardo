import MDAnalysis as mda
from MDAnalysis.transformations import fit_rot_trans

# Load your topology and trajectory (water removed). Change these paths to your own files.
u = mda.Universe("../npt2_nowat.prmtop", "npt3_nowat.nc")

# Select the AtomGroup to center. In this system the residue name of TT1 is
# literally "***" (see reference.pdb); change it for another system.
DA = u.select_atoms("resname ***")
    
# Reference structure to align to: a PDB of the initial configuration of the nanotube
reference = mda.Universe("reference.pdb")

# Create the transformation to align and center in the XY plane
transform = fit_rot_trans(DA, reference, plane="xy")

# Apply the transformation to the trajectory (this modifies the coordinates of each frame as it is read)
u.trajectory.add_transformations(transform)

    # Write the transformed trajectory to a new file
with mda.Writer("centered_trajectory.nc", u.atoms.n_atoms) as W:
    for ts in u.trajectory:
        W.write(u.atoms)
