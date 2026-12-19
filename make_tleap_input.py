import os

def generate_tleap_input():
    # Get the current working directory (where the Python script is)
    script_dir = os.path.dirname(os.path.realpath(__file__))
    os.chdir(script_dir)

    # Get the list of per-molecule .prepc and .mol2 files in the directory.
    # Only the outermol_NNN files written by mol2outer.tcl are used, so that
    # TT1.mol2 and the intermediate outerlayer_* files are not loaded as well.
    prepc_files = sorted([f for f in os.listdir() if f.startswith('outermol_') and f.endswith('.prepc')])
    mol2_files = sorted([f for f in os.listdir() if f.startswith('outermol_') and f.endswith('.mol2')])

    # Define the output file name (an existing tleap.in in this folder is overwritten)
    tleap_filename = "tleap.in"

    # Write to the tleap.in file
    with open(tleap_filename, "w") as tleap_file:
        # Force field and water source
        tleap_file.write("source leaprc.gaff2\n")
        tleap_file.write("source leaprc.water.tip3p\n\n")

        # Load prep files
        for prepc in prepc_files:
            tleap_file.write(f"loadAmberPrep {prepc}\n")
        tleap_file.write("\n")

        # Load force field parameters (adjust filename if needed)
        tleap_file.write("loadAmberParams all.frcmod\n\n")

        # Load mol2 files and assign them to variables
        for i, mol2 in enumerate(mol2_files, 1):
            tleap_file.write(f"mol{i}=loadMol2 {mol2}\n")
        tleap_file.write("\n")

        # Combine molecules
        combined_mols = " ".join([f"mol{i}" for i in range(1, len(mol2_files) + 1)])
        tleap_file.write(f"joel=combine {{{combined_mols}}}\n\n")

        # Check the system
        tleap_file.write("check joel\n\n")

        # Save library file
        tleap_file.write("saveOff joel all.lib\n\n")

        # Solvate the system. The three numbers are the water buffer (in Å) along
        # x, y and z; these are the values in the tleap.in provided in this repository.
        tleap_file.write("solvateBox joel TIP3PBOX {0.0 0.0 0.0}\n\n")

        # Save parameters
        tleap_file.write("saveAmberParm joel TT_all.prmtop TT_all.inpcrd\n\n")

        # Quit tleap
        tleap_file.write("quit\n")

    print(f"{tleap_filename} has been created in {script_dir}")

# Run the function to generate the tleap.in file
generate_tleap_input()
