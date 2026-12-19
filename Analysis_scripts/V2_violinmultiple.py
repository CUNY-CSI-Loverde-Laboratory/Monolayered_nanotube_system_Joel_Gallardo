import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

def parse_xvg(file_path):
    """
    Parses a GROMACS .xvg or .dat file.
    Skips metadata headers (@ and #) and any line that is not purely numeric.
    Assumes the data has at least two columns: [Time, Value].
    """
    data = []
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # Skip GROMACS comment/header lines
            if line.startswith(('@', '#')):
                continue
            parts = line.split()
            # Try to convert all parts to float; if any fails, skip this line
            try:
                nums = [float(x) for x in parts]
            except ValueError:
                # Line contains non‑numeric text (e.g., a column label) – ignore it
                continue
            # Only keep rows with at least two columns (Time, Value)
            if len(nums) >= 2:
                data.append([nums[0], nums[1]])  # first = time, second = value
    return pd.DataFrame(data, columns=['Time', 'Value'])

# ---------------------------------------------------------
# Configuration: Define your files and system labels
# ---------------------------------------------------------
file_groups = {
    "run1": {
        "First 10ns": ["/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/npt2/si_gr/first_test0-si.dat"], 
        "Last 10ns":  ["/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/npt2/npt3_another_250/SI/test0-si.dat"]
    },
    "run2": {
        "First 10ns": ["/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/replica_npt2/si_gr/first_test0-si.dat"],  
        "Last 10ns":  ["/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/replica_npt2/npt3/SI/test0-si.dat"]
    },
    "run3": {
        "First 10ns": ["/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/replica2_npt2/si_gr/first_test0-si.dat"],
        "Last 10ns":  ["/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/replica2_npt2/npt3/SI/test0-si.dat"]   
    },
    "III": {
        "First 10ns": ["sys3_run1_first.xvg"],
        "Last 10ns":  ["sys3_run1_last.xvg"]
    }
}

all_data = []

# Loop through systems and fractional states to compile data
for system_name, fractions in file_groups.items():
    for fraction_name, file_list in fractions.items():
        for file_path in file_list:
            if not os.path.exists(file_path):
                print(f"Warning: File {file_path} not found. Skipping...")
                continue
            print(f"Parsing {file_path} for System {system_name} ({fraction_name})...")
            df_raw = parse_xvg(file_path)
            # Append each value (ignore time) to the master list
            for val in df_raw['Value']:
                all_data.append({
                    "System": system_name,
                    "Trajectory Fraction": fraction_name,
                    "Value": val
                })

# Convert master list to global dataframe
df_master = pd.DataFrame(all_data)

if df_master.empty:
    print("Error: No data was successfully loaded. Check your file paths.")
    exit()

# ---------------------------------------------------------
# Plotting the Compiled Data
# ---------------------------------------------------------
sns.set_theme(style="whitegrid", rc={
    "axes.grid.axis": "y",
    "grid.linestyle": ":",
    "grid.color": "black"
})

plt.figure(figsize=(7, 5))
ax = sns.violinplot(
    data=df_master,
    x="System",
    y="Value",
    hue="Trajectory Fraction",
    split=True,
    inner="box",
    palette={"First 10ns": "#7fb3d5", "Last 10ns": "#f5b041"},
    linewidth=1.5
)

# Label customization to match the paper style
ax.set_ylabel(r'$\xi_{\pi}$', fontsize=14, fontweight='bold')
ax.set_xlabel("Nanotube System 1", fontsize=12, fontweight='bold')
ax.legend(title="Trajectory Fraction", loc="upper center")

plt.tight_layout()
plt.savefig("split_violin_output.png", dpi=300)
print("Plot successfully saved as 'split_violin_output.png'")
plt.show()
