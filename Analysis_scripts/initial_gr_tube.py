import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def read_rdf(filename, skiprows):
    """Read RDF file with proper type conversion and error handling"""
    try:
        df = pd.read_csv(filename, sep=r'\s+', skiprows=skiprows, header=None, 
                        names=['Distance (Ang)', 'Value'], engine='python')
        # Convert columns to numeric, coercing errors to NaN
        df = df.apply(pd.to_numeric, errors='coerce')
        # Drop rows with NaN values
        df = df.dropna()
        return df
    except Exception as e:
        print(f"Error reading {filename}: {e}")
        return None

# Read data

df = read_rdf('/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/npt2/si_gr/initial_cpt_npt2.dat', skiprows=1)
df2 = read_rdf('/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/replica_npt2/si_gr/initial_cpt_npt2.dat', skiprows=1)
df3= read_rdf('/media/joey/nvme2/data/monolayerd_nanotube_final/gromacs/nvt/npt/replica2_npt2/si_gr/initial_cpt_npt2.dat', skiprows=1)

# Check if data was loaded properly
if df is None or df2 is None or df3 is None:
    print("Error: Failed to load data")
    exit()

# Print debug info
print("\ndf:")
print(f"Shape: {df.shape}")
print(f"Distance range: {df['Distance (Ang)'].min():.2f} - {df['Distance (Ang)'].max():.2f} Å")
print(f"g(r) range: {df['Value'].min():.4f} - {df['Value'].max():.4f}")
print(f"Maximum g(r): {df['Value'].max():.4f}")

print("\ndf2:")
print(f"Shape: {df2.shape}")
print(f"Distance range: {df2['Distance (Ang)'].min():.2f} - {df2['Distance (Ang)'].max():.2f} Å")
print(f"g(r) range: {df2['Value'].min():.4f} - {df2['Value'].max():.4f}")
print(f"Maximum g(r): {df2['Value'].max():.4f}")

print("\ndf3:")
print(f"Shape: {df3.shape}")
print(f"Distance range: {df3['Distance (Ang)'].min():.2f} - {df3['Distance (Ang)'].max():.2f} Å")
print(f"g(r) range: {df3['Value'].min():.4f} - {df3['Value'].max():.4f}")
print(f"Maximum g(r): {df3['Value'].max():.4f}")

# Normalize both datasets to peak at 1.0
df_norm = df.copy()
df2_norm = df2.copy()
df3_norm = df3.copy()

df_norm['Value'] = df['Value'] / df['Value'].max()
df2_norm['Value'] = df2['Value'] / df2['Value'].max()
df3_norm['Value'] = df3['Value'] / df3['Value'].max()

print("\nNormalized data:")
print(f"df normalized max: {df_norm['Value'].max():.4f}")
print(f"df2 normalized max: {df2_norm['Value'].max():.4f}")
print(f"df3 normalized max: {df2_norm['Value'].max():.4f}")

# Create figure
plt.figure(figsize=(12, 7), dpi=100)
plt.grid(alpha=0.3, linestyle='--', linewidth=0.5)

# Plot normalized data
plt.plot(df_norm['Distance (Ang)'], df_norm['Value'], 
         label="run3", color='red', linewidth=3, alpha=0.8)
plt.plot(df2_norm['Distance (Ang)'], df2_norm['Value'], 
         label="run2", color='blue', linewidth=3, alpha=0.8)
plt.plot(df3_norm['Distance (Ang)'], df3_norm['Value'], 
         label="run1", color='orange', linewidth=3, alpha=0.8)         

# Set axis limits
x_max = max(df_norm['Distance (Ang)'].max(), df2_norm['Distance (Ang)'].max(), df3_norm['Distance (Ang)'].max())
plt.xlim(0, min(x_max + 0.1*x_max, 40))  # Limit to 40 Å max
plt.ylim(0, 1.2)  # Since normalized, max is 1.0

# Labels and title
plt.xlabel(r"Distance ($\AA$)", fontsize=22, fontweight='bold')
plt.ylabel("Normalized g(r)", fontsize=22, fontweight='bold')
#plt.title('g(r) 12 molecule system(initial 1000 frames of production step)', pad=20, fontsize=16, fontweight='bold')

# Legend
plt.legend(framealpha=0.9, edgecolor='black', fontsize=22, loc='best')

# Add horizontal line at y=1 for reference
#plt.axhline(y=1.0, color='gray', linestyle=':', linewidth=1, alpha=0.5, label='Peak reference')

# Remove the duplicate from legend
handles, labels = plt.gca().get_legend_handles_labels()
by_label = dict(zip(labels, handles))
plt.legend(by_label.values(), by_label.keys(), framealpha=0.9, edgecolor='black', fontsize=22, loc='best')

# Optional: Add vertical lines at first peak positions
try:
    peak1_idx = df['Value'].idxmax()
    peak1_dist = df.loc[peak1_idx, 'Distance (Ang)']
    plt.axvline(x=peak1_dist, color='red', linestyle=':', linewidth=1.5, alpha=0.5)
    
    peak2_idx = df2['Value'].idxmax()
    peak2_dist = df2.loc[peak2_idx, 'Distance (Ang)']
    plt.axvline(x=peak2_dist, color='blue', linestyle=':', linewidth=1.5, alpha=0.5)
    
    peak3_idx = df3['Value'].idxmax()
    peak3_dist = df3.loc[peak3_idx, 'Distance (Ang)']
    plt.axvline(x=peak3_dist, color='orange', linestyle=':', linewidth=1.5, alpha=0.5)
    
    # Add peak position text
    plt.text(peak1_dist, 1.1, f'Peak: {peak1_dist:.2f} Å', color='red', ha='center', fontsize=22)
    plt.text(peak2_dist, 1.05, f'Peak: {peak2_dist:.2f} Å', color='blue', ha='center', fontsize=22)
    plt.text(peak3_dist, 1.15, f'Peak: {peak3_dist:.2f} Å', color='orange', ha='center', fontsize=22)
except:
    pass

plt.tight_layout()
plt.savefig('df_initial_12molecule_normalized.png', dpi=300, bbox_inches='tight', facecolor='white')
plt.show()

print("\nPlot saved as 'rdf_initial_12molecule_normalized.png'")
