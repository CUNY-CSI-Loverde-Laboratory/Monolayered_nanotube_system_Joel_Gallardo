import MDAnalysis as md
import matplotlib.pyplot as plt
import numpy as np
from MDAnalysis.analysis import distances
import pandas as pd
import scipy.stats
import seaborn as sns
import itertools
import time
from tqdm import tqdm

u = md.Universe('../../npt2_nowat.prmtop','../500ns_nowat.nc')



# Output file to save the calculated angles
out = open("first_test0-si.dat", 'w')
angle_out = open("angles_output.dat", 'w')

distance = []
angle = []

# Write headers to the angle output file
angle_out.write("Frame\tDistance\tAngle (degrees)\n")

for ts in tqdm(u.trajectory[0:1000]):    # [-100,-1] checks the  initial 100 frames
    C5  = u.select_atoms('name C5')
    O19 = u.select_atoms('name O19')
    vec1 = C5.positions - O19.positions
    C87 = u.select_atoms('name C87')
    O72  = u.select_atoms('name O72')
    vec2 = C87.positions - O72.positions
    
    # Intra-vector calculations for vec1
    for x1, y1, z1 in vec1:
        for x2, y2, z2 in vec1:
            vec1_mag = np.sqrt(x1**2 + y1**2 + z1**2)
            vec2_mag = np.sqrt(x2**2 + y2**2 + z2**2)
            
            
           
            
            d11 = np.sqrt((x2 - x1)**2 + (y2 - y1)**2 + (z2 - z1)**2)
            dot = x1 * x2 + y1 * y2 + z1 * z2
            
            dot_value = dot / (vec1_mag * vec2_mag)
            dot_value = np.clip(dot_value, -1.0, 1.0)  # Clamping the value within [-1, 1]
            
            theta11 = float(np.arccos(dot / (vec1_mag * vec2_mag)) * 180 / np.pi)
            angle.append((int(ts.frame) + 1, d11, theta11))
            
            # Write the result to the file
            angle_out.write(f"{ts.frame + 1}\t{d11:.3f}\t{theta11:.3f}\n")
    
    # Inter-vector calculations between vec1 and vec2
    for x1, y1, z1 in vec1:
        for x2, y2, z2 in vec2:
            vec1_mag = np.sqrt(x1**2 + y1**2 + z1**2)
            vec2_mag = np.sqrt(x2**2 + y2**2 + z2**2)
            d12 = np.sqrt((x2 - x1)**2 + (y2 - y1)**2 + (z2 - z1)**2)
            dot = x1 * x2 + y1 * y2 + z1 * z2
            theta12 = float(np.arccos(dot / (vec1_mag * vec2_mag)) * 180 / np.pi)
            angle.append((int(ts.frame) + 1, d12, theta12))
            
            # Write the result to the file
            angle_out.write(f"{ts.frame + 1}\t{d12:.3f}\t{theta12:.3f}\n")
    
    # Intra-vector calculations for vec2
    for x1, y1, z1 in vec2:
        for x2, y2, z2 in vec2:
            vec1_mag = np.sqrt(x1**2 + y1**2 + z1**2)
            vec2_mag = np.sqrt(x2**2 + y2**2 + z2**2)            
            d22 = np.sqrt((x2 - x1)**2 + (y2 - y1)**2 + (z2 - z1)**2)
            dot = x1 * x2 + y1 * y2 + z1 * z2
            
            dot_value = dot / (vec1_mag * vec2_mag)
            dot_value = np.clip(dot_value, -1.0, 1.0)  # Clamping the value within [-1, 1]
            
            
            theta22 = float(np.arccos(dot / (vec1_mag * vec2_mag)) * 180 / np.pi)
            angle.append((int(ts.frame) + 1, d22, theta22))
            
            # Write the result to the file
            angle_out.write(f"{ts.frame + 1}\t{d22:.3f}\t{theta22:.3f}\n")
    
    # Clean up to release memory
    del vec1, vec2

# Close the angle output file after writing
angle_out.close()

# Data processing
df = pd.DataFrame(angle, columns=['f', 'd', 'a'])
df = df[df['d'] != 0]
df = df.dropna().drop_duplicates(keep='first', ignore_index=True)

def grade(x):
    s = 0
    if x.iloc[1] <= 3.5:
        if x.iloc[2] <= 30:
            s = 10
        elif 30 < x[2] <= 85:
            s = 5
        elif 85 < x[2] <= 90:
            s = 0
        elif 90 < x[2] <= 95:
            s = 0
        elif 95 < x[2] <= 150:
            s = 5
        elif 150 < x[2] <= 180:
            s = 10
    return s

df['si'] = df.apply(grade, axis=1)
df = df.groupby(['f']).sum().reset_index()

# Write summary data to file
df.to_csv(out, index=True, sep=' ', columns=['si'])
out.close()

plt.show()
