# Save as cylindrical_density_all.py
# Radial (cylindrical) mass-density profile for CPT, linker, PEG and the whole
# molecule, all measured from the nanotube axis and overlaid on one plot.
#
# Groups are defined POSITIVELY (explicit atom names) rather than by exclusion,
# so each selection is auditable and the four are guaranteed not to overlap.
# Reconstructed from the four original exclude-lists:
#     CPT     50 heavy + 30 H  =  80 atoms
#     linker  66 heavy + 61 H  = 127 atoms   (includes ester O23, O61)
#     PEG     30 heavy + 42 H  =  72 atoms
#     whole  146 heavy + 133 H = 279 atoms
import numpy as np
import MDAnalysis as mda
import pandas as pd
import matplotlib.pyplot as plt

# ---- USER INPUT ----
topology = "../npt2_nowat.prmtop"
trajectory = "centered_trajectory.nc"

# The center below is specific to this system and trajectory; change it for your own.
nanotube_center = [67.54, 67.95, 0]   # [x, y, z] - nanotube axis position in the XY plane
nanotube_axis = 2               # 2 for z-axis

max_radius = 100    # Å - outer edge of the profile
nr_bins = 100       # number of radial bins  (1 Å wide here)
mass_or_number = "mass"   # "mass" -> amu/Å^3, "number" -> atoms/Å^3

# z-slab to analyze. Set BOTH to None to use the whole box height each frame.
# A fixed slab silently drops anything outside it - check your z range first.
z_min = None        # Å
z_max = None        # Å

plot_in_nm = True           # x-axis in nm (matches the KDE figure); False -> Å
density_in_g_per_cm3 = False  # True converts amu/Å^3 -> g/cm^3 (x 1.66054)

output_csv = "cylindrical_density_all.csv"
output_png = "cylindrical_density_all.png"

# ---- ATOM GROUPS ----
cpt_atoms = [
    "C1", "C2", "C3", "C4", "C5", "C6", "N7", "C8", "C9", "C10",
    "C11", "N12", "C13", "C14", "C15", "C16", "C17", "C18", "O19", "C20",
    "C21", "C22", "C63", "O64", "O65", "C66", "C67", "C68", "C69", "C70",
    "C71", "O72", "C73", "O74", "C75", "N76", "C77", "C78", "C79", "C80",
    "C81", "N82", "C83", "C84", "C85", "C86", "C87", "C88", "C89", "O145",
    "H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "H9", "H10",
    "H11", "H12", "H46", "H47", "H48", "H49", "H50", "H51", "H52", "H53",
    "H54", "H55", "H56", "H57", "H58", "H59", "H60", "H61", "H62", "H63"
]

linker_atoms = [
    "O23", "C24", "O25", "O26", "C27", "C28", "S29", "S30", "C31", "C32",
    "N33", "C34", "C35", "O36", "C37", "N38", "C39", "C40", "C41", "C42",
    "C43", "C44", "N45", "O46", "N47", "C48", "C49", "O50", "C51", "C52",
    "O53", "C54", "S55", "S56", "C57", "C58", "O59", "C60", "O61", "O62",
    "C90", "C91", "C92", "C93", "C94", "C95", "N96", "C97", "C98", "O99",
    "O115", "N116", "C117", "C118", "N119", "O120", "C121", "C122", "C123", "C124",
    "N125", "C126", "C127", "O128", "O144", "N146",
    "H13", "H14", "H15", "H16", "H17", "H18", "H19", "H20", "H21", "H22",
    "H23", "H24", "H25", "H26", "H27", "H28", "H29", "H30", "H31", "H32",
    "H33", "H34", "H35", "H36", "H37", "H38", "H39", "H40", "H41", "H42",
    "H43", "H44", "H45", "H64", "H65", "H66", "H67", "H68", "H69", "H70",
    "H71", "H72", "H73", "H74", "H75", "H97", "H98", "H99", "H100", "H101",
    "H102", "H103", "H104", "H105", "H106", "H107", "H108", "H109", "H110", "H111",
    "H133"
]

peg_atoms = [
    "C100", "O101", "C102", "C103", "O104", "C105", "C106", "O107", "C108", "C109",
    "O110", "C111", "C112", "O113", "C114", "C129", "O130", "C131", "C132", "O133",
    "C134", "C135", "O136", "C137", "C138", "O139", "C140", "C141", "O142", "C143",
    "H76", "H77", "H78", "H79", "H80", "H81", "H82", "H83", "H84", "H85",
    "H86", "H87", "H88", "H89", "H90", "H91", "H92", "H93", "H94", "H95",
    "H96", "H112", "H113", "H114", "H115", "H116", "H117", "H118", "H119", "H120",
    "H121", "H122", "H123", "H124", "H125", "H126", "H127", "H128", "H129", "H130",
    "H131", "H132"
]

# Whole molecule = CPT + linker + PEG (NOT "all", which would pick up the
# nanotube / ions if they are present in the topology).
whole_atoms = cpt_atoms + linker_atoms + peg_atoms

groups = {
    "CPT": cpt_atoms,
    "Linker": linker_atoms,
    "PEG": peg_atoms,
    "Whole molecule": whole_atoms,
}

plot_style = {
    "CPT":            {"color": "blue",   "label": "Camptothecin portion"},
    "Linker":         {"color": "orange", "label": "Linker portion"},
    "PEG":            {"color": "green",  "label": "PEG/OEG portion"},
    "Whole molecule": {"color": "red",    "label": "Whole molecule"},
}

################################################################
u = mda.Universe(topology, trajectory)
print(f"System: {len(u.atoms)} atoms, {len(u.trajectory)} frames")

# Build one AtomGroup per component, ONCE (positions update as frames load)
selections = {}
for gname, names in groups.items():
    sel = " or ".join(f"name {n}" for n in names)
    ag = u.select_atoms(sel)
    selections[gname] = ag
    print(f"{gname:16s}: {len(names):3d} names -> {len(ag):6d} atoms "
          f"({len(ag) / len(names):.0f} copies)" if len(names) else "")
    if len(ag) == 0:
        raise SystemExit(f"'{gname}' selected 0 atoms - check the atom names "
                         f"against your topology.")

# Sanity check: the three parts should add up to the whole
n_parts = sum(len(selections[g]) for g in ("CPT", "Linker", "PEG"))
print(f"CPT+Linker+PEG = {n_parts}, Whole = {len(selections['Whole molecule'])}")

masses = {g: ag.masses for g, ag in selections.items()}

# Radial bins
r_edges = np.linspace(0, max_radius, nr_bins + 1)
r_centers = 0.5 * (r_edges[:-1] + r_edges[1:])
dr = r_edges[1] - r_edges[0]

profiles = {g: [] for g in groups}
frames = 0

for ts in u.trajectory:
    frames += 1
    if frames % 50 == 0:
        print(f"Processing frame {frames}")

    Lz = ts.dimensions[2]

    for gname, ag in selections.items():
        coords = ag.positions
        weights = masses[gname] if mass_or_number == "mass" else np.ones(len(ag))

        # z-slab filter (mask built and applied to coords and weights together)
        if z_min is not None and z_max is not None:
            z = coords[:, nanotube_axis]
            mask = (z >= z_min) & (z <= z_max)
            coords = coords[mask]
            weights = weights[mask]
            height = z_max - z_min
        else:
            height = Lz

        if len(coords) == 0:
            profiles[gname].append(np.zeros(nr_bins))
            continue

        # Perpendicular distance from the nanotube axis
        dx = coords[:, 0] - nanotube_center[0]
        dy = coords[:, 1] - nanotube_center[1]
        r = np.sqrt(dx**2 + dy**2)

        hist, _ = np.histogram(r, bins=r_edges, weights=weights)

        # Annular shell volumes: exact pi*(r_out^2 - r_in^2)*height
        shell_volumes = np.pi * (r_edges[1:]**2 - r_edges[:-1]**2) * height

        profiles[gname].append(hist / shell_volumes)

# Average over frames
avg = {g: np.mean(np.vstack(v), axis=0) for g, v in profiles.items()}

if density_in_g_per_cm3 and mass_or_number == "mass":
    avg = {g: p * 1.66054 for g, p in avg.items()}
    ylabel = r"Density (g/cm$^3$)"
else:
    ylabel = (r"Mass density (amu/$\AA^3$)" if mass_or_number == "mass"
              else r"Number density (atoms/$\AA^3$)")

x = r_centers / 10.0 if plot_in_nm else r_centers
xlabel = "Radius (nm)" if plot_in_nm else r"Radius ($\AA$)"

# Save
df = pd.DataFrame({"radius_nm" if plot_in_nm else "radius_A": x})
for g, p in avg.items():
    df[f"density_{g.replace(' ', '_')}"] = p
df.to_csv(output_csv, index=False)
print(f"Saved {output_csv}")

# Plot
fig, ax = plt.subplots(figsize=(10, 7))
for g in ("CPT", "Linker", "PEG", "Whole molecule"):
    st = plot_style[g]
    ax.plot(x, avg[g], color=st["color"], linewidth=2.5, label=st["label"])
    ax.fill_between(x, avg[g], color=st["color"], alpha=0.15)

ax.tick_params(labelsize=18, pad=1)
for s in ax.spines.values():
    s.set_linewidth(3)
plt.setp(ax.get_xticklabels(), weight="bold")
plt.setp(ax.get_yticklabels(), weight="bold")
ax.set_xlabel(xlabel, fontsize=21, fontweight="bold")
ax.set_ylabel(ylabel, fontsize=21, fontweight="bold")
ax.legend(loc="upper right", fontsize=15.5)
ax.set_xlim(0, 8)
#ax.set_xlim(0, max_radius / 10.0 if plot_in_nm else max_radius)
plt.tight_layout()
plt.savefig(output_png, dpi=300)
plt.show()

# Where each component peaks
print("\nPeak position of each profile:")
for g in ("CPT", "Linker", "PEG", "Whole molecule"):
    pk = x[np.argmax(avg[g])]
    mean_r = np.average(x, weights=avg[g])
    print(f"  {g:16s} peak at {pk:6.2f}  density-weighted mean {mean_r:6.2f} "
          f"{'nm' if plot_in_nm else 'A'}")

print(f"\nAnalysis complete: {frames} frames processed")
