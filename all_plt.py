#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
import glob
import re

# Find all solution files
files = sorted(glob.glob("solution_*.dat"))

if not files:
    print("No solution files found! Run ./burgers first.")
    exit(1)

print(f"Found {len(files)} files: {files}")

# Create single figure
plt.figure(figsize=(12, 8))

colors = ['blue', 'red', 'green', 'purple', 'orange', 'brown', 'magenta', 'cyan']
linestyles = ['-', '--', '-.', ':', '-', '--', '-.', ':']

for idx, filename in enumerate(files):
    # Parse parameters from filename
    match = re.search(r'N(\d+)_nu([\d.]+)_tf([\d.]+)', filename)
    if match:
        N, nu, tf = match.groups()
        label = f'ν={nu}, N={N}, t={tf}'
    else:
        label = filename
    
    # Load data
    data = np.loadtxt(filename)
    x = data[:, 0]
    u = data[:, 1]
    
    # Check for NaN
    if np.any(np.isnan(u)) or np.any(np.isinf(u)):
        print(f"WARNING: {filename} contains NaN/Inf - skipping!")
        continue
    
    # Plot with different color and style
    plt.plot(x, u, 
             color=colors[idx % len(colors)], 
             linestyle=linestyles[idx % len(linestyles)],
             linewidth=2, 
             label=label)

plt.xlabel('x', fontsize=14)
plt.ylabel('u(x)', fontsize=14)
plt.title('Burgers Equation: Effect of Viscosity (ν)', fontsize=16)
plt.grid(True, alpha=0.3)
plt.xlim([0, 1])
plt.legend(loc='best', fontsize=10)
plt.tight_layout()

plt.savefig('all_in_one_plot.png', dpi=150, bbox_inches='tight')
print("Saved as all_in_one_plot.png")
plt.show()
