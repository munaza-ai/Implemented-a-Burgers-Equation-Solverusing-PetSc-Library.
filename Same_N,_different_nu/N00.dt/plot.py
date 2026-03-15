#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
import glob
import re

# Find all solution files
files = sorted(glob.glob("solution_*.dat"))

if not files:
    print("No solution files found! Run ./burgers first.")
    sys.exit(1)

# Create figure with subplots
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
axes = axes.flatten()

colors = ['blue', 'red', 'green', 'purple', 'orange', 'brown']

for idx, filename in enumerate(files[:4]):  # Plot up to 4 files
    ax = axes[idx]
    
    # Parse parameters from filename
    match = re.search(r'N(\d+)_nu([\d.]+)_tf([\d.]+)', filename)
    if match:
        N, nu, tf = match.groups()
        label = f'N={N}, ν={nu}, t={tf}'
    else:
        label = filename
    
    # Load and plot
    data = np.loadtxt(filename)
    x = data[:, 0]
    u = data[:, 1]
    
    ax.plot(x, u, color=colors[idx % len(colors)], linewidth=2, label=label)
    ax.set_xlabel('x', fontsize=11)
    ax.set_ylabel('u(x)', fontsize=11)
    ax.set_title(label, fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.set_xlim([0, 1])
    ax.legend()

plt.suptitle('Burgers Equation - Parameter Comparison', fontsize=14, y=1.02)
plt.tight_layout()
plt.savefig('comparison_plot.png', dpi=150, bbox_inches='tight')
print("Comparison plot saved as comparison_plot.png")
plt.show()
