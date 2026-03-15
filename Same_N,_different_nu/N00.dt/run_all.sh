#!/bin/bash

echo "Running simulations with different parameters..."

# Clean old files
rm -f solution_*.dat

# Different viscosities (high to low)
./burgers -N 100 -nu 0.1   -dt 0.001  -tfinal 1.0
./burgers -N 200 -nu 0.01  -dt 0.001  -tfinal 1.0
./burgers -N 300 -nu 0.001 -dt 0.0001 -tfinal 1.0
./burgers -N 400 -nu 0.0001 -dt 0.00001 -tfinal 1.0

echo "All simulations complete. Run: python3 plot_compare.py"
