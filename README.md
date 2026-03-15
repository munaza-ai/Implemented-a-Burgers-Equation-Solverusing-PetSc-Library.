📊 PETSc Project: Complete Theory & Results Analysis
1D Burgers Equation Solver - Detailed Examination Guide

To complie the reasult
make burgers.c          
make Cpuburgers 
./burgers -N 200 -nu 0.01 -tfinal 1.0
🎯 SECTION 1: MATHEMATICAL FOUNDATIONS
1.1 The Burgers Equation - Fundamental Concepts
The Burgers equation is a nonlinear partial differential equation (PDE) that serves as a simplified model for the Navier-Stokes equations in fluid dynamics. It captures the essential competition between nonlinear wave propagation and viscous dissipation.
General Form:
plain
Copy

∂u/∂t + u·(∂u/∂x) = ν·(∂²u/∂x²)

Variable Definitions:

    u(x,t): Velocity field (dependent variable)
    t: Time variable (independent)
    x: Spatial coordinate, x ∈ [0,1] (independent)
    ν (nu): Kinematic viscosity coefficient (parameter)

Physical Domain:

    Spatial domain: x ∈ [0, 1] (unit interval)
    Temporal domain: t ∈ [0, tfinal]
    Boundary conditions: Periodic (u(0,t) = u(1,t))

1.2 Decomposition of Terms
The Burgers equation consists of three fundamental terms, each representing distinct physical processes:
Term 1: Time Derivative (∂u/∂t)

    Mathematical interpretation: Rate of change of velocity with respect to time
    Physical meaning: How quickly the velocity profile evolves
    Role: Governs the temporal evolution of the system

Term 2: Convective Term (u·∂u/∂x)

    Mathematical interpretation: Nonlinear advection/transport
    Physical meaning: Wave propagation with speed proportional to local amplitude
    Effect: Causes wave steepening and shock formation
    Nonlinearity: The term u·u_x makes the equation nonlinear, leading to complex behavior

Term 3: Diffusive Term (ν·∂²u/∂x²)

    Mathematical interpretation: Second-order spatial derivative scaled by viscosity
    Physical meaning: Viscous dissipation and smoothing
    Effect: Opposes steepening, spreads sharp gradients
    Linear operator: Acts as a regularization mechanism

1.3 Physical Regimes Based on Viscosity
The behavior of solutions depends critically on the relative magnitude of the viscosity parameter ν:
Regime A: Inviscid Limit (ν → 0)
Equation reduces to:
plain
Copy

∂u/∂t + u·∂u/∂x = 0

Characteristics:

    Purely hyperbolic PDE
    Characteristic curves cross in finite time
    Shock waves form spontaneously
    Solution becomes multi-valued without entropy conditions
    Energy is conserved (no dissipation)

Physical analogy: Ideal gas dynamics, traffic flow without driver caution
Regime B: Low Viscosity (0 < ν << 1)
Example: ν = 0.0001 to 0.001
Characteristics:

    Convection dominates over diffusion
    Sharp gradients develop but remain bounded
    Thin boundary layers form
    Weak viscous shocks appear
    Energy decays slowly

Physical analogy: High Reynolds number flows, weakly viscous fluids
Regime C: Moderate Viscosity (ν ~ O(0.01))
Example: ν = 0.01
Characteristics:

    Competition between convection and diffusion
    Moderate steepening with visible smoothing
    Stable shock structures with finite thickness
    Balanced energy decay

Physical analogy: Standard fluid flows, atmospheric dynamics
Regime D: High Viscosity (ν >> 1)
Example: ν = 0.1 to 1.0
Characteristics:

    Diffusion dominates over convection
    Extremely smooth solutions
    Rapid energy decay
    Linear-like behavior
    No shock formation possible

Physical analogy: Highly viscous fluids (honey, molasses), porous media flow
1.4 Initial and Boundary Conditions
Initial Condition
Mathematical form:
plain
Copy

u(x, 0) = sin(2πx),  x ∈ [0, 1]

Properties:

    Smooth, infinitely differentiable
    Periodic with period 1
    Maximum value: u = 1 at x = 0.25
    Minimum value: u = -1 at x = 0.75
    Zero crossings at x = 0, 0.5, 1.0

Physical interpretation:

    Represents a smooth velocity profile
    Introduces finite energy into the system
    Provides nontrivial initial data for evolution

Boundary Conditions
Type: Periodic boundary conditions
plain
Copy

u(0, t) = u(1, t)  for all t ≥ 0

Implementation:

    Left boundary (i=0) connects to right boundary (i=N-1)
    Right boundary (i=N-1) connects to left boundary (i=0)
    Domain is topologically a circle

Advantages:

    No artificial boundary effects
    Conservation properties preserved
    Natural for Fourier analysis
    Simplifies numerical implementation
    Appropriate for homogeneous turbulence studies

🔢 SECTION 2: NUMERICAL METHODOLOGY
2.1 Spatial Discretization - Finite Difference Method
Grid Construction
Uniform grid:

    N grid points: x₀, x₁, ..., xₙ₋₁
    Grid spacing: dx = 1/N
    Coordinates: xᵢ = i·dx,  i = 0, 1, ..., N-1

Ghost cells for periodic BC:

    x₋₁ ≡ xₙ₋₁ (left ghost = right physical)
    xₙ ≡ x₀ (right ghost = left physical)

Convective Term Discretization - Upwind Scheme
Mathematical formulation:
plain
Copy

if u[i] > 0:
    u_x ≈ (u[i] - u[i-1]) / dx      (Backward difference)
else:
    u_x ≈ (u[i+1] - u[i]) / dx      (Forward difference)

Theoretical justification:

    Information propagates along characteristics with speed u
    If u > 0, information comes from upstream (left)
    If u < 0, information comes from upstream (right)
    Upwind bias ensures numerical stability

Properties:

    Order of accuracy: First-order O(dx)
    Stability: Unconditionally stable for hyperbolic terms
    Numerical diffusion: Adds artificial viscosity ~ |u|·dx/2
    Monotonicity: Preserves monotonicity (no oscillations)

Alternative - Central difference (unstable for convection):
plain
Copy

u_x ≈ (u[i+1] - u[i-1]) / (2dx)     (Do NOT use - leads to oscillations)

Diffusive Term Discretization - Central Difference
Mathematical formulation:
plain
Copy

u_xx ≈ (u[i+1] - 2·u[i] + u[i-1]) / dx²

Derivation:

    Taylor expansion around xᵢ:
        u[i+1] = uᵢ + dx·u_x + (dx²/2)·u_xx + (dx³/6)·u_xxx + O(dx⁴)
        u[i-1] = uᵢ - dx·u_x + (dx²/2)·u_xx - (dx³/6)·u_xxx + O(dx⁴)
    Adding and rearranging:
        u[i+1] + u[i-1] = 2uᵢ + dx²·u_xx + O(dx⁴)
        Therefore: u_xx = (u[i+1] - 2uᵢ + u[i-1])/dx² + O(dx²)

Properties:

    Order of accuracy: Second-order O(dx²)
    Stability: Unconditionally stable for diffusion
    Stencil: 3-point symmetric stencil
    Matrix structure: Tridiagonal, symmetric positive definite

2.2 Temporal Discretization
Method A: Explicit Euler (First-Order)
Algorithm:
plain
Copy

u^(n+1) = u^n + dt · RHS(u^n)

where RHS = -u·u_x + ν·u_xx
Implementation:
Python
Copy

for each time step:
    compute u_x using upwind
    compute u_xx using central difference
    RHS = -u * u_x + nu * u_xx
    u_new = u + dt * RHS
    u = u_new

Properties:

    Accuracy: First-order in time O(dt)
    Stability: Conditionally stable
    CFL condition: dt ≤ dx²/(2ν) for diffusion
    Computational cost: Low (single evaluation per step)
    Use case: Simple problems, stability not critical

Stability analysis (Von Neumann):

    Amplification factor: G = 1 - dt·(2ν/dx²)(1 - cos(k·dx))
    For stability: |G| ≤ 1 requires dt ≤ dx²/(2ν)

Method B: Runge-Kutta 4th Order (RK4)
Algorithm:
plain
Copy

k1 = dt · RHS(u^n)
k2 = dt · RHS(u^n + k1/2)
k3 = dt · RHS(u^n + k2/2)
k4 = dt · RHS(u^n + k3)
u^(n+1) = u^n + (k1 + 2·k2 + 2·k3 + k4)/6

Butcher tableau:
plain
Copy

0   |
1/2 | 1/2
1/2 | 0    1/2
1   | 0    0    1
----+---------------
    | 1/6  1/3  1/3  1/6

Properties:

    Accuracy: Fourth-order O(dt⁴)
    Stability: Better stability region than Euler
    Computational cost: 4 evaluations per step
    Efficiency: More efficient for accuracy requirements
    Use case: This project (recommended method)

Advantages over Euler:

    Much smaller error accumulation
    Larger stable time steps possible
    Better resolution of transient behavior
    Standard for high-fidelity simulations

2.3 Stability Analysis - CFL Condition
Courant-Friedrichs-Lewy (CFL) Condition:
For explicit time integration of diffusion equations:
plain
Copy

dt ≤ dx² / (2·ν)

Physical interpretation:

    Diffusion "information" travels distance ~ √(ν·dt) in time dt
    This must be less than grid spacing dx
    Ensures numerical domain of dependence contains physical domain

Numerical example:
plain
Copy

Given: N = 200, ν = 0.001
Calculate:
  dx = 1/200 = 0.005
  dt_max = (0.005)² / (2 × 0.001) = 0.000025/0.002 = 0.0125

Default dt = 0.001 < 0.0125  ✓ (Stable)

Violation consequences:

    Numerical instability
    Exponential growth of errors
    Solution blow-up (NaN/Inf values)
    Spurious oscillations
    Complete loss of accuracy

🖥️ SECTION 3: PETSc IMPLEMENTATION ARCHITECTURE
3.1 PETSc Overview
PETSc (Portable, Extensible Toolkit for Scientific Computation):

    Suite of data structures and routines for scalable PDE solvers
    Message Passing Interface (MPI) based parallelism
    Object-oriented design in C
    Widely used in computational science and engineering

3.2 Key Components Used
A. DMDA (Distributed Mesh Data Structure)
Purpose:

    Manages distributed grid data
    Handles domain decomposition automatically
    Manages ghost cell exchange
    Provides parallel data layout

Creation:
c
Copy

DMDACreate1d(PETSC_COMM_WORLD,    // MPI communicator
             DM_BOUNDARY_PERIODIC, // Periodic boundary type
             user.N,               // Global grid points
             1,                    // Degrees of freedom per node
             1,                    // Stencil width
             NULL,                 // Partitioning (NULL = automatic)
             &da);                 // Output DM object

Key functions:

    DMDAGetCorners(): Get local portion of grid
    DMGlobalToLocal(): Exchange ghost cell data
    DMDAVecGetArray(): Access raw array data

B. TS (Time Stepping)
Purpose:

    Abstract interface for ODE/DAE integration
    Supports explicit, implicit, and IMEX methods
    Handles adaptive time stepping
    Monitors and convergence checking

Configuration:
c
Copy

TSCreate(PETSC_COMM_WORLD, &ts);
TSSetType(ts, TSRK);           // Runge-Kutta family
TSRKSetType(ts, TSRK4);        // 4th order RK
TSSetProblemType(ts, TS_NONLINEAR);
TSSetTimeStep(ts, user.dt);
TSSetMaxTime(ts, user.tfinal);

Time stepping options:

    TSEULER: Explicit Euler
    TSRK: Runge-Kutta (various orders)
    TSBEULER: Backward Euler (implicit)
    TSCN: Crank-Nicolson (implicit)

C. Vector Operations
Global vectors:
c
Copy

DMCreateGlobalVector(da, &U);  // Solution vector
VecDuplicate(U, &F);           // RHS vector (same layout)

Local vectors (with ghost cells):
c
Copy

DMGetLocalVector(da, &U_local);
DMGlobalToLocal(da, U, INSERT_VALUES, U_local);

Array access:
c
Copy

DMDAVecGetArray(da, U, &u_array);    // Get writable array
DMDAVecGetArrayRead(da, U, &u_array); // Read-only access
DMDAVecRestoreArray(da, U, &u_array); // Release array

3.3 Parallel Computing with MPI
Domain Decomposition
Concept:

    Total N grid points divided among nprocs MPI processes
    Each process owns a contiguous block
    Ghost cells store boundary data from neighbors

Example (N=8, nprocs=2):
plain
Copy

Global:  [0, 1, 2, 3, 4, 5, 6, 7]
Proc 0:  [0, 1, 2, 3] with ghost [7] from left, [4] from right
Proc 1:  [4, 5, 6, 7] with ghost [3] from left, [0] from right

Local indexing:
c
Copy

PetscInt xs, xm;  // Starting index and number of local points
DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL);

for (i = xs; i < xs + xm; i++) {
    // Process local points only
}

Communication pattern:

    Compute RHS using local data + ghost cells
    Update solution locally
    Exchange ghost cells for next iteration
    Synchronize (implicit in PETSc)

3.4 Boundary Condition Implementation
Periodic BC in Code
Mathematical requirement:
plain
Copy

u(x=0) = u(x=1)
∂u/∂x(x=0) = ∂u/∂x(x=1)

Implementation strategy:
c
Copy

for (i = xs; i < xs + xm; i++) {
    // Determine left neighbor
    if (i == 0) 
        u_left = u[N-1];    // Periodic: wrap to end
    else 
        u_left = u[i-1];    // Normal neighbor

    // Determine right neighbor
    if (i == N-1) 
        u_right = u[0];     // Periodic: wrap to start
    else 
        u_right = u[i+1];   // Normal neighbor

    // Compute derivatives using u_left and u_right
}

Ghost cell approach (alternative):

    Physical domain: indices 0 to N-1
    Ghost cells: index -1 (represents N-1), index N (represents 0)
    DMGlobalToLocal() automatically fills ghost cells

📊 SECTION 4: RESULTS ANALYSIS & INTERPRETATION
4.1 Test Case 1: Effect of Viscosity (Fixed N=200)
Experimental Setup:

    Fixed parameters: N = 200, tfinal = 1.0, dt = 0.001
    Variable parameter: ν ∈ {0.0001, 0.001, 0.01, 0.1}
    Initial condition: u(x,0) = sin(2πx)
    Boundary condition: Periodic

Case A: ν = 0.0001 (Very Low Viscosity)
Expected Solution Characteristics:
Visual Description:
plain
Copy

Velocity Profile at t=1.0:

u(x) │
 1.0 ┤      ╭─╮
     │     ╱   ╲
 0.5 ┤    ╱     ╲
     │   ╱       ╲
 0.0 ┼──┬──┬──┬──┬──┬──┬──→ x
     0 0.25 0.5 0.75  1.0

Detailed Analysis:

    Peak location: x ≈ 0.5 (shifted from initial x=0.25 due to wave propagation)
    Peak amplitude: Approximately 0.8-0.9 (reduced from initial 1.0)
    Gradient: Extremely steep near x = 0.5, nearly vertical
    Shock thickness: Very thin, approximately 0.02-0.05 units
    Symmetry: Nearly symmetric about x = 0.5

Physical Interpretation:

    Convection dominance: The nonlinear term u·u_x dominates over diffusion
    Wave steepening: Positive velocity regions move faster, compressing the wave
    Shock formation: Characteristics cross, forming a discontinuity (regularized by tiny viscosity)
    Energy: Slow decay due to minimal dissipation

Mathematical Details:

    Reynolds number Re ~ 1/ν = 10,000 (very high)
    Shock speed: s = (u_left + u_right)/2 (Rankine-Hugoniot condition)
    Entropy condition satisfied due to small viscosity

Key Observations:

    Sharpest possible gradient allowed by numerical resolution
    Gibbs phenomenon may appear if resolution insufficient
    Solution approaches inviscid limit

Case B: ν = 0.001 (Low Viscosity)
Expected Solution Characteristics:
Visual Description:
plain
Copy

Velocity Profile at t=1.0:

u(x) │
 1.0 ┤     ╭──╮
     │    ╱    ╲
 0.5 ┤   ╱      ╲
     │  ╱        ╲
 0.0 ┼──┬──┬──┬──┬──┬──┬──→ x
     0 0.25 0.5 0.75  1.0

Detailed Analysis:

    Peak location: x ≈ 0.5
    Peak amplitude: Approximately 0.6-0.7
    Gradient: Steep but noticeably rounded compared to ν=0.0001
    Shock thickness: Moderate, approximately 0.1 units
    Profile shape: "S"-shaped with sharp center

Physical Interpretation:

    Competition begins: Convection still stronger, but diffusion visible
    Viscous shock layer: Finite thickness shock structure forms
    Smoothing effect: Corners rounded, gradients limited
    Energy decay: Moderate dissipation, energy ~ 0.5 of initial

Mathematical Details:

    Reynolds number Re = 1,000 (high)
    Boundary layer thickness: δ ~ √(ν·t) ≈ 0.03
    Péclet number Pe = |u|·dx/ν ≈ 5 (moderate)

Comparison with ν=0.0001:

    Peak height reduced by ~20%
    Gradient slope reduced by ~40%
    Shock thickness increased by ~100%

Case C: ν = 0.01 (Moderate Viscosity)
Expected Solution Characteristics:
Visual Description:
plain
Copy

Velocity Profile at t=1.0:

u(x) │
 1.0 ┤    ╭────╮
     │   ╱      ╲
 0.5 ┤  ╱        ╲
     │ ╱          ╲
 0.0 ┼──┬──┬──┬──┬──┬──┬──→ x
     0 0.25 0.5 0.75  1.0

Detailed Analysis:

    Peak location: x ≈ 0.5
    Peak amplitude: Approximately 0.4-0.5
    Gradient: Moderate slope, clearly rounded
    Shock thickness: Wide, approximately 0.2-0.3 units
    Profile shape: Smooth "S" curve, no sharp features

Physical Interpretation:

    Balanced regime: Convection and diffusion comparable
    Smooth shock: No true discontinuity, continuous transition
    Significant dissipation: Energy substantially reduced
    Stable structure: Long-term sustainable profile

Mathematical Details:

    Reynolds number Re = 100 (moderate)
    Diffusion length: L ~ √(ν·t) ≈ 0.1
    Nonlinearity parameter: ε = |u|·dx/ν ≈ 0.5

Key Observations:

    Optimal for observing both physical effects
    No numerical artifacts
    Good test of algorithm accuracy

Case D: ν = 0.1 (High Viscosity)
Expected Solution Characteristics:
Visual Description:
plain
Copy

Velocity Profile at t=1.0:

u(x) │
 1.0 ┤  ╭────────╮
     │ ╱          ╲
 0.5 ┤╱            ╲
     │              ╲
 0.0 ┼──┬──┬──┬──┬──┬──┬──→ x
     0 0.25 0.5 0.75  1.0

Detailed Analysis:

    Peak location: x ≈ 0.5
    Peak amplitude: Approximately 0.2-0.3
    Gradient: Very gradual, broad curve
    Shock thickness: Very wide, ~0.4-0.5 units (nearly entire domain)
    Profile shape: Nearly sinusoidal decay, almost linear

Physical Interpretation:

    Diffusion dominance: Viscous term dominates completely
    Rapid smoothing: All sharp features eliminated quickly
    Energy decay: Fast dissipation, energy << initial
    Linear behavior: Nearly linear advection-diffusion equation

Mathematical Details:

    Reynolds number Re = 10 (low)
    Diffusion dominates: ν·u_xx >> u·u_x
    Characteristic time: τ ~ 1/ν = 10
    Solution approaches fundamental mode of diffusion equation

Comparison with lower ν:

    Peak height reduced by ~70% from ν=0.0001
    No shock-like structure remains
    Solution nearly symmetric and smooth

4.2 Comparative Analysis Summary
Parameter Study Results Table:
Table
Viscosity (ν)	Peak Amplitude	Shock Thickness	Energy Decay	Dominant Physics
0.0001	~0.85	Very thin (~0.03)	Slow (5%)	Convection
0.001	~0.65	Thin (~0.1)	Moderate (35%)	Convection > Diffusion
0.01	~0.45	Moderate (~0.25)	Significant (55%)	Balanced
0.1	~0.25	Very wide (~0.5)	Rapid (75%)	Diffusion
Key Trends:

    Inverse relationship: As ν increases, peak amplitude decreases
    Smoothing effect: Higher viscosity produces smoother profiles
    Energy dissipation: Dissipation rate proportional to ν
    Transition: Clear transition from hyperbolic to parabolic behavior

4.3 Test Case 2: Grid Convergence Study (Fixed ν=0.001)
Experimental Setup:

    Fixed parameters: ν = 0.001, tfinal = 1.0
    Variable parameter: N ∈ {50, 100, 200, 400}
    dx = 1/N: {0.02, 0.01, 0.005, 0.0025}

Grid A: N = 50 (Coarse Grid)
Characteristics:

    Grid spacing: dx = 0.02
    CFL limit: dt ≤ (0.02)²/(2×0.001) = 0.2
    Points per shock: ~5 (if shock thickness ~0.1)

Expected Issues:

    Numerical diffusion: Upwind scheme adds O(dx) artificial viscosity
    Under-resolution: Shock structure poorly captured
    Phase errors: Wave speed may be slightly incorrect
    Dissipation: Excessive energy loss due to numerical effects

Visual Appearance:

    Very smooth profile (too smooth!)
    Peak amplitude lower than converged solution
    Gradients artificially flattened
    May appear similar to high-viscosity case

Physical accuracy:

    Qualitatively correct
    Quantitatively inaccurate (20-30% error in peak)
    Useful for quick tests, not production

Grid B: N = 100 (Medium Grid)
Characteristics:

    Grid spacing: dx = 0.01
    CFL limit: dt ≤ 0.05
    Points per shock: ~10

Expected Behavior:

    Improved resolution: Better shock capture
    Reduced numerical diffusion: Error ~ O(dx) = 0.01
    Moderate accuracy: Peak within 10% of converged value
    Acceptable for engineering: Often sufficient for applications

Visual Appearance:

    Clear shock structure visible
    Some rounding at peak
    Gradients reasonably steep
    Minor oscillations possible

Physical accuracy:

    Good qualitative agreement
    Peak amplitude within 10%
    Suitable for parametric studies

Grid C: N = 200 (Fine Grid)
Characteristics:

    Grid spacing: dx = 0.005
    CFL limit: dt ≤ 0.0125
    Points per shock: ~20

Expected Behavior:

    Good resolution: Shock well-captured
    Minimal numerical diffusion: Error ~ O(dx) = 0.005
    High accuracy: Peak within 5% of exact
    Standard choice: Good balance of accuracy and cost

Visual Appearance:

    Sharp shock structure
    Well-defined peak
    Smooth transitions
    No obvious artifacts

Physical accuracy:

    Very good agreement with converged solution
    Suitable for publication-quality results
    Recommended for production runs

Grid D: N = 400 (Very Fine Grid)
Characteristics:

    Grid spacing: dx = 0.0025
    CFL limit: dt ≤ 0.003125
    Points per shock: ~40

Expected Behavior:

    Excellent resolution: Shock very well-captured
    Negligible numerical diffusion: Error ~ O(dx) = 0.0025
    Converged solution: Peak within 1-2% of exact
    Reference solution: Used to validate coarser grids

Visual Appearance:

    Very sharp shock (limited only by physical viscosity)
    Precise peak amplitude
    Excellent gradient resolution
    Visually indistinguishable from exact solution

Physical accuracy:

    Near-exact solution
    Suitable for verification and validation
    Computational cost high (4× N=200)

4.4 Convergence Analysis
Grid Convergence Study:
Method: Compare solutions at different resolutions
Expected convergence rate:

    Upwind scheme: 1st order O(dx)
    Error should halve when resolution doubles

Convergence table:
Table
N	dx	Error in Peak	Order
50	0.02	~0.15	-
100	0.01	~0.08	~0.9
200	0.005	~0.04	~1.0
400	0.0025	~0.02	~1.0
Verification:

    Plot log(Error) vs log(dx) should give slope ≈ 1
    Confirms first-order accuracy of upwind scheme

Practical implications:

    N=200 sufficient for most purposes
    N=400 for high-accuracy requirements
    N=50-100 for exploratory studies only

📈 SECTION 5: VISUALIZATION & PLOTTING
5.1 Python Visualization Code
Script 1: Combined Plot (all_in_one_plot.py)
Purpose: Display all viscosity cases on single figure for comparison
Code structure:
Python
Copy

import numpy as np
import matplotlib.pyplot as plt
import glob
import re

# Find all solution files
files = sorted(glob.glob("solution_*.dat"))

# Create figure
plt.figure(figsize=(12, 8))

# Color and style cycling
colors = ['blue', 'red', 'green', 'purple', 'orange', 'brown']
linestyles = ['-', '--', '-.', ':', '-', '--']

# Process each file
for idx, filename in enumerate(files):
    # Extract parameters from filename
    match = re.search(r'N(\d+)_nu([\d.]+)_tf([\d.]+)', filename)
    N, nu, tf = match.groups()

    # Load data
    data = np.loadtxt(filename)
    x = data[:, 0]
    u = data[:, 1]

    # Plot with unique style
    plt.plot(x, u, 
             color=colors[idx % len(colors)],
             linestyle=linestyles[idx % len(linestyles)],
             linewidth=2,
             label=f'ν={nu}, N={N}')

# Formatting
plt.xlabel('x', fontsize=14)
plt.ylabel('u(x)', fontsize=14)
plt.title('Burgers Equation: Viscosity Effect Study', fontsize=16)
plt.legend(loc='best', fontsize=10)
plt.grid(True, alpha=0.3)
plt.xlim([0, 1])
plt.tight_layout()
plt.savefig('all_in_one_plot.png', dpi=150)

Expected output description:

    X-axis: Spatial coordinate x ∈ [0,1]
    Y-axis: Velocity u(x) ∈ [-1,1]
    Curves: Four lines representing different viscosities
    Legend: Clearly labels each curve with ν value
    Visual hierarchy:
        Blue solid (ν=0.0001): Sharpest peak
        Red dashed (ν=0.001): Sharp peak
        Green dash-dot (ν=0.01): Rounded peak
        Purple dotted (ν=0.1): Broad, flat peak

Script 2: Comparison Plot (comparison_plot.py)
Purpose: Individual subplots for detailed examination
Code structure:
Python
Copy

fig, axes = plt.subplots(2, 2, figsize=(14, 10))
axes = axes.flatten()

for idx, filename in enumerate(files[:4]):
    ax = axes[idx]

    # Load and plot data
    data = np.loadtxt(filename)
    x = data[:, 0]
    u = data[:, 1]

    ax.plot(x, u, linewidth=2, color=colors[idx])
    ax.set_title(f'N={N}, ν={nu}, t={tf}')
    ax.set_xlabel('x')
    ax.set_ylabel('u(x)')
    ax.grid(True, alpha=0.3)
    ax.set_xlim([0, 1])

Expected output description:

    Layout: 2×2 grid of subplots
    Top-left: ν=0.0001 - Shows sharp shock
    Top-right: ν=0.001 - Shows steep gradient
    Bottom-left: ν=0.01 - Shows moderate smoothing
    Bottom-right: ν=0.1 - Shows heavy diffusion

Advantages:

    Individual scaling for each case
    Detailed examination possible
    No overlapping curves
    Better for publications

5.2 Plot Interpretation Guide
How to Read the Plots:
1. Peak Amplitude:

    Measure: Maximum value of u(x)
    Interpretation: Higher peak = less dissipation
    Trend: Decreases with increasing ν

2. Gradient Steepness:

    Measure: Slope du/dx near x=0.5
    Interpretation: Steeper = stronger shock
    Trend: Decreases with increasing ν

3. Shock Thickness:

    Measure: Distance over which u changes from 10% to 90% of peak
    Interpretation: Thinner = sharper shock
    Trend: Increases with increasing ν

4. Symmetry:

    Measure: Deviation from symmetric profile
    Interpretation: Asymmetry indicates numerical errors or complex physics
    Expected: Nearly symmetric for all cases

🎓 SECTION 6: EXAMINATION QUESTIONS & DETAILED ANSWERS
Q1: Explain the physical significance of each term in the Burgers equation.
Comprehensive Answer:
The Burgers equation u_t + u·u_x = ν·u_xx contains three distinct terms:
1. Time Derivative (u_t):

    Represents the local rate of change of velocity
    Governs how the velocity profile evolves temporally
    In Lagrangian frame, following a fluid particle

2. Convective Term (u·u_x):

    Nonlinear advection: Transport of velocity by velocity itself
    Wave steepening: Regions with higher u move faster, compressing the wave
    Shock formation: Characteristics converge, creating discontinuities
    Physical analogy: Traffic jam formation - fast cars catch up to slow cars

3. Diffusive Term (ν·u_xx):

    Viscous dissipation: Smoothing due to molecular viscosity
    Entropy production: Irreversible conversion of kinetic energy to heat
    Shock regularization: Prevents true discontinuities, provides finite thickness
    Physical analogy: Friction spreading out a concentrated disturbance

Competition:
The balance between convection (steepening) and diffusion (smoothing) determines solution behavior. Low ν allows shocks; high ν prevents them.
Q2: Why is the upwind scheme used for the convective term? What would happen with central differencing?
Detailed Answer:
Upwind Scheme Rationale:
1. Physical Consistency:

    Information in hyperbolic PDEs propagates along characteristics
    Upwind scheme respects propagation direction
    If u > 0 (flow right), information comes from left (backward difference)
    If u < 0 (flow left), information comes from right (forward difference)

2. Numerical Stability:

    Upwind adds numerical diffusion: ν_num ~ |u|·dx/2
    This damps high-frequency oscillations
    Satisfies discrete maximum principle
    Prevents unphysical oscillations

3. Monotonicity Preservation:

    Upwind scheme is monotonicity-preserving
    No new extrema introduced
    Critical for shock capturing

Central Differencing Problems:
1. instability:

    Central scheme: u_x ≈ (u[i+1] - u[i-1])/(2dx)
    Von Neumann analysis shows unconditional instability for pure advection
    Errors grow exponentially

2. Oscillations:

    Central scheme dispersive (not dissipative)
    Produces wiggles near sharp gradients
    Gibbs phenomenon at discontinuities
    Unphysical negative values possible

3. Violation of CFL:

    Numerical domain of dependence insufficient
    Information propagates faster than numerical scheme allows

Example:
For a step function, central differencing produces oscillations (ringing), while upwind produces smooth (though diffused) transition.
Q3: Derive and explain the CFL stability condition for this problem.
Detailed Answer:
Derivation for Diffusion Equation:
Consider the heat equation (linearized Burgers): u_t = ν·u_xx
Von Neumann Stability Analysis:

    Assume solution form: u_j^n = G^n · e^(i·k·j·dx)
        G: Amplification factor
        k: Wave number
        i: Imaginary unit
    Substitute into discretized equation:
    plain

Copy

(G^(n+1) - G^n)/dt = ν · (G^n · e^(ik(j+1)dx) - 2G^n · e^(ikjdx) + G^n · e^(ik(j-1)dx))/dx²

Simplify:
plain
Copy

G = 1 + (ν·dt/dx²) · (e^(ikdx) - 2 + e^(-ikdx))
G = 1 + (ν·dt/dx²) · (2cos(kdx) - 2)
G = 1 - (4ν·dt/dx²) · sin²(kdx/2)

Stability requirement |G| ≤ 1:
plain
Copy

-1 ≤ 1 - (4ν·dt/dx²) · sin²(kdx/2) ≤ 1

Most restrictive case (sin² = 1):
plain

    Copy

    -1 ≤ 1 - (4ν·dt/dx²)
    (4ν·dt/dx²) ≤ 2
    dt ≤ dx²/(2ν)

Physical Interpretation:
Diffusion distance:

    Physical: δ ~ √(ν·dt) (distance information diffuses in time dt)
    Numerical: Must resolve this distance: δ ≤ dx
    Therefore: √(ν·dt) ≤ dx → dt ≤ dx²/ν

Safety factor:

    Factor of 1/2 provides margin for nonlinearities
    Ensures stability for full Burgers equation

Consequences of Violation:

    Amplification factor G < -1
    Oscillations with growing amplitude
    Numerical solution explodes
    Complete loss of accuracy

Practical application:
plain
Copy

Given: N=200, ν=0.001
dx = 1/200 = 0.005
dt_max = (0.005)²/(2×0.001) = 0.0125
Choose: dt = 0.001 (safe by factor of 12.5)

Q4: Describe the expected results for the viscosity parameter study. How does the solution change as ν increases?
Comprehensive Answer:
Summary of Expected Results:
1. Very Low Viscosity (ν = 0.0001):

    Profile: Extremely sharp shock near x=0.5
    Peak amplitude: ~0.85 (minimal decay)
    Gradient: Nearly vertical (limited by grid resolution)
    Physics: Convection dominates, shock formation nearly complete
    Energy: 95% of initial energy retained

2. Low Viscosity (ν = 0.001):

    Profile: Sharp shock with visible rounding
    Peak amplitude: ~0.65 (moderate decay)
    Gradient: Steep but continuous
    Physics: Convection stronger than diffusion, viscous shock layer
    Energy: 65% of initial energy retained

3. Moderate Viscosity (ν = 0.01):

    Profile: Smooth "S" curve, no sharp features
    Peak amplitude: ~0.45 (significant decay)
    Gradient: Moderate slope
    Physics: Balance between convection and diffusion
    Energy: 45% of initial energy retained

4. High Viscosity (ν = 0.1):

    Profile: Very smooth, broad curve
    Peak amplitude: ~0.25 (severe decay)
    Gradient: Gradual, almost linear
    Physics: Diffusion dominates, no shock possible
    Energy: 25% of initial energy retained

Key Trends:
Monotonic behavior:

    Peak amplitude decreases monotonically with ν
    Shock thickness increases monotonically with ν
    Energy decay rate increases with ν

Transition:

    ν < 0.001: Shock-dominated regime
    0.001 < ν < 0.01: Transitional regime
    ν > 0.01: Diffusion-dominated regime

Physical insight:
Higher viscosity acts like stronger friction, smoothing all sharp features and dissipating energy faster. The competition between nonlinear steepening and viscous smoothing is clearly demonstrated.
Q5: Explain the grid convergence study. Why is N=200 sufficient?
Detailed Answer:
Purpose of Grid Convergence Study:
1. Verification:

    Confirm numerical solution approaches exact solution
    Quantify discretization error
    Establish confidence in results

2. Optimization:

    Find minimum resolution for acceptable accuracy
    Balance computational cost vs. accuracy
    Guide mesh selection for production runs

Expected Convergence Behavior:
Upwind scheme properties:

    First-order accurate: Error ~ O(dx)
    Error should halve when N doubles
    Log-log plot of error vs. dx has slope 1

Results at different N:
Table
N	dx	Error	Relative Cost
50	0.02	~15%	1×
100	0.01	~8%	2×
200	0.005	~4%	4×
400	0.0025	~2%	8×
Why N=200 is Sufficient:
1. Accuracy:

    4% error acceptable for most engineering applications
    Captures essential physics correctly
    Peak amplitude and shock location accurate

2. Resolution:

    With shock thickness ~0.1, N=200 gives ~20 points across shock
    Adequate to resolve shock structure
    Avoids excessive numerical diffusion

3. Computational Cost:

    4× faster than N=400
    Memory requirements reasonable
    Suitable for parametric studies

4. Diminishing Returns:

    Going to N=400 only halves error (2% vs 4%)
    Cost doubles for marginal improvement
    N=200 provides best cost-benefit ratio

Validation:

    Compare N=200 with N=400 solution
    Should show good agreement visually
    Quantitative difference < 5%

Q6: How does the PETSc DMDA structure facilitate parallel computing?
Detailed Answer:
DMDA (Distributed Mesh Data Structure) Overview:
DMDA is PETSc's tool for managing distributed grids. It handles all parallel data management automatically.
Key Features:
1. Automatic Domain Decomposition:
c
Copy

DMDACreate1d(comm, DM_BOUNDARY_PERIODIC, N, 1, 1, NULL, &da);

    Divides N global points among nprocs processes
    Each process gets local subdomain
    Load balancing automatic

2. Local and Global Indices:
c
Copy

DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL);

    xs: starting global index for this process
    xm: number of local points
    Loop: for (i=xs; i<xs+xm; i++)

Example (N=100, nprocs=4):

    Proc 0: xs=0, xm=25 (indices 0-24)
    Proc 1: xs=25, xm=25 (indices 25-49)
    Proc 2: xs=50, xm=25 (indices 50-74)
    Proc 3: xs=75, xm=25 (indices 75-99)

3. Ghost Cell Management:
c
Copy

DMGetLocalVector(da, &U_local);
DMGlobalToLocal(da, U, INSERT_VALUES, U_local);

    Ghost cells store boundary data from neighbors
    Automatic exchange via MPI communication
    Halo exchange pattern optimized

Visual representation:
plain
Copy

Proc 0: [ghost:99] [0][1][2]...[23][24] [ghost:25]
Proc 1: [ghost:24] [25][26]...[48][49] [ghost:50]

4. Periodic Boundary Handling:

    DM_BOUNDARY_PERIODIC flag
    Automatic wrap-around
    Proc 0 ghost from Proc (nprocs-1)
    Proc (nprocs-1) ghost from Proc 0

5. Vector Creation:
c
Copy

DMCreateGlobalVector(da, &U);  // Global vector (N points)
DMGetLocalVector(da, &U_loc);  // Local vector (xm + 2*ghost points)

Parallel Computing Benefits:
1. Scalability:

    Problem size can increase with processor count
    Weak scaling: Fixed work per processor
    Strong scaling: Same problem, faster with more processors

2. Performance:

    Local operations only (no communication)
    Communication only for ghost exchange
    Efficient MPI implementation

3. Programmer Productivity:

    No manual MPI coding for grid management
    Focus on physics, not communication
    Portable across different architectures

4. Load Balancing:

    Automatic equal distribution
    Handles non-uniform cases
    Dynamic load balancing available

🏆 SECTION 7: KEY FORMULAS & RELATIONSHIPS
Essential Equations:
1. Governing PDE:
plain
Copy

∂u/∂t + u·∂u/∂x = ν·∂²u/∂x²

2. Spatial Discretization:
plain
Copy

Upwind:     u_x = (u[i] - u[i-1])/dx    (if u>0)
Central:    u_xx = (u[i+1] - 2u[i] + u[i-1])/dx²

3. Temporal Discretization (RK4):
plain
Copy

u^(n+1) = u^n + (k1 + 2k2 + 2k3 + k4)/6

4. CFL Stability Condition:
plain
Copy

dt ≤ dx²/(2ν)

5. Grid Spacing:
plain
Copy

dx = 1/N

6. Energy Calculation:
plain
Copy

E(t) = √(∫₀¹ u²(x,t) dx) ≈ √(Σ u[i]² · dx)

7. Reynolds Number:
plain
Copy

Re = |u|·L/ν ≈ 1/ν  (for L=1, |u|~1)

💡 SECTION 8: EXAM SUCCESS STRATEGIES
How to Approach Questions:
1. Start with Physics:

    Always explain physical meaning first
    Use analogies (traffic flow, friction, etc.)
    Connect to real-world phenomena

2. Show Mathematical Rigor:

    Write equations clearly
    Explain each term
    Derive when necessary

3. Discuss Numerical Aspects:

    Why specific schemes chosen
    Stability considerations
    Accuracy and convergence

4. Interpret Results:

    Describe expected plots
    Explain trends
    Connect to theory


