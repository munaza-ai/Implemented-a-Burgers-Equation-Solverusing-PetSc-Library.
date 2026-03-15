static char help[] = "Solves the 1D Burgers equation using PETSc.\n\n\
The equation is: u_t + u*u_x = nu*u_xx\n\
with periodic boundary conditions.\n\n\
Command line options:\n\
  -N <n>       : number of grid points (default 100)\n\
  -nu <value>  : viscosity coefficient (default 0.01)\n\
  -dt <value>  : time step size (default 0.001)\n\
  -tfinal <t>  : final time (default 1.0)\n";

#include <petsc.h>

/* User-defined context */
typedef struct {
    PetscReal nu;       /* viscosity */
    PetscInt  N;        /* number of grid points */
    PetscReal dt;       /* time step */
    PetscReal tfinal;   /* final time */
    PetscReal dx;       /* grid spacing */
} UserContext;

/*
   FormFunctionLocal - Evaluates the right-hand side function f(u,t)
*/
PetscErrorCode FormFunctionLocal(DMDALocalInfo *info, PetscReal t, void *uvec, void *fvec, void *ctx)
{
    UserContext    *user = (UserContext*)ctx;
    PetscReal      *u = (PetscReal*)uvec, *f = (PetscReal*)fvec;
    PetscReal      nu = user->nu, dx = user->dx;
    PetscInt       i, xs = info->xs, xm = info->xm, N = info->mx;
    PetscReal      u_left, u_right, u_xx, u_x;

    PetscFunctionBeginUser;

    for (i = xs; i < xs + xm; i++) {
        /* Periodic boundary conditions */
        if (i == 0)       u_left  = u[N-1];
        else              u_left  = u[i-1];
        if (i == N-1)     u_right = u[0];
        else              u_right = u[i+1];

        /* Convective term: u*u_x (upwinding) */
        if (u[i] > 0)     u_x = (u[i] - u_left) / dx;
        else              u_x = (u_right - u[i]) / dx;

        /* Diffusive term: u_xx */
        u_xx = (u_right - 2.0*u[i] + u_left) / (dx*dx);

        f[i] = -u[i]*u_x + nu*u_xx;
    }

    PetscFunctionReturn(0);
}

/*
   FormJacobianLocal - Evaluates the Jacobian matrix (optional for explicit methods)
*/
PetscErrorCode FormJacobianLocal(DMDALocalInfo *info, PetscReal t, void *uvec, Mat J, Mat B, void *ctx)
{
    UserContext    *user = (UserContext*)ctx;
    PetscReal      *u = (PetscReal*)uvec;
    PetscReal      nu = user->nu, dx = user->dx;
    PetscInt       i, xs = info->xs, xm = info->xm, N = info->mx;
    PetscReal      v[3];
    MatStencil     row, col[3];

    PetscFunctionBeginUser;

    for (i = xs; i < xs + xm; i++) {
        row.i = i;

        /* Diagonal entry */
        col[0].i = i;
        v[0] = -2.0*nu/(dx*dx);  /* diffusion contribution */

        /* Off-diagonal entries */
        if (i == 0)       col[1].i = N-1;
        else              col[1].i = i-1;
        v[1] = nu/(dx*dx);

        if (i == N-1)     col[2].i = 0;
        else              col[2].i = i+1;
        v[2] = nu/(dx*dx);

        PetscCall(MatSetValuesStencil(B, 1, &row, 3, col, v, INSERT_VALUES));
    }

    PetscCall(MatAssemblyBegin(B, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(B, MAT_FINAL_ASSEMBLY));

    PetscFunctionReturn(0);
}

/*
   FormInitialSolution - Sets the initial condition
*/
PetscErrorCode FormInitialSolution(DM da, Vec U, UserContext *user)
{
    PetscReal      *u;
    PetscInt       i, xs, xm, N = user->N;
    PetscReal      x, dx = user->dx;

    PetscFunctionBeginUser;

    PetscCall(DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL));
    PetscCall(DMDAVecGetArray(da, U, &u));

    for (i = xs; i < xs + xm; i++) {
        x = i * dx;
        /* Initial condition: smooth profile */
        u[i] = PetscSinReal(2.0*PETSC_PI*x);
    }

    PetscCall(DMDAVecRestoreArray(da, U, &u));

    PetscFunctionReturn(0);
}

int main(int argc, char **argv)
{
    TS             ts;
    DM             da;
    Vec            U;
    UserContext    user;
    PetscReal      t = 0.0;
    PetscMPIInt    rank;

    PetscFunctionBeginUser;
    PetscCall(PetscInitialize(&argc, &argv, NULL, help));
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));

    /* Set default parameters */
    user.N = 100;
    user.nu = 0.01;
    user.dt = 0.001;
    user.tfinal = 1.0;

    /* Get command line options */
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-N", &user.N, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-nu", &user.nu, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-dt", &user.dt, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-tfinal", &user.tfinal, NULL));

    user.dx = 1.0 / user.N;

    if (rank == 0) {
        PetscCall(PetscPrintf(PETSC_COMM_SELF,
               "Burgers: nu=%g, N=%d, dt=%g, tfinal=%g\n",
        (double)user.nu, user.N, (double)user.dt, (double)user.tfinal));
    }

    /* Create distributed array for 1D grid */
    PetscCall(DMDACreate1d(PETSC_COMM_WORLD, DM_BOUNDARY_PERIODIC, user.N, 1, 1, NULL, &da));
    PetscCall(DMSetFromOptions(da));
    PetscCall(DMSetUp(da));

    /* Create solution vector */
    PetscCall(DMCreateGlobalVector(da, &U));

    /* Set initial condition */
    PetscCall(FormInitialSolution(da, U, &user));

    /* Create timestepper */
    PetscCall(TSCreate(PETSC_COMM_WORLD, &ts));
    PetscCall(TSSetType(ts, TSEULER));  /* Explicit Euler (can change with -ts_type) */
    PetscCall(TSSetDM(ts, da));
    PetscCall(TSSetProblemType(ts, TS_NONLINEAR));
    PetscCall(TSSetTime(ts, 0.0));
    PetscCall(TSSetTimeStep(ts, user.dt));
    PetscCall(TSSetMaxTime(ts, user.tfinal));
    PetscCall(TSSetExactFinalTime(ts, TS_EXACTFINALTIME_MATCHSTEP));

    /* Set RHS function */
    PetscCall(DMDATSSetRHSFunctionLocal(da, INSERT_VALUES,
        (DMDATSRHSFunctionLocal)FormFunctionLocal, &user));
    /* Set up monitor */
// Option 2: If you want to set up a monitor later:
// PetscCall(TSMonitorSet(ts, YourMonitorFunction, NULL, NULL));
    /* Solve */
    PetscCall(TSSetFromOptions(ts));
    PetscCall(TSSolve(ts, U));

    /* Output solution */
    PetscCall(VecView(U, PETSC_VIEWER_STDOUT_WORLD));
               /* Output solution to file with parameters in filename */
    {
        PetscReal *u_array, x;
        PetscInt  xs, xm, i;
        FILE      *fp;
        char      filename[256];
        
        PetscCall(DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL));
        PetscCall(DMDAVecGetArray(da, U, &u_array));
        
        /* Create filename with parameters */
        snprintf(filename, sizeof(filename), 
                 "solution_N%d_nu%g_tf%g.dat", 
                 user.N, user.nu, user.tfinal);
        
        fp = fopen(filename, "w");
        fprintf(fp, "# x u(x)\n");
        fprintf(fp, "# N=%d, nu=%g, dt=%g, tfinal=%g\n", 
                user.N, user.nu, user.dt, user.tfinal);
        for (i = xs; i < xs + xm; i++) {
            x = i * user.dx;
            fprintf(fp, "%.6f %.6f\n", x, u_array[i]);
        }
        fclose(fp);
        
        PetscCall(DMDAVecRestoreArray(da, U, &u_array));
        if (rank == 0) {
            PetscCall(PetscPrintf(PETSC_COMM_SELF, "Solution written to %s\n", filename));
        }
    }

    /* Cleanup */
    PetscCall(VecDestroy(&U));
    PetscCall(DMDestroy(&da));
    PetscCall(TSDestroy(&ts));
    PetscCall(PetscFinalize());

    return 0;
}
