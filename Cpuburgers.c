static char help[] = "Solves 1D Burgers equation using PETSc (CPU-only).\n\n\
The equation is: u_t + u*u_x = nu*u_xx\n\
with periodic boundary conditions.\n\n\
Command line options:\n\
  -N <n>       : number of grid points (default 100)\n\
  -nu <value>  : viscosity coefficient (default 0.01)\n\
  -dt <value>  : time step size (default 0.001)\n\
  -tfinal <t>  : final time (default 1.0)\n\
  -output <f>  : output filename base (default: solution)\n";

#include <petsc.h>
#include <stdio.h>

/* User-defined context */
typedef struct {
    PetscReal nu;       /* viscosity */
    PetscInt  N;        /* number of grid points */
    PetscReal dt;       /* time step */
    PetscReal tfinal;   /* final time */
    PetscReal dx;       /* grid spacing */
    char      filename_base[256];
    FILE      *fp;      /* file pointer for time series */
} UserContext;

/*
   Monitor function - called at each timestep
*/
PetscErrorCode Monitor(TS ts, PetscInt step, PetscReal t, Vec U, void *ctx)
{
    UserContext    *user = (UserContext*)ctx;
    DM             da;
    PetscReal      *u;
    PetscInt       xs, xm, i;
    PetscReal      umax, umin, usum, umean, energy;
    
    PetscFunctionBeginUser;
    
    /* Get DM and array */
    PetscCall(TSGetDM(ts, &da));
    PetscCall(DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL));
    PetscCall(DMDAVecGetArrayRead(da, U, &u));
    
    /* Compute statistics */
    umax = umin = u[xs];
    usum = 0.0;
    for (i = xs; i < xs + xm; i++) {
        if (u[i] > umax) umax = u[i];
        if (u[i] < umin) umin = u[i];
        usum += u[i];
    }
    umean = usum / xm;
    
    /* Compute L2 energy */
    energy = 0.0;
    for (i = xs; i < xs + xm; i++) {
        energy += u[i] * u[i];
    }
    energy = PetscSqrtReal(energy * user->dx);
    
    /* Print to screen */
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, 
        "Step %4d  t = %6.3f  max = %7.4f  min = %7.4f  mean = %7.4f  energy = %7.4f\n",
        step, (double)t, (double)umax, (double)umin, (double)umean, (double)energy));
    
    /* Save to time series file */
    if (user->fp) {
        fprintf(user->fp, "%d %.6f %.6f %.6f %.6f %.6f\n", 
                step, (double)t, (double)umax, (double)umin, (double)umean, (double)energy);
        fflush(user->fp);
    }
    
    PetscCall(DMDAVecRestoreArrayRead(da, U, &u));
    PetscFunctionReturn(0);
}

/*
   RHS Function - CPU version using DMDA
*/
PetscErrorCode FormFunction(TS ts, PetscReal t, Vec U, Vec F, void *ctx)
{
    UserContext    *user = (UserContext*)ctx;
    DM             da;
    Vec            U_local;
    PetscScalar    *u, *f;
    PetscInt       i, xs, xm, N;
    PetscReal      nu = user->nu, dx = user->dx;
    PetscReal      u_left, u_right, u_x, u_xx;
    
    PetscFunctionBeginUser;
    
    PetscCall(TSGetDM(ts, &da));
    PetscCall(DMGetLocalVector(da, &U_local));
    PetscCall(DMGlobalToLocal(da, U, INSERT_VALUES, U_local));
    
    PetscCall(DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL));
    PetscCall(DMDAGetInfo(da, NULL, &N, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL));
    PetscCall(DMDAVecGetArrayRead(da, U_local, &u));
    PetscCall(DMDAVecGetArray(da, F, &f));
    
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
    
    PetscCall(DMDAVecRestoreArrayRead(da, U_local, &u));
    PetscCall(DMDAVecRestoreArray(da, F, &f));
    PetscCall(DMRestoreLocalVector(da, &U_local));
    
    PetscFunctionReturn(0);
}

/*
   Initial condition: smooth sine wave
*/
PetscErrorCode FormInitialSolution(DM da, Vec U, UserContext *user)
{
    PetscScalar    *u;
    PetscInt       i, xs, xm;
    PetscReal      x;
    
    PetscFunctionBeginUser;
    
    PetscCall(DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL));
    PetscCall(DMDAVecGetArray(da, U, &u));
    
    for (i = xs; i < xs + xm; i++) {
        x = i * user->dx;
        u[i] = PetscSinReal(2.0*PETSC_PI*x);
    }
    
    PetscCall(DMDAVecRestoreArray(da, U, &u));
    PetscFunctionReturn(0);
}

int main(int argc, char **argv)
{
    TS             ts;
    DM             da;
    Vec            U, F;
    UserContext    user;
    PetscMPIInt    rank;
    char           time_filename[512];
    PetscInt       i;
    
    PetscFunctionBeginUser;
    PetscCall(PetscInitialize(&argc, &argv, NULL, help));
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));

    /* Default parameters */
    user.N = 100;
    user.nu = 0.01;
    user.dt = 0.001;
    user.tfinal = 1.0;
    strcpy(user.filename_base, "solution");
    user.fp = NULL;

    /* Get command line options */
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-N", &user.N, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-nu", &user.nu, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-dt", &user.dt, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-tfinal", &user.tfinal, NULL));
    PetscCall(PetscOptionsGetString(NULL, NULL, "-output", user.filename_base, 
                                     sizeof(user.filename_base), NULL));

    user.dx = 1.0 / user.N;

    if (rank == 0) {
        PetscCall(PetscPrintf(PETSC_COMM_SELF,
               "Burgers Equation (CPU-only)\n"));
        PetscCall(PetscPrintf(PETSC_COMM_SELF,
               "  N=%d, nu=%g, dx=%g, dt=%g, tfinal=%g\n", 
               user.N, user.nu, user.dx, user.dt, user.tfinal));
    }

    /* Create DMDA for 1D grid with periodic BC */
    PetscCall(DMDACreate1d(PETSC_COMM_WORLD, DM_BOUNDARY_PERIODIC, user.N, 1, 1, NULL, &da));
    PetscCall(DMSetFromOptions(da));
    PetscCall(DMSetUp(da));

    /* Create vectors */
    PetscCall(DMCreateGlobalVector(da, &U));
    PetscCall(VecDuplicate(U, &F));

    /* Set initial condition */
    PetscCall(FormInitialSolution(da, U, &user));

    /* Open time history file */
    snprintf(time_filename, sizeof(time_filename), "%s_history.dat", user.filename_base);
    user.fp = fopen(time_filename, "w");
    if (user.fp && rank == 0) {
        fprintf(user.fp, "# step time max_u min_u mean_u energy\n");
    }

    /* Create timestepper */
    PetscCall(TSCreate(PETSC_COMM_WORLD, &ts));
    PetscCall(TSSetType(ts, TSRK));           /* Runge-Kutta */
    PetscCall(TSRKSetType(ts, TSRK4));        /* 4th order */
    PetscCall(TSSetDM(ts, da));
    PetscCall(TSSetProblemType(ts, TS_NONLINEAR));
    PetscCall(TSSetTime(ts, 0.0));
    PetscCall(TSSetTimeStep(ts, user.dt));
    PetscCall(TSSetMaxTime(ts, user.tfinal));
    PetscCall(TSSetExactFinalTime(ts, TS_EXACTFINALTIME_MATCHSTEP));

    /* Set RHS function */
    PetscCall(TSSetRHSFunction(ts, F, FormFunction, &user));
    
    /* Set monitor */
    PetscCall(TSMonitorSet(ts, Monitor, &user, NULL));

    /* Solve */
    PetscCall(TSSetFromOptions(ts));
    PetscCall(TSSolve(ts, U));

    /* Output final solution */
    {
        PetscScalar *u_array;
        PetscInt    xs, xm;
        FILE        *fp;
        char        filename[512];
        PetscReal   x;
        
        PetscCall(DMDAGetCorners(da, &xs, NULL, NULL, &xm, NULL, NULL));
        PetscCall(DMDAVecGetArrayRead(da, U, &u_array));
        
        snprintf(filename, sizeof(filename), 
                 "%s_N%d_nu%g_tf%g.dat", 
                 user.filename_base, user.N, user.nu, user.tfinal);
        
        fp = fopen(filename, "w");
        if (fp && rank == 0) {
            fprintf(fp, "# x u(x)\n");
            fprintf(fp, "# N=%d, nu=%g, dt=%g, tfinal=%g, CPU-only\n", 
                    user.N, user.nu, user.dt, user.tfinal);
            for (i = xs; i < xs + xm; i++) {
                x = i * user.dx;
                fprintf(fp, "%.6f %.6f\n", (double)x, (double)u_array[i]);
            }
            fclose(fp);
            PetscCall(PetscPrintf(PETSC_COMM_SELF, 
                "Solution written to %s\n", filename));
        }
        
        PetscCall(DMDAVecRestoreArrayRead(da, U, &u_array));
    }

    /* Close time history file */
    if (user.fp) {
        fclose(user.fp);
        if (rank == 0) {
            PetscCall(PetscPrintf(PETSC_COMM_SELF, 
                "Time history written to %s\n", time_filename));
        }
    }

    /* Cleanup */
    PetscCall(VecDestroy(&U));
    PetscCall(VecDestroy(&F));
    PetscCall(DMDestroy(&da));
    PetscCall(TSDestroy(&ts));
    PetscCall(PetscFinalize());

    return 0;
}
