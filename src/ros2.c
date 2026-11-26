/**
 * ROS2 Rosenbrock Method (Sandu 2001)
 * Second-order Rosenbrock solver for stiff ODE systems
 *
 * Implementation based on the method description in:
 * Sandu, A. (2001), Journal of Computational Physics
 * "Positive Numerical Integration Methods for Chemical Kinetic Systems"
 *
 * Since 2026-11-18 (headers/ros2.h, docs/adr/0020) this file knows nothing of the model and
 * nothing of MKL: the linear solver is handed in (headers/linear_solver.h; the model's is
 * PARDISO, src/solver_pardiso.c), and what the model does at an accepted step (clamping
 * negative number densities, printing its step line) are hooks of the caller. It was
 * ros2_mkl.c until then; the arithmetic of a step and of the step control is unchanged.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stddef.h>  // for NULL
#include <math.h>

#include "headers/ros2.h"

/* The matrix of a step, A = I/(gamma*h) - J, on the solver's pattern: A has the same sparsity
 * as J (the pattern keeps the diagonal). One function for the two places that need it: every
 * step, and the one matrix the solver's analysis is run on. */
void ros2_matrix( LinearSolver *solver, double dt )
{
    int i, j;
    const int n = solver->n;
    const double gamma  = ROS2_GAMMA;
    double GDTINV       = 1.0 / (gamma*dt); // value of 1.0/(gamma*dt)
    double *J_data      = solver->J;
    double *ImJ_data    = solver->A;
    int rowIdx, colIdx;
    for (i = 0; i < n; ++i) {
        rowIdx = i;
        for (j = solver->xa[i]; j < solver->xa[i+1]; ++j) {
            colIdx = solver->asub[j];
            if (colIdx == rowIdx) {
                ImJ_data[j] = GDTINV - J_data[j];
            } else {
                ImJ_data[j] = - J_data[j];
            }
        }
    }
}

/* The solver's analysis, once: on the Jacobian of the state y and a step of ROS2_ANALYSIS_DT,
 * chosen short so that the matrix is diagonally dominant. */
int ros2_prepare( Jacobian jac, double t, double *y, LinearSolver *solver, void *params )
{
    /* Compute the Jacobian */
    jac(t, y, solver->J, params);
    ros2_matrix(solver, ROS2_ANALYSIS_DT);
    return solver->analyse(solver);
}

/**
 * ROS2 integration step
 *
 * Note: currently, this function cannot be applied to non-autonomous system ydot=f(t,y).
 */
void ros2_step(ODE_System f, Jacobian jac, double t, double *y, double dt, int n, double *y_next, double *error, LinearSolver *solver, void *params) {
    int i;

    // ROS2 solver parameters - from KPP
    const double gamma  = ROS2_GAMMA; // 1.0 + 1.0/sqrt(2.0)
    double GDTINV       = 1.0 / (gamma*dt); // value of 1.0/(gamma*dt)
    //double UROUND = ; // Roundoff parameter
    //double CONCMIN = ; // Min concentration, 

    double *ydot = (double*)malloc(n * sizeof(double));
    double *k1 = (double*)malloc(n * sizeof(double));
    double *k2 = (double*)malloc(n * sizeof(double));
    double *yp = (double*)malloc(n * sizeof(double)); // prediction of y
    double *rhs = (double*)malloc(n * sizeof(double));
    
    /* Step 1: Evaluate f(t,y) */
    f(t, y, ydot, params);
    
    /* Compute the Jacobian */
    jac(t, y, solver->J, params);
    
    /* Form the matrix ImJ = I/(gamma*dt)-J and factor it */
    ros2_matrix(solver, dt);
    if ( solver->factor(solver) ) {
        abort();   }

    /*---------------------Stage 1.-----------------------*/
    /* Refer to equation (8.4) in Sandu (2001)
     * Solve K1 in 
     *          ImJ * K1 = F[ Yn ] 
     *
     * Here, rhs = ydot
     */
    for (i = 0; i < n; i++) {
        rhs[i] = ydot[i];
        //printf("%d %.6e\n", i, ydot[i]);
    }
    /*
     * SOLVE THE LINEAR SYSTEM USING THE FACTORED FORM OF ImJ.
     */
    if ( solver->solve(solver, rhs, k1) ) {
        abort();   }

    /*---------------------Stage 2.-----------------------*/
    /* Compute intermediate results: 
     *          Y_stage_2 = yn + K1/gamma 
     */
    for (i = 0; i < n; i++) {
        yp[i] = y[i] + k1[i]/gamma;
    }
    
    /* rhs = F[ Y_stage_2 ] - K1 * (2.0/(gamma*dt))
     * time is: tn + dt
     */
    f(t + dt, yp, ydot, params);
    for (i = 0; i < n; i++) {
        rhs[i] = ydot[i] - k1[i] * (2.0*GDTINV);
    }
    // Solve
    if ( solver->solve(solver, rhs, k2) ) {
        abort();   }

    /*-----------------Final solution.-------------------*/
    /* Update solution */
    for (i = 0; i < n; i++) {
        y_next[i] = y[i] + 1.5/gamma * k1[i] + 0.5/gamma * k2[i];
    }
    
    /*-----------------Estimate error.-------------------*/
    /* Compute error estimate */
    for (i = 0; i < n; i++) {
        //printf("G: %.6e, %.6e, %.6e\n", D1, D2, D3);
        error[i] = 0.5/gamma * k1[i] + 0.5/gamma * k2[i];
        //printf("G: %.6e, %.6e, %.6e\n", error[i], g2[i], g3[i]);
    }
    
    /* Free memory */
    free(ydot);
    free(k1);
    free(k2);
    free(yp);
    free(rhs);
}

/**
 * ROS2 integrator with adaptive step size control
 */
void ros2_integrate(
        ODE_System f, Jacobian jac, double *y0, double *t0, double t_end,
        double h_init, double Hmin, double Hmax,
        double *abs_tol, double rel_tol, int n,
        LinearSolver *solver, const Ros2Hooks *hooks, void *params
) {

    double t = *t0;
    double h = h_init;
    double *y = (double*)malloc(n * sizeof(double));
    double *y_next = (double*)malloc(n * sizeof(double));
    double *error = (double*)malloc(n * sizeof(double));

    int RejectLastH, RejectMoreH; // Number to judge whether last step or last multiple steps are rejected
    double FacRej = 0.1; // Step decrease factor after multiple rejections (default=0.1)
    double fac; // Prediction of time step factor
    double hnew; // Prediction of new time step size
    /* Diagnostic: with the environment variable SNAPE_ROS2_DIAG set, every rejected step and
     * every accepted step whose error norm exceeds 0.5 prints one stderr line with the error
     * norm and the component (level, species index) that contributes most to it. */
    const int diag = ( getenv("SNAPE_ROS2_DIAG") != NULL );

    /* Initialize y */
    for (int i = 0; i < n; i++) {
        y[i] = y0[i];
    }
    //printf("\nh = 13.6e, t = 13.6e, y[0 to %d] = 13.6e\n", 6-1);
    /* Initialize reject parameters */
    RejectLastH = 0; RejectMoreH = 0;

    while (t < t_end) {
        /* Make sure we don't go beyond t_end */
        if (t + h > t_end) {
            h = t_end - t;
        }

        /* Take a step */
        ros2_step(f, jac, t, y, h, n, y_next, error, solver, params);

        /* Compute error norm (using WRMS norm) */
        double err_norm = 0.0;
        for (int i = 0; i < n; i++) {
            double scale = abs_tol[i] + rel_tol * fmax(fabs(y[i]), fabs(y_next[i]));
            err_norm += pow(error[i] / scale, 2);
        }
        err_norm = sqrt(err_norm / n);
        if ( diag && !(err_norm < 0.5) ) {
            int imax = 0; double emax = -1.0;
            for (int i = 0; i < n; i++) {
                double scale = abs_tol[i] + rel_tol * fmax(fabs(y[i]), fabs(y_next[i]));
                double e = fabs(error[i] / scale);
                if ( e > emax ) { emax = e; imax = i; }
            }
            const int block = ( hooks != NULL ) ? hooks->block : 0;
            if ( block > 0 )
            fprintf(stderr, "ROS2_DIAG %s t=%.6e h=%.4e err=%.3e worst: level %d species %d |e/scale|=%.3e y=%.6e y_next=%.6e err=%.3e\n",
                    (err_norm < 1.0) ? "accept" : "REJECT", t, h, err_norm, imax / block, imax % block, emax,
                    y[imax], y_next[imax], error[imax]);
            else
            fprintf(stderr, "ROS2_DIAG %s t=%.6e h=%.4e err=%.3e worst: component %d |e/scale|=%.3e y=%.6e y_next=%.6e err=%.3e\n",
                    (err_norm < 1.0) ? "accept" : "REJECT", t, h, err_norm, imax, emax,
                    y[imax], y_next[imax], error[imax]);
        }
        //printf("Est. err=%.6e, \n",err_norm);
        //printf("Est=%.6e, %.6e\n",error[0],error[1]);
        /* Update step size */
        fac     = 0.9 * pow(1.0 / err_norm, 1.0/3.0);
        fac     = fmax(0.1, fmin(fac, 10.0));  /* Limit step size changes */
        hnew    = fac*h;
        //printf("h=%.6e\n",h);

        /* Accept/reject step based on error */
        if ( (err_norm < 1.0) ) {
            /* Accept step */
            if ( hooks != NULL && hooks->accept != NULL ) hooks->accept(y_next, abs_tol, params);
            t += h;
            for (int i = 0; i < n; i++) {
                y[i] = y_next[i];
            }
            if ( hooks != NULL && hooks->report != NULL ) hooks->report(h, t, y, params);
            /* Predict next step size */
            hnew = fmax(Hmin, fmin(hnew, Hmax));
            if (RejectLastH) {  // No step size increase after a rejected step
                hnew = fmin(hnew,h);
            }
            RejectLastH = 0;
            RejectMoreH = 0;
            h = hnew;
            //break;
        } else {
            /* Reject step */
	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	    // This part is to avoid very small time step due to negative concentrations. When 
	    // this situation happens, I mannually convert negative concentrations.
	    if(h<Hmin) {
		if ( hooks != NULL && hooks->accept != NULL ) hooks->accept(y_next, abs_tol, params);
		/* Force accept to prevent infinite loop at minimum step size */
		t += h;
		for (int i = 0; i < n; i++) y[i] = y_next[i];
		RejectLastH = 0;
		RejectMoreH = 0;
		h = Hmin;
		continue;
	    }
	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            /* Get a new step size to redo the integration */
            if (RejectMoreH) {
                hnew = h*FacRej;
            }
            RejectMoreH = RejectLastH;
            RejectLastH = 1;
            h = hnew;
        }

        //break;
    }

    /* Copy final result to y0 */
    for (int i = 0; i < n; i++) {
        y0[i] = y[i];
        *t0 = t;
    }

    /* Free memory */
    free(y);
    free(y_next);
    free(error);
}

