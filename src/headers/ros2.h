#ifndef SNAPE_ROS2_H
#define SNAPE_ROS2_H

#include "linear_solver.h"

/* The integrator (src/ros2.c): the two-stage Rosenbrock method ROS2 (Sandu 2001, the constants
 * of KPP) with an error-controlled step, for an autonomous stiff system dy/dt = f(y). Since
 * 2026-11-18 (docs/adr/0020) it knows nothing of the model: the system is the two callbacks, the
 * linear solver is handed in (linear_solver.h), and the two things the model wants done at an
 * accepted step are hooks. Until that day the file was ros2_mkl.c, called PARDISO itself through
 * a cast of params, clamped negative number densities over the model's levels and species and
 * printed the model's step line.
 *
 * FOR THE MODEL:
 *     Pardiso_Solver_Create( &solver, n, nnz, xa, asub );
 *     ros2_prepare( jac, t, y, &solver, &column );            once, before the first step
 *     ros2_integrate( f, jac, y, &t, t_end, h, Hmin, Hmax, abs_tol, rel_tol, n,
 *                     &solver, &hooks, &column );              as often as wanted
 *     solver.release( &solver );
 */

/* The system: the right-hand side f(t, y) into dydt, and its Jacobian df/dy into J_data, the
 * value array of the solver's matrix (its pattern is the caller's). params is passed through
 * untouched. t is handed over for completeness: the method treats the system as autonomous. */
typedef void (*ODE_System)(double t, double *y, double *dydt, void *params);
typedef void (*Jacobian)(double t, double *y, double *J_data, void *params);

/* What a caller may want done at a step. Any of the two functions may be NULL, and so may the
 * whole struct. */
typedef struct
{
    /* called with the result of a step that is going to be accepted, before it becomes the
     * state (also for a step forced through below the minimum step): the model sets negative
     * number densities to zero here. It may change y_next. */
    void (*accept)( double *y_next, const double *abs_tol, void *params );
    /* called after an accepted step with its size, the new time and the new state (not for a
     * forced step): the model prints its step line here. */
    void (*report)( double h, double t, const double *y, void *params );
    /* for the diagnostic of SNAPE_ROS2_DIAG only: the unknowns come in blocks of this many (the
     * model: the species of a level), and the worst component is named as block and position.
     * 0: it is named by its index. */
    int block;
} Ros2Hooks;

#define ROS2_GAMMA        1.70710678118655  /* 1 + 1/sqrt(2) */
#define ROS2_ANALYSIS_DT  1.0e-7            /* s: the step of the matrix the solver's analysis is run on */

/* Form A = I/(gamma h) - J in the solver's value arrays, from the J the Jacobian routine left. */
void ros2_matrix( LinearSolver *solver, double h );

/* Run the solver's analysis once, on the matrix of the state y for a step of ROS2_ANALYSIS_DT
 * (short, so that the matrix is diagonally dominant). Returns the solver's error code, 0 on
 * success. The model calls it at its start state with the rate coefficients of the first
 * refresh; PARDISO's analysis reads the values, so this matrix is part of what a run computes. */
int  ros2_prepare( Jacobian jac, double t, double *y, LinearSolver *solver, void *params );

/* One step of size dt from (t, y): the result in y_next, the error estimate (the difference to
 * the embedded first-order result) in error. Evaluates f twice and the Jacobian once, factors
 * once, solves twice. Aborts if the solver reports an error. */
void ros2_step(ODE_System f, Jacobian jac,
        double t, double *y, double dt, int n, double *y_next,
        double *error, LinearSolver *solver, void *params);

/* Integrate y0 from *t0 to t_end; on return y0 holds the state there and *t0 the time reached.
 * The first step tried is h_init. A step is accepted when the weighted root-mean-square norm of
 * its error estimate, with the weights abs_tol[i] + rel_tol max(|y_i|, |y_next,i|), is below 1.
 * The next step is 0.9 norm^(-1/3) times the last, between a tenth and ten times it; after an
 * accepted step it is kept between Hmin and Hmax and does not grow if the step before was
 * rejected; from the third rejection in a row it is a tenth of the last. A rejected step that
 * was already below Hmin is taken all the same and the next one is Hmin (so that negative
 * values cannot stall a run). */
void ros2_integrate(
        ODE_System f, Jacobian jac, double *y0, double *t0, double t_end,
        double h_init, double Hmin, double Hmax,
        double *abs_tol, double rel_tol, int n,
        LinearSolver *solver, const Ros2Hooks *hooks, void *params
);

#endif /* SNAPE_ROS2_H */
