#ifndef SNAPE_LINEAR_SOLVER_H
#define SNAPE_LINEAR_SOLVER_H

/* The linear solver behind a step of the integrator (docs/adr/0020, 2026-11-18). A Rosenbrock
 * step solves two systems with one matrix, A = I/(gamma h) - J, whose pattern never changes
 * during a run. The integrator (ros2.h) forms A and asks a LinearSolver to factor it and to
 * solve with the factors; which library does that is the adapter's business. The model's
 * adapter is PARDISO (solver_pardiso.h); the integrator's standalone test brings a dense one.
 * Until that day the integrator reached PARDISO through a cast of its params argument, and
 * PARDISO's set-up, analysis and release were in main().
 *
 * The matrix is in CSR form with 0-based indices, rows then columns ascending; the pattern
 * (xa, asub) is the caller's and must outlive the solver. The two value arrays belong to the
 * solver: J is where the Jacobian routine writes, A what the solver factors.
 *
 * The life of a solver:
 *     <adapter>_Create( &s, n, nnz, xa, asub );    allocates J and A, sets the four functions
 *     s.analyse( &s );     once, on the values then in A (an adapter may order and scale by them)
 *     s.factor( &s );      as often as A changes
 *     s.solve( &s, rhs, x );                       with the last factorisation; A is not to be
 *                                                  touched between factor and solve
 *     s.release( &s );     frees what Create allocated
 * analyse, factor and solve return 0 on success and the adapter's error code otherwise, having
 * said what went wrong. */
typedef struct LinearSolver
{
    int         n;      /* order of the matrix */
    int         nnz;    /* number of stored entries */
    const int  *xa;     /* row pointers, n + 1 */
    const int  *asub;   /* column indices, nnz */
    double     *J;      /* nnz values: the Jacobian (written by the Jacobian routine) */
    double     *A;      /* nnz values: the matrix to factor */

    int   (*analyse)( struct LinearSolver *s );
    int   (*factor) ( struct LinearSolver *s );
    int   (*solve)  ( struct LinearSolver *s, double *rhs, double *x );
    void  (*release)( struct LinearSolver *s );
    void   *impl;       /* the adapter's own data */
} LinearSolver;

#endif /* SNAPE_LINEAR_SOLVER_H */
