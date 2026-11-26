/* Standalone test of the integrator (src/ros2.c, headers/ros2.h; docs/adr/0020, 2026-11-18): the
 * ROS2 step and its step control, on small stiff systems, with a dense linear solver that the
 * test brings itself. No MKL, no input file, no model: the integrator is handed its system, its
 * solver and its hooks, and that is all it knows.
 *
 *     tools/test_ros2            (make test runs it)
 *
 * What is checked:
 *   1. one step of a linear scalar equation against the method written out in its textbook form
 *      (Sandu 2001: two stages, the result, the embedded error estimate) and against its
 *      stability function, which is (1 + (1 - 2 gamma) z)/(1 - gamma z)^2 only for
 *      gamma = 1 + 1/sqrt(2) and then tends to zero for a very stiff component;
 *   2. the order: with a fixed step, halving the step divides the error by four, on a stiff
 *      linear system with a known solution and on a nonlinear equation;
 *   3. the matrix and the solver: the matrix handed to the analysis and to every factorisation is
 *      I/(gamma h) - J, entry by entry; one analysis by ros2_prepare and none by the integrator;
 *      per step one Jacobian, one factorisation, two solves and two evaluations of the
 *      right-hand side; a solver that reports an error stops the step;
 *   4. THE STEP CONTROL, attempt by attempt: every step the integrator tries on three problems
 *      that make it reject (a start step far too large; a forcing that jumps, at a tight and
 *      at a loose tolerance; a minimum step that is too large) is replayed here, its error norm computed from the step's own error
 *      estimate, and what the control does next (accept, reject, the next step size, no growth
 *      after a rejection, a tenth from the third rejection in a row, the step forced through
 *      below the minimum, the last step cut to end on the end time) compared with the rule
 *      written out from headers/ros2.h;
 *   5. the hooks: accept at every accepted and every forced step, before the result becomes the
 *      state, and what it changes is the state; report after every accepted step only; none
 *      needed;
 *   6. Robertson's problem (three species, rates from 0.04 to 3e7) to t = 40 against its
 *      reference solution, the sum of the three kept to round-off, and a tighter tolerance
 *      giving a smaller error.
 * tools/mutate_ros2.py puts deliberate errors into src/ros2.c and requires this test to fail.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <signal.h>

#include "headers/ros2.h"

#include "test_support.h"

#define NMAX 3
#define MAXA 20000

/* ========================================================================================
 * A dense linear solver for the integrator's interface: the full pattern, Gaussian elimination
 * with partial pivoting; it records what it is asked to do
 * ======================================================================================== */
typedef struct
{
    int    *xa, *asub, *piv;
    double *lu;
    int     nanalyse, nfactor, nsolve;
    double  a_analysed[NMAX*NMAX], a_factored[NMAX*NMAX];
    int     fail_factor, analyse_code;
} Dense;

static int dense_analyse(LinearSolver *s)
{
    Dense *d = (Dense*)s->impl;
    d->nanalyse++;
    memcpy(d->a_analysed, s->A, (size_t)s->nnz*sizeof(double));
    return d->analyse_code;
}
static int dense_factor(LinearSolver *s)
{
    Dense *d = (Dense*)s->impl;
    const int n = s->n;
    int i, j, k, p;
    d->nfactor++;
    memcpy(d->a_factored, s->A, (size_t)s->nnz*sizeof(double));
    if ( d->fail_factor ) { printf("dense solver: a factorisation that fails on purpose\n"); return 1; }
    memcpy(d->lu, s->A, (size_t)n*n*sizeof(double));
    for ( k=0;k<n;++k ) {
        p = k;
        for ( i=k+1;i<n;++i ) if ( fabs(d->lu[i*n+k]) > fabs(d->lu[p*n+k]) ) p = i;
        d->piv[k] = p;
        if ( d->lu[p*n+k] == 0.0 ) return 2;
        if ( p != k ) for ( j=0;j<n;++j ) { const double t = d->lu[k*n+j]; d->lu[k*n+j] = d->lu[p*n+j]; d->lu[p*n+j] = t; }
        for ( i=k+1;i<n;++i ) {
            d->lu[i*n+k] /= d->lu[k*n+k];
            for ( j=k+1;j<n;++j ) d->lu[i*n+j] -= d->lu[i*n+k]*d->lu[k*n+j];
        }
    }
    return 0;
}
static int dense_solve(LinearSolver *s, double *rhs, double *x)
{
    Dense *d = (Dense*)s->impl;
    const int n = s->n;
    int i, j, k;
    d->nsolve++;
    for ( i=0;i<n;++i ) x[i] = rhs[i];
    for ( k=0;k<n;++k ) {
        if ( d->piv[k] != k ) { const double t = x[k]; x[k] = x[d->piv[k]]; x[d->piv[k]] = t; }
        for ( i=k+1;i<n;++i ) x[i] -= d->lu[i*n+k]*x[k];
    }
    for ( i=n-1;i>=0;--i ) {
        for ( j=i+1;j<n;++j ) x[i] -= d->lu[i*n+j]*x[j];
        x[i] /= d->lu[i*n+i];
    }
    return 0;
}
static void dense_release(LinearSolver *s)
{
    Dense *d = (Dense*)s->impl;
    free(d->xa); free(d->asub); free(d->piv); free(d->lu); free(s->J); free(s->A); free(d);
    s->impl = NULL;
}
static Dense *Dense_Create(LinearSolver *s, int n)
{
    Dense *d = (Dense*)calloc(1, sizeof(Dense));
    int i, j;
    d->xa = (int*)malloc((size_t)(n+1)*sizeof(int)); d->asub = (int*)malloc((size_t)n*n*sizeof(int));
    d->piv = (int*)calloc((size_t)n, sizeof(int));   d->lu = (double*)calloc((size_t)n*n, sizeof(double));
    for ( i=0;i<n;++i ) { d->xa[i] = i*n; for ( j=0;j<n;++j ) d->asub[i*n+j] = j; }
    d->xa[n] = n*n;
    s->n = n; s->nnz = n*n; s->xa = d->xa; s->asub = d->asub;
    s->J = (double*)calloc((size_t)n*n, sizeof(double)); s->A = (double*)calloc((size_t)n*n, sizeof(double));
    s->analyse = dense_analyse; s->factor = dense_factor; s->solve = dense_solve; s->release = dense_release;
    s->impl = d;
    return d;
}

/* ========================================================================================
 * The systems
 * ======================================================================================== */
enum { SCALAR, LINEAR2, SQUARE, ROBERTSON, FORCED };
typedef struct
{
    int     kind, n;
    double  lambda;                 /* SCALAR: y' = lambda y */
    /* what the system saw: evaluations, and every step tried (the right-hand side is evaluated
     * at the start of an attempt and at its end) */
    int     nf, njac, recording;
    int     nattempt;
    double  at_t[MAXA], at_dt[MAXA], at_y[MAXA][NMAX];
    /* what the hooks saw */
    int     naccept, nreport;
    double  rep_h[MAXA], rep_t[MAXA];
    int     plant;                  /* the accept hook writes 42 into the first unknown once */
} Sys;

/* LINEAR2: y' = A y with A = P diag(-1, -1000) P^-1, P = [[1, 1], [1, -1]] */
static const double A2[4] = { -500.5, 499.5, 499.5, -500.5 };

static void sys_f(double t, double *y, double *dydt, void *params)
{
    Sys *s = (Sys*)params;
    if ( s->recording ) {
        if ( s->nf % 2 == 0 ) {
            if ( s->nattempt >= MAXA ) { printf("FAIL: more than %d steps tried\n", MAXA); exit(1); }
            s->at_t[s->nattempt] = t;
            memcpy(s->at_y[s->nattempt], y, (size_t)s->n*sizeof(double));
        } else {
            s->at_dt[s->nattempt] = t - s->at_t[s->nattempt];
            s->nattempt++;
        }
    }
    s->nf++;
    switch ( s->kind ) {
        case SCALAR:    dydt[0] = s->lambda*y[0]; break;
        case LINEAR2:   dydt[0] = A2[0]*y[0] + A2[1]*y[1]; dydt[1] = A2[2]*y[0] + A2[3]*y[1]; break;
        case SQUARE:    dydt[0] = -y[0]*y[0]; break;
        case ROBERTSON: dydt[0] = -0.04*y[0] + 1.0e4*y[1]*y[2];
                        dydt[1] =  0.04*y[0] - 1.0e4*y[1]*y[2] - 3.0e7*y[1]*y[1];
                        dydt[2] =  3.0e7*y[1]*y[1]; break;
        case FORCED:    dydt[0] = -50.0*(y[0] - ( t < 1.0 ? 0.0 : 1.0 )); break;     /* a forcing that jumps at t = 1 */
    }
}
static void sys_jac(double t, double *y, double *J, void *params)
{
    Sys *s = (Sys*)params;
    (void)t;
    s->njac++;
    switch ( s->kind ) {
        case SCALAR:    J[0] = s->lambda; break;
        case LINEAR2:   memcpy(J, A2, sizeof(A2)); break;
        case SQUARE:    J[0] = -2.0*y[0]; break;
        case ROBERTSON: J[0] = -0.04;  J[1] = 1.0e4*y[2];                    J[2] = 1.0e4*y[1];
                        J[3] =  0.04;  J[4] = -1.0e4*y[2] - 6.0e7*y[1];      J[5] = -1.0e4*y[1];
                        J[6] =  0.0;   J[7] = 6.0e7*y[1];                    J[8] = 0.0; break;
        case FORCED:    J[0] = -50.0; break;
    }
}
static void hook_accept(double *y_next, const double *abs_tol, void *params)
{
    Sys *s = (Sys*)params;
    (void)abs_tol;
    s->naccept++;
    if ( s->plant == 1 ) { y_next[0] = 42.0; s->plant = 2; }
}
static void hook_report(double h, double t, const double *y, void *params)
{
    Sys *s = (Sys*)params;
    (void)y;
    if ( s->nreport < MAXA ) { s->rep_h[s->nreport] = h; s->rep_t[s->nreport] = t; }
    s->nreport++;
}
static const Ros2Hooks hooks = { hook_accept, hook_report, 0 };

static Sys *new_sys(int kind)
{
    Sys *s = (Sys*)calloc(1, sizeof(Sys));
    s->kind = kind;
    s->n = ( kind == LINEAR2 ) ? 2 : ( kind == ROBERTSON ) ? 3 : 1;
    return s;
}

/* ========================================================================================
 * 1. One step of a linear scalar equation
 * ======================================================================================== */
static void test_step(void)
{
    static const double zs[] = { -1.0e-3, -0.1, -1.0, -10.0, -1.0e3, -1.0e6, -1.0e8, 0.3 };
    /* gamma as the method has it: 1 + 1/sqrt(2) written with fifteen digits (the constant of KPP).
     * The last digit matters to a very stiff component: the z^2 term of the stability function
     * vanishes only for the exact value, and with this one it is 4e-15 z^2. */
    const double g = ROS2_GAMMA, y0 = 1.3;
    Sys *s = new_sys(SCALAR);
    LinearSolver ls;
    Dense *d = Dense_Create(&ls, 1);
    int i;
    double worst = 0.0;

    for ( i=0;i<(int)(sizeof(zs)/sizeof(zs[0]));++i ) {
        const double h = 0.25, lam = zs[i]/h, z = zs[i];
        /* the method in its textbook form: (1 - gamma h J) k1 = f(y0), (1 - gamma h J) k2 = f(y0 + h k1) - 2 k1,
         * y1 = y0 + 3/2 h k1 + 1/2 h k2, and the embedded first-order result y0 + h k1 */
        const double k1 = lam*y0/(1.0 - g*z), k2 = (lam*(y0 + h*k1) - 2.0*k1)/(1.0 - g*z);
        const double want = y0 + 1.5*h*k1 + 0.5*h*k2, want_err = want - (y0 + h*k1);
        const double R = (1.0 + (1.0 - 2.0*g)*z + (g*g - 2.0*g + 0.5)*z*z)/((1.0 - g*z)*(1.0 - g*z));
        double y = y0, y1 = 0.0, err = 0.0;
        s->lambda = lam;
        ros2_step(sys_f, sys_jac, 0.0, &y, h, 1, &y1, &err, &ls, s);
        /* (for a stiff z the result is what is left of terms of the size of y0 that cancel, so it
         * is compared on that scale: its last digits are round-off in either form) */
        CHECK(fabs(y1 - want) <= 1e-12*fabs(want) + 1e-13*fabs(y0), "one step, z = %g: %.17g, the two stages written out give %.17g", z, y1, want);
        CHECK(fabs(err - want_err) <= 1e-12*(fabs(want) + fabs(y0)), "one step, z = %g: the error estimate is %.17g, the difference to the first-order result %.17g", z, err, want_err);
        CHECK(fabs(y1 - R*y0) <= 1e-12*fabs(R*y0) + 1e-13*fabs(y0), "one step, z = %g: y1/y0 = %.12e, the stability function gives %.12e", z, y1/y0, R);
        CHECK(y == y0, "one step changed the state it started from");
        if ( fabs(y1 - want) > worst*fabs(y0) ) worst = fabs(y1 - want)/fabs(y0);
    }
    CHECK(fabs(g - (1.0 + 1.0/sqrt(2.0))) < 1e-13 && fabs(g*g - 2.0*g + 0.5) < 1e-13,
          "gamma is %.17g, not 1 + 1/sqrt(2): the method is then not the L-stable ROS2 (the z^2 term of its stability function is %.3e)", g, g*g - 2.0*g + 0.5);
    {   /* a very stiff component is damped to nothing (the method is L-stable), and stays positive */
        double y = y0, y1 = 0.0, err = 0.0;
        s->lambda = -1.0e12;
        ros2_step(sys_f, sys_jac, 0.0, &y, 1.0, 1, &y1, &err, &ls, s);
        CHECK(y1 > 0.0 && y1 < 1.0e-11*y0, "one step with z = -1e12 leaves %.3e of the start value", y1/y0);
    }
    printf("test_ros2: 1. one step of y' = lambda y, z = h lambda from -1e8 to 0.3: the two stages, the result and the error estimate "
           "of the method written out within %.1e of the start value; its stability function, with gamma = 1 + 1/sqrt(2) to 13 digits; z = -1e12 damped to nothing\n", worst);
    (void)d;
    ls.release(&ls); free(s);
}

/* ========================================================================================
 * 2. The order
 * ======================================================================================== */
static double fixed_steps(int kind, int nstep, double T)
{
    Sys *s = new_sys(kind);
    LinearSolver ls;
    double y[NMAX], y1[NMAX], err[NMAX], e = 0.0;
    int i, k;
    Dense_Create(&ls, s->n);
    if ( kind == LINEAR2 ) { y[0] = 2.0; y[1] = 0.0; } else y[0] = 1.0;       /* LINEAR2: P (1, 1) */
    for ( i=0;i<nstep;++i ) {
        ros2_step(sys_f, sys_jac, i*T/nstep, y, T/nstep, s->n, y1, err, &ls, s);
        for ( k=0;k<s->n;++k ) y[k] = y1[k];
    }
    if ( kind == LINEAR2 ) { e = fmax(fabs(y[0] - (exp(-T) + exp(-1000.0*T))), fabs(y[1] - (exp(-T) - exp(-1000.0*T)))); }
    else                   { e = fabs(y[0] - 1.0/(1.0 + T)); }
    ls.release(&ls); free(s);
    return e;
}
static void test_order(void)
{
    const double a1 = fixed_steps(LINEAR2, 100, 1.0), a2 = fixed_steps(LINEAR2, 200, 1.0), a3 = fixed_steps(LINEAR2, 400, 1.0);
    const double b1 = fixed_steps(SQUARE, 50, 1.0),  b2 = fixed_steps(SQUARE, 100, 1.0),  b3 = fixed_steps(SQUARE, 200, 1.0);
    CHECK(a1/a2 > 3.6 && a1/a2 < 4.4 && a2/a3 > 3.8 && a2/a3 < 4.2, "stiff linear system: the errors of 100, 200, 400 steps are %.3e %.3e %.3e (ratios %.2f %.2f, second order gives 4)", a1, a2, a3, a1/a2, a2/a3);
    CHECK(b1/b2 > 3.6 && b1/b2 < 4.4 && b2/b3 > 3.8 && b2/b3 < 4.2, "y' = -y^2: the errors of 50, 100, 200 steps are %.3e %.3e %.3e (ratios %.2f %.2f, second order gives 4)", b1, b2, b3, b1/b2, b2/b3);
    CHECK(a3 < 1e-5 && b3 < 5e-5, "the errors with the smallest steps are %.3e and %.3e", a3, b3);
    printf("test_ros2: 2. the order: halving a fixed step divides the error by %.2f and %.2f (a stiff linear system with eigenvalues -1 and "
           "-1000, to %.1e) and by %.2f and %.2f (y' = -y^2, to %.1e)\n", a1/a2, a2/a3, a3, b1/b2, b2/b3, b3);
}

/* ========================================================================================
 * 3. The matrix and the solver
 * ======================================================================================== */
static Sys *bad_sys; static LinearSolver bad_ls;
static void step_with_failing_factor(void)
{
    double y[2] = { 2.0, 0.0 }, y1[2], err[2];
    ((Dense*)bad_ls.impl)->fail_factor = 1;
    ros2_step(sys_f, sys_jac, 0.0, y, 0.01, 2, y1, err, &bad_ls, bad_sys);
}
static void test_solver_use(void)
{
    Sys *s = new_sys(LINEAR2);
    LinearSolver ls;
    Dense *d = Dense_Create(&ls, 2);
    double y[2] = { 2.0, 0.0 }, y1[2], err[2], t = 0.0, tol[2] = { 1e-8, 1e-8 };
    const double g = 1.70710678118655;
    int i, rc, nf0, nj0, nfac0, nsol0;

    rc = ros2_prepare(sys_jac, 0.0, y, &ls, s);
    CHECK(rc == 0 && d->nanalyse == 1 && d->nfactor == 0 && d->nsolve == 0 && s->njac == 1 && s->nf == 0,
          "ros2_prepare: %d analyses, %d factorisations, %d solves, %d Jacobians, %d right-hand sides (1 0 0 1 0 expected)", d->nanalyse, d->nfactor, d->nsolve, s->njac, s->nf);
    for ( i=0;i<4;++i )
        CHECK(close_rel(d->a_analysed[i], ( i == 0 || i == 3 ? 1.0/(g*1.0e-7) : 0.0 ) - A2[i], 1e-14), "the matrix of the analysis, entry %d: %.17g, I/(gamma 1e-7) - J gives %.17g",
              i, d->a_analysed[i], ( i == 0 || i == 3 ? 1.0/(g*1.0e-7) : 0.0 ) - A2[i]);
    d->analyse_code = 7;
    CHECK(ros2_prepare(sys_jac, 0.0, y, &ls, s) == 7, "ros2_prepare must hand back the solver's error code");
    d->analyse_code = 0;

    nf0 = s->nf; nj0 = s->njac; nfac0 = d->nfactor; nsol0 = d->nsolve;
    ros2_step(sys_f, sys_jac, 0.0, y, 0.0125, 2, y1, err, &ls, s);
    CHECK(s->nf - nf0 == 2 && s->njac - nj0 == 1 && d->nfactor - nfac0 == 1 && d->nsolve - nsol0 == 2 && d->nanalyse == 2,
          "one step: %d right-hand sides, %d Jacobians, %d factorisations, %d solves (2 1 1 2 expected), %d analyses in all (2 expected)",
          s->nf - nf0, s->njac - nj0, d->nfactor - nfac0, d->nsolve - nsol0, d->nanalyse);
    for ( i=0;i<4;++i )
        CHECK(close_rel(d->a_factored[i], ( i == 0 || i == 3 ? 1.0/(g*0.0125) : 0.0 ) - A2[i], 1e-14), "the matrix of a step of 0.0125, entry %d: %.17g, I/(gamma h) - J gives %.17g",
              i, d->a_factored[i], ( i == 0 || i == 3 ? 1.0/(g*0.0125) : 0.0 ) - A2[i]);
    /* the integrator analyses nothing itself */
    ros2_integrate(sys_f, sys_jac, y, &t, 0.5, 1e-3, 1e-12, 1.0, tol, 1e-6, 2, &ls, NULL, s);
    CHECK(d->nanalyse == 2, "the integrator ran the solver's analysis (%d in all)", d->nanalyse);
    CHECK(d->nsolve - nsol0 == 2*(d->nfactor - nfac0) && s->njac - nj0 == d->nfactor - nfac0 && s->nf - nf0 == 2*(s->njac - nj0),
          "over an integration: %d Jacobians, %d factorisations, %d solves, %d right-hand sides", s->njac - nj0, d->nfactor - nfac0, d->nsolve - nsol0, s->nf - nf0);
    CHECK(fabs(y[0] - (exp(-0.5) + exp(-500.0))) < 1e-4 && fabs(y[1] - (exp(-0.5) - exp(-500.0))) < 1e-4 && t == 0.5, "the stiff linear system to t = 0.5 without hooks: %.8f %.8f at t = %.17g", y[0], y[1], t);

    /* a solver that reports an error stops the step (the model aborts there, as it did) */
    bad_sys = new_sys(LINEAR2);
    Dense_Create(&bad_ls, 2);
    rc = run_child(step_with_failing_factor);
    CHECK(rc == -1000 - SIGABRT, "a step whose factorisation fails must abort; the child ended with %d (%d is an abort)", rc, -1000 - SIGABRT);
    printf("test_ros2: 3. the matrix handed to the analysis and to a factorisation = I/(gamma h) - J; one analysis by ros2_prepare, none by the "
           "integrator; per step two right-hand sides, one Jacobian, one factorisation, two solves; a failing factorisation aborts\n");
    bad_ls.release(&bad_ls); free(bad_sys);
    ls.release(&ls); free(s);
}

/* ========================================================================================
 * 4. The step control, attempt by attempt
 * ======================================================================================== */
typedef struct { int accepted, rejected, forced, three_in_a_row, no_growth, cut, min_kept, second_mild; } Counts;

static void replay(int kind, const double *y_init, double t0, double t_end, double h_init, double Hmin, double Hmax,
                   double atol, double rtol, const char *what, Counts *total)
{
    Sys *s = new_sys(kind);
    LinearSolver ls, ls2;
    double y[NMAX], abs_tol[NMAX], yn[NMAX], err[NMAX], t = t0;
    const int n = s->n;
    int i, k, rej_last = 0, rej_more = 0, run = 0;
    double h = h_init, tt = t0, ycur[NMAX], sum_h = 0.0;
    Counts c = {0, 0, 0, 0, 0, 0, 0, 0};

    Dense_Create(&ls, n); Dense_Create(&ls2, n);
    for ( k=0;k<n;++k ) { y[k] = y_init[k]; ycur[k] = y_init[k]; abs_tol[k] = atol; }
    s->recording = 1;
    ros2_integrate(sys_f, sys_jac, y, &t, t_end, h_init, Hmin, Hmax, abs_tol, rtol, n, &ls, &hooks, s);
    s->recording = 0;

    /* every attempt again: the same step taken here, its error norm, and what the rule of
     * headers/ros2.h does with it */
    for ( i=0;i<s->nattempt;++i ) {
        double err_norm = 0.0, fac, hnew;
        int ok = 1;
        if ( tt + h > t_end ) { h = t_end - tt; c.cut++; }
        CHECK(s->at_t[i] == tt, "%s: attempt %d starts at t = %.17g, the rule gives %.17g", what, i, s->at_t[i], tt);
        CHECK(close_rel(s->at_dt[i], h, 1e-9) || fabs(s->at_dt[i] - h) <= 4.0*DBL_EPSILON*fabs(tt + h), "%s: attempt %d at t = %g tries a step of %.17g, the rule gives %.17g", what, i, tt, s->at_dt[i], h);
        for ( k=0;k<n;++k ) if ( s->at_y[i][k] != ycur[k] ) ok = 0;
        CHECK(ok, "%s: attempt %d does not start from the state the rule gives", what, i);
        if ( nfail > 20 ) break;
        ros2_step(sys_f, sys_jac, tt, ycur, h, n, yn, err, &ls2, s);
        for ( k=0;k<n;++k ) { const double scale = abs_tol[k] + rtol*fmax(fabs(ycur[k]), fabs(yn[k])); err_norm += (err[k]/scale)*(err[k]/scale); }
        err_norm = sqrt(err_norm/n);
        fac = 0.9*pow(1.0/err_norm, 1.0/3.0);
        fac = fmax(0.1, fmin(fac, 10.0));
        hnew = fac*h;
        if ( err_norm < 1.0 ) {                                 /* accepted */
            c.accepted++; sum_h += h;
            tt += h;
            for ( k=0;k<n;++k ) ycur[k] = yn[k];
            if ( hnew < Hmin ) c.min_kept++;
            hnew = fmax(Hmin, fmin(hnew, Hmax));
            if ( rej_last ) { if ( hnew > h ) c.no_growth++; hnew = fmin(hnew, h); }
            rej_last = 0; rej_more = 0; run = 0;
            h = hnew;
        } else if ( h < Hmin ) {                                /* too small already: taken all the same */
            c.forced++; sum_h += h;
            tt += h;
            for ( k=0;k<n;++k ) ycur[k] = yn[k];
            rej_last = 0; rej_more = 0; run = 0;
            h = Hmin;
        } else {                                                /* rejected */
            c.rejected++; run++;
            if ( run == 2 && fac > 0.1 ) c.second_mild++;       /* a second rejection whose own factor is not the tenth */
            if ( rej_more ) { hnew = h*0.1; c.three_in_a_row++; }
            rej_more = rej_last;
            rej_last = 1;
            h = hnew;
        }
    }
    CHECK(tt >= t_end && t == tt, "%s: the attempts end at t = %.17g by the rule, the integrator hands back %.17g, the end time is %.17g", what, tt, t, t_end);
    CHECK(fabs(t - t_end) <= 4.0*DBL_EPSILON*fabs(t_end), "%s: the integrator ends at %.17g, not on the end time %.17g", what, t, t_end);
    for ( k=0;k<n;++k ) CHECK(y[k] == ycur[k], "%s: the state handed back differs from the attempts replayed (%.17g, %.17g)", what, y[k], ycur[k]);
    CHECK(fabs(sum_h - (t_end - t0)) <= 1e-9*(t_end - t0), "%s: the steps taken add up to %.12g, the interval is %.12g", what, sum_h, t_end - t0);
    /* the hooks: accept at every step taken, report at the accepted ones, with their sizes and times */
    CHECK(s->naccept == c.accepted + c.forced && s->nreport == c.accepted, "%s: %d calls of the accept hook and %d of the report hook for %d accepted and %d forced steps",
          what, s->naccept, s->nreport, c.accepted, c.forced);
    {
        double trep = t0;
        int r = 0, bad = 0;
        for ( i=0;i<s->nreport && i<MAXA;++i ) { if ( !( s->rep_t[i] > trep && s->rep_h[i] > 0.0 && s->rep_h[i] <= Hmax*(1.0 + 1e-12) ) ) bad = 1; trep = s->rep_t[i]; ++r; }
        CHECK(!bad && ( c.forced > 0 || fabs(trep - t_end) <= 4.0*DBL_EPSILON*fabs(t_end) ), "%s: the reported steps do not advance to the end time (%d reports, the last at %.17g)", what, r, trep);
    }
    printf("test_ros2: 4. step control, %s: %d steps tried: %d accepted, %d rejected (%d times a tenth after three in a row, %d second "
           "rejections with a factor of their own), %d forced below the minimum step, %d times growth held back after a rejection, %d times "
           "the minimum step kept, %d cut to the end time; every one as the rule says\n",
           what, s->nattempt, c.accepted, c.rejected, c.three_in_a_row, c.second_mild, c.forced, c.no_growth, c.min_kept, c.cut);
    total->accepted += c.accepted; total->rejected += c.rejected; total->forced += c.forced;
    total->three_in_a_row += c.three_in_a_row; total->no_growth += c.no_growth; total->cut += c.cut;
    total->min_kept += c.min_kept; total->second_mild += c.second_mild;
    ls.release(&ls); ls2.release(&ls2); free(s);
}
static void test_control(void)
{
    static const double rob0[3] = { 1.0, 0.0, 0.0 }, one[1] = { 1.0 }, zero[1] = { 0.0 };
    Counts total = {0, 0, 0, 0, 0, 0, 0, 0};
    replay(ROBERTSON, rob0, 0.0, 40.0, 10.0, 1e-14, 1e6, 1e-12, 1e-6, "Robertson's problem from a first step of 10", &total);
    replay(FORCED, zero, 0.0, 3.0, 0.2, 1e-14, 0.25, 1e-10, 1e-7, "a forcing that jumps at t = 1, steps of at most 0.25", &total);
    replay(ROBERTSON, rob0, 0.0, 1.0, 1e-2, 1e-2, 1e6, 1e-12, 1e-8, "Robertson's problem with a minimum step of 0.01", &total);
    replay(SQUARE, one, 0.0, 2.0, 1e-4, 1e-14, 0.3, 1e-10, 1e-6, "y' = -y^2, steps of at most 0.3", &total);
    replay(FORCED, zero, 0.0, 3.0, 0.2, 1e-14, 0.25, 1e-3, 1e-2, "the jumping forcing at a loose tolerance", &total);
    replay(FORCED, zero, 0.0, 3.0, 0.2, 1e-3, 0.25, 1e-10, 1e-7, "the jumping forcing with a minimum step of 0.001", &total);
    CHECK(total.rejected > 10 && total.three_in_a_row > 0 && total.forced > 0 && total.no_growth > 0 && total.cut > 0 && total.min_kept > 0 && total.second_mild > 0,
          "the six problems do not exercise every branch of the step control: %d rejected, %d three in a row, %d second rejections with their own "
          "factor, %d forced, %d growth held back, %d minimum kept, %d cut",
          total.rejected, total.three_in_a_row, total.second_mild, total.forced, total.no_growth, total.min_kept, total.cut);
}

/* ========================================================================================
 * 5. The hooks
 * ======================================================================================== */
static void test_hooks(void)
{
    Sys *s = new_sys(SCALAR);
    LinearSolver ls;
    double y[1] = { 1.0 }, t = 0.0, tol[1] = { 1e-10 };
    static const Ros2Hooks only_report = { NULL, hook_report, 0 };
    Dense_Create(&ls, 1);
    /* what the accept hook changes is the state: it plants 42 at the first step taken, and with
     * lambda = 0 nothing changes it afterwards */
    s->lambda = 0.0; s->plant = 1; s->recording = 1;
    ros2_integrate(sys_f, sys_jac, y, &t, 1.0, 0.1, 1e-12, 0.5, tol, 1e-6, 1, &ls, &hooks, s);
    CHECK(y[0] == 42.0 && s->nattempt > 1 && s->at_y[0][0] == 1.0 && s->at_y[1][0] == 42.0, "the accept hook's change did not become the state: %g at the end, %g at the second step", y[0], s->at_y[1][0]);
    /* a hook left out is not called, and without hooks the result is the same */
    {
        Sys *a = new_sys(SQUARE), *b = new_sys(SQUARE);
        double ya[1] = { 1.0 }, yb[1] = { 1.0 }, ta = 0.0, tb = 0.0;
        ros2_integrate(sys_f, sys_jac, ya, &ta, 1.0, 0.01, 1e-12, 0.5, tol, 1e-6, 1, &ls, &only_report, a);
        ros2_integrate(sys_f, sys_jac, yb, &tb, 1.0, 0.01, 1e-12, 0.5, tol, 1e-6, 1, &ls, NULL, b);
        CHECK(a->naccept == 0 && a->nreport > 0 && b->naccept == 0 && b->nreport == 0, "hooks called that were not given: %d %d %d %d", a->naccept, a->nreport, b->naccept, b->nreport);
        CHECK(ya[0] == yb[0] && ta == tb && fabs(ya[0] - 0.5) < 1e-5, "with and without the report hook: %.17g and %.17g", ya[0], yb[0]);
        free(a); free(b);
    }
    printf("test_ros2: 5. the hooks: what the accept hook changes is the state; a hook that is not given is not called; the result does not "
           "depend on the report hook\n");
    ls.release(&ls); free(s);
}

/* ========================================================================================
 * 6. Robertson's problem
 * ======================================================================================== */
static double robertson(double rtol, double *sum_err, int *nstep)
{
    /* the reference solution at t = 40 (Hairer & Wanner, Solving Ordinary Differential Equations II) */
    static const double ref[3] = { 0.7158270687193947, 9.185534764557853e-06, 0.2841637457451476 };
    Sys *s = new_sys(ROBERTSON);
    LinearSolver ls;
    double y[3] = { 1.0, 0.0, 0.0 }, t = 0.0, tol[3] = { 1e-14, 1e-14, 1e-14 }, e = 0.0;
    int k;
    Dense_Create(&ls, 3);
    ros2_integrate(sys_f, sys_jac, y, &t, 40.0, 1e-6, 1e-14, 1e6, tol, rtol, 3, &ls, &hooks, s);
    for ( k=0;k<3;++k ) if ( fabs(y[k] - ref[k])/ref[k] > e ) e = fabs(y[k] - ref[k])/ref[k];
    *sum_err = fabs(y[0] + y[1] + y[2] - 1.0);
    *nstep = s->nreport;
    ls.release(&ls); free(s);
    return e;
}
static void test_robertson(void)
{
    double s1, s2, e1, e2;
    int n1, n2;
    e1 = robertson(1e-4, &s1, &n1);
    e2 = robertson(1e-6, &s2, &n2);
    CHECK(e1 < 2e-3 && e2 < 1e-4 && e2 < e1, "Robertson's problem at t = 40: relative errors %.2e (tolerance 1e-4) and %.2e (1e-6)", e1, e2);
    CHECK(s1 < 1e-13 && s2 < 1e-13, "Robertson's problem: the sum of the three species drifts by %.1e and %.1e", s1, s2);
    CHECK(n2 > n1, "a tighter tolerance must take more steps: %d and %d", n1, n2);
    printf("test_ros2: 6. Robertson's problem to t = 40: within %.1e of the reference solution at a tolerance of 1e-4 (%d steps) and %.1e at "
           "1e-6 (%d steps); the sum of the three species kept to %.0e\n", e1, n1, e2, n2, fmax(s1, s2));
}

int main(void)
{
    test_step();
    test_order();
    test_solver_use();
    test_control();
    test_hooks();
    test_robertson();
    printf("test_ros2: %d checks\n", ncheck);
    if ( nfail ) { printf("test_ros2: %d checks FAILED\n", nfail); return 1; }
    printf("test_ros2: all checks passed\n");
    return 0;
}
