/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.
 * solver_pardiso.c : the model's linear solver, Intel MKL PARDISO
 *
 * The adapter of headers/linear_solver.h that the model runs on (docs/adr/0020). Every PARDISO
 * call of the model is in this file, with the arguments it had in main.c (initialisation,
 * symbolic factorisation, release) and in ros2_mkl.c (numeric factorisation, solves) until
 * 2026-11-18: the calls and their order are unchanged, so are the results.
 _._._._._._._._._._._._._._._._._._._._._.*/

#include <stdio.h>
#include <stdlib.h>
#include <stddef.h>  // for NULL

#include "mkl.h"
#include "mkl_pardiso.h"

#include "headers/solver_pardiso.h"

typedef struct
{
    // PARDISO parameters
    void    *pt[64];
    int     iparm[64];
    int     maxfct;
    int     mnum;
    int     ierr;
    int     mtype;  // Real non-symmetric matrix
    int     msglvl;
    int     nrhs;   // Number of right hand sides
} PardisoData;

/* Phase 1: Symbolic factorization, once. PARDISO reorders (METIS) and, for a non-symmetric
 * matrix, scales and matches by the values of the matrix it is handed here. */
static int pardiso_analyse( LinearSolver *s )
{
    PardisoData *p = (PardisoData*)s->impl;
    int phase = 11;
    int n = s->n;
    PARDISO(p->pt, &(p->maxfct), &(p->mnum), &(p->mtype), &phase,
        &n, s->A, s->xa, s->asub,
        NULL, &(p->nrhs), p->iparm, &(p->msglvl), NULL, NULL, &(p->ierr));
    if (p->ierr) {
        printf("Phase 1 error: %d\n", p->ierr);
    }
    return p->ierr;
}

/* Phase 2: Numerical factorization */
static int pardiso_factor( LinearSolver *s )
{
    PardisoData *p = (PardisoData*)s->impl;
    int phase = 22;
    int n = s->n;
    PARDISO(p->pt, &(p->maxfct), &(p->mnum), &(p->mtype), &phase,
            &n, s->A, s->xa, s->asub,
            NULL, &(p->nrhs), p->iparm, &(p->msglvl), NULL, NULL, &(p->ierr));
    if (p->ierr) {
        printf("Phase 2 error: %d\n", p->ierr);
    }
    return p->ierr;
}

/* Phase 3: solve the linear system using the factored form of the matrix (with iterative
 * refinement, which reads the matrix again) */
static int pardiso_solve( LinearSolver *s, double *rhs, double *x )
{
    PardisoData *p = (PardisoData*)s->impl;
    int phase = 33;
    int n = s->n;
    PARDISO(p->pt, &(p->maxfct), &(p->mnum), &(p->mtype), &phase,
            &n, s->A, s->xa, s->asub,
            NULL, &(p->nrhs), p->iparm, &(p->msglvl), rhs, x, &(p->ierr));
    if (p->ierr) {
        printf("Phase 3 error: %d\n", p->ierr);
    }
    return p->ierr;
}

/* Clean up PARDISO memory, and the solver's own */
static void pardiso_release( LinearSolver *s )
{
    PardisoData *p = (PardisoData*)s->impl;
    int phase = -1;
    int n = s->n;
    PARDISO(p->pt, &(p->maxfct), &(p->mnum), &(p->mtype), &phase,
            &n, NULL, s->xa, s->asub,
            NULL, &(p->nrhs), p->iparm, &(p->msglvl), NULL, NULL, &(p->ierr));
    free(s->J); s->J = NULL;
    free(s->A); s->A = NULL;
    free(p);    s->impl = NULL;
}

void Pardiso_Solver_Create( LinearSolver *s, int n, int nnz, const int *xa, const int *asub )
{
    PardisoData *p = (PardisoData*)malloc(sizeof(PardisoData));
    int i;

    s->n    = n;
    s->nnz  = nnz;
    s->xa   = xa;
    s->asub = asub;
    // Allocate memory for Jacobian-related matrices
    s->J    = (double*)malloc((size_t)nnz * sizeof(double));
    s->A    = (double*)malloc((size_t)nnz * sizeof(double));
    if ( p == NULL || s->J == NULL || s->A == NULL ) {
        fprintf(stderr, "\nFATAL: Pardiso_Solver_Create: out of memory\n");
        exit(EXIT_FAILURE);
    }
    s->impl    = p;
    s->analyse = pardiso_analyse;
    s->factor  = pardiso_factor;
    s->solve   = pardiso_solve;
    s->release = pardiso_release;

    p->nrhs    = 1; // TBD: not sure if this value can be changed in the future. --Shao 2025/05/03
    // PARDISO variables
    for (i = 0; i < 64; i++) {
        p->pt[i]    = NULL;
        p->iparm[i] = 0;
    }
    p->maxfct   = 1;
    p->mnum     = 1;
    p->ierr     = 0;
    p->mtype    = 11;   // Real non-symmetric matrix
    p->msglvl   = 0;    // control of printed message
    // Initialize PARDISO
    pardisoinit(p->pt, &(p->mtype), p->iparm);
    p->iparm[0]     = 1;    // No defaults
    p->iparm[1]     = 2;    // Fill-in reordering (METIS)
    //p->iparm[3]     = 1;    // Whether to parallel solve
    p->iparm[7]     = 2;    // Max iterative refinement steps
    //p->iparm[9]     = 8;    // Perturb pivots (improve stability)
    p->iparm[34]    = 1;    // Zero-based indexing
}
