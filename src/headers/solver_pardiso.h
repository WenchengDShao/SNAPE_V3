#ifndef SNAPE_SOLVER_PARDISO_H
#define SNAPE_SOLVER_PARDISO_H

#include "linear_solver.h"

/* The model's linear solver: Intel MKL PARDISO for a real non-symmetric matrix (docs/adr/0020).
 * The whole life of PARDISO is in solver_pardiso.c, the only source that includes MKL: its
 * initialisation and parameters (Create), the symbolic factorisation (analyse, phase 11, once),
 * the numeric factorisation (factor, phase 22), the solves (solve, phase 33) and the release of
 * its memory (release, phase -1). The parameters are those main() set until 2026-11-18: METIS
 * reordering, two steps of iterative refinement, 0-based indexing, PARDISO's defaults for the
 * rest (among them scaling and matching for a non-symmetric matrix, which read the VALUES of
 * the matrix handed to the analysis: the matrix of that one call matters to every later result). */
void Pardiso_Solver_Create( LinearSolver *s, int n, int nnz, const int *xa, const int *asub );

#endif /* SNAPE_SOLVER_PARDISO_H */
