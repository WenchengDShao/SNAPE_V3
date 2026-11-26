//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// The special-reactions table
// (Until 2026-11-18 this header also held ParamStruct, the bag of everything the integrator,
// the right-hand side and the Jacobian routine were handed. What it carried belongs to the
// column system, headers/deriv_jacob.h, and to the linear solver, headers/linear_solver.h; the
// callback types of the integrator are in headers/ros2.h.)
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#ifndef SNAPE_STRUCTS_INTEG_H
#define SNAPE_STRUCTS_INTEG_H

#include "Parameters.h"

/* Special reactions read from input/special_reactions.txt (forms: FORM_* in Parameters.h).
 * Rows are applied in file order by Update_RCOEF_Special, so a row may read a coefficient an
 * earlier row wrote. Reaction and species references are resolved to positions by name at load. */
typedef struct
{
    int     n;                      /* number of rows read */
    int     form[NSPECIAL_MAX];     /* FORM_LINDEMANN, FORM_REVERSE_EQ, ... */
    int     target[NSPECIAL_MAX];   /* reaction position whose k is rewritten */
    int     ref[NSPECIAL_MAX];      /* reaction position read by REVERSE_EQ/CUSTOM_CL2, else -1 */
    int     tb[NSPECIAL_MAX];       /* third-body species index (fixed species are >= NVAR), else -1 */
    double  a[NSPECIAL_MAX];        /* form parameter a (0 if the cell is empty) */
    double  b[NSPECIAL_MAX];        /* form parameter b (0 if the cell is empty) */
    double  c[NSPECIAL_MAX];        /* form parameter c (optional column 7; TROE, HET_NUCLEATION), 0 if absent */
    double  d[NSPECIAL_MAX];        /* form parameter d (optional column 8; TROE, HET_NUCLEATION), 0 if absent */
} SpecialReactions;

#endif /* SNAPE_STRUCTS_INTEG_H */
