#ifndef SNAPE_JACOBIAN_LAYOUT_H
#define SNAPE_JACOBIAN_LAYOUT_H

#include "Parameters.h"
#include "network_generated.h"

/* The layout of the column-wide Jacobian, stated ONCE (docs/adr/0019, 2026-11-18; until then the
 * arithmetic below was written out in deriv_jacob.c, in cloud.c's settling term and in the cloud
 * test). The matrix is in CSR form, rows then columns ascending. Row r = k*NVAR + m (level k,
 * species m) holds, in this order:
 *     the entry for column (k-1, m)                        if k > 0
 *     the level's chemistry entries, i.e. row m of the generated per-level pattern
 *         (gen_asub_lev[gen_xa_lev[m] .. gen_xa_lev[m+1]) shifted by k*NVAR)
 *     the entry for column (k+1, m)                        if k < NLEVEL-1
 * xa is the row-pointer array Column_Pattern builds (deriv_jacob.h); a slot is a position in the
 * value array. Whoever writes into the matrix (chem_jac, Cloud_Settling_Jac) or reads it (a
 * test) finds a slot with these four functions and with nothing else. */

/* first chemistry slot of row (k, m): slot s of the generated per-level row m is at
 * Jac_Slot_Chem(xa, k, m) + (s - gen_xa_lev[m]) */
static inline int Jac_Slot_Chem( const int *xa, int k, int m )  { return xa[k*NVAR + m] + (k > 0); }

/* the diagonal slot of row (k, m) */
static inline int Jac_Slot_Diag( const int *xa, int k, int m )  { return xa[k*NVAR + m] + (k > 0) + (gen_diag_slot[m] - gen_xa_lev[m]); }

/* in row (k, m), the slot of column (k-1, m): the same species one level below (k > 0 only) */
static inline int Jac_Slot_Below( const int *xa, int k, int m ) { return xa[k*NVAR + m]; }

/* in row (k, m), the slot of column (k+1, m): the same species one level above (k < NLEVEL-1 only) */
static inline int Jac_Slot_Above( const int *xa, int k, int m ) { return xa[k*NVAR + m + 1] - 1; }

#endif /* SNAPE_JACOBIAN_LAYOUT_H */
