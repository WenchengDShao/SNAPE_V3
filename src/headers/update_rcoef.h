#ifndef UPDATE_RCOEF_H
#define UPDATE_RCOEF_H

#include "structs_integ.h"

/* Base rate coefficients for one level (two-body Arrhenius k, three-body k0) into rate_coefs. */
void Update_RCOEF(
        double  *A0_2B, double   *B0_2B, double   *C0_2B,
        double  *A0_3B, double   *B0_3B, double   *C0_3B,
        double  temperature,
        double  *rate_coefs
);

/* Apply the special reactions (input/special_reactions.txt) in file order to one level's
 * k_coef row, which must hold the base coefficients on entry. */
void Update_RCOEF_Special(
        const double  *Ainf_3B,
        const double  *Binf_3B,
        const double  *Cinf_3B,
        double  temperature,
        const double  *conc_var,
        const double  *conc_fix,
        double  *k_coef,
        const SpecialReactions *sp
);

/* The photolysis rate coefficients: Radiation_Update of radiation.h (Update_RCOEF_Photo until 2026-11-17). */

#endif /* UPDATE_RCOEF_H */
