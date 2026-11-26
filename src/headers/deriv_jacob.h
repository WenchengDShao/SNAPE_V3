#ifndef DERIV_JACOB_H
#define DERIV_JACOB_H

#include "Parameters.h"
#include "structs_integ.h"
#include "config.h"
#include "cloud.h"
#include "radiation.h"
#include "jacobian_layout.h"

/* The column system (src/deriv_jacob.c, docs/adr/0019; since 2026-11-18): the equations the model
 * integrates for the column, dy/dt = f(y), with y the number densities of the variable species
 * on the levels (y[level*NVAR + species]). f is the chemistry of every level, the cloud scheme's
 * exchange and settling, the vertical eddy diffusion, the boundary fluxes and the species pinned
 * at the bottom. Until that day main() built the parts by hand (the rate coefficients in a block
 * of its time loop, the transport coefficients inline) and passed them in a bag, ParamStruct, which is gone.
 *
 * FOR THE MODEL the system is one value and these calls:
 *     static ColumnSystem column;
 *     Column_Setup( &column, ... );                 once: all that the fixed profiles decide
 *     nsweep = Column_Refresh( &column, y );        the rate coefficients for the state y
 *     chem_f( t, y, ydot, &column );                the right-hand side
 *     chem_jac( t, y, J, &column );                 its Jacobian, in the layout of jacobian_layout.h
 *     Budget_Terms( t, y, &column, ... );           the right-hand side split by process
 *     Free_Column( &column );
 * THE RATE COEFFICIENTS ARE FROZEN BETWEEN TWO REFRESHES: chem_f and chem_jac use the ones of the
 * last Column_Refresh whatever y they are handed. That is how the model integrates (it refreshes
 * once per inner step, not per integrator step), and it is what makes chem_jac the Jacobian of
 * chem_f. A refresh is three steps in this order: the base coefficients, the special reactions
 * in file order on top of them (docs/adr/0001), and the radiation scheme's update, which writes
 * the photolysis coefficients (docs/adr/0016).
 *
 * The struct is visible so that main() can hold it statically and a test can read it; nothing
 * but the functions below writes a field. */
typedef struct
{
    /* the rate coefficients, [level*NREACT + reaction position] */
    double  *k_coef;                    /* of the last refresh: cm3 s-1 (two-body), cm6 s-1
                                           (three-body) or s-1 (photolysis) */
    double  *k_base;                    /* the base coefficients (two-body Arrhenius k, three-body
                                           k0) on the temperature profile; photolysis positions unused */
    double  *Ainf_3B, *Binf_3B, *Cinf_3B;   /* high-pressure limits of the three-body reactions (the
                                           fall-off forms of the special reactions read them) */
    SpecialReactions special;           /* the special reactions, in file order */
    double   temperature[NLEVEL];       /* K */
    Radiation *rad;                     /* the radiation scheme, updated at every refresh; NULL: none
                                           (the photolysis coefficients then stay as they are) */
    /* transport and boundaries */
    const double *conc_fix;             /* the fixed species of the state, [level*NFIX + species]
                                           (M among them); the caller's array, which must outlive
                                           the system and does not change */
    double   dz[NLEVEL];                /* layer thickness, cm */
    double   Phi_coef[NINTERF];         /* -Kzz M / dzi at the interfaces, cm-2 s-1: the flux through
                                           interface j is Phi_coef[j] (x[j] - x[j-1]) with x the
                                           mixing ratio; zero at the bottom and at the top */
    double   Phi_top[NVAR];             /* boundary fluxes, cm-2 s-1, positive upward */
    double   Phi_bottom[NVAR];
    int      ind_fix_bottom[NFIXBOTTOM+1];  /* the species pinned at the bottom level */
    const CloudScheme *cloud;           /* the cloud scheme (the caller's; never NULL) */
    /* the pattern of the Jacobian (jacobian_layout.h) */
    int      nnz;                       /* number of entries */
    int     *xa;                        /* row pointers, NLEVEL*NVAR + 1 */
    int     *asub;                      /* column indices, nnz */
} ColumnSystem;

/* Build the system: everything that depends only on what is fixed during a run. It takes what
 * it is made of and nothing more (not the run configuration): the Arrhenius parameters and the
 * special reactions as the network readers hand them over, the temperature profile, the
 * altitude grid and the eddy diffusion coefficient on its interfaces, the fixed species of the
 * state (for M), the boundary fluxes and the pinned species, the cloud scheme and the radiation
 * scheme (or NULL). The arrays are copied except conc_fix, the cloud scheme and the radiation
 * scheme, which are kept by address. */
void Column_Setup(
        ColumnSystem *col,
        double  *A0_2B, double *B0_2B, double *C0_2B,           /* NTWOBODY */
        double  *A0_3B, double *B0_3B, double *C0_3B,           /* NTHREEBODY */
        double  *Ainf_3B, double *Binf_3B, double *Cinf_3B,     /* NTHREEBODY */
        const SpecialReactions *special,
        const double *temperature,      /* NLEVEL, K */
        const double *altitude,         /* NLEVEL, cm */
        const double *alt_interf,       /* NINTERF, cm */
        const double *Kzz,              /* NINTERF, cm2 s-1 */
        const double *conc_fix,         /* NLEVEL*NFIX, cm-3 */
        const double *Phi_top,          /* NVAR */
        const double *Phi_bottom,       /* NVAR */
        const int    *ind_fix_bottom,   /* NFIXBOTTOM */
        const CloudScheme *cloud,
        Radiation *rad
);

/* Refresh: bring the rate coefficients to the state y. Returns the number of pairs of sweeps the
 * radiation scheme's diffuse field took to converge (0 without a radiation scheme). */
int  Column_Refresh( ColumnSystem *col, const double *y );

/* The right-hand side f(y) with the rate coefficients of the last refresh; params is the
 * ColumnSystem (the integrator's callback type). t is not used: the system is autonomous. */
void chem_f( double t, double *y, double *ydot, void *params );

/* The Jacobian df/dy at y with the rate coefficients of the last refresh, into J_data (nnz
 * values in the layout of jacobian_layout.h). Analytic except the liquid derivatives of cloud
 * Scheme 1 (finite differences, cloud.h) and the settling velocity, which is frozen. */
void chem_jac( double t, double *y, double *J_data, void *params );

/* The right-hand side at y split by process, for the `rates` diagnostic:
 *   rates[k*NREACT + r]   the rate of reaction r at level k, cm-3 s-1;
 *   chem[k*NVAR + m]      the net chemistry of species m;
 *   cloudt[k*NVAR + m]    the cloud scheme's exchange term (zero without a scheme);
 *   transport[k*NVAR + m] the rest of f: eddy diffusion, boundary fluxes, settling; at the bottom
 *                         level a pinned species gets the residual that keeps it fixed.
 * chem + cloudt + transport is f, zero at steady state. */
void Budget_Terms( double t, double *y, ColumnSystem *col,
                   double *rates, double *chem, double *cloudt, double *transport );

void Free_Column( ColumnSystem *col );

/* The pattern of the column-wide Jacobian alone (Column_Setup calls it; a test that needs only
 * the layout may): the generated per-level chemistry pattern tiled over the levels plus the two
 * vertical neighbours of every row. Allocates *xa (NLEVEL*NVAR + 1) and *asub (*nnz). */
void Column_Pattern( int *nnz, int **xa, int **asub );

#endif /* DERIV_JACOB_H */
