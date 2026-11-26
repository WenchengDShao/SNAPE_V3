/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.

* File Name : Update_RCOEF.c

* Creation Date : 18-10-2024

* Last Modified : Thu 21 Nov 2024 09:12:00 PM CET

* Created By :

* Purpose :

_._._._._._._._._._._._._._._._._._._._._.*/

#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/structs_integ.h"
#include "headers/network_generated.h"

/* The photolysis rate coefficients are the radiation scheme's (src/radiation.c, headers/radiation.h;
 * the routine Update_RCOEF_Photo of this file until 2026-11-17). This file keeps the base and the
 * special rate coefficients. */

//int GetSpcIndex( char spc_var_names[NVAR][MLSPCNM], char spc_fix_names[NFIX][MLSPCNM], char *spnm );

//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// Update rate coefficients of two-body and three-body reactions
//   Arguments :
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

// Base rate coefficients for one level: two-body Arrhenius k and three-body k0 (low-pressure
// limit), i.e. everything that follows directly from the A, B, C columns of the network file.
//   Arguments : the Arrhenius parameter arrays, the level temperature, and the level's
//               rate_coefs row (NREACT long) to fill; photolysis entries are left untouched.
// Special reactions (Lindemann fall-off, reverse rates from equilibrium constants, ...) are NOT
// applied here: Update_RCOEF_Special applies them, in file order, to a copy of this row every
// time the rate coefficients are refreshed (Column_Refresh in deriv_jacob.c).
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

void Update_RCOEF(
        double  *A0_2B,
        double  *B0_2B,
        double  *C0_2B,
        double  *A0_3B,
        double  *B0_3B,
        double  *C0_3B,
        double  temperature,
        double  *rate_coefs     /* k_coef_ini row for this level */
){
    int i;
    int istrt;

    /* First, two-body reaction coefficients */
    for ( i=0;i<NTWOBODY;++i ) {
        rate_coefs[i] = A0_2B[i] * pow(temperature,B0_2B[i]) * exp(-1.0*C0_2B[i]/temperature);
    }

    /* Second, three-body reaction coefficient k0. Where a kinf exists, the fall-off combination
     *      k = k0*kinf/(k0*[M]+kinf)
     * is a LINDEMANN row (or, times the broadening factor Fc^x, a TROE row) in
     * input/special_reactions.txt. NOTE the resulting coefficient is
     * THIRD-ORDER: the reaction rate is "k[A][B][M]", not "k[A][B]". */
    istrt = NTWOBODY; /* Starting index */
    for ( i=0;i<NTHREEBODY;++i ) {
        rate_coefs[istrt+i] = A0_3B[i] * pow(temperature,B0_3B[i]) * exp(-1.0*C0_3B[i]/temperature);
    }
}

//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// Special reactions: data-driven post-processing of one level's k_coef row, replacing the
// formerly hard-coded kinf_inds loop and the unrolled special block. The (form, target, ref,
// third body, a, b) rows come from input/special_reactions.txt (Read_Special_Reactions) and are
// applied IN ORDER, so a row may read a k that an earlier row wrote (e.g. PRESCALE_M before
// CUSTOM_CL2). On entry k_coef must hold the base coefficients (a fresh copy of k_coef_ini), so
// "k at target before this row" is the base value, e.g. the equilibrium constant for REVERSE_EQ.
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

void Update_RCOEF_Special(
        const double  *Ainf_3B,
        const double  *Binf_3B,
        const double  *Cinf_3B,
        double  temperature,
        const double  *conc_var,    /* this level's variable-species concentrations */
        const double  *conc_fix,    /* this level's fixed-species concentrations */
        double  *k_coef,        /* this level's k_coef row, updated in place */
        const SpecialReactions *sp
){
    int i, t, isp;
    double kt, kinf, tb;
    double conc_M = conc_fix[INDSPCM];

    for ( i=0;i<sp->n;++i ) {
        t  = sp->target[i];
        kt = k_coef[t];                 /* k at target BEFORE this row */
        switch ( sp->form[i] ) {
            case FORM_LINDEMANN:
                /* k = k0*kinf/(k0*[TB] + kinf),  kinf = Ainf*T^Binf*exp(-Cinf/T).
                 * Note that Ainf_3B[0] corresponds to reaction[NTWOBODY]. */
                kinf = Ainf_3B[t-NTWOBODY] * pow(temperature,Binf_3B[t-NTWOBODY]) *
                       exp(-1.0*Cinf_3B[t-NTWOBODY]/temperature);
                isp  = sp->tb[i];
                tb   = (isp < NVAR) ? conc_var[isp] : conc_fix[isp-NVAR];
                k_coef[t] = kt*kinf / ( kt*tb + kinf );
                break;
            case FORM_REVERSE_EQ:
                /* k = k[ref]/k[target]; k[target] currently holds the equilibrium constant. */
                k_coef[t] = k_coef[sp->ref[i]] / kt;
                break;
            case FORM_CUSTOM_CL2:
                /* k = a*(b/T + conc_M)*k[ref] */
                k_coef[t] = sp->a[i] * ( sp->b[i]/temperature + conc_M ) * k_coef[sp->ref[i]];
                break;
            case FORM_PRESCALE_M:
                /* k = k[target]/(a + b*conc_M) */
                k_coef[t] = kt / ( sp->a[i] + sp->b[i]*conc_M );
                break;
            case FORM_TROE: {
                /* k = k0*kinf/(k0*[TB] + kinf) * Fc^x,  x = 1/(1 + log10(k0*[TB]/kinf)^2),
                 * Fc = a*exp(-T/b) + c*exp(-T/d); a zero (empty) b or d makes its term constant,
                 * so JPL's Fc = 0.6 is a = 0.6 alone and Naidoo et al. (2005) for SO2 + O + M is
                 * 0.558 | 316 | 0.442 | 7442. Like LINDEMANN the result is the THIRD-order
                 * coefficient of "k[A][B][TB]". k0*[TB] = 0 gives x = 0 and Fc^0 = 1. */
                kinf = Ainf_3B[t-NTWOBODY] * pow(temperature,Binf_3B[t-NTWOBODY]) *
                       exp(-1.0*Cinf_3B[t-NTWOBODY]/temperature);
                isp  = sp->tb[i];
                tb   = (isp < NVAR) ? conc_var[isp] : conc_fix[isp-NVAR];
                {
                    const double kM  = kt*tb;
                    const double fc  = sp->a[i]*((sp->b[i] > 0.0) ? exp(-temperature/sp->b[i]) : 1.0)
                                     + sp->c[i]*((sp->d[i] > 0.0) ? exp(-temperature/sp->d[i]) : 1.0);
                    const double lg  = log10(kM/kinf);
                    const double xpo = 1.0/(1.0 + lg*lg);
                    k_coef[t] = kt*kinf/(kM + kinf) * pow(fc, xpo);
                }
                break;
            }
            case FORM_CO_OH_JW06: {
                /* CO + OH -> CO2 + H, Joshi & Wang (2006) eqs 21-30 as coded in the Venus PCM
                 * (LMD photochemistry_venus.F90, reaction e001, "joshi et al., 2006" block): the
                 * HOCO-forming channel k1a and the direct channel k1b in the fall-off regime, summed
                 * (the PCM counts both as CO2 + H), with the natural logarithm in F(x) (the PCM's
                 * reading of the paper's "log x"). k1a,0 of eq. 29 is per [He]; a*[TB] replaces
                 * [He] with a = the third body's efficiency relative to He (the PCM: 1.34 for N2
                 * times 2.5 for CO2 = 3.35, [TB] = M). The target's base coefficient is ignored. */
                const double T = temperature;
                isp = sp->tb[i];
                tb  = (isp < NVAR) ? conc_var[isp] : conc_fix[isp-NVAR];
                {
                    const double k1a0   = sp->a[i]*tb
                                        / ( 1.0/(3.62e-26*pow(T,-2.739)*exp(-20.0/T))
                                          + 1.0/(6.48e-33*pow(T, 0.140)*exp(-57.0/T)) );
                    const double k1b0   = 1.17e-19*pow(T, 2.053)*exp( 139.0/T)
                                        + 9.56e-12*pow(T,-0.664)*exp(-167.0/T);
                    const double k1ainf = 1.52e-17*pow(T, 1.858)*exp(  28.8/T)
                                        + 4.78e-8 *pow(T,-1.851)*exp(-318.0/T);
                    const double x  = k1a0/(k1ainf - k1b0);
                    const double y  = k1b0/(k1ainf - k1b0);
                    const double fc = 0.628*exp(-1223.0/T) + (1.0 - 0.628)*exp(-39.0/T) + exp(-T/255.0);
                    const double lx = log(x);
                    const double fx = pow(fc, 1.0/(1.0 + lx*lx));
                    const double k1a = k1a0*((1.0 + y)/(1.0 + x))*fx;
                    const double k1b = k1b0*(1.0/(1.0 + x))*fx;
                    k_coef[t] = k1a + k1b;
                }
                break;
            }
            case FORM_HET_NUCLEATION: {
                /* Heterogeneous uptake of the first reactant (a vapour) by the second (a
                 * prescribed particle population, a fixed species that is also the product):
                 * the transition-regime rate per particle of Zhang et al. (2012), Appendix B,
                 * equations A1-A3 (Dahneke 1983), k = 4 pi Rp Ds (1 + Kn) / (1 + 2 Kn (1 + Kn) / alpha)
                 * in cm3 s-1, with the hard-sphere binary diffusivity of the vapour in the third
                 * body, Ds = beta / [TB], beta = 3 / (4 pi (ds + dg)^2) sqrt(2 pi k T (ms + mg) / (ms mg)),
                 * the mean free path lambda = 2 Ds / v, v = sqrt(8 k T / (pi ms)), and
                 * Kn = lambda / Rp. a = Rp (cm), b = alpha, c = ms (amu), d = mg (amu); the
                 * molecular diameters are HET_DIAM each (the paper's 3 Angstrom). The target's
                 * base coefficient is ignored. A vanishing third-body density gives the
                 * free-molecular limit alpha pi Rp^2 v. */
                const double T  = temperature;
                const double Rp = sp->a[i], alpha = sp->b[i];
                const double ms = sp->c[i]*AMU_G, mg = sp->d[i]*AMU_G;
                const double kB = KBOLTZMANN*1.0e7;                  /* erg K-1 */
                const double dsum = 2.0*HET_DIAM;
                isp = sp->tb[i];
                tb  = (isp < NVAR) ? conc_var[isp] : conc_fix[isp-NVAR];
                {
                    const double vbar = sqrt(8.0*kB*T/(PI*ms));
                    if ( !(tb > 0.0) ) {
                        k_coef[t] = alpha*PI*Rp*Rp*vbar;
                    } else {
                        const double beta = 3.0/(4.0*PI*dsum*dsum) * sqrt(2.0*PI*kB*T*(ms + mg)/(ms*mg));
                        const double Ds   = beta/tb;
                        const double Kn   = 2.0*Ds/(vbar*Rp);
                        k_coef[t] = 4.0*PI*Rp*Ds*(1.0 + Kn)/(1.0 + 2.0*Kn*(1.0 + Kn)/alpha);
                    }
                }
                break;
            }
            default:
                printf("\nERROR: Update_RCOEF_Special: unknown form %d\n", sp->form[i]);
                abort();
        }
    }
}
