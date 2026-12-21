/* -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.
 * cloud.c : cloud schemes (see headers/cloud.h, docs/adr/0004 and docs/adr/0005)
 *
 * The condensible pairs are compiled in from the reaction network's condensation block
 * (gen_cond_gas/gen_cond_liq and the Jacobian slots gen_cond_slot_lg/_gq/_qq in
 * network_generated.h); the SVP curve of each vapour is read from the file named by [cloud] svp:
 * '|'-delimited rows "species | form | a | b | c | d | e | f", blank lines and '#' comments
 * ignored. The temperature profile is fixed, so everything that depends on it alone (the pure
 * saturation number densities, and for Scheme 1 the viscosity and the solution tables at each
 * level's temperature and density) is evaluated once here.
 *
 * Scheme 0 is the pair of per-level functions S0_Rhs_Level/S0_Jac_Level, applied to every pair
 * under scheme = 0 and to the relaxation pairs ([cloud] relaxation_species, docs/adr/0010)
 * under scheme = 1; Cloud_Pair_Scheme says which pair gets which term. UNDER scheme = none
 * THERE IS NO CLOUD EXCHANGE AT ALL: no pair gets a term and the relaxation species list is not
 * used (the user's decision of 2026-11-13, docs/adr/0010 amended; until then the terms of this
 * file would have applied the list under 'none' while deriv_jacob.c never called them). The SVP
 * curves of either shipped file, in any of the forms, serve Scheme 0 (make test). Scheme 1 is the droplet
 * condensation of Dai et al. (2022, JGR Planets 127, e2021JE007060; docs/adr/0005): equations
 * 3-13 and 17-18 of the paper (A4-A5 for the rate coefficients) with the constants of its
 * Table 1 except the droplet density and surface tension, which since 2026-11-04 follow the
 * droplet composition and temperature (Cloud_Droplet_Density, Cloud_Droplet_Surface_Tension:
 * the parameterizations of the Venus PCM, Stolzenbach et al. 2023 Tables A.6 and A.7, i.e.
 * Vehkamaki et al. 2002 and 2003; the comment at those functions), in S1_Droplet, S1_Droplets,
 * S1_Rc_factor and S1_Term (since 2026-11-17 the droplets of a level are one value, Droplets in
 * cloud.h, computed in one place: docs/adr/0017). The first implementation (2026-10-14) was
 * the kernel of the 3-D model OASIS (oasis_vchem_v4.2/src/physics/storm/storm_vcld.h,
 * storm_vcld_functions.h) transcribed verbatim; its departures from the paper were removed on
 * 2026-10-15: the surface tension is 71.11 erg cm-2 for both species (OASIS: 72.4 and 72), the
 * molecular diameters 4.4e-8 and 2.65e-8 cm (4.3e-8 and 2.6e-8), the molecular masses M/Na
 * (1.67e-24 M), the water mass in the droplet volume 18 (19), the Kulmala & Laaksonen pressure
 * converted from atm to bar in input/svp_dai2022.txt (used as bar), the droplet diameter the
 * cube root of the condensed and the nucleus volumes, equation 6 (the sum of the two radii),
 * the rate coefficient of either species built on that diameter (on a radius inferred from
 * that species' own liquid, or on the bare nucleus when it has none), no Na k / R rounding
 * factor, and no regime switches at a liquid VMR of 1e-13, which the paper does not have (they
 * had already been replaced by their continuous limits, see docs/cloud-scheme-1-log.md, step 4).
 * One departure from the paper is kept on purpose (decided 2026-10-15, docs/adr/0005): the
 * molar ratio m = q_H2O_l / q_H2SO4_l in the rate coefficients is floored at 0.03 and capped
 * at 99999, OASIS's and Dai's code's values for pure acid and pure water, applied everywhere
 * (OASIS applies them only below its 1e-13 threshold). The paper's unbounded m makes the
 * rate coefficient of a species vanish with its mass fraction in the droplet (equations 9-10
 * convert the diameter growth of equation 2 into molecules at the droplet's composition), so
 * a species absent from a droplet could never start condensing on it until transport brought
 * a trace; the floor and cap give it a minimum uptake instead (0.55 % of the diffusion flux
 * for water on dry acid, 5.4e-5 for acid on pure water).
 * Where the paper is silent, OASIS's conventions are kept: without any liquid the equilibrium
 * pressures are the pure-liquid ones and the rate coefficients use m = 0.118 (Dai's initial
 * ratio); the composition is clamped to the range of the solution tables (x1 from 1e-8 to 1);
 * a negative transient liquid counts as zero in the droplet (the guard restores it). The
 * departures the implicit integration needs: the term is evaluated at the ODE state instead of
 * being sub-cycled, the exhaustion guard of Scheme 0 replaces the explicit per-step limiters,
 * the settling velocity has no Courant clamp (there is no explicit step to protect). All of
 * it is called from chem_f/chem_jac in deriv_jacob.c, whatever the scheme (no gate there since
 * 2026-11-17: Cloud_Rhs_Level and Cloud_Jac_Level return at once under scheme = none).
 *
 * The ice pair (2026-11-05, docs/adr/0011, docs/h2o-ice-log.md; the comment in cloud.h): a
 * second condensation line of the water vapour, [ H2O -> H2O_s ], found by name
 * (Cloud_Find_Ice, a step of Read_Cloud), gets the ice term (Cloud_Ice_Term, Ice_Rhs_Level/Ice_Jac_Level) when it is
 * named in relaxation_species by its condensed species (under scheme = 1) or under scheme = 0,
 * never under scheme = none: the deposition of
 * the vapour onto ice by saturation adjustment on the ice curve, gated by the droplets'
 * equilibrium water pressure, and the freezing/melting exchange between the droplet water and
 * the ice across the droplet liquidus, kc (n_eq - n_sat,ice). The equilibrium pressure is
 * Scheme 1's n_eq at the level's droplet composition (the droplets' n_eq[1]) where Scheme 1 has
 * droplets, the pure-water SVP of the svp file otherwise; its derivatives with respect to the
 * two liquids are one-sided finite differences like Scheme 1's own (Ice_dNeq).
 _._._._._._._._._._._._._._._._._._._._._.*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/structs_integ.h"
#include "headers/config.h"
#include "headers/utils.h"
#include "headers/cloud.h"
#include "headers/text_input.h"
#include "headers/jacobian_layout.h"
#include "headers/network_generated.h"

_Static_assert(GEN_NCLDRCT == NCLDRCT,
               "network_generated.h was built for a different number of condensation pairs than Parameters.h; run `make generate`");

/* ============================================================================================
 * SVP curves
 * ============================================================================================ */

static const char *svp_form_names[] = { "LOG10_POLY", "LN_POLY", "LN_KL", "LN_TPOLY" };
#define NSVP_FORMS ((int)(sizeof(svp_form_names)/sizeof(svp_form_names[0])))

double SVP_ln_bar( int form, const double *c, double T )
{
    switch ( form ) {
    case SVP_FORM_LOG10_POLY:
        return log(10.0) * (c[0] + c[1]/(T + c[2]) + c[3]/(T*T) + c[4]/(T*T*T) + c[5]/(T*T*T*T));
    case SVP_FORM_LN_POLY:
        return c[0] + c[1]/T + c[2]/(T*T) + c[3]/(T*T*T) + c[4]/(T*T*T*T) + c[5]/(T*T*T*T*T);
    case SVP_FORM_LN_KL:
        /* OASIS lnP1_s with a = 16.259, b = 10156, c = 0.38, d = 905, e = 360, same operation order */
        return c[0] - c[1] / c[4] + c[1] * (-1.0 / T + 1.0 / c[4] + c[2] / (c[3] - c[4]) * (1.0 + log(c[4] / T) - c[4] / T));
    case SVP_FORM_LN_TPOLY:
        /* Murphy & Koop (2005) ice: ln p = a + b/T + c ln T + d T (e = f = 0 there) */
        return c[0] + c[1]/T + c[2]*log(T) + c[3]*T + c[4]/(T*T) + c[5]*T*T;
    default:
        return NAN;
    }
}

double SVP_bar( int form, const double *c, double T )
{
    if ( form == SVP_FORM_LOG10_POLY )
        return pow(10.0, c[0] + c[1]/(T + c[2]) + c[3]/(T*T) + c[4]/(T*T*T) + c[5]/(T*T*T*T));
    return exp(SVP_ln_bar(form, c, T));
}

double SVP_numden( int form, const double *c, double T )
{
    /* p [bar] * 1e5 Pa/bar / (kB [J/K] * T) gives m-3; * 1e-6 gives cm-3 */
    return SVP_bar(form, c, T) * 1.0e5 / (KBOLTZMANN * T) * 1.0e-6;
}

static char *trim_cell( char *s )
{
    while ( *s==' ' || *s=='\t' || *s=='\n' || *s=='\r' ) ++s;
    size_t n = strlen(s);
    while ( n > 0 && (s[n-1]==' ' || s[n-1]=='\t' || s[n-1]=='\n' || s[n-1]=='\r') ) s[--n] = '\0';
    return s;
}

/* Slot s of the per-level pattern must lie in row 'row' and address column 'col'. */
static void check_slot( int s, int row, int col, const char *what )
{
    if ( s < gen_xa_lev[row] || s >= gen_xa_lev[row+1] || gen_asub_lev[s] != col ) {
        printf("\nFATAL: network_generated.h: %s slot %d does not address (row %d, column %d); "
               "the header is stale or hand-edited, run `make generate`\n", what, s, row, col);
        exit(EXIT_FAILURE);
    }
}

static void Cloud_Init_Pairs( const int *ind_fix_bottom, CloudScheme *cl )
{
    int p, j, i;
    cl->npair = NCLDRCT;
    for ( p=0;p<NCLDRCT;++p ) {            /* all pairs first: the cross slots below need every liquid */
        cl->gas[p] = gen_cond_gas[p];
        cl->liq[p] = gen_cond_liq[p];
        cl->gas_pinned[p] = 0;
        for ( i=0;i<NFIXBOTTOM;++i ) if ( ind_fix_bottom[i] == cl->gas[p] ) cl->gas_pinned[p] = 1;
    }
    for ( p=0;p<NCLDRCT;++p ) {
        cl->slot_gg[p] = gen_diag_slot[cl->gas[p]];
        cl->slot_ll[p] = gen_diag_slot[cl->liq[p]];
        cl->slot_lg[p] = gen_cond_slot_lg[p];
        check_slot(cl->slot_gg[p], cl->gas[p], cl->gas[p], "gen_diag_slot");
        check_slot(cl->slot_ll[p], cl->liq[p], cl->liq[p], "gen_diag_slot");
        check_slot(cl->slot_lg[p], cl->liq[p], cl->gas[p], "gen_cond_slot_lg");
        for ( j=0;j<NCLDRCT;++j ) {
            cl->slot_gq[p][j] = gen_cond_slot_gq[p*NCLDRCT + j];
            cl->slot_qq[p][j] = gen_cond_slot_qq[p*NCLDRCT + j];
            check_slot(cl->slot_gq[p][j], cl->gas[p], cl->liq[j], "gen_cond_slot_gq");
            check_slot(cl->slot_qq[p][j], cl->liq[p], cl->liq[j], "gen_cond_slot_qq");
        }
        cl->slot_gl[p] = cl->slot_gq[p][p];
        if ( cl->slot_qq[p][p] != cl->slot_ll[p] ) {
            printf("\nFATAL: network_generated.h: gen_cond_slot_qq[%d][%d] = %d is not the diagonal slot %d; run `make generate`\n",
                   p, p, cl->slot_qq[p][p], cl->slot_ll[p]);
            exit(EXIT_FAILURE);
        }
    }
    cl->p_acid = cl->p_water = -1;
    cl->p_ice = cl->p_h2o = -1;
    cl->nsed = 0;
    for ( p=0;p<NCLDRCT_ALLOC;++p ) cl->relax[p] = 0;
    cl->nrelax = 0;
}

/* The pair a name of the svp file or of relaxation_species stands for: the condensed species
 * of a line names that line; a vapour's name names its line, or, where the vapour has two (the
 * water with its liquid and its ice line, after Cloud_Find_Ice), its line that is not the ice
 * line (so the shipped 'H2O' rows and tokens keep meaning the droplet water, and the ice line
 * is named 'H2O_s'); -1 if none or ambiguous. */
static int Cloud_Pair_Named( const CloudScheme *cl, char spc_var_names[NVAR][MLSPCNM], const char *name )
{
    int p, found = -1, ngas = 0, pgas = -1;
    for ( p=0;p<cl->npair;++p ) {
        if ( strcmp(spc_var_names[cl->liq[p]], name) == 0 ) found = p;
        if ( strcmp(spc_var_names[cl->gas[p]], name) == 0 && p != cl->p_ice ) { ngas++; pgas = p; }
    }
    if ( found < 0 && ngas == 1 ) found = pgas;
    return found;
}

static void Cloud_Print_Lines( const CloudScheme *cl, char spc_var_names[NVAR][MLSPCNM] )
{
    int p;
    for ( p=0;p<cl->npair;++p ) printf("%s%s -> %s", p ? ", " : " ", spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]]);
    if ( cl->npair == 0 ) printf(" none");
}

static void Cloud_Find_Ice( char spc_var_names[NVAR][MLSPCNM], CloudScheme *cl )
{
    int p;
    cl->p_ice = cl->p_h2o = -1;
    for ( p=0;p<cl->npair;++p ) {
        if ( strcmp(spc_var_names[cl->gas[p]], "H2O") != 0 ) continue;
        if ( strcmp(spc_var_names[cl->liq[p]], "H2O_s") == 0 ) cl->p_ice = p;
        else cl->p_h2o = p;
    }
    if ( cl->p_ice >= 0 && cl->p_h2o < 0 ) {
        printf("\nFATAL: the ice line '[ H2O -> H2O_s ]' needs the liquid water line '[ H2O -> <liquid> ]' in the network "
               "(the droplet liquidus exchange is between the droplet water and the ice); the lines are:");
        Cloud_Print_Lines(cl, spc_var_names);
        printf("\n");
        exit(EXIT_FAILURE);
    }
}

static void Cloud_Set_Relaxation( const char *list, char spc_var_names[NVAR][MLSPCNM], CloudScheme *cl )
{
    char buf[CFG_PATH_MAX];
    char *tok;
    int p, ntok = 0, none = 0;
    for ( p=0;p<cl->npair;++p ) cl->relax[p] = 0;
    cl->nrelax = 0;
    snprintf(buf, sizeof(buf), "%s", list);
    for ( tok = strtok(buf, ", \t"); tok != NULL; tok = strtok(NULL, ", \t") ) {
        ntok++;
        if ( strcmp(tok, "none") == 0 ) { none = 1; continue; }
        const int found = Cloud_Pair_Named(cl, spc_var_names, tok);
        if ( found < 0 ) {
            printf("\nFATAL: [cloud] relaxation_species = '%s': '%s' is neither the vapour of a condensation line "
                   "'[ gas -> liquid ]' of the network nor the condensed species of one (the ice line of a vapour is named "
                   "by its condensed species, e.g. H2O_s); the lines are:", list, tok);
            Cloud_Print_Lines(cl, spc_var_names);
            printf("\n");
            exit(EXIT_FAILURE);
        }
        if ( cl->relax[found] ) {
            printf("\nFATAL: [cloud] relaxation_species = '%s': the line '%s -> %s' is listed twice ('%s')\n",
                   list, spc_var_names[cl->gas[found]], spc_var_names[cl->liq[found]], tok);
            exit(EXIT_FAILURE);
        }
        cl->relax[found] = 1;
        cl->nrelax++;
    }
    if ( ntok == 0 || (none && (ntok > 1 || cl->nrelax > 0)) ) {
        printf("\nFATAL: [cloud] relaxation_species = '%s': must be 'none' or a list of condensible species\n", list);
        exit(EXIT_FAILURE);
    }
}

int Cloud_Pair_Scheme( const CloudScheme *cl, int p )
{
    /* scheme = none: no cloud exchange at all, whatever relaxation_species lists */
    if ( cl->scheme == CLOUD_SCHEME_NONE ) return CLOUD_SCHEME_NONE;
    if ( p == cl->p_ice ) return ( cl->relax[p] || cl->scheme == 0 ) ? CLOUD_SCHEME_ICE : CLOUD_SCHEME_NONE;
    if ( cl->relax[p] || cl->scheme == 0 ) return 0;
    if ( cl->scheme == 1 && (p == cl->p_acid || p == cl->p_water) ) return 1;
    return CLOUD_SCHEME_NONE;
}

static void Cloud_Read_SVP( const char *fname, const char *network_name,
                            char spc_var_names[NVAR][MLSPCNM],
                            const double *temperature, CloudScheme *cl )
{
    int     p, i, l;
    int     seen[NCLDRCT_ALLOC];

    for ( p=0;p<NCLDRCT;++p ) seen[p] = 0;

    FILE *fp = fopen(fname, "r");
    if ( fp == NULL ) { printf("\nFATAL: cannot open %s\n", fname); exit(EXIT_FAILURE); }
    char line[1024];
    int  lineno = 0;
    while ( fgets(line, sizeof(line), fp) != NULL ) {
        lineno++;
        char *s = line;
        while ( *s==' ' || *s=='\t' ) ++s;
        if ( *s=='\0' || *s=='\n' || *s=='\r' || *s=='#' ) continue;

        /* Split on '|' preserving empty cells: species | form | a | b | c | d | e | f */
        char *fields[2+NSVP_COEF];
        int   nf = 0;
        fields[nf++] = s;
        for ( char *q=s; *q && nf<2+NSVP_COEF; ++q ) {
            if ( *q=='|' ) { *q='\0'; fields[nf++] = q+1; }
        }
        if ( nf < 2+NSVP_COEF ) {
            printf("\nFATAL: %s line %d: expected 'species | form | a | b | c | d | e | f' (%d of %d columns)\n",
                   fname, lineno, nf, 2+NSVP_COEF);
            exit(EXIT_FAILURE);
        }
        for ( i=0;i<2+NSVP_COEF;++i ) fields[i] = trim_cell(fields[i]);

        /* Species: the vapour of a single condensation pair or the condensed species of one
         * (the ice row of the water is 'H2O_s'), and listed once. */
        int pair = Cloud_Pair_Named(cl, spc_var_names, fields[0]);
        if ( pair < 0 ) {
            printf("\nFATAL: %s line %d: '%s' is not a condensible species (neither the vapour of a condensation line of %s "
                   "nor the condensed species of one; the ice row of a vapour is named by its condensed species, e.g. H2O_s; "
                   "the lines are:", fname, lineno, fields[0], network_name);
            Cloud_Print_Lines(cl, spc_var_names);
            printf(")\n");
            exit(EXIT_FAILURE);
        }
        if ( seen[pair] ) {
            printf("\nFATAL: %s line %d: second SVP row for '%s' (first on line %d)\n",
                   fname, lineno, fields[0], seen[pair]);
            exit(EXIT_FAILURE);
        }
        seen[pair] = lineno;

        /* Form */
        int form = -1;
        for ( i=0;i<NSVP_FORMS;++i ) if ( strcmp(fields[1], svp_form_names[i]) == 0 ) form = i;
        if ( form < 0 ) {
            printf("\nFATAL: %s line %d: unknown SVP form '%s' (known: ", fname, lineno, fields[1]);
            for ( i=0;i<NSVP_FORMS;++i ) printf("%s%s", i ? ", " : "", svp_form_names[i]);
            printf(")\n");
            exit(EXIT_FAILURE);
        }
        cl->form[pair] = form;

        /* Six coefficients, each a complete number */
        for ( i=0;i<NSVP_COEF;++i ) {
            char *end;
            const char *cell = fields[2+i];
            double v = strtod(cell, &end);
            if ( *cell == '\0' || *end != '\0' ) {
                printf("\nFATAL: %s line %d: coefficient %c = '%s' is not a number (all six, a..f, are required)\n",
                       fname, lineno, 'a'+i, cell);
                exit(EXIT_FAILURE);
            }
            cl->coef[pair][i] = v;
        }
    }
    fclose(fp);

    for ( p=0;p<NCLDRCT;++p ) {
        if ( !seen[p] ) {
            printf("\nFATAL: %s: no SVP row for the condensation line '[ %s -> %s ]' of %s (a row named '%s' or '%s')\n",
                   fname, spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]], network_name,
                   spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]]);
            exit(EXIT_FAILURE);
        }
    }

    /* Saturation number densities on the (fixed) temperature profile. */
    for ( l=0;l<NLEVEL;++l ) {
        for ( p=0;p<NCLDRCT;++p ) {
            double n = SVP_numden(cl->form[p], cl->coef[p], temperature[l]);
            if ( !isfinite(n) || n < 0.0 ) {
                printf("\nFATAL: %s: SVP of %s is not finite at level %d (T = %g K): %g cm-3\n",
                       fname, spc_var_names[cl->gas[p]], l, temperature[l], n);
                exit(EXIT_FAILURE);
            }
            cl->nsat[l][p] = n;
        }
    }
}

/* ============================================================================================
 * Scheme 1: constants (Dai et al. 2022, Table 1) and helpers (interpolation and viscosity table from OASIS)
 * ============================================================================================ */

/* Constants of Dai et al. (2022), Table 1, cgs. The Boltzmann constant is the exact value (the
 * paper prints 1.381e-16); the Avogadro constant and the viscosity table are OASIS's values,
 * which the paper does not print (it cites Fenghour et al. 1998 for the viscosity). The droplet
 * density rho_p = 1.8 g cm-3 and the surface tension 71.11 erg cm-2 of that table were replaced
 * on 2026-11-04 by the functions of the composition and temperature below. */
#define S1_PI        3.14159265358979323846   /* M_PI */
#define S1_M_CO2     44.0                     /* g mol-1, M_atm */
#define S1_M_H2SO4   98.0                     /* M_1 */
#define S1_M_H2O     18.0                     /* M_2 */
#define S1_R_GAS     8.314E7                  /* g cm2 s-2 mol-1 K-1 */
#define S1_NA        6.02E23                  /* mol-1 */
#define S1_ALPHA     1.0                      /* accommodation coefficient */
#define S1_KB        1.380649E-16             /* g cm2 s-2 K-1 */
#define S1_G_VENUS   8.7E2                    /* cm s-2 */
#define S1_R_S       4E-7                     /* cm, nucleus radius r_s (4e-3 um) */
#define S1_m_H2O     (S1_M_H2O / S1_NA)       /* g, molecular masses M_i / Na (equation 3) */
#define S1_m_H2SO4   (S1_M_H2SO4 / S1_NA)
#define S1_d_CO2     3.3E-8                   /* cm, molecular diameters d_atm, d_2, d_1 (equation 4) */
#define S1_d_H2O     2.65E-8
#define S1_d_H2SO4   4.4E-8
#define S1_M_RATIO_NO_LIQUID 0.118            /* m for the rate coefficients without any liquid (OASIS, Dai's code) */
#define S1_M_RATIO_MIN       0.03             /* floor and cap on m: OASIS's and Dai's pure-acid and pure-water values, */
#define S1_M_RATIO_MAX       99999.0          /* a departure from the paper kept on purpose (the file comment) */

/* Droplet density and surface tension of the H2SO4-H2O solution as functions of its acid mass
 * fraction w and temperature T (2026-11-04, docs/adr/0005 amended, docs/cloud-scheme-1-droplet-
 * properties-log.md): they replace Dai's constants rho_p = 1.8 g cm-3 and sigma = 71.11 erg cm-2
 * (Myhre et al. 1998 at 80 wt% and 273 K, "assumed constant" in the paper) everywhere they
 * stood, the droplet diameter (equation 6), the Kelvin factor (equation 11) and the Stokes
 * velocity (equation 17), at the actual droplet composition (S1_Composition: the clamped mole
 * fraction the solution tables see, pure acid without any liquid). The parameterizations are
 * the ones the Venus PCM uses (Stolzenbach et al. 2023, Icarus 395, 115447, Tables A.6 and A.7):
 *   density      rho(w, T) = a(w) + b(w) T + c(w) T^2   [g cm-3]        Vehkamaki et al. 2002, eq. 10
 *                (polynomials of degree 6 in w, fitted to the National Research Council 1928 and
 *                Myhre et al. 1998 data, 220-373 K)
 *   surface      sigma(w, T) = a(w) + T b(w)            [J m-2]         Vehkamaki et al. 2002, eq. 9
 *   tension      (degree 5 in w; data 233-323 K)                        for T < 305 K
 *                sigma(x, T) = (a(x) + b(x) T1) T1^1.256, T1 = 1 - T/Tc(x),
 *                Tc(x) = 647.15 (1-x)^2 + 900 x^2 + 3156.186 x (1-x)    Vehkamaki et al. 2003, eq. 9
 *                (x = the acid MOLE fraction; the same data refitted with sigma -> 0 at the
 *                pseudo-critical temperature of the mixture)            for T >= 305 K
 * The 305 K seam is Table A.6's; the two fits agree there within 0.7 % for 50-90 wt% and 1.5 %
 * at pure acid. Two coefficients printed in those tables are misprints of the originals, which
 * are used: Table A.6, the w^4 term of b(w), -7.37386e-3 for -9.37386e-3 (as printed the
 * surface tension would be four times water's); Table A.7, the w^6 term of c(w), 2.58739e-4
 * for 2.58139e-4 (3 % on pure acid). The 2013 correction to Vehkamaki 2002 concerns only its
 * nucleation-rate equation (15). T is capped at S1_T_PROPS_MAX = 400 K, the PCM's upper limit:
 * the 2003 form has no value for water-rich droplets above 647 K (T1 < 0) and the density fit
 * none worth having at 733 K (0.22 g cm-3 for water), and the term is evaluated down to the
 * surface because the nuclei profile is held at its 40 km value below its table; no droplet
 * exists there. No cap at the low end (the lowest level with nuclei is 156 K, 14 K below the
 * PCM's range; the fits are linear or quadratic in T there and the PCM itself extrapolates
 * them 60 K below the data). The fits give 1.83 g cm-3 and 69 erg cm-2 at 85 wt% and 250 K,
 * 1.75 g cm-3 and 71.3 erg cm-2 at 80 wt% and 273 K (Dai's point), 52 erg cm-2 for pure acid
 * at 250 K (so the Kelvin factor of the acid on a bare nucleus drops from 2.5 to 1.9). */
#define S1_T_PROPS_MAX   400.0   /* K, the temperature cap of the property fits (Stolzenbach 2023 Table A.6) */
#define S1_SIGMA_T_SEAM  305.0   /* K, Vehkamaki 2002 below, Vehkamaki 2003 from here (Table A.6) */
static const double S1_RHO_A[7]   = { 0.7681724,   2.1847140,   7.163002,  -44.31447,    88.75606,   -75.73729,    23.43228   };
static const double S1_RHO_B[7]   = { 1.808225E-3, -9.294656E-3, -0.03742148, 0.2565321, -0.5362872,  0.4857736,  -0.1629592  };
static const double S1_RHO_C[7]   = { -3.478524E-6, 1.335867E-5, 5.195706E-5, -3.717636E-4, 7.990811E-4, -7.458060E-4, 2.58139E-4 };
static const double S1_SIG02_A[6] = { 0.11864,    -0.11651,     0.76852,    -2.40909,     2.95434,    -1.25852    };
static const double S1_SIG02_B[6] = { -0.00015709, 0.00040102, -0.00239950, 0.007611235, -0.00937386, 0.00389722 };
static const double S1_SIG03_A[6] = { 0.2358,     -0.529,       4.073,     -12.6707,     15.3552,    -6.3138     };
static const double S1_SIG03_B[6] = { -0.14738,    0.6253,     -5.4808,     17.2366,    -21.0487,     8.719      };

static double S1_Poly( const double *c, int n, double x )
{
    double y = c[n-1];
    int i;
    for ( i=n-2;i>=0;--i ) y = y * x + c[i];
    return y;
}

double Cloud_Droplet_Density( double w_acid, double T )
{
    if ( T > S1_T_PROPS_MAX ) T = S1_T_PROPS_MAX;
    return S1_Poly(S1_RHO_A, 7, w_acid) + S1_Poly(S1_RHO_B, 7, w_acid) * T + S1_Poly(S1_RHO_C, 7, w_acid) * T * T;
}

double Cloud_Droplet_Surface_Tension( double w_acid, double T )
{
    if ( T > S1_T_PROPS_MAX ) T = S1_T_PROPS_MAX;
    if ( T < S1_SIGMA_T_SEAM )
        return 1.0E3 * (S1_Poly(S1_SIG02_A, 6, w_acid) + T * S1_Poly(S1_SIG02_B, 6, w_acid));   /* J m-2 -> erg cm-2 */
    const double x  = (w_acid / S1_M_H2SO4) / (w_acid / S1_M_H2SO4 + (1.0 - w_acid) / S1_M_H2O);   /* mole fraction */
    const double Tc = 647.15 * (1.0 - x) * (1.0 - x) + 900.0 * x * x + 3156.186 * x * (1.0 - x);
    const double T1 = 1.0 - T / Tc;
    return 1.0E3 * (S1_Poly(S1_SIG03_A, 6, x) + S1_Poly(S1_SIG03_B, 6, x) * T1) * pow(T1, 1.256);
}

/* CO2 dynamic viscosity (g cm-1 s-1) against T (K), hard-coded as in OASIS genesis_vcld_input.h */
static const double S1_ETA_T[CLOUD_NETA] = {200, 220, 240, 260, 280, 300, 320, 340, 360, 380, 400, 420, 440, 460, 480};
static const double S1_ETA[CLOUD_NETA]   = {1.006E-4, 1.106E-4, 1.207E-4, 1.306E-4, 1.405E-4, 1.502E-4, 1.598E-4, 1.693E-4,
                                            1.787E-4, 1.879E-4, 1.970E-4, 2.059E-4, 2.147E-4, 2.233E-4, 2.318E-4};

/* Piecewise-linear interpolation with linear extrapolation at both ends (OASIS lSpline, ported
 * unchanged apart from const). x[n] increasing; X[N] increasing; Y[N] filled. */
static void lSpline( int n, const double x[], const double y[], int N, const double X[], double Y[] )
{
    int i, j;
    double xn, yn;
    j = 0;
    xn = X[j];
    for(i=0;i<n-1;i++){
        while(xn<x[i+1]){
            yn=(y[i+1]-y[i])*(xn-x[i])/(double)(x[i+1]-x[i])+y[i];
            Y[j]=yn;
            j++;
            if(j == N) {
                break;
            } else {
                xn = X[j];
            }
        }
        if(j == N) {
            break;
        }
    }
    if(j<N) {
        for (i=j; i<N; i++) {
            xn = X[i];
            yn = (y[n-1]-y[n-2])*(xn-x[n-2])/(double)(x[n-1]-x[n-2])+y[n-2];
            Y[i] = yn;
        }
    }
}

static int find_var_species( char spc_var_names[NVAR][MLSPCNM], const char *name )
{
    int i;
    for ( i=0;i<NVAR;++i ) if ( strcmp(spc_var_names[i], name) == 0 ) return i;
    return -1;
}

/* The numeric tables (the nuclei profile, the solution tables) are read by Read_Numeric_Rows of
 * text_input.c, which was this file's read_numeric_rows until 2026-11-18 (docs/adr/0018). */

static void Cloud_Read_CCN( const char *fname, const double *altitude, double *ccn )
{
    enum { MAXROWS = 4096 };
    static double rows[MAXROWS*2];
    double alt_particle[MAXROWS], particle_read[MAXROWS], particle_read_log[MAXROWS];
    double alt_km[NLEVEL], n_p_log[NLEVEL];
    int i, n_ccn;

    n_ccn = Read_Numeric_Rows(fname, 2, MAXROWS, rows, "altitude[km] number_density[cm-3]");
    if ( n_ccn < 2 ) {
        printf("\nFATAL: %s has %d rows; the nuclei profile needs at least 2\n", fname, n_ccn);
        exit(EXIT_FAILURE);
    }
    for ( i=0;i<n_ccn;++i ) { alt_particle[i] = rows[2*i]; particle_read[i] = rows[2*i+1]; }
    for ( i=0;i<n_ccn;++i ) {
        if ( i > 0 && alt_particle[i] <= alt_particle[i-1] ) {
            printf("\nFATAL: %s: altitudes not strictly increasing at row %d (%g km after %g km)\n",
                   fname, i+1, alt_particle[i], alt_particle[i-1]);
            exit(EXIT_FAILURE);
        }
        if ( !(particle_read[i] > 0.0) || !isfinite(particle_read[i]) ) {
            printf("\nFATAL: %s: row %d has a non-positive number density %g (the profile is log-interpolated)\n",
                   fname, i+1, particle_read[i]);
            exit(EXIT_FAILURE);
        }
    }
    /* Log-space interpolation onto the level centres; held at the first row below the table
     * (sub-cloud evaporation and settling stay active) and zero above it (OASIS). */
    for ( i=0;i<NLEVEL;++i ) alt_km[i] = altitude[i] / 1.0E5;
    for ( i=0;i<n_ccn;++i )  particle_read_log[i] = log(particle_read[i]);
    lSpline(n_ccn, alt_particle, particle_read_log, NLEVEL, alt_km, n_p_log);
    for ( i=0;i<NLEVEL;++i ) {
        if      ( alt_km[i] < alt_particle[0] )       ccn[i] = particle_read[0];
        else if ( alt_km[i] > alt_particle[n_ccn-1] ) ccn[i] = 0.0;
        else                                          ccn[i] = exp(n_p_log[i]);
    }
}

static void Cloud_Read_Solution( const char *dir, CloudScheme *cl )
{
    static const char *names[CLOUD_NZT] = { "200K", "250K", "298K", "350K" };
    static const double T_of[CLOUD_NZT] = { 200.0, 250.0, 298.0, 350.0 };
    static double data[CLOUD_NZT][CLOUD_NZX][4];
    char path[CFG_PATH_MAX + 16];
    int  i, j, n;

    for ( j=0;j<CLOUD_NZT;++j ) {
        snprintf(path, sizeof(path), "%s/%s.txt", dir, names[j]);
        n = Read_Numeric_Rows(path, 4, CLOUD_NZX, &data[j][0][0], "Zeleznik (1991) table: x1, -mu0/RT, -mu1/RT, -mu2/RT");
        if ( n != CLOUD_NZX ) {
            printf("\nFATAL: %s has %d rows; the solution table needs exactly %d (x1 = 0, 0.02, ..., 1)\n",
                   path, n, CLOUD_NZX);
            exit(EXIT_FAILURE);
        }
    }
    /* Composition grid from the 350 K file (OASIS), checked against the other three. */
    for ( i=0;i<CLOUD_NZX;++i ) {
        cl->zx1[i] = data[CLOUD_NZT-1][i][0];
        for ( j=0;j<CLOUD_NZT;++j ) {
            if ( data[j][i][0] != cl->zx1[i] ) {
                printf("\nFATAL: %s/%s.txt row %d: x1 = %g differs from the 350K table (%g)\n",
                       dir, names[j], i+1, data[j][i][0], cl->zx1[i]);
                exit(EXIT_FAILURE);
            }
            cl->zdu_acid[j][i]  = data[j][i][2] - data[j][CLOUD_NZX-1][2];
            cl->zdu_water[j][i] = data[j][i][3] - data[j][0][3];
        }
    }
    cl->zx1[0] = 1E-8;
    for ( i=1;i<CLOUD_NZX;++i ) {
        if ( !(cl->zx1[i] > cl->zx1[i-1]) ) {
            printf("\nFATAL: %s: x1 not strictly increasing at row %d (%g after %g)\n", dir, i+1, cl->zx1[i], cl->zx1[i-1]);
            exit(EXIT_FAILURE);
        }
    }
    for ( j=0;j<CLOUD_NZT;++j ) cl->zT[j] = T_of[j];
}

/* Scheme 1's set-up, after the relaxation marks, the ice pair and the curves (it reads all
 * three, which is why the order is Read_Cloud's to keep): the acid and water pairs and the
 * settling constituents by species name, and the per-level tables from the profiles the
 * scheme holds. */
static void Cloud_Scheme1_Setup( char spc_var_names[NVAR][MLSPCNM], CloudScheme *cl )
{
    int p, k, i, j;

    /* Scheme 1 is specific to the H2SO4-H2O binary: those two pairs, found by name among the
     * pairs that are not relaxation pairs (those have Scheme 0's term). Any other pair that is
     * not a relaxation pair is inert under Scheme 1 (its liquid a tracer; Print_Cloud says so):
     * the S2 pair with relaxation_species = none, the model before 2026-11-01. */
    cl->p_acid = cl->p_water = -1;
    for ( p=0;p<cl->npair;++p ) {
        if ( cl->relax[p] || p == cl->p_ice ) continue;     /* the ice line is never the droplet water */
        if ( strcmp(spc_var_names[cl->gas[p]], "H2SO4") == 0 ) cl->p_acid  = p;
        if ( strcmp(spc_var_names[cl->gas[p]], "H2O")   == 0 ) cl->p_water = p;
    }
    if ( cl->p_acid < 0 || cl->p_water < 0 ) {
        printf("\nFATAL: cloud scheme 1 is the H2SO4-H2O droplet scheme: the network's condensation lines that are not "
               "relaxation species ([cloud] relaxation_species) or the ice line must include '[ H2SO4 -> <liquid> ]' and "
               "'[ H2O -> <liquid> ]'; they are");
        for ( p=0;p<cl->npair;++p ) if ( !cl->relax[p] && p != cl->p_ice ) printf("%s %s -> %s", p ? "," : ":", spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]]);
        printf("%s\n", cl->npair ? "" : " none");
        exit(EXIT_FAILURE);
    }
    /* Settling constituents: the two liquids and, if the species list has it, the dissolved SO2. */
    cl->nsed = 0;
    cl->sed[cl->nsed++] = cl->liq[cl->p_acid];
    cl->sed[cl->nsed++] = cl->liq[cl->p_water];
    i = find_var_species(spc_var_names, "SO2_l");
    if ( i >= 0 ) cl->sed[cl->nsed++] = i;

    /* Per-level tables: viscosity, pure SVPs, and the solution tables interpolated in T
     * (OASIS svmr_interp_vcld does this inside the kernel; it depends on T and M only). */
    for ( k=0;k<NLEVEL;++k ) {
        double temp = cl->temp[k], tmp_4_H2SO4[CLOUD_NZT], tmp_4_H2O[CLOUD_NZT], tmp1, tmp2;
        lSpline(CLOUD_NETA, S1_ETA_T, S1_ETA, 1, &temp, &cl->eta[k]);
        cl->lnp_acid[k]  = SVP_ln_bar(cl->form[cl->p_acid],  cl->coef[cl->p_acid],  temp);
        cl->lnp_water[k] = SVP_ln_bar(cl->form[cl->p_water], cl->coef[cl->p_water], temp);
        for ( i=0;i<CLOUD_NZX;++i ) {
            for ( j=0;j<CLOUD_NZT;++j ) {
                tmp_4_H2SO4[j] = cl->zdu_acid[j][i];
                tmp_4_H2O[j]   = cl->zdu_water[j][i];
            }
            lSpline(CLOUD_NZT, cl->zT, tmp_4_H2SO4, 1, &temp, &tmp1);
            lSpline(CLOUD_NZT, cl->zT, tmp_4_H2O,   1, &temp, &tmp2);
            cl->lnsv_acid[k][i]  = cl->lnp_acid[k]  - tmp1 - log(temp * S1_KB * cl->nM[k] / 1E6);
            cl->lnsv_water[k][i] = cl->lnp_water[k] - tmp2 - log(temp * S1_KB * cl->nM[k] / 1E6);
        }
        if ( !isfinite(cl->eta[k]) || cl->eta[k] <= 0.0 || !isfinite(cl->lnp_acid[k]) || !isfinite(cl->lnp_water[k]) ) {
            printf("\nFATAL: cloud scheme 1: viscosity or pure SVP not finite at level %d (T = %g K)\n", k, temp);
            exit(EXIT_FAILURE);
        }
    }
}

/* The constructor (cloud.h): the only way a CloudScheme is built, by the model, the test and the
 * tools alike (2026-11-17, docs/adr/0017). The steps below and their order are private: the SVP
 * reader and the relaxation marks need the pairs and the ice pair, Scheme 1's set-up needs the
 * marks, the ice pair and the curves. */
void Read_Cloud(
        int     scheme,
        double  relaxation_rate,
        const char *relaxation_species,
        const char *svp_file,
        const char *ccn_file,
        const char *solution_dir,
        const char *network_name,
        char    spc_var_names[NVAR][MLSPCNM],
        const double *temperature,
        const double *nM,
        const double *altitude,
        const double *alt_interf,
        const int    *ind_fix_bottom,
        CloudScheme  *cl
){
    int k;
    if ( scheme != CLOUD_SCHEME_NONE && scheme != 0 && scheme != 1 ) {
        printf("\nFATAL: Read_Cloud: unknown cloud scheme %d (CLOUD_SCHEME_NONE, 0 or 1)\n", scheme);
        exit(EXIT_FAILURE);
    }
    memset(cl, 0, sizeof(*cl));
    cl->scheme = scheme;
    cl->rate   = relaxation_rate;
    snprintf(cl->relaxation_list, sizeof(cl->relaxation_list), "%s", relaxation_species);
    snprintf(cl->svp_file,        sizeof(cl->svp_file),        "%s", svp_file);
    snprintf(cl->ccn_file,        sizeof(cl->ccn_file),        "%s", ccn_file     != NULL ? ccn_file     : "");
    snprintf(cl->solution_dir,    sizeof(cl->solution_dir),    "%s", solution_dir != NULL ? solution_dir : "");
    for ( k=0;k<NLEVEL;++k ) {
        cl->temp[k] = temperature[k];
        cl->nM[k]   = nM[k];
        cl->alt[k]  = altitude[k];
    }
    for ( k=0;k<NINTERF;++k ) cl->alt_interf[k] = alt_interf[k];
    for ( k=0;k<NLEVEL;++k )  cl->dz[k] = alt_interf[k+1] - alt_interf[k];

    Cloud_Init_Pairs( ind_fix_bottom, cl );
    Cloud_Find_Ice( spc_var_names, cl );
    Cloud_Set_Relaxation( relaxation_species, spc_var_names, cl );
    Cloud_Read_SVP( svp_file, network_name, spc_var_names, temperature, cl );
    if ( cl->scheme == 1 ) {
        Cloud_Read_CCN( ccn_file, altitude, cl->ccn );
        Cloud_Read_Solution( solution_dir, cl );
        Cloud_Scheme1_Setup( spc_var_names, cl );
    }
}

/* ============================================================================================
 * Scheme 1: the term at one level (Dai et al. 2022, equations 3-13 and A4-A5; "mr" = volume
 * mixing ratio = n / M)
 * ============================================================================================ */

/* The droplets of a level as the kernel holds them (2026-11-17, docs/adr/0017): the public
 * description (Droplets, cloud.h) and, in the kernel's own units, the two quantities the
 * exchange term is built from, of which the public n_eq and C are the conversions. EVERYTHING
 * HERE DEPENDS ON THE LEVEL AND ITS TWO LIQUIDS ONLY, not on the vapours: it is computed in one
 * place, S1_Droplets, and the exchange term (S1_Term), the ice term (Ice_Neq) and
 * Cloud_Droplets take it from there; the settling takes the part it needs from S1_Droplet. */
typedef struct
{
    Droplets d;         /* number, diameter, composition, density, surface tension, mass, settling
                           velocity, n_eq and C (cloud.h) */
    double  factor[2];  /* condensation rate coefficient C_i, cm-3 s-1 per unit VMR difference */
    double  svmr[2];    /* equilibrium VMR over the droplet */
    int     no_cloud;   /* 1: no positive liquid at all (bare nuclei), a discontinuous branch */
} S1Droplets;

typedef struct
{
    int     active;     /* 0 where the nuclei profile is zero (everything below is then 0) */
    int     branch;     /* code of the discontinuous branches (no liquid at all, the guard on
                           either species), for the finite differences */
    double  F[2];       /* [0] acid, [1] water: exchange term, cm-3 s-1, > 0 = condensation */
    double  dFdg[2];    /* d F_i / d g_i on the current branch */
    S1Droplets dr;      /* the droplets the term was evaluated on */
} S1Term;

/* The droplet composition: the H2SO4 mole fraction x1 = q_a / (q_a + q_w) of the positive
 * liquids, clamped to the solution tables' range (1e-8, OASIS's stand-in for 0, to 1), and pure
 * acid (1) where there is no liquid at all. The tables, the droplet density and the surface
 * tension all see this one composition. Returns the acid mass fraction of it (what the
 * property fits take) and x1 through the pointer. */
static double S1_Composition( double n_H2SO4_liquid, double n_H2O_liquid, double *x1_out )
{
    const double n_acid  = (n_H2SO4_liquid > 0.0) ? n_H2SO4_liquid : 0.0;
    const double n_water = (n_H2O_liquid   > 0.0) ? n_H2O_liquid   : 0.0;
    double x1 = 1.0;
    if ( n_acid > 0.0 || n_water > 0.0 ) {
        x1 = n_acid / (n_acid + n_water);
        if ( x1 < 1E-8 ) x1 = 1E-8;
        if ( x1 > 1.0 )  x1 = 1.0;
    }
    *x1_out = x1;
    return S1_M_H2SO4 * x1 / (S1_M_H2SO4 * x1 + S1_M_H2O * (1.0 - x1));
}

/* The physical part of the droplets of a level, into d: their number (the nuclei), the droplet
 * diameter (equation 6: the condensed mass, at the droplet density of its composition, shared
 * equally by the nuclei, each a sphere of radius r_s), the Stokes velocity (equations 17-18, at
 * that density), the droplet density and surface tension at the droplet composition and the
 * level's temperature (Cloud_Droplet_Density/_Surface_Tension; the slip correction with the mean
 * free path of the gas since 2026-12-21, the comment at Cc below), the acid mass fraction they
 * were evaluated at and the condensed mass, for the liquids (cm-3) at a level. Returns the mean
 * free path of water (equation 4), which the kernel uses again. A negative transient liquid
 * counts as zero. The nuclei profile must be > 0 at the level. n_eq and C are left at zero:
 * S1_Droplets adds them; the settling needs no more than this. */
static double S1_Droplet( const CloudScheme *cl, int level, double n_H2SO4_liquid, double n_H2O_liquid, Droplets *d )
{
    const double pi = S1_PI, num_den_atm = cl->nM[level], num_den_CCN_lev = cl->ccn[level];
    const double n_acid  = (n_H2SO4_liquid > 0.0) ? n_H2SO4_liquid : 0.0;
    const double n_water = (n_H2O_liquid   > 0.0) ? n_H2O_liquid   : 0.0;
    double mass_total, dd_H2O, miu_H2O, lambda_H2O, lambda_gas, Dp, Cc, v_stokes, x1, w_acid, rho_d, sigma_d;

    w_acid  = S1_Composition(n_H2SO4_liquid, n_H2O_liquid, &x1);
    rho_d   = Cloud_Droplet_Density(w_acid, cl->temp[level]);
    sigma_d = Cloud_Droplet_Surface_Tension(w_acid, cl->temp[level]);
    mass_total = (n_acid * S1_M_H2SO4 + n_water * S1_M_H2O) / S1_NA;             // g cm-3 (equation A18)
    dd_H2O     = (S1_d_CO2 + S1_d_H2O) / 2.0;
    miu_H2O    = S1_M_CO2 / (S1_M_CO2 + S1_M_H2O);
    lambda_H2O = 1.0 / (pi * num_den_atm * dd_H2O * dd_H2O * sqrt(miu_H2O));
    Dp  = 2.0 * cbrt(3.0 * (mass_total / num_den_CCN_lev) / (4.0 * pi * rho_d) + S1_R_S * S1_R_S * S1_R_S);
    /* The slip correction (equation 18) takes the mean free path of the gas the droplet falls
     * through, from the viscosity of CO2, and the coefficients measured in CO2 (Rader 1990,
     * J. Aerosol Sci. 21, 161: oil drops in carbon dioxide):
     *     Cc = 1 + Kn [alpha + beta exp(-gamma / Kn)],   Kn = 2 lambda / Dp,
     *     alpha = 1.150, beta = 1.647 - alpha = 0.497, gamma = 0.92,
     *     lambda = eta / (0.491 rho c),   rho c = p (8 M / (pi R T))^(1/2),   p = n k T.
     * The coefficients belong to this definition of lambda (its 0.491) and to this gas.
     * UNTIL 2026-12-21 lambda_H2O STOOD HERE, with 1.257, 0.4 and 1.1, the coefficients of air: the
     * mean free path of a water molecule in CO2 (equation 4), as in the OASIS kernel the scheme was
     * ported from. That one is the diffusion mean free path of the condensation rate
     * (lambda = 3 D / c), about four times longer in the clouds, and with it the droplets of the
     * upper cloud settled two to four times too fast. */
    lambda_gas = cl->eta[level]
                 / (0.491 * num_den_atm * S1_KB * cl->temp[level] * sqrt(8.0 * S1_M_CO2 / (pi * S1_R_GAS * cl->temp[level])));
    Cc  = 1.0 + 2.0 * lambda_gas / Dp * (1.150 + 0.497 * exp(-0.92 * Dp / (2.0 * lambda_gas)));
    v_stokes = -2.0 / 9.0 * (Dp / 2.0) * (Dp / 2.0) * S1_G_VENUS * rho_d * Cc / cl->eta[level]; // cm s-1, downward
    d->active          = 1;
    d->has_liquid      = ( n_acid > 0.0 || n_water > 0.0 );
    d->number          = num_den_CCN_lev;
    d->diameter        = Dp;
    d->w_acid          = w_acid;
    d->density         = rho_d;
    d->surface_tension = sigma_d;
    d->mass            = mass_total;
    d->v_settle        = v_stokes;
    d->n_eq[0] = d->n_eq[1] = 0.0;
    d->C[0]    = d->C[1]    = 0.0;
    return lambda_H2O;
}

/* Condensation rate coefficient of one species (equations 9-10, A4-A5), cm-3 s-1 per unit
 * difference between the vapour's VMR and its equilibrium VMR: the diffusion flux to the
 * droplet surface, 2 pi n_p D_i f_i n_atm D_p, times the species' mass fraction in the droplet
 * (M_1 / (M_1 + M_2 m) for the acid, M_2 m / (M_1 + M_2 m) for the water, m = q_H2O_l /
 * q_H2SO4_l floored at 0.03 and capped at 99999, see S1_Term): the paper converts the
 * diameter growth of equation 2 into molecules at the droplet's composition, equations 7-8. */
static double S1_Rc_factor( double mass_fraction, double f_Kn_a, double D_sp, double num_den_CCN,
                            double num_den_atm, double Dp )
{
    return 2.0 * S1_PI * num_den_CCN * D_sp * f_Kn_a * num_den_atm * Dp * mass_fraction;
}

/* The droplets of a level: everything that the level and its two liquids determine (the comment
 * at S1Droplets). Returns 0, with dr all zero, where the nuclei profile is zero (no droplets:
 * the cloud region ends with the nuclei table). The arithmetic is the kernel's, line for line
 * (it was the first part of S1_Term until 2026-11-17). */
static int S1_Droplets( const CloudScheme *cl, int level, double n_H2SO4_liquid, double n_H2O_liquid, S1Droplets *dr )
{
    const double pi = S1_PI, M_CO2 = S1_M_CO2, M_H2SO4 = S1_M_H2SO4, M_H2O = S1_M_H2O, R_gas = S1_R_GAS;
    const double alpha = S1_ALPHA, k = S1_KB, m_H2O = S1_m_H2O, m_H2SO4 = S1_m_H2SO4;
    const double d_CO2 = S1_d_CO2, d_H2SO4 = S1_d_H2SO4;
    const double temp = cl->temp[level], num_den_atm = cl->nM[level], num_den_CCN_lev = cl->ccn[level];

    memset(dr, 0, sizeof(*dr));
    // Only in the cloud region (the nuclei profile is zero above its table).
    if ( !(num_den_CCN_lev > 0.0) ) return 0;

    const double mr_H2SO4_liquid = n_H2SO4_liquid / num_den_atm;
    const double mr_H2O_liquid   = n_H2O_liquid / num_den_atm;

    // mean free path of H2SO4 (equation 4; the water's comes with the droplet)
    double dd_H2SO4, miu_H2SO4, lambda_H2SO4, lambda_H2O;
    dd_H2SO4     = (d_CO2 + d_H2SO4) / 2.0;
    miu_H2SO4    = M_CO2 / (M_CO2 + M_H2SO4);
    lambda_H2SO4 = 1.0 / (pi * num_den_atm * dd_H2SO4 * dd_H2SO4 * sqrt(miu_H2SO4));
    // droplet diameter and settling velocity (equations 6, 17, 18) with the droplet density and
    // surface tension at the droplet composition and T (the Kelvin factor below takes them)
    lambda_H2O = S1_Droplet(cl, level, n_H2SO4_liquid, n_H2O_liquid, &dr->d);
    const double Dp = dr->d.diameter, rho_drop = dr->d.density, sigma = dr->d.surface_tension;
    // flux-matching factors (equation 5) and molecular diffusion coefficients (equation 3)
    double f_Kn_a_H2SO4, f_Kn_a_H2O, D_H2SO4, D_H2O;
    f_Kn_a_H2SO4 = 1.0 / (1.0 + 2.0 * lambda_H2SO4 / (Dp * alpha));
    f_Kn_a_H2O   = 1.0 / (1.0 + 2.0 * lambda_H2O / (Dp * alpha));
    D_H2SO4 = lambda_H2SO4 * sqrt(8.0 * k * temp / (pi * m_H2SO4)) / 3.0;
    D_H2O   = lambda_H2O * sqrt(8.0 * k * temp / (pi * m_H2O)) / 3.0;

    // Droplet composition: x1 = the H2SO4 mole fraction (clamped to the solution tables'
    // range, S1_Composition: the composition the droplet density and surface tension were
    // evaluated at as well) for the equilibrium pressures, and the molar ratio m = q_H2O_l /
    // q_H2SO4_l for the rate coefficients (equations 7-10, through the mass fractions
    // M_1 / (M_1 + M_2 m) and M_2 m / (M_1 + M_2 m)), floored at 0.03 and capped at 99999: the
    // file comment, a departure from the paper kept on purpose so that a species the droplet
    // lacks keeps a minimum uptake. Without any liquid ("no cloud", an initial state) the
    // equilibrium pressures are the pure-liquid ones, the rate coefficients use m = 0.118, as
    // in OASIS and Dai's code (the paper is silent), and the droplet properties are pure
    // acid's. A negative transient liquid counts as zero.
    const double qa_pos = (mr_H2SO4_liquid > 0.0) ? mr_H2SO4_liquid : 0.0;
    const double qw_pos = (mr_H2O_liquid   > 0.0) ? mr_H2O_liquid   : 0.0;
    const int no_cloud = (qa_pos <= 0.0 && qw_pos <= 0.0);
    double m_ratio, x1_new;
    S1_Composition(n_H2SO4_liquid, n_H2O_liquid, &x1_new);     // 1 without liquid; the tables start at x1 = 1e-8
    if (no_cloud) {
        m_ratio = S1_M_RATIO_NO_LIQUID;
    } else {
        m_ratio = (qa_pos > 0.0) ? qw_pos / qa_pos : S1_M_RATIO_MAX;
        if (m_ratio < S1_M_RATIO_MIN) m_ratio = S1_M_RATIO_MIN;     // pure H2SO4 (OASIS, Dai's code)
        if (m_ratio > S1_M_RATIO_MAX) m_ratio = S1_M_RATIO_MAX;     // pure H2O
    }
    const double w_acid  = M_H2SO4 / (M_H2SO4 + M_H2O * m_ratio);          // mass fractions (equations 7-8)
    const double w_water = M_H2O * m_ratio / (M_H2SO4 + M_H2O * m_ratio);
    // Equilibrium VMRs (equation 11): the pure SVP (the svp file) times the solution correction
    // of the Zeleznik tables at (T, x1) (the T interpolation is in cl->lnsv_*, see
    // Cloud_Scheme1_Setup) times the Kelvin factor exp(4 sigma M_i / (R T rho_d D_p)) with the
    // droplet's surface tension and density at its composition (S1_Droplet).
    const double kelvin_acid  = exp(4.0 * sigma * M_H2SO4 / (R_gas * temp * rho_drop * Dp));
    const double kelvin_water = exp(4.0 * sigma * M_H2O   / (R_gas * temp * rho_drop * Dp));
    double mr_H2SO4_svp, mr_H2O_svp;
    if (no_cloud) {
        mr_H2SO4_svp = exp(cl->lnp_acid[level])  * 1E6 / (k * temp * num_den_atm) * kelvin_acid;   // bar -> dyn cm-2 -> VMR
        mr_H2O_svp   = exp(cl->lnp_water[level]) * 1E6 / (k * temp * num_den_atm) * kelvin_water;
    } else {
        double tmp1, tmp2;
        lSpline(CLOUD_NZX, cl->zx1, cl->lnsv_acid[level],  1, &x1_new, &tmp1);
        lSpline(CLOUD_NZX, cl->zx1, cl->lnsv_water[level], 1, &x1_new, &tmp2);
        mr_H2SO4_svp = exp(tmp1) * kelvin_acid;
        mr_H2O_svp   = exp(tmp2) * kelvin_water;
    }
    dr->svmr[0] = mr_H2SO4_svp;
    dr->svmr[1] = mr_H2O_svp;

    // Condensation rate coefficients (equations 9-10)
    dr->factor[0] = S1_Rc_factor(w_acid,  f_Kn_a_H2SO4, D_H2SO4, num_den_CCN_lev, num_den_atm, Dp);
    dr->factor[1] = S1_Rc_factor(w_water, f_Kn_a_H2O,   D_H2O,   num_den_CCN_lev, num_den_atm, Dp);
    dr->no_cloud = no_cloud;

    // The same two as the glossary states them: a number density and a rate (the conversions
    // Cloud_Scheme1_Diag made until 2026-11-17).
    dr->d.n_eq[0] = dr->svmr[0] * cl->nM[level];
    dr->d.n_eq[1] = dr->svmr[1] * cl->nM[level];
    dr->d.C[0] = dr->factor[0] / cl->nM[level];
    dr->d.C[1] = dr->factor[1] / cl->nM[level];
    return 1;
}

/* The exchange term of the acid and the water at a level: the droplets (S1_Droplets, which the
 * vapours do not enter) and, on top of them, the rate. */
static void S1_Term( const CloudScheme *cl, int level,
                     double n_H2SO4_gas, double n_H2O_gas, double n_H2SO4_liquid, double n_H2O_liquid,
                     S1Term *t )
{
    const double num_den_atm = cl->nM[level];
    int i;

    memset(t, 0, sizeof(*t));
    // Only in the cloud region (the nuclei profile is zero above its table).
    if ( !S1_Droplets(cl, level, n_H2SO4_liquid, n_H2O_liquid, &t->dr) ) return;
    t->active = 1;

    const double mr_H2SO4_gas    = n_H2SO4_gas / num_den_atm;
    const double mr_H2O_gas      = n_H2O_gas / num_den_atm;
    const double mr_H2SO4_liquid = n_H2SO4_liquid / num_den_atm;
    const double mr_H2O_liquid   = n_H2O_liquid / num_den_atm;

    // The term: rate = C_i (mr_gas - mr_svp) (equation A19), with the Scheme 0 exhaustion
    // guard (evaporation never faster than C_i mr_liquid, so the liquid cannot go negative)
    // and the Scheme 0 reservoir rule where the vapour is pinned at the bottom.
    const double mr_gas[2] = { mr_H2SO4_gas, mr_H2O_gas }, mr_liq[2] = { mr_H2SO4_liquid, mr_H2O_liquid };
    const int pair_of[2] = { cl->p_acid, cl->p_water };
    int guard[2];
    for ( i=0;i<2;++i ) {
        const double rate  = t->dr.factor[i] * ( mr_gas[i] - t->dr.svmr[i] );
        const double floor = -t->dr.factor[i] * mr_liq[i];
        const int pinned   = ( level == 0 && cl->gas_pinned[pair_of[i]] );
        guard[i] = 0;
        if ( pinned ) {
            t->F[i] = floor;  t->dFdg[i] = 0.0;
        } else if ( rate < floor ) {
            t->F[i] = floor;  t->dFdg[i] = 0.0;  guard[i] = 1;
        } else {
            t->F[i] = rate;   t->dFdg[i] = t->dr.factor[i] / num_den_atm;
        }
    }
    t->branch = t->dr.no_cloud + 16*guard[0] + 32*guard[1];
}

int Cloud_Droplets( const CloudScheme *cl, int level, const double *y_level, Droplets *d )
{
    S1Droplets dr;
    memset(d, 0, sizeof(*d));
    if ( cl->scheme != 1 ) return 0;
    if ( !S1_Droplets(cl, level, y_level[cl->liq[cl->p_acid]], y_level[cl->liq[cl->p_water]], &dr) ) return 0;
    *d = dr.d;
    return 1;
}

/* ============================================================================================
 * The exchange term per level: Scheme 0 and Scheme 1
 * ============================================================================================ */

/* Scheme 0 at one level (see cloud.h): F = kc * max(g - n_sat, -q), positive = condensation.
 * While the vapour is supersaturated, or the liquid can cover its deficit, F = kc (g - n_sat);
 * otherwise F = -kc q (the liquid evaporates at the rate kc and cannot go negative). At the
 * pinned bottom level the vapour is a reservoir: only its liquid changes, F = -kc q. Applied
 * to the pairs Scheme 0 handles: all of them under scheme = 0, the relaxation pairs otherwise. */
static void S0_Rhs_Level( const CloudScheme *cl, int level, const double *y, double *ydot )
{
    const double kc = cl->rate;
    int p;
    for ( p=0;p<cl->npair;++p ) {
        if ( Cloud_Pair_Scheme(cl, p) != 0 ) continue;
        const double g = y[cl->gas[p]];
        const double q = y[cl->liq[p]];
        if ( level == 0 && cl->gas_pinned[p] ) {
            ydot[cl->liq[p]] -= kc*q;
            continue;
        }
        const double F = kc*fmax(g - cl->nsat[level][p], -q);
        ydot[cl->gas[p]] -= F;
        ydot[cl->liq[p]] += F;
    }
}

/* Its derivative: in the branch F = kc (g - n_sat), dF/dg = kc; in the branch F = -kc q,
 * dF/dq = -kc. Column sums are zero in both (vapour + liquid conserved). Accumulated, never
 * assigned, so a network reaction between the two species keeps its entries. */
static void S0_Jac_Level( const CloudScheme *cl, int level, const double *y, double *J )
{
    const double kc = cl->rate;
    int p;
    for ( p=0;p<cl->npair;++p ) {
        if ( Cloud_Pair_Scheme(cl, p) != 0 ) continue;
        const double g = y[cl->gas[p]];
        const double q = y[cl->liq[p]];
        if ( level == 0 && cl->gas_pinned[p] ) {
            J[cl->slot_ll[p]] -= kc;
            continue;
        }
        if ( g - cl->nsat[level][p] >= -q ) {   /* F = kc (g - n_sat) */
            J[cl->slot_gg[p]] -= kc;
            J[cl->slot_lg[p]] += kc;
        } else {                                /* F = -kc q */
            J[cl->slot_gl[p]] += kc;
            J[cl->slot_ll[p]] -= kc;
        }
    }
}

/* Scheme 1 at one level: dg_i/dt -= F_i (unless pinned), dq_i/dt += F_i. */
static void S1_Rhs_Level( const CloudScheme *cl, int level, const double *y, double *ydot )
{
    const int pr[2] = { cl->p_acid, cl->p_water };
    S1Term t;
    int i;
    S1_Term(cl, level, y[cl->gas[pr[0]]], y[cl->gas[pr[1]]], y[cl->liq[pr[0]]], y[cl->liq[pr[1]]], &t);
    if ( !t.active ) return;
    for ( i=0;i<2;++i ) {
        if ( !(level == 0 && cl->gas_pinned[pr[i]]) ) ydot[cl->gas[pr[i]]] -= t.F[i];
        ydot[cl->liq[pr[i]]] += t.F[i];
    }
}

/* The finite-difference step for the liquid column j at a level: 1e-6 of the TOTAL liquid
 * (both species; the term depends on each liquid mostly through the droplet mass and
 * composition, so a step relative to the perturbed liquid alone, when that one is tiny or
 * zero next to the other, would only resolve rounding noise and give off-diagonal entries of
 * the size of the rate coefficient), plus an absolute floor of 1e-20 VMR, far below the
 * 1e-13-VMR regime thresholds. Shared with the standalone test, which uses the same step
 * where the derivative is singular (a liquid at zero: the droplet diameter grows as the cube
 * root of the mass, so the tangent there is infinite and only the secant over the step has a
 * meaning). */
static double S1_FD_Step( const CloudScheme *cl, int level, double q_acid, double q_water )
{
    return 1.0e-6*(fabs(q_acid) + fabs(q_water)) + 1.0e-20*cl->nM[level];
}

/* d F_i / d q_j, i, j = acid, water, by one-sided finite differences of the term on the branch
 * the base point is on: forward with the step above, else backward with it, else the same
 * with the step divided by 10, 100 and 1000 (a point on another discontinuous branch, i.e.
 * the guard or the no-liquid state, would give a secant across a jump); if no point on the
 * branch is found the entry is left at zero, which costs stability margin, not accuracy (the
 * integrator is a W-method). The step is the same for both liquids, so a liquid that is a
 * trace of the other is perturbed by far more than itself; that secant is right because,
 * with the floor and cap on the molar ratio, the rate coefficient of a trace does not change
 * over the step and under the guard F_j = -C_j q_j is linear in it (without the floor the
 * coefficient vanished with the trace, and the diagonal entry of a trace needed a step of
 * 1e-5 of the trace itself, docs/cloud-scheme-1-log.md, steps 8-9). Returns 0 where the term
 * is off. */
int Cloud_Scheme1_Jac_Liquids( const CloudScheme *cl, int level, const double *y, double dFdq[2][2] )
{
    const int pr[2] = { cl->p_acid, cl->p_water };
    const double g[2] = { y[cl->gas[pr[0]]], y[cl->gas[pr[1]]] };
    const double q[2] = { y[cl->liq[pr[0]]], y[cl->liq[pr[1]]] };
    S1Term t0, t1;
    int i, j, attempt;

    for ( i=0;i<2;++i ) for ( j=0;j<2;++j ) dFdq[i][j] = 0.0;
    S1_Term(cl, level, g[0], g[1], q[0], q[1], &t0);
    if ( !t0.active ) return 0;

    for ( j=0;j<2;++j ) {
        double h = S1_FD_Step(cl, level, q[0], q[1]);
        int found = 0;
        for ( attempt=0; attempt<4 && !found; ++attempt, h *= 0.1 ) {
            double qp[2] = { q[0], q[1] };
            qp[j] = q[j] + h;
            S1_Term(cl, level, g[0], g[1], qp[0], qp[1], &t1);
            if ( t1.branch == t0.branch ) {
                for ( i=0;i<2;++i ) dFdq[i][j] = (t1.F[i] - t0.F[i]) / h;
                found = 1;
                break;
            }
            if ( q[j] - h >= 0.0 ) {
                qp[j] = q[j] - h;
                S1_Term(cl, level, g[0], g[1], qp[0], qp[1], &t1);
                if ( t1.branch == t0.branch ) {
                    for ( i=0;i<2;++i ) dFdq[i][j] = (t0.F[i] - t1.F[i]) / h;
                    found = 1;
                    break;
                }
            }
        }
        if ( !found ) for ( i=0;i<2;++i ) dFdq[i][j] = 0.0;
    }
    return 1;
}

/* The Jacobian block: d F_i / d g_i analytic (the term is linear in the vapour on every
 * branch), d F_i / d q_j from Cloud_Scheme1_Jac_Liquids. The entries go to the vapour row and
 * the liquid row of pair i against the vapour column of i and the liquid columns of both
 * pairs; column sums are zero by construction (vapour + liquid conserved), and a pinned
 * vapour's row is not touched. */
static void S1_Jac_Level( const CloudScheme *cl, int level, const double *y, double *J )
{
    const int pr[2] = { cl->p_acid, cl->p_water };
    S1Term t0;
    double dFdq[2][2];      /* [i][j] = d F_i / d q_j */
    int i, j;

    if ( !Cloud_Scheme1_Jac_Liquids(cl, level, y, dFdq) ) return;
    S1_Term(cl, level, y[cl->gas[pr[0]]], y[cl->gas[pr[1]]], y[cl->liq[pr[0]]], y[cl->liq[pr[1]]], &t0);

    for ( i=0;i<2;++i ) {
        const int p = pr[i];
        const int pinned = ( level == 0 && cl->gas_pinned[p] );
        if ( !pinned ) J[cl->slot_gg[p]] -= t0.dFdg[i];
        J[cl->slot_lg[p]] += t0.dFdg[i];
        for ( j=0;j<2;++j ) {
            if ( !pinned ) J[cl->slot_gq[p][pr[j]]] -= dFdq[i][j];
            J[cl->slot_qq[p][pr[j]]] += dFdq[i][j];
        }
    }
}

/* ============================================================================================
 * The ice pair (cloud.h): deposition gated by the droplets, exchange across the droplet liquidus
 * ============================================================================================ */

/* The droplets' equilibrium water number density at a level: Scheme 1's n_eq at the droplet
 * composition where it has droplets (its term is active: nuclei at the level), the pure-water
 * SVP otherwise (no nuclei above the table; scheme 0 or none). *s1 says which. */
static double Ice_Neq( const CloudScheme *cl, int level, const double *y, int *s1 )
{
    *s1 = 0;
    if ( cl->scheme == 1 ) {
        S1Droplets dr;      /* the droplets alone: their equilibrium pressure does not depend on the vapours */
        if ( S1_Droplets(cl, level, y[cl->liq[cl->p_acid]], y[cl->liq[cl->p_water]], &dr) ) { *s1 = 1; return dr.d.n_eq[1]; }
    }
    return cl->nsat[level][cl->p_h2o];
}

/* d n_eq / d q_j (j = 0 acid, 1 water) by the one-sided finite differences of
 * Cloud_Scheme1_Jac_Liquids (same step, same branch rule: the branch is the exchange term's,
 * guards included, which is why this evaluates the term and not the droplets alone); zero,
 * returning 0, where n_eq is the pure-water SVP (a constant). */
static int Ice_dNeq( const CloudScheme *cl, int level, const double *y, double dneq[2] )
{
    S1Term t0, t1;
    int j, attempt;
    dneq[0] = dneq[1] = 0.0;
    if ( cl->scheme != 1 ) return 0;
    const int pr[2] = { cl->p_acid, cl->p_water };
    const double g[2] = { y[cl->gas[pr[0]]], y[cl->gas[pr[1]]] };
    const double q[2] = { y[cl->liq[pr[0]]], y[cl->liq[pr[1]]] };
    S1_Term(cl, level, g[0], g[1], q[0], q[1], &t0);
    if ( !t0.active ) return 0;
    for ( j=0;j<2;++j ) {
        double h = S1_FD_Step(cl, level, q[0], q[1]);
        int found = 0;
        for ( attempt=0; attempt<4 && !found; ++attempt, h *= 0.1 ) {
            double qp[2] = { q[0], q[1] };
            qp[j] = q[j] + h;
            S1_Term(cl, level, g[0], g[1], qp[0], qp[1], &t1);
            if ( t1.branch == t0.branch ) { dneq[j] = (t1.dr.svmr[1] - t0.dr.svmr[1]) / h * cl->nM[level]; found = 1; break; }
            if ( q[j] - h >= 0.0 ) {
                qp[j] = q[j] - h;
                S1_Term(cl, level, g[0], g[1], qp[0], qp[1], &t1);
                if ( t1.branch == t0.branch ) { dneq[j] = (t0.dr.svmr[1] - t1.dr.svmr[1]) / h * cl->nM[level]; found = 1; break; }
            }
        }
        if ( !found ) dneq[j] = 0.0;
    }
    return 1;
}

void Cloud_Ice_Term( const CloudScheme *cl, int level, const double *y,
                     double *F_dep, double *F_frz, double *n_eq, double *theta, int *branch )
{
    const double kc  = cl->rate;
    const double n_i = cl->nsat[level][cl->p_ice];
    const double g   = y[cl->gas[cl->p_ice]];
    const double qs  = y[cl->liq[cl->p_ice]];
    const double ql  = y[cl->liq[cl->p_h2o]];
    const double eps = CLOUD_ICE_GATE_WIDTH;
    int s1, b = 0;
    const double neq = Ice_Neq(cl, level, y, &s1);
    double th = (neq - (1.0 - eps)*n_i) / (eps*n_i);
    if ( th < 0.0 ) th = 0.0;
    if ( th > 1.0 ) th = 1.0;
    double Fd, Ff;
    /* Deposition: Scheme 0's saturation adjustment on the ice curve, its condensing branch
     * times the gate; the pinned bottom vapour is a reservoir (only the ice changes). */
    if ( level == 0 && cl->gas_pinned[cl->p_ice] ) { Fd = -kc*qs; b |= 1; }
    else if ( g >= n_i )                            { Fd = kc*th*(g - n_i); b |= 2; if ( th > 0.0 && th < 1.0 ) b |= 4; }
    else if ( g - n_i >= -qs )                      { Fd = kc*(g - n_i); b |= 8; }
    else                                            { Fd = -kc*qs; b |= 16; }
    /* The liquidus exchange: the droplet water freezes where the droplets' equilibrium water
     * pressure exceeds the ice saturation, ice melts into the droplets where it does not, at
     * kc times the distance, never more than the water available on the side it leaves. */
    Ff = kc*(neq - n_i);
    if ( Ff > kc*ql )  { Ff = kc*ql;  b |= 32; }
    if ( Ff < -kc*qs ) { Ff = -kc*qs; b |= 64; }
    *F_dep = Fd; *F_frz = Ff; *n_eq = neq; *theta = th; *branch = b;
}

static void Ice_Rhs_Level( const CloudScheme *cl, int level, const double *y, double *ydot )
{
    double Fd, Ff, neq, th;
    int b;
    Cloud_Ice_Term(cl, level, y, &Fd, &Ff, &neq, &th, &b);
    if ( !(b & 1) ) ydot[cl->gas[cl->p_ice]] -= Fd;
    ydot[cl->liq[cl->p_ice]] += Fd + Ff;
    ydot[cl->liq[cl->p_h2o]] -= Ff;
}

/* Its derivative: linear in the vapour and in the ice on every branch; in the droplet liquids
 * through n_eq (the gate inside its ramp, the liquidus exchange when neither bound holds),
 * with d n_eq / d q_j from Ice_dNeq. Column sums are zero (water conserved); the pinned
 * vapour's row is not touched. Accumulated, never assigned. */
static void Ice_Jac_Level( const CloudScheme *cl, int level, const double *y, double *J )
{
    const int pi = cl->p_ice, pw = cl->p_h2o;
    const double kc = cl->rate, n_i = cl->nsat[level][pi], g = y[cl->gas[pi]];
    double Fd, Ff, neq, th, dneq[2];
    int b, j, have_dneq = 0;
    Cloud_Ice_Term(cl, level, y, &Fd, &Ff, &neq, &th, &b);
    const int pj[2] = { cl->p_acid, cl->p_water };   /* valid only under scheme 1 (Ice_dNeq returns 0 otherwise) */

    /* Deposition: vapour row (-Fd) and ice row (+Fd). */
    if ( b & 1 ) {
        J[cl->slot_ll[pi]] -= kc;
    } else if ( b & 2 ) {
        J[cl->slot_gg[pi]] -= kc*th;
        J[cl->slot_lg[pi]] += kc*th;
        if ( b & 4 ) {
            have_dneq = Ice_dNeq(cl, level, y, dneq);
            if ( have_dneq ) {
                const double f = kc*(g - n_i)/(CLOUD_ICE_GATE_WIDTH*n_i);
                for ( j=0;j<2;++j ) {
                    J[cl->slot_gq[pi][pj[j]]] -= f*dneq[j];
                    J[cl->slot_qq[pi][pj[j]]] += f*dneq[j];
                }
            }
        }
    } else if ( b & 8 ) {
        J[cl->slot_gg[pi]] -= kc;
        J[cl->slot_lg[pi]] += kc;
    } else {
        J[cl->slot_gl[pi]] += kc;
        J[cl->slot_ll[pi]] -= kc;
    }
    /* The liquidus exchange: ice row (+Ff), droplet water row (-Ff). */
    if ( b & 32 ) {
        J[cl->slot_qq[pi][pw]] += kc;
        J[cl->slot_ll[pw]]     -= kc;
    } else if ( b & 64 ) {
        J[cl->slot_ll[pi]]     -= kc;
        J[cl->slot_qq[pw][pi]] += kc;
    } else {
        int have = Ice_dNeq(cl, level, y, dneq);
        if ( have ) for ( j=0;j<2;++j ) {
            J[cl->slot_qq[pi][pj[j]]] += kc*dneq[j];
            J[cl->slot_qq[pw][pj[j]]] -= kc*dneq[j];
        }
    }
}

void Cloud_Rhs_Level( const CloudScheme *cl, int level, const double *y, double *ydot )
{
    if ( cl->scheme == CLOUD_SCHEME_NONE ) return;   /* no cloud exchange; the relaxation list is not used */
    if ( cl->scheme == 0 || cl->nrelax > 0 ) S0_Rhs_Level(cl, level, y, ydot);
    if ( cl->scheme == 1 )                   S1_Rhs_Level(cl, level, y, ydot);
    if ( cl->p_ice >= 0 && Cloud_Pair_Scheme(cl, cl->p_ice) == CLOUD_SCHEME_ICE ) Ice_Rhs_Level(cl, level, y, ydot);
}

void Cloud_Jac_Level( const CloudScheme *cl, int level, const double *y, double *J )
{
    if ( cl->scheme == CLOUD_SCHEME_NONE ) return;
    if ( cl->scheme == 0 || cl->nrelax > 0 ) S0_Jac_Level(cl, level, y, J);
    if ( cl->scheme == 1 )                   S1_Jac_Level(cl, level, y, J);
    if ( cl->p_ice >= 0 && Cloud_Pair_Scheme(cl, cl->p_ice) == CLOUD_SCHEME_ICE ) Ice_Jac_Level(cl, level, y, J);
}

/* ============================================================================================
 * Scheme 1: settling of the droplet constituents (OASIS vcld_settling, donor-cell)
 * ============================================================================================ */

/* Stokes velocity at every level (0 where the term is off) and its linear interpolation to the
 * interfaces 1..NLEVEL-1 (v_h[0] and v_h[NLEVEL] are never used: prescribed zero fluxes). */
static void S1_Interface_Velocity( const CloudScheme *cl, const double *y, double *v_h )
{
    const int iqa = cl->liq[cl->p_acid], iqw = cl->liq[cl->p_water];
    double v[NLEVEL];
    Droplets d;
    int k, lev;
    for ( k=0;k<NLEVEL;++k ) {
        if ( cl->ccn[k] > 0.0 ) { S1_Droplet(cl, k, y[k*NVAR + iqa], y[k*NVAR + iqw], &d); v[k] = d.v_settle; }
        else                    v[k] = 0.0;
    }
    v_h[0] = 0.0;
    v_h[NLEVEL] = 0.0;
    for ( lev=1;lev<NLEVEL;++lev ) {
        const double xi = cl->alt_interf[lev], xip = cl->alt[lev], xim = cl->alt[lev-1];
        v_h[lev] = v[lev-1] + (v[lev] - v[lev-1]) / (xip - xim) * (xi - xim);
    }
}

void Cloud_Settling_Rhs( const CloudScheme *cl, const double *y, double *ydot )
{
    if ( cl->scheme != 1 || cl->nsed == 0 ) return;
    double v_h[NINTERF], fluxh[NINTERF], n_phase[NLEVEL];
    int s, k, lev;
    S1_Interface_Velocity(cl, y, v_h);
    for ( s=0;s<cl->nsed;++s ) {
        const int isp = cl->sed[s];
        for ( k=0;k<NLEVEL;++k ) {
            n_phase[k] = y[k*NVAR + isp];
            if ( n_phase[k] < 0.0 ) n_phase[k] = 0.0;
        }
        /* Interface flux: the velocity times the donor (upwind) cell's concentration, the cell
         * above for downward settling (v < 0); zero through the bottom and the top. */
        fluxh[0] = 0.0;
        fluxh[NLEVEL] = 0.0;
        for ( lev=1;lev<NLEVEL;++lev )
            fluxh[lev] = v_h[lev] * ((v_h[lev] < 0.0) ? n_phase[lev] : n_phase[lev-1]);
        for ( k=0;k<NLEVEL;++k )
            ydot[k*NVAR + isp] += (fluxh[k] - fluxh[k+1]) / cl->dz[k];
    }
}

/* Frozen-velocity derivative of the divergence above (the floor at zero makes a negative
 * concentration contribute nothing, so its entry is zero). Row (k, s) depends on (k, s) and on
 * the donor neighbour of each interface: (k+1, s) through the upper interface and (k-1, s)
 * through the lower one for downward settling. Accumulated into the slots the Jacobian's
 * layout gives those columns (headers/jacobian_layout.h). */
void Cloud_Settling_Jac( const CloudScheme *cl, const double *y, double *J_data, const int *xa )
{
    if ( cl->scheme != 1 || cl->nsed == 0 ) return;
    double v_h[NINTERF];
    int s, k;
    S1_Interface_Velocity(cl, y, v_h);
    for ( s=0;s<cl->nsed;++s ) {
        const int isp = cl->sed[s];
        for ( k=0;k<NLEVEL;++k ) {
            const int r    = k*NVAR + isp;
            const int diag = Jac_Slot_Diag(xa, k, isp);
            const double dz = cl->dz[k];
            if ( k > 0 ) {                       /* + fluxh[k] / dz */
                if ( v_h[k] < 0.0 ) { if ( y[r] >= 0.0 )      J_data[diag]  += v_h[k] / dz; }
                else                { if ( y[r-NVAR] >= 0.0 ) J_data[Jac_Slot_Below(xa, k, isp)] += v_h[k] / dz; }
            }
            if ( k < NLEVEL-1 ) {                /* - fluxh[k+1] / dz */
                if ( v_h[k+1] < 0.0 ) { if ( y[r+NVAR] >= 0.0 ) J_data[Jac_Slot_Above(xa, k, isp)] -= v_h[k+1] / dz; }
                else                  { if ( y[r] >= 0.0 )      J_data[diag]        -= v_h[k+1] / dz; }
            }
        }
    }
}

/* ============================================================================================
 * Printing
 * ============================================================================================ */

void Print_Cloud( const CloudScheme *cl, char spc_var_names[NVAR][MLSPCNM] )
{
    int p, l, i;
    if ( cl->scheme == CLOUD_SCHEME_NONE )
        printf("\nCloud scheme: none (no cloud exchange: every condensed species is an inert tracer and the relaxation species are not used)\n");
    else if ( cl->scheme == 0 )
        printf("\nCloud scheme: 0 (saturation adjustment), relaxation rate kc = %g s-1\n", cl->rate);
    else {
        printf("\nCloud scheme: 1 (droplet condensation, Dai et al. 2022: equations 3-13, 17-18, constants of Table 1 except the droplet\n"
               "  density and surface tension, which follow the droplet composition and temperature since 2026-11-04: the fits of\n"
               "  Vehkamaki et al. 2002 / 2003 = Stolzenbach et al. 2023 Tables A.6 and A.7, T capped at 400 K, the surface-tension seam\n"
               "  at 305 K; e.g. %.3f g cm-3 and %.2f erg cm-2 at 85 wt%% and 250 K against Dai's 1.8 and 71.11)\n",
               Cloud_Droplet_Density(0.85, 250.0), Cloud_Droplet_Surface_Tension(0.85, 250.0));
        printf("  nuclei profile: %s\n  solution tables: %s\n  settling constituents:", cl->ccn_file, cl->solution_dir);
        for ( i=0;i<cl->nsed;++i ) printf(" %s", spc_var_names[cl->sed[i]]);
        printf("\n  the relaxation rate (%g s-1) is not used by the acid and the water\n", cl->rate);
    }
    printf("Relaxation species ([cloud] relaxation_species = %s): ", cl->relaxation_list);
    if ( cl->nrelax == 0 ) printf("none\n");
    else if ( cl->scheme == CLOUD_SCHEME_NONE ) {
        for ( p=0;p<cl->npair;++p ) if ( cl->relax[p] ) printf("%s -> %s ", spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]]);
        printf("listed but NOT USED: [cloud] scheme = none means no cloud exchange (the list works under scheme 0 or 1)\n");
    } else {
        for ( p=0;p<cl->npair;++p ) if ( cl->relax[p] ) printf("%s -> %s ", spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]]);
        printf("handled by Scheme 0's term (saturation adjustment at kc = %g s-1, no settling)%s%s\n", cl->rate,
               cl->scheme == 0 ? " like every pair under scheme 0" : "",
               cl->p_ice >= 0 && cl->relax[cl->p_ice] ? ", the ice line by the ice term" : "");
    }
    if ( cl->p_ice >= 0 ) {
        if ( Cloud_Pair_Scheme(cl, cl->p_ice) == CLOUD_SCHEME_ICE )
            printf("Ice (the line %s -> %s, docs/adr/0011): deposition by saturation adjustment on the ice curve at kc = %g s-1 where the\n"
                   "  droplets' equilibrium water pressure (%s; the pure-water SVP where they have no nuclei) is at or above the ice\n"
                   "  saturation pressure (ramp of width %g below it), sublimation everywhere the vapour is below it; the droplet water\n"
                   "  freezes / the ice melts into the droplets at kc (n_eq - n_sat,ice) across the droplet liquidus; no settling\n",
                   spc_var_names[cl->gas[cl->p_ice]], spc_var_names[cl->liq[cl->p_ice]], cl->rate,
                   cl->scheme == 1 ? "Scheme 1's n_eq at the droplet composition" : "the pure-water SVP", CLOUD_ICE_GATE_WIDTH);
        else
            printf("Ice (the line %s -> %s): %s, so %s is an inert tracer\n",
                   spc_var_names[cl->gas[cl->p_ice]], spc_var_names[cl->liq[cl->p_ice]],
                   cl->scheme == CLOUD_SCHEME_NONE ? "scheme = none" : "not listed in relaxation_species",
                   spc_var_names[cl->liq[cl->p_ice]]);
    }
    printf("Condensible pairs and SVP curves (%s):\n", cl->svp_file);
    for ( p=0;p<cl->npair;++p ) {
        printf("  %s -> %s: %s", spc_var_names[cl->gas[p]], spc_var_names[cl->liq[p]], svp_form_names[cl->form[p]]);
        for ( i=0;i<NSVP_COEF;++i ) printf(" %c=%g", 'a'+i, cl->coef[p][i]);
        if ( cl->gas_pinned[p] ) printf("  (vapour pinned at the bottom level: a reservoir)");
        const int ps = Cloud_Pair_Scheme(cl, p);
        if      ( ps == 1 )                 printf("  [Scheme 1: %s]", p == cl->p_acid ? "acid" : "water");
        else if ( ps == 0 )                 printf("  [Scheme 0%s]", cl->relax[p] && cl->scheme != 0 ? ": relaxation species" : "");
        else if ( ps == CLOUD_SCHEME_ICE )  printf("  [ice: deposition gated by the droplets, droplet-liquidus exchange]");
        else if ( cl->scheme == CLOUD_SCHEME_NONE ) printf("  [inert: scheme = none]");
        else if ( p == cl->p_ice )          printf("  [inert: the ice line is not listed in relaxation_species]");
        else                                printf("  [inert: no scheme handles it]");
        printf("\n");
    }
    if ( cl->npair == 0 ) { printf("  (none)\n"); return; }
    printf("Pure-phase saturation number density [cm-3] of each line (column = its condensed species)%s:\n  %5s %8s %7s",
           cl->scheme == 1 ? ", cloud condensation nuclei [cm-3], droplet density [g cm-3] and surface tension [erg cm-2] at 85 wt%" : "",
           "level", "alt[km]", "T[K]");
    for ( p=0;p<cl->npair;++p ) printf(" %13s", spc_var_names[cl->liq[p]]);
    if ( cl->scheme == 1 ) printf(" %13s %9s %9s", "CCN", "rho(85%)", "sig(85%)");
    printf("\n");
    for ( l=0;l<NLEVEL;++l ) {
        printf("  %5d %8.2f %7.1f", l, cl->alt[l]/1.0e5, cl->temp[l]);
        for ( p=0;p<cl->npair;++p ) printf(" %13.6e", cl->nsat[l][p]);
        if ( cl->scheme == 1 ) printf(" %13.6e %9.4f %9.2f", cl->ccn[l],
                                      Cloud_Droplet_Density(0.85, cl->temp[l]), Cloud_Droplet_Surface_Tension(0.85, cl->temp[l]));
        printf("\n");
    }
}
