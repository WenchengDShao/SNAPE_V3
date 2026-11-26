#ifndef SNAPE_CLOUD_H
#define SNAPE_CLOUD_H

/* Cloud schemes: exchange of mass between a condensible (vapour) species and its liquid-phase
 * species. The pairs come from the condensation block of the reaction network ("[ gas -> liquid ]",
 * compiled in by the generator as gen_cond_gas/gen_cond_liq together with the Jacobian slots of
 * the couplings); the saturation vapour pressure (SVP) curve of each vapour comes from the file
 * named by [cloud] svp in the run configuration.
 *
 * Scheme 0 (saturation adjustment, docs/adr/0004) is an exchange term in the ODE right-hand side
 * and Jacobian (deriv_jacob.c calls Cloud_Rhs_Level/Cloud_Jac_Level per level, whatever the
 * scheme: they add nothing under scheme = none): with vapour g,
 * liquid q, saturation number density n_sat and the relaxation rate kc ([cloud] relaxation_rate),
 *     F = kc * max(g - n_sat, -q)      [cm-3 s-1, positive = condensation]
 *     dg/dt -= F,  dq/dt += F
 * i.e. a supersaturated vapour condenses, an undersaturated one evaporates liquid, at the rate
 * kc times the distance to saturation, as long as the liquid can cover the deficit; when it
 * cannot, the liquid evaporates at the rate kc and runs out without going negative. Vapour +
 * liquid is conserved exactly by the term. Where the vapour is pinned by the bottom fixed-VMR
 * boundary it is a reservoir: its liquid evaporates (F = -kc q), the vapour is not touched and
 * nothing condenses. The term is linear in each branch and part of the Jacobian, so the
 * integrator treats it implicitly; the vapour then exceeds saturation by (net production)/kc
 * wherever liquid exists.
 *
 * Scheme 1 (droplet condensation, Dai et al. 2022, docs/adr/0005) is the condensation scheme of
 * that paper (equations 3-13, 17-18 and A4-A5, with the constants of its Table 1 except the
 * droplet density and surface tension, since 2026-11-04 functions of the droplet composition
 * and temperature, Cloud_Droplet_Density and Cloud_Droplet_Surface_Tension below; also the
 * scheme of the 3-D model OASIS, whose kernel was the first implementation, cloud.c), in the
 * same place: H2SO4 and H2O vapour condense onto, or evaporate from, a prescribed population of
 * cloud condensation nuclei ([cloud] ccn) whose droplets share all condensed mass equally,
 *     F_i = max( C_i (g_i - n_eq,i), -C_i q_i )
 * with a condensation rate coefficient C_i set by the diffusion of vapour i to the droplet
 * surface (nuclei number, droplet diameter, flux-matching factor) times the species' mass
 * fraction in the droplet (at a molar ratio q_H2O_l : q_H2SO4_l floored and capped as in
 * OASIS, cloud.c), and an equilibrium number density n_eq,i = pure SVP (the svp file)
 * times the solution correction from the Zeleznik (1991) tables ([cloud] solution_dir) at the
 * droplet composition q_H2SO4_l : q_H2O_l, times a Kelvin factor (with the droplet's surface
 * tension and density at that composition). Both C_i and n_eq,i depend on
 * the two liquids, so the Jacobian carries, per pair, the derivatives with respect to both
 * liquids: analytic in the vapour, one-sided finite differences in the liquids taken on the
 * branch the base point is on. The Scheme 0 guard (second argument of the max) keeps a liquid
 * from going negative; the pinned bottom vapour is a reservoir as in Scheme 0. The term is off
 * where the nuclei profile is zero (above its table). The formulation is continuous in the
 * liquids, as the paper's is (the regime switches of the OASIS kernel at a liquid VMR of 1e-13
 * are not part of it: a liquid that hovers at such a threshold, as the acid does at the cloud
 * base, made the term jump at every crossing, cloud.c and docs/adr/0005). The droplet
 * constituents (H2SO4_l, H2O_l and, if present, SO2_l) settle together at the droplet's Stokes
 * velocity: Cloud_Settling_Rhs/_Jac add a donor-cell flux divergence between levels (zero flux
 * through the top and the bottom), with the velocity frozen in the Jacobian. The relaxation
 * rate is not used by Scheme 1's own pairs.
 *
 * Relaxation species ([cloud] relaxation_species, since 2026-11-01, docs/adr/0010): the
 * condensible species named there have their pairs handled by Scheme 0's term, at the
 * relaxation rate, under scheme 0 or 1; the remaining pairs follow the scheme (under
 * Scheme 1 they must include the acid and the water, and any other one is inert). UNDER
 * scheme = none THERE IS NO CLOUD EXCHANGE AT ALL: every condensed species is inert and the list
 * is not used, though still read and checked (the user's decision of 2026-11-13, docs/adr/0010
 * amended; the record said "whatever scheme says" until then, and the model never applied the
 * list under 'none'). So one run condenses H2SO4 and H2O on the droplets and S2 by saturation adjustment
 * on its pure-sulfur curve, and 'none' leaves the S2 pair inert on the same binary. A
 * relaxation pair does not settle (Scheme 0 has no sedimentation): its condensate moves by
 * eddy diffusion and evaporates wherever its vapour is undersaturated.
 *
 * The ice pair (since 2026-11-05, docs/adr/0011, docs/h2o-ice-log.md): a network may give the
 * water vapour a second condensation line, "[ H2O -> H2O_s ]" (the species H2O_s, found by
 * name), whose condensed species is water ice. Named in relaxation_species by its condensed
 * species (the vapour's name keeps naming the liquid line, as in the svp file), or under
 * scheme = 0, it gets the ice term
 * at the relaxation rate instead of Scheme 0's (Cloud_Ice_Term, cloud.c): the DEPOSITION of the
 * vapour onto ice, Scheme 0's saturation adjustment on the ice curve (the H2O_s row of the
 * svp file: the sublimation curve), whose condensing branch acts only where ice is the stable
 * phase against the droplets, i.e. where the droplets' equilibrium water pressure (Scheme 1's
 * n_eq at the level's droplet composition; the pure-water SVP where Scheme 1 has no droplets
 * or is not the scheme) is at or above the ice saturation pressure (a ramp of relative width
 * CLOUD_ICE_GATE_WIDTH below it keeps the term continuous), while its subliming branch acts
 * everywhere; and the exchange between the droplet water H2O_l and the ice across the
 * DROPLET LIQUIDUS, F = kc (n_eq - n_sat,ice), positive = freezing, bounded by the water
 * available on either side: the droplet water freezes where the droplets' equilibrium water
 * pressure exceeds the ice saturation pressure (a dilute, cold droplet) and ice melts into
 * the droplets where it does not (the concentrated droplets of the cloud). Water is
 * conserved by both; the pinned bottom vapour is a reservoir as in Scheme 0. The ice is a
 * condensate of its own: not part of the droplet mass, diameter or composition, not
 * settling, moved by eddy diffusion. Unlisted, the ice pair is inert (H2O_s a tracer). */

#include "Parameters.h"
#include "config.h"

/* SVP forms (column 2 of the svp file), T in K, p in bar:
 *   LOG10_POLY   log10 p = a + b/(T + c) + d/T^2 + e/T^3 + f/T^4
 *   LN_POLY      ln p    = a + b/T + c/T^2 + d/T^3 + e/T^4 + f/T^5
 *   LN_KL        ln p    = a - b/e + b*( -1/T + 1/e + c/(d - e)*(1 + ln(e/T) - e/T) )
 *                (Kulmala & Laaksonen 1990 for H2SO4: a, b = parameters, c = 0.38, d = the
 *                critical temperature 905 K, e = the reference temperature 360 K; f unused;
 *                the source's a gives atm, the file's a includes the conversion to bar)
 *   LN_TPOLY     ln p    = a + b/T + c ln T + d T + e/T^2 + f T^2
 *                (since 2026-11-05: the shape of the Murphy & Koop 2005 ice curve, ln p[Pa] =
 *                9.550426 - 5723.265/T + 3.53068 ln T - 0.00728332 T, whose a in the file
 *                includes the conversion to bar; also Marti & Mauersberger 1993 and any
 *                Clausius-Clapeyron line, with e = f = 0) */
#define SVP_FORM_LOG10_POLY 0
#define SVP_FORM_LN_POLY    1
#define SVP_FORM_LN_KL      2
#define SVP_FORM_LN_TPOLY   3
#define NSVP_COEF           6

/* The ice pair's term (Cloud_Pair_Scheme returns it for the ice pair when it is listed in
 * relaxation_species or under scheme = 0) and the relative width, in units of the ice
 * saturation number density, of the ramp below it over which the deposition's condensing
 * branch switches off: fully on where the droplets' equilibrium water pressure is at or
 * above the ice saturation pressure, off 1 % below it. */
#define CLOUD_SCHEME_ICE      2
#define CLOUD_ICE_GATE_WIDTH  0.01

/* NCLDRCT may be 0 for a network without a condensation block; keep the arrays non-empty. */
#define NCLDRCT_ALLOC       ((NCLDRCT) > 0 ? (NCLDRCT) : 1)

/* Scheme 1 tables: Zeleznik (1991) solution tables (4 temperatures x 51 compositions), the CO2
 * viscosity table (15 points), and the settling constituents (H2SO4_l, H2O_l, SO2_l). */
#define CLOUD_NZT           4
#define CLOUD_NZX           51
#define CLOUD_NETA          15
#define CLOUD_NSED_MAX      3

/* A cloud scheme as built by Read_Cloud, THE ONLY WAY TO BUILD ONE (2026-11-17, docs/adr/0017):
 * the model, the standalone test and the tools all call it, and nothing else writes a field.
 * The fields are visible so that main() can hold the value statically and a test can read the
 * pairs, the Jacobian slots and the saturation number densities to state what it expects. */
typedef struct
{
    int     scheme;                         /* CLOUD_SCHEME_NONE, 0 for Scheme 0, 1 for Scheme 1 */
    double  rate;                           /* kc, s-1 ([cloud] relaxation_rate; Scheme 0 only) */
    int     npair;                          /* number of condensible pairs (= NCLDRCT) */
    int     gas[NCLDRCT_ALLOC];             /* variable-species index of the vapour */
    int     liq[NCLDRCT_ALLOC];             /* variable-species index of its liquid */
    int     gas_pinned[NCLDRCT_ALLOC];      /* 1 if the vapour is pinned at the bottom level */
    int     relax[NCLDRCT_ALLOC];           /* 1 if the pair is listed as a relaxation pair: handled
                                               by Scheme 0's term under scheme 0 or 1, not used
                                               under scheme = none
                                               ([cloud] relaxation_species, docs/adr/0010) */
    int     nrelax;                         /* number of relaxation pairs */
    int     p_ice;                          /* the ice pair [ H2O -> H2O_s ] (by name), -1 if none */
    int     p_h2o;                          /* the liquid water pair [ H2O -> <liquid> ] whatever
                                               the scheme (= p_water under Scheme 1); -1 if none */
    int     slot_gg[NCLDRCT_ALLOC];         /* per-level Jacobian slots (gen_xa_lev order) of */
    int     slot_gl[NCLDRCT_ALLOC];         /*   d(dg/dt)/dg, d(dg/dt)/dq,                     */
    int     slot_lg[NCLDRCT_ALLOC];         /*   d(dq/dt)/dg, d(dq/dt)/dq (own pair)           */
    int     slot_ll[NCLDRCT_ALLOC];
    int     slot_gq[NCLDRCT_ALLOC][NCLDRCT_ALLOC]; /* d(dg_p/dt)/dq_j and d(dq_p/dt)/dq_j for   */
    int     slot_qq[NCLDRCT_ALLOC][NCLDRCT_ALLOC]; /*   every pair j (slot_gq[p][p] = slot_gl) */
    int     form[NCLDRCT_ALLOC];            /* SVP_FORM_* */
    double  coef[NCLDRCT_ALLOC][NSVP_COEF]; /* a..f of the form */
    double  nsat[NLEVEL][NCLDRCT_ALLOC];    /* pure-liquid saturation number density per level,
                                               cm-3 (the temperature profile is fixed, so this
                                               is evaluated once at start-up) */

    /* What the scheme was built from (Read_Cloud keeps them for Print_Cloud): the relaxation
     * species text, the svp file and, read only under Scheme 1, the nuclei profile and the
     * directory of the solution tables (empty strings when not given); and the profiles. */
    char    relaxation_list[CFG_PATH_MAX];
    char    svp_file[CFG_PATH_MAX];
    char    ccn_file[CFG_PATH_MAX];
    char    solution_dir[CFG_PATH_MAX];
    double  temp[NLEVEL];                   /* temperature, K */
    double  nM[NLEVEL];                     /* total number density M, cm-3 */
    double  alt[NLEVEL];                    /* level-centre altitude, cm */
    double  alt_interf[NINTERF];            /* interface altitudes, cm */
    double  dz[NLEVEL];                     /* alt_interf[k+1] - alt_interf[k], cm */

    /* Scheme 1 only (untouched otherwise) */
    int     p_acid, p_water;                /* pair index of H2SO4 -> H2SO4_l and H2O -> H2O_l */
    int     nsed;                           /* settling constituents: H2SO4_l, H2O_l and, when */
    int     sed[CLOUD_NSED_MAX];            /*   the species list has it, SO2_l (var. indices) */
    double  ccn[NLEVEL];                    /* cloud condensation nuclei, cm-3 (0 = term off) */
    double  eta[NLEVEL];                    /* CO2 dynamic viscosity at T, g cm-1 s-1 */
    double  lnp_acid[NLEVEL];               /* ln of the pure SVP [bar] of H2SO4 at T */
    double  lnp_water[NLEVEL];              /* ln of the pure SVP [bar] of H2O at T */
    double  zT[CLOUD_NZT];                  /* Zeleznik table temperatures, K */
    double  zx1[CLOUD_NZX];                 /* H2SO4 mole fraction grid (x1[0] reset to 1e-8) */
    double  zdu_acid[CLOUD_NZT][CLOUD_NZX]; /* (mu_1 - mu_1_pure)/RT, read as -(col3 - col3[x1=1]) */
    double  zdu_water[CLOUD_NZT][CLOUD_NZX];/* (mu_2 - mu_2_pure)/RT, read as -(col4 - col4[x1=0]) */
    double  lnsv_acid[NLEVEL][CLOUD_NZX];   /* ln of the equilibrium VMR over a flat solution of */
    double  lnsv_water[NLEVEL][CLOUD_NZX];  /*   composition zx1[i] at the level's T and M */
} CloudScheme;

/* SVP in bar, and its natural logarithm, for one form and coefficient set. */
double SVP_bar( int form, const double *coef, double T );
double SVP_ln_bar( int form, const double *coef, double T );

/* Saturation number density, cm-3: p / (kB T). */
double SVP_numden( int form, const double *coef, double T );

/* Build a cloud scheme. It takes what it reads, not the run configuration, so the test and the
 * tools call it as the model does (docs/adr/0017; Read_Radiation has the same shape):
 *   scheme              CLOUD_SCHEME_NONE, 0 or 1 ([cloud] scheme)
 *   relaxation_rate     kc, s-1 ([cloud] relaxation_rate)
 *   relaxation_species  the [cloud] relaxation_species text: 'none', or condensation lines named
 *                       by their vapour (which names the liquid line of a vapour that also has
 *                       an ice line) or by their condensed species (the only way to name the ice
 *                       line, 'H2O_s'), separated by commas or blanks, each line once; anything
 *                       else is fatal with the list and the lines. Read and checked whatever the
 *                       scheme; not used under scheme = none.
 *   svp_file            the svp file (every pair needs exactly one row; a row for a species that
 *                       is not a condensible, an unknown form, a malformed row or a non-finite
 *                       SVP is fatal with file:line); the saturation number densities are
 *                       evaluated on the temperature profile.
 *   ccn_file            Scheme 1: the nuclei profile ("altitude[km] number_density[cm-3]" rows, at
 *                       least 2, altitudes strictly increasing, densities > 0), log-interpolated
 *                       onto the level-centre altitudes, held at the first row below the table
 *                       and zero above it, as OASIS does.
 *   solution_dir        Scheme 1: the four Zeleznik files <dir>/200K.txt .. 350K.txt (51 rows x 4
 *                       columns: x1, pure-component -mu/RT, -mu_1/RT, -mu_2/RT).
 *                       Neither is opened under scheme 0 or none (NULL is accepted there).
 *   network_name        only used in messages
 *   temperature, nM     per level: K, and the total number density M in cm-3
 *   altitude, alt_interf level centres (NLEVEL) and interfaces (NINTERF), cm
 *   ind_fix_bottom      the NFIXBOTTOM species pinned at the bottom level (a pinned vapour is a
 *                       reservoir there)
 * The pairs and their Jacobian slots come from the generated header; a slot that does not
 * address its pair is fatal (stale header). The ice pair and the liquid water pair are found by
 * name ([ H2O -> H2O_s ] and the other [ H2O -> ... ] line; an ice line without a liquid line is
 * fatal). Under Scheme 1 the pairs that are not relaxation pairs or the ice line must be the
 * acid's and the water's (fatal otherwise), the settling constituents are found by name and the
 * per-level tables are precomputed. The steps and their order are the module's own; none is
 * public any more. */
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
);

/* Print the scheme, the pairs, their curves, the saturation number density profile and (Scheme
 * 1) the nuclei profile and settling constituents: everything from the scheme itself. */
void Print_Cloud( const CloudScheme *cl, char spc_var_names[NVAR][MLSPCNM] );

/* Which scheme handles pair p: 0 (the relaxation term: every pair under scheme = 0, the
 * relaxation pairs under scheme = 1), 1 (the droplet scheme: the acid and the water under
 * scheme = 1), CLOUD_SCHEME_ICE (the ice pair, listed as a relaxation species under scheme = 1
 * or under scheme = 0) or CLOUD_SCHEME_NONE (inert: every other pair, and EVERY pair under
 * scheme = none, whatever the relaxation species list says). A query, for the test and for
 * Print_Cloud. */
int Cloud_Pair_Scheme( const CloudScheme *cl, int p );

/* The ice pair's term at one level for the state y_level (that level's NVAR entries; valid
 * only where Cloud_Pair_Scheme(cl, cl->p_ice) == CLOUD_SCHEME_ICE): F_dep, the deposition
 * (cm-3 s-1, positive = vapour to ice), F_frz, the liquidus exchange (positive = droplet
 * water to ice), n_eq, the droplets' equilibrium water number density the gate and the
 * exchange compare with the ice saturation (cm-3), theta, the gate (0..1), and the branch
 * code (bits: 1 pinned bottom, 2 vapour above ice saturation, 4 inside the ramp, 8 subliming,
 * 16 sublimation limited by the ice, 32 freezing limited by the droplet water, 64 melting
 * limited by the ice). Public for the test and the figures. */
void Cloud_Ice_Term( const CloudScheme *cl, int level, const double *y_level,
                     double *F_dep, double *F_frz, double *n_eq, double *theta, int *branch );

/* The exchange terms at one level, add them to ydot (y, ydot: that level's NVAR entries): Scheme
 * 0's term on the pairs it handles (all of them under scheme = 0, the relaxation pairs under
 * scheme = 1), Scheme 1's term on the acid and the water under scheme = 1, and the ice term on the
 * ice pair where it is listed. Nothing at all under scheme = none. */
void Cloud_Rhs_Level( const CloudScheme *cl, int level, const double *y, double *ydot );

/* Its derivative at one level: add it to the per-level Jacobian block J (NNZ_LEV slots in
 * gen_xa_lev/gen_asub_lev order, as filled by gen_chem_jac). */
void Cloud_Jac_Level( const CloudScheme *cl, int level, const double *y, double *J );

/* Scheme 1's droplet density [g cm-3] and surface tension [erg cm-2]: those of the H2SO4-H2O
 * solution at the acid mass fraction w_acid (0..1) and the temperature T [K] (2026-11-04,
 * docs/adr/0005 amended), the parameterizations the Venus PCM uses (Stolzenbach et al. 2023,
 * Tables A.6 and A.7, two misprints corrected from the originals, cloud.c): the density fit of
 * Vehkamaki et al. (2002, equation 10), the surface tension fit of the same paper (equation 9)
 * below 305 K and of Vehkamaki et al. (2003, equation 9, in the mole fraction, with the
 * pseudo-critical temperature of the mixture) from 305 K. T is capped at 400 K inside, the
 * PCM's upper limit (the 2003 form has no value for water-rich droplets above 647 K). The term
 * evaluates them at the droplet composition the solution tables see (pure acid without any
 * liquid) and uses them in the droplet diameter, the Kelvin factor and the Stokes velocity.
 * Public for the test, the start-up printout and the figures. */
double Cloud_Droplet_Density( double w_acid, double T );
double Cloud_Droplet_Surface_Tension( double w_acid, double T );

/* The droplets of Scheme 1 at one level (GLOSSARY.md: droplets), as one value (2026-11-17,
 * docs/adr/0017): everything that the level and its two liquids determine, and nothing that
 * depends on the vapours. The exchange term of the acid and the water is
 *     F_i = max( C_i (g_i - n_eq,i), -C_i q_i )
 * on top of it (the pinned bottom vapour a reservoir), the ice term takes the droplets'
 * equilibrium water pressure n_eq[1] from it, the settling its velocity; they and this value
 * are computed in one place (S1_Droplets in cloud.c), so what a test or a tool reads here is
 * what the model used. Whoever needs the droplets of a level from outside the cloud module (an
 * output file, the optics of a later model) takes this value; the module hands out no other.
 * Not in it, because the working model has one droplet size per level and no droplet optics: an
 * effective radius, a size distribution, a refractive index. */
typedef struct
{
    int     active;             /* 0 where the nuclei profile is zero (no droplets: every field 0) */
    int     has_liquid;         /* 0: bare nuclei, no positive liquid at the level */
    double  number;             /* droplets per cm3 of air: the cloud condensation nuclei */
    double  diameter;           /* droplet diameter, cm (the volume-mean one: the condensed mass
                                   shared equally by the nuclei, plus the nucleus) */
    double  w_acid;             /* droplet composition: the acid mass fraction (0..1; 1 for bare
                                   nuclei), the composition the two properties below are taken at */
    double  density;            /* droplet density, g cm-3 */
    double  surface_tension;    /* droplet surface tension, erg cm-2 */
    double  mass;               /* mass loading: condensed acid and water, g per cm3 of air */
    double  v_settle;           /* settling (Stokes) velocity, cm s-1, <= 0: downward */
    double  n_eq[2];            /* equilibrium number density of the vapour over the droplets,
                                   cm-3: [0] the acid, [1] the water */
    double  C[2];               /* condensation rate coefficient, s-1: [0] the acid, [1] the water */
} Droplets;

/* The droplets at one level for the state y_level (that level's NVAR entries). Returns 1 where
 * Scheme 1 has droplets; 0, with every field zero, where the nuclei profile is zero or the
 * scheme is not Scheme 1. */
int Cloud_Droplets( const CloudScheme *cl, int level, const double *y_level, Droplets *d );

/* Scheme 1: the derivatives dFdq[i][j] = d F_i / d q_j (i, j = 0 acid, 1 water) of the exchange
 * term at one level by the finite differences described in cloud.c; returns 0 (all zero) where
 * the term is off. Public for the standalone test. */
int Cloud_Scheme1_Jac_Liquids( const CloudScheme *cl, int level, const double *y_level, double dFdq[2][2] );

/* Scheme 1 settling of the droplet constituents over the whole column (y, ydot: NLEVEL*NVAR):
 * add the donor-cell flux divergence to ydot, and its frozen-velocity derivative to the
 * column-wide CSR Jacobian J_data (row pointers xa, layout of jacobian_layout.h). No-ops unless
 * scheme == 1. */
void Cloud_Settling_Rhs( const CloudScheme *cl, const double *y, double *ydot );
void Cloud_Settling_Jac( const CloudScheme *cl, const double *y, double *J_data, const int *xa );

#endif /* SNAPE_CLOUD_H */
