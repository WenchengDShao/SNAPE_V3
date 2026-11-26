/* Standalone test of the radiation scheme (src/radiation.c, headers/radiation.h, docs/adr/0016).
 *
 * It needs no input file and no MKL: every check plants its own inputs and calls one of the three
 * steps of an update through the interface the model's own Radiation_Update uses.
 *
 *   step 2, Radiation_Two_Stream, on planted layer optics:
 *     1. pure absorption: the direct beam is Beer's law along the slant path, there is no diffuse
 *        flux, the actinic flux is the mean of the beam at the two interfaces of the level;
 *     2. near-conservative scattering: what enters the column leaves it, i.e. the net flux is the
 *        same at every interface (to what the cap of the single-scattering albedo at 1 - 1e-8 and
 *        the convergence threshold allow), and no flux is negative;
 *     3. the bottom albedo: the upward diffuse flux at the bottom is the albedo times what arrives
 *        there; reflected light crosses an absorbing column as exp(-tau/EDDCOEF); with an albedo
 *        of 1 under a conservative column everything comes back out of the top;
 *     4. cold and warm start: the same field from a zero field and from a neighbouring field, the
 *        warm start in fewer pairs of sweeps; a converged field is confirmed in one pair;
 *     7. the actinic flux of a scattering column: what the layers absorb (the change of the net
 *        flux across each) is their absorption optical depth times the actinic flux the step
 *        returns, in thin layers; added on 2026-11-17 because a mutation of the code that left the
 *        diffuse part out of the actinic flux passed checks 1 to 6;
 *   step 3, Radiation_Photolysis_Rates, on planted actinic fluxes:
 *     5. the wavelength integration: integrands whose integral over the two-resolution grid is
 *        known in closed form, and a structured one against the trapezoid rule written out with
 *        weights taken from the grid itself; the per-level table, the branching ratio, the
 *        diurnal factor; no other position of k_coef is written;
 *   step 1, Radiation_Layer_Optics, on a planted absorber list and state:
 *     6. the optics of the column: optical depth, single-scattering albedo and asymmetry factor
 *        against the definitions written out in another order of summation, with an absorber on a
 *        per-level table, two scatterers of different asymmetry, empty levels and a wavelength
 *        range where nothing absorbs.
 *
 * The wavelength axis is used as a parameter axis: the solve treats every wavelength as a column
 * of its own, so one call runs NWAVE13 columns of different optical depth or albedo.
 *
 * The tolerances of checks 2 and 4 record what the scheme delivers today (2026-11-17), with
 * margin; they are not derived. The test is built for the configured network's counts (NLEVEL,
 * NCRSAB, IRAYLEIGH, NPHOTO, ...) and plants inputs for whatever they are.
 *
 * Build and run: make test (from snape_mkl_v2.3/). */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/utils.h"
#include "headers/radiation.h"

static int nfail = 0;
#define FAIL(...) do { nfail++; if ( nfail <= 30 ) { printf("  FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

/* relative difference of a and b, measured against floor where both are smaller */
static double rel( double a, double b, double floor )
{
    double s = fmax( fmax(fabs(a), fabs(b)), floor );
    return ( s > 0.0 ) ? fabs(a - b)/s : 0.0;
}

/* --------------------------------------------------------------------------------------------- */
/* planted columns for the two-stream step                                                       */
/* --------------------------------------------------------------------------------------------- */

static LayerOptics      lo, lo2;
static RadiationFluxes  fl, fl2;
static double           waves[NWAVE13], stel[NWAVE13];
static double         **actinic, **actinic2;
static double           shape[NLEVEL];      /* share of the column's optical depth in every level */

#define SLANT 63.0      /* degrees: the shipped beam angle */

static double mu0_of( double slant ) { return cos(slant*PI/180.0); }

/* a cloud around 55 % of the column's height over a thin background */
static void column_shape( void )
{
    double sum = 0.0;
    int i;
    for ( i=0;i<NLEVEL;++i ) {
        const double x = ( i - 0.55*NLEVEL )/( 0.12*NLEVEL );
        shape[i] = exp(-x*x) + 0.003;
        sum += shape[i];
    }
    for ( i=0;i<NLEVEL;++i ) { shape[i] /= sum; }
}

/* total optical depth of column j: geometric from tmin to tmax along the wavelength axis */
static double tau_column( int j, double tmin, double tmax )
{
    return tmin * pow( tmax/tmin, j/(NWAVE13 - 1.0) );
}

/* layer optics with the optical depth of column j spread by shape[], the single-scattering albedo
 * 1 - eps(j) with eps geometric from eps0 (column 0) to eps1 (the last column), and one asymmetry
 * factor */
static void plant_optics( LayerOptics *o, double tmin, double tmax, double eps0, double eps1, double g )
{
    int i, j;
    for ( j=0;j<NWAVE13;++j ) {
        const double t = tau_column(j, tmin, tmax);
        const double eps = ( eps0 == eps1 ) ? eps0 : eps0 * pow( eps1/eps0, j/(NWAVE13 - 1.0) );
        for ( i=0;i<NLEVEL;++i ) {
            o->dtau[i][j] = shape[i]*t;
            o->w0[i][j]   = 1.0 - eps;
            o->g0[i][j]   = g;
        }
    }
}

static void zero_field( RadiationFluxes *f ) { memset( f, 0, sizeof(*f) ); }

/* optical depth above (ab = 1) or below (ab = 0) interface i of column j, summed like the solve does */
static double tau_above( const LayerOptics *o, int i, int j )
{
    double t = 0.0;
    int l;
    for ( l=NLEVEL-1;l>=i;--l ) { t = o->dtau[l][j] + t; }
    return t;
}
static double tau_below( const LayerOptics *o, int i, int j )
{
    double t = 0.0;
    int l;
    for ( l=0;l<i;++l ) { t += o->dtau[l][j]; }
    return t;
}

/* net downward flux through interface i of column j: the direct beam through the horizontal plus
 * the downward minus the upward diffuse flux */
static double net_down( const RadiationFluxes *f, int i, int j, double mu0 )
{
    return mu0*f->direct_beam[i][j] + f->diffuse_down[i][j] - f->diffuse_up[i][j];
}

/* --------------------------------------------------------------------------------------------- */
/* 1. pure absorption                                                                            */
/* --------------------------------------------------------------------------------------------- */
static void test_pure_absorption( void )
{
    const double mu0 = mu0_of(SLANT);
    double worst_beam = 0.0, worst_act = 0.0, worst_diff = 0.0;
    int i, j, nsweep;

    plant_optics( &lo, 1.0e-4, 60.0, 1.0, 1.0, 0.0 );      /* w0 = 0 */
    zero_field( &fl );
    nsweep = Radiation_Two_Stream( &lo, stel, waves, SLANT, 0.0, &fl, actinic );
    if ( nsweep != 1 ) FAIL("pure absorption: %d pairs of sweeps, expected 1 (nothing to iterate)", nsweep);
    for ( j=0;j<NWAVE13;++j ) {
        for ( i=0;i<NINTERF;++i ) {
            const double want = stel[j]*exp( -tau_above(&lo, i, j)/mu0 );
            const double e = rel( fl.direct_beam[i][j], want, 0.0 );
            if ( e > worst_beam ) worst_beam = e;
            if ( e > 1.0e-12 ) FAIL("pure absorption: direct beam at interface %d, column %d: %.15e, Beer's law %.15e", i, j, fl.direct_beam[i][j], want);
            if ( fabs(fl.diffuse_up[i][j]) > worst_diff )   worst_diff = fabs(fl.diffuse_up[i][j]);
            if ( fabs(fl.diffuse_down[i][j]) > worst_diff ) worst_diff = fabs(fl.diffuse_down[i][j]);
            if ( fl.diffuse_up[i][j] != 0.0 || fl.diffuse_down[i][j] != 0.0 )
                FAIL("pure absorption: diffuse flux at interface %d, column %d: up %e, down %e, expected none", i, j, fl.diffuse_up[i][j], fl.diffuse_down[i][j]);
        }
        for ( i=0;i<NLEVEL;++i ) {
            const double want = 0.5*( fl.direct_beam[i][j] + fl.direct_beam[i+1][j] )/CONST_hc*waves[j];
            const double e = rel( actinic[i][j], want, 0.0 );
            if ( e > worst_act ) worst_act = e;
            if ( e > 1.0e-12 ) FAIL("pure absorption: actinic flux at level %d, column %d: %.15e, expected %.15e", i, j, actinic[i][j], want);
        }
    }
    printf("test_radiation: 1. pure absorption, %d columns of optical depth 1e-4 to 60: direct beam against Beer's law within %.1e, "
           "largest diffuse flux %.1e, actinic flux within %.1e, %d pair of sweeps\n", NWAVE13, worst_beam, worst_diff, worst_act, nsweep);
}

/* --------------------------------------------------------------------------------------------- */
/* 2. near-conservative scattering                                                               */
/* --------------------------------------------------------------------------------------------- */
#define TOL_CONSERVATION 2.0e-5     /* of the incident flux; recorded 2026-11-17 (largest seen: 2.5e-6, at optical depth 30) */

static void test_conservation( void )
{
    const double mu0 = mu0_of(SLANT);
    const double gs[3] = { 0.0, 0.74, 0.85 };
    int c, i, j;

    for ( c=0;c<3;++c ) {
        double worst = 0.0, lowest = 0.0, refl_min = 2.0, refl_max = -1.0;
        int nsweep, jworst = 0;
        plant_optics( &lo, 1.0e-3, 30.0, 1.0e-8, 1.0e-8, gs[c] );      /* w0 at the cap, 1 - 1e-8 */
        zero_field( &fl );
        nsweep = Radiation_Two_Stream( &lo, stel, waves, SLANT, 0.0, &fl, actinic );
        if ( nsweep >= PHOTO_ITER_MAX ) FAIL("conservation, g = %.2f: not converged in %d pairs of sweeps", gs[c], nsweep);
        for ( j=0;j<NWAVE13;++j ) {
            const double in  = mu0*stel[j];
            const double top = net_down( &fl, NINTERF-1, j, mu0 );
            const double refl = fl.diffuse_up[NINTERF-1][j]/in;
            if ( refl < refl_min ) refl_min = refl;
            if ( refl > refl_max ) refl_max = refl;
            for ( i=0;i<NINTERF;++i ) {
                const double e = fabs( net_down( &fl, i, j, mu0 ) - top )/in;
                if ( e > worst ) { worst = e; jworst = j; }
                if ( fl.diffuse_up[i][j]/in < lowest )   lowest = fl.diffuse_up[i][j]/in;
                if ( fl.diffuse_down[i][j]/in < lowest ) lowest = fl.diffuse_down[i][j]/in;
            }
        }
        if ( worst > TOL_CONSERVATION )
            FAIL("conservation, g = %.2f: the net flux changes by %.3e of the incident flux inside the column (optical depth %.3g), tolerance %.1e",
                 gs[c], worst, tau_column(jworst, 1.0e-3, 30.0), TOL_CONSERVATION);
        if ( lowest < -1.0e-12 ) FAIL("conservation, g = %.2f: a negative diffuse flux, %.3e of the incident flux", gs[c], lowest);
        if ( !( refl_min >= 0.0 && refl_max <= 1.0 + TOL_CONSERVATION ) )
            FAIL("conservation, g = %.2f: reflected fraction %.6f to %.6f outside [0, 1]", gs[c], refl_min, refl_max);
        printf("test_radiation: 2. conservative scattering, g = %.2f, optical depth 1e-3 to 30, black bottom: net flux constant through the "
               "column within %.1e of the incident flux (worst at optical depth %.3g), reflected fraction %.4f to %.4f, %d pairs of sweeps\n",
               gs[c], worst, tau_column(jworst, 1.0e-3, 30.0), refl_min, refl_max, nsweep);
    }
}

/* --------------------------------------------------------------------------------------------- */
/* 3. the bottom albedo                                                                          */
/* --------------------------------------------------------------------------------------------- */
static void test_bottom_albedo( void )
{
    const double mu0 = mu0_of(SLANT);
    const double albedos[3] = { 0.3, 0.6, 1.0 };
    double worst_bc = 0.0, worst_refl = 0.0, worst_back = 0.0;
    int a, i, j, nsweep = 0;

    /* (a) the boundary condition itself, on a scattering and absorbing column */
    for ( a=0;a<3;++a ) {
        plant_optics( &lo, 1.0e-2, 8.0, 0.5, 1.0e-4, 0.7 );     /* w0 from 0.5 to 0.9999 */
        zero_field( &fl );
        nsweep = Radiation_Two_Stream( &lo, stel, waves, SLANT, albedos[a], &fl, actinic );
        if ( nsweep >= PHOTO_ITER_MAX ) FAIL("bottom albedo %.1f: not converged in %d pairs of sweeps", albedos[a], nsweep);
        for ( j=0;j<NWAVE13;++j ) {
            const double want = albedos[a]*( fl.diffuse_down[0][j] + mu0*fl.direct_beam[0][j] );
            const double e = rel( fl.diffuse_up[0][j], want, 0.0 );
            if ( e > worst_bc ) worst_bc = e;
            if ( e > 1.0e-14 ) FAIL("bottom albedo %.1f, column %d: upward flux at the bottom %.15e, albedo x arriving flux %.15e", albedos[a], j, fl.diffuse_up[0][j], want);
        }
    }
    /* (b) pure absorption over a reflecting bottom: the reflected light is the only diffuse flux
     *     and crosses the layers as exp(-tau/EDDCOEF) */
    plant_optics( &lo, 1.0e-3, 5.0, 1.0, 1.0, 0.0 );
    zero_field( &fl );
    nsweep = Radiation_Two_Stream( &lo, stel, waves, SLANT, 0.6, &fl, actinic );
    for ( j=0;j<NWAVE13;++j ) {
        const double at_bottom = 0.6*mu0*fl.direct_beam[0][j];
        for ( i=0;i<NINTERF;++i ) {
            const double want = at_bottom*exp( -tau_below(&lo, i, j)/EDDCOEF );
            const double e = rel( fl.diffuse_up[i][j], want, 1.0e-300 );
            if ( e > worst_refl ) worst_refl = e;
            if ( e > 1.0e-11 ) FAIL("reflected light in an absorbing column: interface %d, column %d: %.15e, expected %.15e", i, j, fl.diffuse_up[i][j], want);
            if ( fl.diffuse_down[i][j] != 0.0 ) FAIL("reflected light in an absorbing column: a downward diffuse flux %e at interface %d, column %d", fl.diffuse_down[i][j], i, j);
        }
    }
    /* (c) an albedo of 1 under a conservative column: nothing is absorbed anywhere, so the net
     *     flux is zero at every interface and all of the incident flux leaves through the top */
    plant_optics( &lo, 1.0e-3, 10.0, 1.0e-8, 1.0e-8, 0.74 );
    zero_field( &fl );
    nsweep = Radiation_Two_Stream( &lo, stel, waves, SLANT, 1.0, &fl, actinic );
    if ( nsweep >= PHOTO_ITER_MAX ) FAIL("albedo 1 under a conservative column: not converged in %d pairs of sweeps", nsweep);
    for ( j=0;j<NWAVE13;++j ) {
        for ( i=0;i<NINTERF;++i ) {
            const double e = fabs( net_down( &fl, i, j, mu0 ) )/( mu0*stel[j] );
            if ( e > worst_back ) worst_back = e;
        }
    }
    if ( worst_back > TOL_CONSERVATION ) FAIL("albedo 1 under a conservative column: a net flux of %.3e of the incident flux", worst_back);
    printf("test_radiation: 3. bottom albedo 0.3, 0.6, 1: upward flux at the bottom = albedo x arriving flux within %.1e; reflected light through "
           "an absorbing column against exp(-tau/%.1f) within %.1e; albedo 1 under a conservative column: net flux at most %.1e of the incident "
           "flux (%d pairs of sweeps)\n", worst_bc, (double)EDDCOEF, worst_refl, worst_back, nsweep);
}

/* --------------------------------------------------------------------------------------------- */
/* 4. cold and warm start                                                                        */
/* --------------------------------------------------------------------------------------------- */
#define TOL_START 1.0e-5    /* cold against warm field, relative; recorded 2026-11-17 (largest seen: 7e-7) */

static double field_difference( const RadiationFluxes *p, const RadiationFluxes *q )
{
    double worst = 0.0;
    int i, j;
    for ( i=0;i<NINTERF;++i ) {
        for ( j=0;j<NWAVE13;++j ) {
            const double floor = 1.0e-9*stel[j];
            double e = rel( p->diffuse_up[i][j], q->diffuse_up[i][j], floor );
            if ( e > worst ) worst = e;
            e = rel( p->diffuse_down[i][j], q->diffuse_down[i][j], floor );
            if ( e > worst ) worst = e;
            e = rel( p->direct_beam[i][j], q->direct_beam[i][j], floor );
            if ( e > worst ) worst = e;
        }
    }
    return worst;
}

static void test_cold_and_warm_start( void )
{
    int i, j, n_cold, n_again, n_cold2, n_warm2;
    double d_again, d_start;

    plant_optics( &lo, 1.0e-2, 20.0, 0.3, 1.0e-6, 0.74 );      /* w0 from 0.7 to 0.999999 */
    zero_field( &fl );
    n_cold = Radiation_Two_Stream( &lo, stel, waves, SLANT, 0.2, &fl, actinic );
    if ( n_cold >= PHOTO_ITER_MAX ) FAIL("cold start: not converged in %d pairs of sweeps", n_cold);

    /* the converged field is confirmed at once, and stays where it is */
    memcpy( &fl2, &fl, sizeof(fl) );
    n_again = Radiation_Two_Stream( &lo, stel, waves, SLANT, 0.2, &fl2, actinic2 );
    d_again = field_difference( &fl, &fl2 );
    if ( n_again != 1 ) FAIL("a converged field took %d pairs of sweeps to confirm, expected 1", n_again);
    if ( d_again > 10.0*PHOTO_ITER_TOL ) FAIL("a converged field moved by %.3e when solved again", d_again);

    /* a neighbouring column (2 %% more optical depth): from the old field and from zero */
    for ( i=0;i<NLEVEL;++i ) {
        for ( j=0;j<NWAVE13;++j ) {
            lo2.dtau[i][j] = 1.02*lo.dtau[i][j]; lo2.w0[i][j] = lo.w0[i][j]; lo2.g0[i][j] = lo.g0[i][j];
        }
    }
    n_warm2 = Radiation_Two_Stream( &lo2, stel, waves, SLANT, 0.2, &fl2, actinic2 );    /* fl2: the old field */
    zero_field( &fl );
    n_cold2 = Radiation_Two_Stream( &lo2, stel, waves, SLANT, 0.2, &fl, actinic );
    d_start = field_difference( &fl, &fl2 );
    if ( !( n_warm2 < n_cold2 ) ) FAIL("the warm start took %d pairs of sweeps, the cold start %d: expected fewer", n_warm2, n_cold2);
    if ( d_start > TOL_START ) FAIL("cold and warm start differ by %.3e, tolerance %.1e", d_start, TOL_START);
    for ( i=0;i<NLEVEL;++i ) {
        for ( j=0;j<NWAVE13;++j ) {
            if ( rel( actinic[i][j], actinic2[i][j], 1.0e-9*stel[j]/CONST_hc*waves[j] ) > TOL_START )
                { FAIL("cold and warm start: actinic flux at level %d, column %d: %e against %e", i, j, actinic[i][j], actinic2[i][j]); i = NLEVEL; break; }
        }
    }
    printf("test_radiation: 4. cold and warm start, single-scattering albedo 0.7 to 0.999999, optical depth 0.01 to 20, albedo 0.2: cold %d pairs "
           "of sweeps; the converged field confirmed in %d (moved %.1e); 2 %% more optical depth: warm %d, cold %d pairs, fields within %.1e\n",
           n_cold, n_again, d_again, n_warm2, n_cold2, d_start);
}

/* --------------------------------------------------------------------------------------------- */
/* 7. the actinic flux of a scattering column                                                    */
/* --------------------------------------------------------------------------------------------- */
#define TOL_ACTINIC 5.0e-4      /* relative; the layers are thin, not infinitesimal; recorded 2026-11-17 (largest seen: 4e-5 for a
                                   column, 3e-4 of the mean layer for a single layer, which is held to ten times this) */

static void test_actinic_flux( void )
{
    const double mu0 = mu0_of(SLANT);
    double worst_column = 0.0, worst_layer = 0.0, share_min = 2.0, share_max = -1.0;
    int i, j, nsweep;

    /* thin layers: columns of optical depth 1e-3 to 0.5, single-scattering albedo 0.2 to 0.95 */
    plant_optics( &lo, 1.0e-3, 0.5, 0.8, 0.05, 0.6 );
    zero_field( &fl );
    nsweep = Radiation_Two_Stream( &lo, stel, waves, SLANT, 0.3, &fl, actinic );
    if ( nsweep >= PHOTO_ITER_MAX ) FAIL("actinic flux: not converged in %d pairs of sweeps", nsweep);
    for ( j=0;j<NWAVE13;++j ) {
        double absorbed = 0.0, predicted = 0.0, direct = 0.0;
        for ( i=0;i<NLEVEL;++i ) {
            /* the energy the layer keeps, and what its absorption optical depth takes from the
             * actinic flux (converted back from photons to energy) */
            const double kept = net_down( &fl, i+1, j, mu0 ) - net_down( &fl, i, j, mu0 );
            const double want = ( 1.0 - lo.w0[i][j] )*lo.dtau[i][j]*actinic[i][j]*CONST_hc/waves[j];
            absorbed += kept; predicted += want;
            direct += ( 1.0 - lo.w0[i][j] )*lo.dtau[i][j]*0.5*( fl.direct_beam[i][j] + fl.direct_beam[i+1][j] );
        }
        for ( i=0;i<NLEVEL;++i ) {
            const double kept = net_down( &fl, i+1, j, mu0 ) - net_down( &fl, i, j, mu0 );
            const double want = ( 1.0 - lo.w0[i][j] )*lo.dtau[i][j]*actinic[i][j]*CONST_hc/waves[j];
            const double e = fabs( kept - want )/predicted*NLEVEL;      /* against the mean layer of the column */
            if ( e > worst_layer ) worst_layer = e;
        }
        {
            const double e = rel( absorbed, predicted, 0.0 ), share = 1.0 - direct/predicted;
            if ( e > worst_column ) worst_column = e;
            if ( e > TOL_ACTINIC ) FAIL("actinic flux, column %d (optical depth %.3g): the layers absorb %.6e, the actinic flux says %.6e", j, tau_column(j, 1.0e-3, 0.5), absorbed, predicted);
            if ( share < share_min ) share_min = share;
            if ( share > share_max ) share_max = share;
        }
    }
    if ( worst_layer > 10.0*TOL_ACTINIC ) FAIL("actinic flux: a layer's absorption differs from its actinic flux by %.3e of the column's mean layer", worst_layer);
    if ( !( share_max > 0.2 ) ) FAIL("actinic flux: the diffuse field carries at most %.3f of the absorption; the check does not test it", share_max);
    printf("test_radiation: 7. actinic flux of a scattering column (optical depth 1e-3 to 0.5, single-scattering albedo 0.2 to 0.95, albedo 0.3): "
           "absorbed flux of the column = absorption optical depth x actinic flux within %.1e (a single layer within %.1e of the mean layer); the "
           "diffuse field carries %.2f to %.2f of it; %d pairs of sweeps\n", worst_column, worst_layer, share_min, share_max, nsweep);
}

/* --------------------------------------------------------------------------------------------- */
/* 5. the wavelength integration                                                                 */
/* --------------------------------------------------------------------------------------------- */
static PhotolysisTables ph;

static void test_wavelength_integration( void )
{
    const double diurnal = 0.37;
    const int    istrt = NTWOBODY + NTHREEBODY;
    const double SENTINEL = -7.0;
    double *k_coef = (double*)malloc( (size_t)NLEVEL*NREACT*sizeof(double) );
    double *table  = (double*)malloc( (size_t)NLEVEL*NWAVE13*sizeof(double) );
    double  wq[NWAVE13];        /* trapezoid weights taken from the grid itself */
    double  a[NLEVEL], b[NLEVEL];
    double  worst_lin = 0.0, worst_gen = 0.0, worst_lev = 0.0;
    const double int_1 = WAVE3 - WAVE1, int_lambda = 0.5*( (double)WAVE3*WAVE3 - (double)WAVE1*WAVE1 );
    int i, j, k, p_lin = 0, p_gen = ( NPHOTO > 1 ) ? 1 : -1, p_lev = ( NPHOTO > 2 ) ? NPHOTO-1 : -1, nother = 0;

    wq[0] = 0.5*( waves[1] - waves[0] );
    for ( k=1;k<NWAVE13-1;++k ) { wq[k] = 0.5*( waves[k+1] - waves[k-1] ); }
    wq[NWAVE13-1] = 0.5*( waves[NWAVE13-1] - waves[NWAVE13-2] );

    memset( &ph, 0, sizeof(ph) );
    /* the planted actinic flux of level i is a_i + b_i lambda: the trapezoid rule is exact for it */
    for ( i=0;i<NLEVEL;++i ) {
        a[i] = 3.0e12*( 1.0 + 0.1*i ); b[i] = 2.0e10*( 1.0 + 0.03*i*i );
        for ( k=0;k<NWAVE13;++k ) { actinic[i][k] = a[i] + b[i]*waves[k]; }
    }
    /* photolysis p_lin: a constant cross section and a branching ratio of 1/4 */
    for ( k=0;k<NWAVE13;++k ) { ph.cross[p_lin][k] = 2.0e-18; ph.branch[p_lin][k] = 0.25; }
    /* photolysis p_gen: a banded cross section and a branching ratio that falls with wavelength */
    if ( p_gen >= 0 ) {
        for ( k=0;k<NWAVE13;++k ) {
            const double x = ( waves[k] - 215.0 )/30.0;
            ph.cross[p_gen][k]  = 1.0e-17*exp(-x*x)*( 1.0 + 0.3*sin(0.7*waves[k]) ) + 1.0e-21;
            ph.branch[p_gen][k] = 1.0/( 1.0 + waves[k]/400.0 );
        }
    }
    /* photolysis p_lev: a per-level table (constant in wavelength, different at every level); its
     * single table holds a decoy that must not be used */
    if ( p_lev >= 0 ) {
        for ( i=0;i<NLEVEL;++i ) { for ( k=0;k<NWAVE13;++k ) { table[(size_t)i*NWAVE13+k] = 4.0e-19*( 1.0 + 0.5*i ); } }
        ph.cross_lev[p_lev] = table;
        for ( k=0;k<NWAVE13;++k ) { ph.cross[p_lev][k] = 1.0e-3; ph.branch[p_lev][k] = 1.0; }
    }

    for ( i=0;i<NLEVEL*NREACT;++i ) { k_coef[i] = SENTINEL; }
    Radiation_Photolysis_Rates( actinic, &ph, diurnal, k_coef );

    for ( i=0;i<NLEVEL;++i ) {
        double want, got, e;
        got  = k_coef[i*NREACT+istrt+p_lin];
        want = diurnal*0.25*2.0e-18*( a[i]*int_1 + b[i]*int_lambda );
        e = rel( got, want, 0.0 ); if ( e > worst_lin ) worst_lin = e;
        if ( e > 1.0e-12 ) FAIL("wavelength integration, level %d: %.15e, the closed form gives %.15e", i, got, want);
        if ( p_gen >= 0 ) {
            got = k_coef[i*NREACT+istrt+p_gen];
            want = 0.0;
            for ( k=0;k<NWAVE13;++k ) { want += wq[k]*ph.branch[p_gen][k]*ph.cross[p_gen][k]*actinic[i][k]; }
            want *= diurnal;
            e = rel( got, want, 0.0 ); if ( e > worst_gen ) worst_gen = e;
            if ( e > 1.0e-10 ) FAIL("wavelength integration of a banded cross section, level %d: %.15e, the trapezoid rule on the grid gives %.15e", i, got, want);
        }
        if ( p_lev >= 0 ) {
            got  = k_coef[i*NREACT+istrt+p_lev];
            want = diurnal*4.0e-19*( 1.0 + 0.5*i )*( a[i]*int_1 + b[i]*int_lambda );
            e = rel( got, want, 0.0 ); if ( e > worst_lev ) worst_lev = e;
            if ( e > 1.0e-12 ) FAIL("wavelength integration with a per-level table, level %d: %.15e, expected %.15e", i, got, want);
        }
        for ( j=0;j<NREACT;++j ) {
            if ( j < istrt ) {
                if ( k_coef[i*NREACT+j] != SENTINEL ) { FAIL("level %d: position %d of k_coef, not a photolysis, was written", i, j); }
                else nother++;
            } else if ( j-istrt != p_lin && j-istrt != p_gen && j-istrt != p_lev && k_coef[i*NREACT+j] != 0.0 ) {
                FAIL("level %d: photolysis %d has no cross section and got the coefficient %e", i, j-istrt, k_coef[i*NREACT+j]);
            }
        }
    }
    printf("test_radiation: 5. wavelength integration on %d levels: a linear integrand against its closed form within %.1e (the grid spans "
           "%.0f nm), a banded cross section against the trapezoid rule with the grid's own weights within %.1e, a per-level table within %.1e; "
           "%d other positions of k_coef untouched\n", NLEVEL, worst_lin, int_1, worst_gen, worst_lev, nother);
    free(k_coef);
    free(table);
}

/* --------------------------------------------------------------------------------------------- */
/* 6. the optics of the column                                                                   */
/* --------------------------------------------------------------------------------------------- */
static AbsorberList ab;

static void test_layer_optics( void )
{
    double *conc_var = (double*)calloc( (size_t)NLEVEL*NVAR, sizeof(double) );
    double *conc_fix = (double*)calloc( (size_t)NLEVEL*NFIX, sizeof(double) );
    double *table    = (double*)malloc( (size_t)NLEVEL*NWAVE13*sizeof(double) );
    double  dz[NLEVEL];
    double  worst_tau = 0.0, worst_w0 = 0.0, worst_g0 = 0.0;
    const int nscat = NCRSAB - IRAYLEIGH;
    const int k_abs = ( IRAYLEIGH > 0 ) ? 0 : -1;                   /* an absorber on its single table */
    const int k_lev = ( IRAYLEIGH > 1 ) ? IRAYLEIGH-1 : -1;         /* an absorber on a per-level table */
    const int k_ray = ( nscat > 0 ) ? IRAYLEIGH : -1;               /* a scatterer of asymmetry CONST_ag0 */
    const int k_mie = ( nscat > 1 ) ? NCRSAB-1 : -1;                /* a scatterer with its own asymmetry */
    const int JCLEAR = 12;      /* in the first JCLEAR columns nothing absorbs */
    int i, j, k, ncapped = 0, nempty = 0;

    memset( &ab, 0, sizeof(ab) );
    /* every entry is a species: alternately a variable and a fixed one */
    for ( k=0;k<NCRSAB;++k ) { ab.species[k] = ( k % 2 == 0 ) ? ( k/2 ) % NVAR : NVAR + ( k/2 ) % NFIX; }
    for ( i=0;i<NLEVEL;++i ) {
        dz[i] = 2.0e5*( 1.0 + 0.01*i );
        if ( i == 0 || i == NLEVEL/2 ) continue;        /* two empty levels */
        for ( k=0;k<NVAR;++k ) { conc_var[i*NVAR+k] = 1.0e10*( 1.0 + k )*( 1.0 + 0.1*i ); }
        for ( k=0;k<NFIX;++k ) { conc_fix[i*NFIX+k] = 3.0e12*( 1.0 + 2.0*k )/( 1.0 + 0.05*i ); }
    }
    for ( j=0;j<NWAVE13;++j ) {
        const double clear = ( j < JCLEAR ) ? 0.0 : 1.0;
        if ( k_abs >= 0 ) ab.cross[k_abs][j] = clear*1.0e-18*( 1.0 + (double)j/NWAVE13 );
        if ( k_lev >= 0 ) ab.cross[k_lev][j] = 1.0e-10;             /* a decoy: the per-level table is the one to use */
        if ( k_ray >= 0 ) { ab.cross[k_ray][j] = 3.0e-20*( 1.0 + 1.0e3/( 1.0 + j ) ); ab.asym[k_ray][j] = CONST_ag0; }
        if ( k_mie >= 0 ) { ab.cross[k_mie][j] = 5.0e-19*( 1.0 + 0.2*sin(0.01*j) );   ab.asym[k_mie][j] = 0.74 - 1.0e-4*j; }
        for ( i=0;i<NLEVEL;++i ) { table[(size_t)i*NWAVE13+j] = clear*2.0e-19*( 1.0 + 0.01*i )*( 1.5 + cos(0.02*j) ); }
    }
    if ( k_lev >= 0 ) ab.cross_lev[k_lev] = table;

    Radiation_Layer_Optics( &ab, dz, conc_var, conc_fix, &lo );

    for ( i=0;i<NLEVEL;++i ) {
        for ( j=0;j<NWAVE13;++j ) {
            /* the definitions, summed scatterers first */
            double absn = 0.0, scat = 0.0, scat_g = 0.0, want_tau, want_w0, want_g0, e;
            for ( k=NCRSAB-1;k>=0;--k ) {
                const int s = ab.species[k];
                const double n = ( s < NVAR ) ? conc_var[i*NVAR+s] : conc_fix[i*NFIX+s-NVAR];
                const double sigma = ( k == k_lev ) ? table[(size_t)i*NWAVE13+j] : ab.cross[k][j];
                if ( k >= IRAYLEIGH ) { scat += sigma*n; scat_g += sigma*n*ab.asym[k][j]; }
                else                  { absn += sigma*n; }
            }
            want_tau = ( absn + scat )*dz[i];
            want_w0  = ( absn + scat > 0.0 ) ? scat/( absn + scat ) : 0.0;
            if ( want_w0 > 1.0 - 1.0e-8 ) { want_w0 = 1.0 - 1.0e-8; ncapped++; }
            want_g0  = ( scat > 0.0 ) ? scat_g/scat : CONST_ag0;
            if ( absn + scat == 0.0 ) nempty++;
            e = rel( lo.dtau[i][j], want_tau, 0.0 ); if ( e > worst_tau ) worst_tau = e;
            if ( e > 1.0e-12 ) FAIL("layer optics: optical depth at level %d, wavelength %d: %.15e, expected %.15e", i, j, lo.dtau[i][j], want_tau);
            e = fabs( lo.w0[i][j] - want_w0 ); if ( e > worst_w0 ) worst_w0 = e;
            if ( e > 1.0e-12 ) FAIL("layer optics: single-scattering albedo at level %d, wavelength %d: %.15f, expected %.15f", i, j, lo.w0[i][j], want_w0);
            e = fabs( lo.g0[i][j] - want_g0 ); if ( e > worst_g0 ) worst_g0 = e;
            if ( e > 1.0e-12 ) FAIL("layer optics: asymmetry factor at level %d, wavelength %d: %.15f, expected %.15f", i, j, lo.g0[i][j], want_g0);
        }
    }
    if ( nscat > 0 && IRAYLEIGH > 0 && ncapped == 0 ) FAIL("layer optics: no point reached the cap of the single-scattering albedo; the check is vacuous there");
    if ( nempty == 0 ) FAIL("layer optics: no empty point; the check is vacuous there");
    printf("test_radiation: 6. optics of the column from a planted absorber list (%d absorbers, %d scatterers) and state: optical depth within "
           "%.1e, single-scattering albedo within %.1e, asymmetry factor within %.1e; %d points at the cap 1 - 1e-8, %d empty points\n",
           IRAYLEIGH, nscat, worst_tau, worst_w0, worst_g0, ncapped, nempty);
    free(conc_var); free(conc_fix); free(table);
}

/* --------------------------------------------------------------------------------------------- */
int main( void )
{
    int j;

    Radiation_Wavelengths( waves );
    if ( !( waves[0] == WAVE1 && fabs(waves[NWAVE13-1] - WAVE3) < 1.0e-9 && fabs(waves[NWAVE12-1] - WAVE2) < 1.0e-9 ) )
        FAIL("the wavelength grid runs from %.6f over %.6f to %.6f nm, expected %.1f, %.1f, %.1f", waves[0], waves[NWAVE12-1], waves[NWAVE13-1],
             (double)WAVE1, (double)WAVE2, (double)WAVE3);
    for ( j=1;j<NWAVE13;++j ) { if ( !( waves[j] > waves[j-1] ) ) { FAIL("the wavelength grid does not increase at point %d", j); break; } }
    for ( j=0;j<NWAVE13;++j ) { stel[j] = 1.0 + 0.5*sin(0.01*j); }     /* any positive stellar flux */
    column_shape();
    actinic  = allocate_matrix( NLEVEL, NWAVE13 );
    actinic2 = allocate_matrix( NLEVEL, NWAVE13 );

    test_pure_absorption();
    test_conservation();
    test_bottom_albedo();
    test_cold_and_warm_start();
    test_wavelength_integration();
    test_layer_optics();
    test_actinic_flux();

    free_matrix( actinic, NLEVEL, NWAVE13 );
    free_matrix( actinic2, NLEVEL, NWAVE13 );
    if ( nfail > 0 ) {
        printf("test_radiation: %d check(s) FAILED\n", nfail);
        return EXIT_FAILURE;
    }
    printf("test_radiation: all checks passed\n");
    return EXIT_SUCCESS;
}
