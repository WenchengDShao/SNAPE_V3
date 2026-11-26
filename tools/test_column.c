/* Standalone test of the column system (src/deriv_jacob.c, headers/deriv_jacob.h; docs/adr/0019,
 * 2026-11-18): its set-up, the refresh of the rate coefficients, the right-hand side, the
 * Jacobian and the budget terms; and of the special-reaction forms (src/update_rcoef.c). No MKL.
 *
 *     tools/test_column <config.ini>            (make test runs it on CONFIG)
 *
 * The column is built as main() builds it: the configuration's files are read by the model's own
 * readers, the cloud scheme by Read_Cloud, the radiation scheme by Read_Radiation, the column by
 * Column_Setup. Beside that column the test builds others through the same constructor, with the
 * chemistry switched off (rate parameters of zero) or with another cloud scheme, to look at one
 * process at a time. It writes no field of a ColumnSystem.
 *
 * What is checked:
 *   1. the special-reaction forms at points worked out here from their definitions, and that the
 *      rows of a table are applied in file order;
 *   2. the set-up: the base rate coefficients, the layer thicknesses, the diffusion coefficients
 *      at the interfaces, the pattern of the Jacobian and the four slot functions of its layout;
 *   3. the refresh: a fresh copy of the base coefficients every time, the special reactions on
 *      top, the photolysis coefficients of the radiation scheme for the state it is handed;
 *   4. THE JACOBIAN AGAINST FINITE DIFFERENCES OF THE RIGHT-HAND SIDE, every column of the
 *      matrix (level x species), on the shipped start state and on a planted one, under the
 *      configured cloud scheme, Scheme 0 and none: chemistry, cloud exchange, diffusion and the
 *      pinned rows together, and that nothing outside the pattern depends on anything. Two parts
 *      of the Jacobian are approximations by design and are treated as such: the settling
 *      velocity is frozen (its part is taken out of both sides; tools/test_cloud.c checks it on
 *      its own), and the derivatives of Scheme 1's term with respect to the droplet liquids are
 *      secants (a looser tolerance);
 *   5. the transport term alone against the flux form written out here, and that it conserves
 *      the column of every species that is not pinned, up to the boundary fluxes;
 *   6. chemistry off, cloud on: exchange, settling and diffusion together conserve the column of
 *      every condensible family (a vapour and its condensed species) that is not pinned;
 *   7. the budget terms: chemistry + cloud + transport is the right-hand side, the transport
 *      term is diffusion plus settling, a pinned species gets the residual that keeps it fixed.
 * tools/mutate_column.py puts deliberate errors into the two sources and requires this test to
 * fail.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "headers/Parameters.h"
#include "headers/Constants.h"
#include "headers/structs_integ.h"
#include "headers/config.h"
#include "headers/initialize.h"
#include "headers/text_input.h"
#include "headers/utils.h"
#include "headers/update_rcoef.h"
#include "headers/cloud.h"
#include "headers/radiation.h"
#include "headers/deriv_jacob.h"
#include "headers/network_generated.h"

#include "test_support.h"

#define NTOT (NLEVEL*NVAR)

static RunConfig cfg;
static char spc_var_names[NVAR][MLSPCNM], spc_fix_names[NFIX][MLSPCNM], react_names[NREACT][MLRCTNM];
static double A0_2B[NTWOBODY+1], B0_2B[NTWOBODY+1], C0_2B[NTWOBODY+1];
static double A0_3B[NTHREEBODY+1], B0_3B[NTHREEBODY+1], C0_3B[NTHREEBODY+1];
static double Ainf_3B[NTHREEBODY+1], Binf_3B[NTHREEBODY+1], Cinf_3B[NTHREEBODY+1];
static double zero_2B[NTWOBODY+1], zero_3B[NTHREEBODY+1];
static int    branch_ind[NPHOTO+1];
static double altitude[NLEVEL], alt_interf[NINTERF], temperature[NLEVEL], pressure[NLEVEL], Kzz[NINTERF];
static double ystart[NTOT], conc_fix[NLEVEL*NFIX], yp[NTOT], tstart;
static double Phi_top[NVAR], Phi_bottom[NVAR];
static int    ind_fix_bottom[NFIXBOTTOM+1];
static SpecialReactions special, no_special;
static CloudScheme cloud, cloud0, cloud_none;
/* For the columns that look at one process: a planted grid whose layers are NOT all of one
 * thickness (the shipped grid is uniform, so on it a thickness taken from the wrong level would
 * go unseen), boundary fluxes at the top and at the bottom for many species (the shipped bottom
 * fluxes are all zero), and the cloud schemes on that grid. */
static double p_alt[NLEVEL], p_alti[NINTERF], p_top[NVAR], p_bot[NVAR];
static CloudScheme cloudp, cloudp0, cloudp_none;
static Radiation rad, rad2;      /* rad2: a second radiation scheme from the same files, updated by the test itself */
static ColumnSystem col, col0, coln, col_t, col_c1, col_c0, col_s;
static SpecialReactions one_special;     /* a planted table: one row whose third body is a variable species */

static double M_at(int k) { return conc_fix[k*NFIX+INDSPCM]; }
static int is_pinned(int m) { int i; for ( i=0;i<NFIXBOTTOM;++i ) if ( ind_fix_bottom[i] == m ) return 1; return 0; }

/* a column built by the model's constructor: the model's own (the shipped grid and boundary
 * fluxes, the chemistry, the radiation scheme) under a cloud scheme, or one without chemistry
 * and radiation on the planted grid with the planted fluxes */
static void setup(ColumnSystem *c, int chemistry, const CloudScheme *cl)
{
    if ( chemistry )
        Column_Setup(c, A0_2B, B0_2B, C0_2B, A0_3B, B0_3B, C0_3B, Ainf_3B, Binf_3B, Cinf_3B, &special,
                     temperature, altitude, alt_interf, Kzz, conc_fix, Phi_top, Phi_bottom, ind_fix_bottom, cl, &rad);
    else
        Column_Setup(c, zero_2B, zero_2B, zero_2B, zero_3B, zero_3B, zero_3B, zero_3B, zero_3B, zero_3B, &no_special,
                     temperature, p_alt, p_alti, Kzz, conc_fix, p_top, p_bot, ind_fix_bottom, cl, NULL);
}

/* ========================================================================================
 * 1. The special-reaction forms
 * ======================================================================================== */
static void test_special_forms(void)
{
    const double T = 250.0, M = 1.0e19;
    double k[NREACT+1], cv[NVAR], cf[NFIX], ainf[NTHREEBODY+1], binf[NTHREEBODY+1], cinf[NTHREEBODY+1];
    SpecialReactions sp;
    int i, nform = 0;
    const int t2 = 0, r2 = ( NTWOBODY > 1 ) ? 1 : 0, t3 = NTWOBODY;     /* a two-body target, a reference, a three-body target */
    const int tbv = 0, tbM = NVAR + INDSPCM;                            /* third bodies: a variable species, M */
    double kinf, k0, want, x, fc;

    for ( i=0;i<NVAR;++i ) cv[i] = 1.0e10*(i + 1);
    for ( i=0;i<NFIX;++i ) cf[i] = 3.0e16*(i + 1);
    cf[INDSPCM] = M;
    cv[tbv] = 3.0e17;
    for ( i=0;i<NTHREEBODY;++i ) { ainf[i] = 3.0e-11*(i + 1); binf[i] = 0.5; cinf[i] = 100.0; }
#define ROW(F, TGT, TB, REF, A, B, C, D) do { sp.form[sp.n] = (F); sp.target[sp.n] = (TGT); sp.tb[sp.n] = (TB); sp.ref[sp.n] = (REF); \
                                              sp.a[sp.n] = (A); sp.b[sp.n] = (B); sp.c[sp.n] = (C); sp.d[sp.n] = (D); sp.n++; } while (0)
#define BASE() do { for ( i=0;i<NREACT;++i ) k[i] = 1.0e-12*(i + 1); sp.n = 0; } while (0)
#define APPLY() Update_RCOEF_Special(ainf, binf, cinf, T, cv, cf, k, &sp)

    if ( NTHREEBODY > 0 ) {
        kinf = ainf[0]*pow(T, 0.5)*exp(-100.0/T);
        /* LINDEMANN: k0 kinf / (k0 [TB] + kinf), with M and with a variable species as third body */
        BASE(); k0 = k[t3]; ROW(FORM_LINDEMANN, t3, tbM, -1, 0, 0, 0, 0); APPLY();
        want = k0*kinf/(k0*M + kinf);
        CHECK(close_rel(k[t3], want, 1e-14), "LINDEMANN with M: %.17g, the definition gives %.17g", k[t3], want);
        BASE(); ROW(FORM_LINDEMANN, t3, tbv, -1, 0, 0, 0, 0); APPLY();
        want = k0*kinf/(k0*cv[tbv] + kinf);
        CHECK(close_rel(k[t3], want, 1e-14), "LINDEMANN with a variable species as third body: %.17g, the definition gives %.17g", k[t3], want);
        for ( i=0;i<NREACT;++i ) if ( i != t3 ) CHECK(k[i] == 1.0e-12*(i + 1), "LINDEMANN changed the coefficient of reaction %d, which it does not target", i);
        /* TROE: the same times Fc^x, x = 1/(1 + log10(k0 [TB]/kinf)^2); a constant Fc and Naidoo's two terms */
        BASE(); ROW(FORM_TROE, t3, tbM, -1, 0.6, 0, 0, 0); APPLY();
        x = 1.0/(1.0 + pow(log10(k0*M/kinf), 2.0));
        want = k0*kinf/(k0*M + kinf)*pow(0.6, x);
        CHECK(close_rel(k[t3], want, 1e-13), "TROE with Fc = 0.6: %.17g, the definition gives %.17g", k[t3], want);
        BASE(); ROW(FORM_TROE, t3, tbM, -1, 0.558, 316.0, 0.442, 7442.0); APPLY();
        fc = 0.558*exp(-T/316.0) + 0.442*exp(-T/7442.0);
        want = k0*kinf/(k0*M + kinf)*pow(fc, x);
        CHECK(close_rel(k[t3], want, 1e-13), "TROE with two exponential terms: %.17g, the definition gives %.17g", k[t3], want);
        nform += 2;
    }
    /* REVERSE_EQ: k[ref] / K, K being the target's base value */
    BASE(); ROW(FORM_REVERSE_EQ, t2, -1, t3 < NREACT ? t3 : r2, 0, 0, 0, 0); APPLY();
    want = (1.0e-12*((t3 < NREACT ? t3 : r2) + 1))/(1.0e-12*(t2 + 1));
    CHECK(close_rel(k[t2], want, 1e-14), "REVERSE_EQ: %.17g, k[ref]/K is %.17g", k[t2], want);
    /* CUSTOM_CL2: a (b/T + M) k[ref] */
    BASE(); ROW(FORM_CUSTOM_CL2, t2, -1, r2, 2.5e-3, 7.0e20, 0, 0); APPLY();
    want = 2.5e-3*(7.0e20/T + M)*(1.0e-12*(r2 + 1));
    CHECK(close_rel(k[t2], want, 1e-14), "CUSTOM_CL2: %.17g, the definition gives %.17g", k[t2], want);
    /* PRESCALE_M: k / (a + b M) */
    BASE(); ROW(FORM_PRESCALE_M, t2, -1, -1, 2.0, 3.0e-19, 0, 0); APPLY();
    want = (1.0e-12*(t2 + 1))/(2.0 + 3.0e-19*M);
    CHECK(close_rel(k[t2], want, 1e-14), "PRESCALE_M: %.17g, the definition gives %.17g", k[t2], want);
    nform += 3;
    /* the rows are applied in file order: a row reads what an earlier row wrote, not the base value */
    if ( r2 != t2 ) {
        double first, second;
        BASE(); ROW(FORM_PRESCALE_M, r2, -1, -1, 2.0, 3.0e-19, 0, 0); ROW(FORM_CUSTOM_CL2, t2, -1, r2, 2.5e-3, 7.0e20, 0, 0); APPLY();
        first = k[t2];
        want = 2.5e-3*(7.0e20/T + M)*((1.0e-12*(r2 + 1))/(2.0 + 3.0e-19*M));
        CHECK(close_rel(first, want, 1e-14), "PRESCALE_M then CUSTOM_CL2 reading it: %.17g, in file order it is %.17g", first, want);
        BASE(); ROW(FORM_CUSTOM_CL2, t2, -1, r2, 2.5e-3, 7.0e20, 0, 0); ROW(FORM_PRESCALE_M, r2, -1, -1, 2.0, 3.0e-19, 0, 0); APPLY();
        second = k[t2];
        want = 2.5e-3*(7.0e20/T + M)*(1.0e-12*(r2 + 1));
        CHECK(close_rel(second, want, 1e-14) && !close_rel(first, second, 1e-3), "the two rows in the other order: %.17g, in file order it is %.17g", second, want);
    }
    /* CO_OH_JW06: without a third body only the direct channel is left, k1b,0(T); a third body adds to it */
    {
        double kzero, kM;
        BASE(); ROW(FORM_CO_OH_JW06, t2, tbM, -1, 3.35, 0, 0, 0); cf[INDSPCM] = 0.0; APPLY(); kzero = k[t2];
        want = 1.17e-19*pow(T, 2.053)*exp(139.0/T) + 9.56e-12*pow(T, -0.664)*exp(-167.0/T);
        CHECK(close_rel(kzero, want, 1e-13), "CO_OH_JW06 without a third body: %.17g, the direct channel k1b,0 is %.17g", kzero, want);
        BASE(); ROW(FORM_CO_OH_JW06, t2, tbM, -1, 3.35, 0, 0, 0); cf[INDSPCM] = M; APPLY(); kM = k[t2];
        CHECK(kM > kzero && kM < 10.0*kzero, "CO_OH_JW06 at M = 1e19: %.6g against %.6g without a third body", kM, kzero);
        {   /* the two channels written out again (Joshi & Wang 2006, equations 21-30 as the Venus PCM has them) */
            const double k1a0 = 3.35*M/(1.0/(3.62e-26*pow(T, -2.739)*exp(-20.0/T)) + 1.0/(6.48e-33*pow(T, 0.140)*exp(-57.0/T)));
            const double k1b0 = want;
            const double k1ainf = 1.52e-17*pow(T, 1.858)*exp(28.8/T) + 4.78e-8*pow(T, -1.851)*exp(-318.0/T);
            const double xx = k1a0/(k1ainf - k1b0), yy = k1b0/(k1ainf - k1b0);
            const double fcc = 0.628*exp(-1223.0/T) + (1.0 - 0.628)*exp(-39.0/T) + exp(-T/255.0);
            const double fx = pow(fcc, 1.0/(1.0 + log(xx)*log(xx)));
            CHECK(close_rel(kM, k1a0*((1.0 + yy)/(1.0 + xx))*fx + k1b0*(1.0/(1.0 + xx))*fx, 1e-13), "CO_OH_JW06 at M = 1e19: %.17g against the two channels written out", kM);
        }
    }
    /* HET_NUCLEATION: the free-molecular limit without a third body; Dahneke's expression with one */
    {
        const double Rp = 1.0e-4, alpha = 0.5, ms = 32.0*AMU_G, mg = 44.0*AMU_G, kB = KBOLTZMANN*1.0e7;
        const double vbar = sqrt(8.0*kB*T/(PI*ms));
        const double beta = 3.0/(4.0*PI*pow(2.0*HET_DIAM, 2.0))*sqrt(2.0*PI*kB*T*(ms + mg)/(ms*mg));
        const double Ds = beta/M, Kn = 2.0*Ds/(vbar*Rp);
        BASE(); ROW(FORM_HET_NUCLEATION, t2, tbM, -1, Rp, alpha, 32.0, 44.0); cf[INDSPCM] = 0.0; APPLY();
        CHECK(close_rel(k[t2], alpha*PI*Rp*Rp*vbar, 1e-13), "HET_NUCLEATION without a third body: %.17g, the free-molecular rate is %.17g", k[t2], alpha*PI*Rp*Rp*vbar);
        BASE(); ROW(FORM_HET_NUCLEATION, t2, tbM, -1, Rp, alpha, 32.0, 44.0); cf[INDSPCM] = M; APPLY();
        want = 4.0*PI*Rp*Ds*(1.0 + Kn)/(1.0 + 2.0*Kn*(1.0 + Kn)/alpha);
        CHECK(close_rel(k[t2], want, 1e-13), "HET_NUCLEATION at M = 1e19: %.17g, Dahneke's expression gives %.17g", k[t2], want);
    }
    nform += 2;
#undef ROW
#undef BASE
#undef APPLY
    printf("test_column: 1. the special-reaction forms: %d forms at points worked out from their definitions, a variable species as third "
           "body, the rows applied in file order\n", nform);
}

/* ========================================================================================
 * 2. The set-up
 * ======================================================================================== */
static void test_setup(void)
{
    int k, m, r, i, s, ok;
    for ( k=0;k<NLEVEL;++k ) {
        const double T = temperature[k];
        for ( i=0;i<NTWOBODY;++i )
            CHECK(close_rel(col.k_base[k*NREACT+i], A0_2B[i]*pow(T, B0_2B[i])*exp(-C0_2B[i]/T), 1e-14) || col.k_base[k*NREACT+i] == A0_2B[i]*pow(T, B0_2B[i])*exp(-C0_2B[i]/T),
                  "base coefficient of two-body reaction %d at level %d: %.17g", i, k, col.k_base[k*NREACT+i]);
        for ( i=0;i<NTHREEBODY;++i )
            CHECK(close_rel(col.k_base[k*NREACT+NTWOBODY+i], A0_3B[i]*pow(T, B0_3B[i])*exp(-C0_3B[i]/T), 1e-14) || col.k_base[k*NREACT+NTWOBODY+i] == A0_3B[i]*pow(T, B0_3B[i])*exp(-C0_3B[i]/T),
                  "base coefficient k0 of three-body reaction %d at level %d: %.17g", i, k, col.k_base[k*NREACT+NTWOBODY+i]);
        CHECK(col.dz[k] == alt_interf[k+1] - alt_interf[k], "layer thickness of level %d: %.17g", k, col.dz[k]);
        CHECK(col.temperature[k] == temperature[k], "temperature of level %d", k);
    }
    CHECK(col.Phi_coef[0] == 0.0 && col.Phi_coef[NINTERF-1] == 0.0, "the diffusion coefficient must be zero at the bottom and the top interface: %g %g", col.Phi_coef[0], col.Phi_coef[NINTERF-1]);
    for ( k=1;k<NLEVEL;++k ) {
        const double want = -Kzz[k]*0.5*(M_at(k) + M_at(k-1))/(altitude[k] - altitude[k-1]);
        CHECK(close_rel(col.Phi_coef[k], want, 1e-14), "diffusion coefficient at interface %d: %.17g, -Kzz M / dz is %.17g", k, col.Phi_coef[k], want);
    }
    for ( i=0;i<NVAR;++i ) CHECK(col.Phi_top[i] == Phi_top[i] && col.Phi_bottom[i] == Phi_bottom[i], "boundary fluxes of %s", spc_var_names[i]);
    for ( i=0;i<NFIXBOTTOM;++i ) CHECK(col.ind_fix_bottom[i] == ind_fix_bottom[i], "pinned species %d", i);
    CHECK(col.special.n == special.n, "the special reactions: %d rows, the file has %d", col.special.n, special.n);

    /* the pattern and the layout's four functions */
    CHECK(col.nnz == NLEVEL*NNZ_LEV + 2*NVAR*(NLEVEL-1) && col.xa[0] == 0 && col.xa[NTOT] == col.nnz, "the pattern has %d entries", col.nnz);
    ok = 1;
    for ( r=0;r<NTOT;++r ) for ( s=col.xa[r]+1;s<col.xa[r+1];++s ) if ( col.asub[s] <= col.asub[s-1] ) ok = 0;
    CHECK(ok, "the columns of a row of the pattern must ascend");
    for ( k=0;k<NLEVEL;++k ) for ( m=0;m<NVAR;++m ) {
        r = k*NVAR + m;
        CHECK(col.asub[Jac_Slot_Diag(col.xa, k, m)] == r, "Jac_Slot_Diag of level %d species %d addresses column %d", k, m, col.asub[Jac_Slot_Diag(col.xa, k, m)]);
        if ( k > 0 )        CHECK(col.asub[Jac_Slot_Below(col.xa, k, m)] == r - NVAR, "Jac_Slot_Below of level %d species %d addresses column %d", k, m, col.asub[Jac_Slot_Below(col.xa, k, m)]);
        if ( k < NLEVEL-1 ) CHECK(col.asub[Jac_Slot_Above(col.xa, k, m)] == r + NVAR, "Jac_Slot_Above of level %d species %d addresses column %d", k, m, col.asub[Jac_Slot_Above(col.xa, k, m)]);
        for ( s=gen_xa_lev[m];s<gen_xa_lev[m+1];++s )
            CHECK(col.asub[Jac_Slot_Chem(col.xa, k, m) + (s - gen_xa_lev[m])] == k*NVAR + gen_asub_lev[s], "chemistry slot %d of level %d species %d", s, k, m);
        CHECK(col.xa[r+1] - col.xa[r] == (gen_xa_lev[m+1] - gen_xa_lev[m]) + (k > 0) + (k < NLEVEL-1), "row of level %d species %d has %d entries", k, m, col.xa[r+1] - col.xa[r]);
    }
    printf("test_column: 2. the set-up: base rate coefficients of %d reactions on %d levels, layer thicknesses, diffusion coefficients, "
           "the pattern of the Jacobian (%d entries) and the four slot functions\n", NTWOBODY + NTHREEBODY, NLEVEL, col.nnz);
}

/* ========================================================================================
 * 3. The refresh
 * ======================================================================================== */
static void test_refresh(void)
{
    static double k1[NLEVEL*NREACT], k2[NLEVEL*NREACT], kr[NLEVEL*NREACT], kexp[NREACT], yh[NTOT];
    int k, i, n1, n2, n3, m1, m2, m3, nphoto_pos = 0, same = 1, same_photo = 1, moved = 0;
    double worst = 0.0;

    quiet_begin(); n1 = Column_Refresh(&col, ystart); m1 = Radiation_Update(&rad2, ystart, conc_fix, kr); quiet_end();
    memcpy(k1, col.k_coef, sizeof(k1));
    CHECK(n1 > 0 && n1 == m1, "the refresh must hand back the radiation scheme's number of sweeps: it gave %d, the scheme alone takes %d", n1, m1);
    /* the photolysis positions are what the radiation scheme writes for this state and the fixed
     * species (a second scheme, read from the same files and updated here, gives the same bits) */
    for ( k=0;k<NLEVEL;++k ) for ( i=NTWOBODY+NTHREEBODY;i<NREACT;++i ) if ( k1[k*NREACT+i] != kr[k*NREACT+i] ) same_photo = 0;
    CHECK(same_photo, "the photolysis coefficients after the first refresh are not the radiation scheme's for that state");
    /* two-body and three-body positions: the special reactions, in file order, on a fresh copy of the base */
    for ( k=0;k<NLEVEL;++k ) {
        for ( i=0;i<NREACT;++i ) kexp[i] = col.k_base[k*NREACT+i];
        Update_RCOEF_Special(Ainf_3B, Binf_3B, Cinf_3B, temperature[k], ystart + k*NVAR, conc_fix + k*NFIX, kexp, &special);
        for ( i=0;i<NTWOBODY+NTHREEBODY;++i )
            CHECK(k1[k*NREACT+i] == kexp[i], "level %d reaction %d (%s): %.17g after the refresh, the special reactions on the base value give %.17g",
                  k, i, react_names[i], k1[k*NREACT+i], kexp[i]);
    }
    /* a second refresh on the same state: the same coefficients, bit for bit where the radiation does
     * not enter (a row applied to what the first refresh left would differ), the photolysis within
     * the convergence of the diffuse field */
    quiet_begin(); n2 = Column_Refresh(&col, ystart); m2 = Radiation_Update(&rad2, ystart, conc_fix, kr); quiet_end();
    memcpy(k2, col.k_coef, sizeof(k2));
    for ( k=0;k<NLEVEL;++k ) for ( i=NTWOBODY+NTHREEBODY;i<NREACT;++i ) if ( k2[k*NREACT+i] != kr[k*NREACT+i] ) same_photo = 0;
    CHECK(same_photo && n2 == m2, "the photolysis coefficients after the second refresh are not the radiation scheme's (%d and %d pairs of sweeps)", n2, m2);
    for ( k=0;k<NLEVEL;++k ) for ( i=0;i<NTWOBODY+NTHREEBODY;++i ) if ( k1[k*NREACT+i] != k2[k*NREACT+i] ) same = 0;
    CHECK(same, "a second refresh on the same state changed a two-body or three-body coefficient: the base values were not copied afresh");
    for ( k=0;k<NLEVEL;++k ) for ( i=NTWOBODY+NTHREEBODY;i<NREACT;++i ) {
        const double a = k1[k*NREACT+i], b = k2[k*NREACT+i];
        CHECK(a >= 0.0 && isfinite(a), "photolysis coefficient of reaction %d at level %d is %g", i, k, a);
        if ( a > 0.0 ) ++nphoto_pos;
        if ( a > 1e-30 && fabs(a - b)/a > worst ) worst = fabs(a - b)/a;
    }
    CHECK(nphoto_pos > NPHOTO, "only %d photolysis coefficients are positive", nphoto_pos);
    CHECK(worst < 1e-4, "the photolysis coefficients of two refreshes on the same state differ by %.2e", worst);
    CHECK(n2 <= n1, "the second refresh, from the first one's diffuse field, took %d pairs of sweeps, the first %d", n2, n1);
    /* the refresh follows the state it is handed: half of every variable species */
    for ( i=0;i<NTOT;++i ) yh[i] = 0.5*ystart[i];
    quiet_begin(); n3 = Column_Refresh(&col, yh); m3 = Radiation_Update(&rad2, yh, conc_fix, kr); quiet_end();
    for ( k=0;k<NLEVEL;++k ) for ( i=NTWOBODY+NTHREEBODY;i<NREACT;++i ) {
        if ( col.k_coef[k*NREACT+i] != kr[k*NREACT+i] ) same_photo = 0;
        if ( k2[k*NREACT+i] > 1e-30 && fabs(col.k_coef[k*NREACT+i] - k2[k*NREACT+i]) > 1e-3*k2[k*NREACT+i] ) ++moved;
    }
    CHECK(same_photo && n3 == m3, "the photolysis coefficients after a refresh on another state are not the radiation scheme's for that state");
    CHECK(moved > 0, "with half of every variable species no photolysis coefficient moved by a thousandth");
    for ( k=0;k<NLEVEL;++k ) {
        for ( i=0;i<NREACT;++i ) kexp[i] = col.k_base[k*NREACT+i];
        Update_RCOEF_Special(Ainf_3B, Binf_3B, Cinf_3B, temperature[k], yh + k*NVAR, conc_fix + k*NFIX, kexp, &special);
        for ( i=0;i<NTWOBODY+NTHREEBODY;++i ) CHECK(col.k_coef[k*NREACT+i] == kexp[i], "level %d reaction %d after a refresh on another state", k, i);
    }
    /* a special reaction whose third body is a variable species gets that species at ITS level (the
     * shipped rows of a network may all read M, which would not show a state taken from another
     * level): CO_OH_JW06 on the first two-body reaction with species 0 as third body, on the planted state */
    if ( NTWOBODY > 0 ) {
        int differ = 0;
        Column_Refresh(&col_s, yp);
        for ( k=0;k<NLEVEL;++k ) {
            const double T = temperature[k], tb = yp[k*NVAR+0];
            const double k1a0 = 1.0*tb/(1.0/(3.62e-26*pow(T, -2.739)*exp(-20.0/T)) + 1.0/(6.48e-33*pow(T, 0.140)*exp(-57.0/T)));
            const double k1b0 = 1.17e-19*pow(T, 2.053)*exp(139.0/T) + 9.56e-12*pow(T, -0.664)*exp(-167.0/T);
            const double k1ainf = 1.52e-17*pow(T, 1.858)*exp(28.8/T) + 4.78e-8*pow(T, -1.851)*exp(-318.0/T);
            const double xx = k1a0/(k1ainf - k1b0), yy = k1b0/(k1ainf - k1b0);
            const double fcc = 0.628*exp(-1223.0/T) + (1.0 - 0.628)*exp(-39.0/T) + exp(-T/255.0);
            const double fx = ( tb > 0.0 ) ? pow(fcc, 1.0/(1.0 + log(xx)*log(xx))) : 1.0;
            const double want = k1a0*((1.0 + yy)/(1.0 + xx))*fx + k1b0*(1.0/(1.0 + xx))*fx;
            CHECK(close_rel(col_s.k_coef[k*NREACT+0], want, 1e-12), "level %d: a special reaction with %s as third body has the coefficient %.17g, with that "
                  "level's %s and temperature it is %.17g", k, spc_var_names[0], col_s.k_coef[k*NREACT+0], spc_var_names[0], want);
            if ( k > 0 && !close_rel(col_s.k_coef[k*NREACT+0], col_s.k_coef[0], 1e-6) ) differ = 1;
        }
        CHECK(differ, "the planted special reaction has the same coefficient at every level: the check above shows nothing");
    }
    /* without a radiation scheme the photolysis coefficients stay as they are and no sweep is reported */
    CHECK(Column_Refresh(&col_t, ystart) == 0, "a column without a radiation scheme reported sweeps");
    for ( i=0;i<NLEVEL*NREACT;++i ) CHECK(col_t.k_coef[i] == 0.0, "a column with rate parameters of zero and no radiation has the coefficient %g at position %d", col_t.k_coef[i], i);
    /* back to the start state for what follows */
    quiet_begin(); Column_Refresh(&col, ystart); Column_Refresh(&col0, ystart); Column_Refresh(&coln, ystart); quiet_end();
    Column_Refresh(&col_c1, ystart); Column_Refresh(&col_c0, ystart);
    printf("test_column: 3. the refresh: %d two- and three-body coefficients per level = the special reactions (%d rows) in file order on "
           "a fresh copy of the base values; %d of %d photolysis coefficients positive, two refreshes on one state within %.1e "
           "(%d then %d pairs of sweeps) and bit for bit the radiation scheme's own for each state handed over; half of every "
           "variable species moves %d of them\n",
           NTWOBODY + NTHREEBODY, special.n, nphoto_pos, NLEVEL*NPHOTO, worst, n1, n2, moved);
}

/* ========================================================================================
 * 4. The Jacobian against finite differences of the right-hand side
 * ======================================================================================== */
#define TOL_EXACT  1.0e-5   /* chemistry (analytic), diffusion (linear), the cloud terms' analytic derivatives:
                               the forward difference of a quadratic term is off by step/2 = 5e-7 */
#define TOL_SECANT 2.0e-2   /* the derivatives of Scheme 1's term and of the ice term's n_eq with respect to
                               the droplet liquids are secants over a step of the model's own choosing */
/* One column of the Jacobian by a one-sided difference of the right-hand side: d[r] = (f(y + h e_c) - f(y))/h,
 * with the settling term's part taken out when wanted. */
static void column_difference(ColumnSystem *c, double *y, int cidx, double h, const double *f0, const double *fs0, int without_settling, double *d)
{
    static double f1[NTOT], fs1[NTOT];
    const double save = y[cidx];
    int r;
    y[cidx] = save + h;
    h = y[cidx] - save;
    chem_f(0.0, y, f1, c);
    if ( without_settling ) { memset(fs1, 0, sizeof(fs1)); Cloud_Settling_Rhs(c->cloud, y, fs1); }
    for ( r=0;r<NTOT;++r ) d[r] = ( f1[r] == f0[r] ) ? 0.0 : (f1[r] - f0[r])/h - ( without_settling ? (fs1[r] - fs0[r])/h : 0.0 );
    y[cidx] = save;
}
static void test_jacobian(ColumnSystem *c, const double *y_in, const char *what)
{
    static double y[NTOT], f0[NTOT], fs0[NTOT], G[NTOT], dfw[NTOT], dbw[NTOT];
    const CloudScheme *cl = c->cloud;
    double *J = (double*)malloc((size_t)c->nnz*sizeof(double)), *Js = (double*)calloc((size_t)c->nnz, sizeof(double));
    int is_sed[NVAR], is_drop[NVAR], is_cloud[NVAR];
    int kc, m, r, s, i;
    long n_entries = 0, n_secant = 0, n_secant_skipped = 0, n_far = 0, n_outside = 0, n_kink = 0, n_absent = 0;
    double worst_exact = 0.0, worst_secant = 0.0;

    for ( m=0;m<NVAR;++m ) { is_sed[m] = 0; is_drop[m] = 0; is_cloud[m] = 0; }
    if ( cl->scheme != CLOUD_SCHEME_NONE ) for ( s=0;s<cl->npair;++s ) { is_cloud[cl->gas[s]] = 1; is_cloud[cl->liq[s]] = 1; }
    if ( cl->scheme == 1 ) {
        for ( s=0;s<cl->nsed;++s ) is_sed[cl->sed[s]] = 1;
        is_drop[cl->liq[cl->p_acid]] = 1; is_drop[cl->liq[cl->p_water]] = 1;
    }
    memcpy(y, y_in, sizeof(y));
    chem_f(0.0, y, f0, c);
    chem_jac(0.0, y, J, c);
    memset(fs0, 0, sizeof(fs0));
    Cloud_Settling_Rhs(cl, y, fs0);
    Cloud_Settling_Jac(cl, y, Js, c->xa);

    /* the pinned rows are zero, in the right-hand side and in the Jacobian */
    for ( i=0;i<NFIXBOTTOM;++i ) {
        r = ind_fix_bottom[i];
        CHECK(f0[r] == 0.0, "%s: the right-hand side of the pinned %s at the bottom is %g", what, spc_var_names[r], f0[r]);
        for ( s=c->xa[r];s<c->xa[r+1];++s ) CHECK(J[s] == 0.0, "%s: the Jacobian row of the pinned %s has the entry %g", what, spc_var_names[r], J[s]);
    }
    /* the size of a row: its terms taken one by one, for the round-off of a difference of its values */
    for ( r=0;r<NTOT;++r ) {
        G[r] = fabs(f0[r]);
        for ( s=c->xa[r];s<c->xa[r+1];++s ) G[r] += fabs(J[s]*y[c->asub[s]]);
    }
    for ( kc=0;kc<NLEVEL;++kc ) for ( m=0;m<NVAR;++m ) {
        const int cidx = kc*NVAR + m;
        /* The step is a millionth of the value itself, so that a quadratic term is off by 5e-7;
         * a species that is exactly absent gets a step that is tiny beside everything else at
         * the level, and only the forward difference. Where the forward difference disagrees
         * with an entry, the backward one is asked: the cloud terms are piecewise (a liquid
         * that runs out, the gate of the ice term), a steady state can sit on such an edge,
         * and there the Jacobian is the slope on one side of the point. A condensible species
         * that is exactly ABSENT sits on such an edge by construction (a liquid that has run
         * out; a vapour below a saturation that may be smaller than any step), with no second
         * side to ask: its column is not compared in the rows of the cloud species of its
         * level. tools/test_cloud.c checks those terms branch by branch. */
        const double h = ( y[cidx] != 0.0 ) ? 1.0e-6*fabs(y[cidx]) : 1.0e-30*M_at(kc);
        /* Scheme 1's own step for its liquid derivatives (cloud.h): a millionth of the two
         * liquids together plus 1e-20 of M. Its secant is the local slope only where that step
         * is small beside the liquid in question; elsewhere the entry is not compared. */
        const double model_step = ( cl->scheme == 1 )
            ? 1.0e-6*(fabs(y[kc*NVAR + cl->liq[cl->p_acid]]) + fabs(y[kc*NVAR + cl->liq[cl->p_water]])) + 1.0e-20*M_at(kc) : 0.0;
        int have_backward = 0;
        column_difference(c, y, cidx, h, f0, fs0, is_sed[m], dfw);
        if ( y[cidx] == 0.0 ) {
            /* an absent species: the difference over half the step too, and the two extrapolated to
             * a step of zero, so that a term quadratic in the species (a reaction of the species
             * with itself, whose slope at zero is zero) leaves nothing; dbw keeps the size of
             * what was cancelled */
            column_difference(c, y, cidx, 0.5*h, f0, fs0, is_sed[m], dbw);
            for ( r=0;r<NTOT;++r ) { const double d1 = dfw[r], d2 = dbw[r]; dfw[r] = 2.0*d2 - d1; dbw[r] = fabs(d1) + fabs(d2); }
        }
        for ( r=0;r<NTOT;++r ) {
            const int kr = r/NVAR, mr = r % NVAR;
            int slot = -1, secant, ok;
            double j, err, floor_, tol;
            if ( kr < kc - 1 || kr > kc + 1 ) {       /* two levels away nothing may move at all */
                ++n_far;
                CHECK(dfw[r] == 0.0, "%s: %s at level %d depends on %s at level %d, two levels or more away", what, spc_var_names[mr], kr, spc_var_names[m], kc);
                continue;
            }
            if ( kr == 0 && is_pinned(mr) ) { CHECK(dfw[r] == 0.0, "%s: the pinned %s at the bottom moved", what, spc_var_names[mr]); continue; }
            for ( s=c->xa[r];s<c->xa[r+1];++s ) if ( c->asub[s] == cidx ) slot = s;
            j = ( slot >= 0 ) ? J[slot] - ( is_sed[m] ? Js[slot] : 0.0 ) : 0.0;     /* the settling velocity is frozen in the Jacobian */
            floor_ = 1.0e-13*G[r]/h + ( y[cidx] == 0.0 ? 4.0e-13*G[r]/h + 1.0e-12*dbw[r] : 0.0 );
            if ( slot < 0 ) {
                ++n_outside;
                CHECK(fabs(dfw[r]) <= floor_, "%s: d %s(level %d) / d %s(level %d) is %.6e by finite differences and the pattern has no entry for it (round-off %.1e)",
                      what, spc_var_names[mr], kr, spc_var_names[m], kc, dfw[r], floor_);
                continue;
            }
            if ( y[cidx] == 0.0 && is_cloud[m] && is_cloud[mr] && kr == kc ) { ++n_absent; continue; }
            secant = ( cl->scheme == 1 && is_drop[m] && kr == kc );
            if ( secant && !( model_step <= 1.0e-3*fabs(y[cidx]) ) ) { ++n_secant_skipped; continue; }
            tol = secant ? TOL_SECANT : TOL_EXACT;
            ++n_entries;
            if ( secant ) ++n_secant;
            err = fabs(dfw[r] - j);
            ok = ( err <= tol*fabs(j) + floor_ );
            if ( !ok && y[cidx] != 0.0 ) {
                if ( !have_backward ) { column_difference(c, y, cidx, -h, f0, fs0, is_sed[m], dbw); have_backward = 1; }
                if ( fabs(dbw[r] - j) <= tol*fabs(j) + floor_ ) { ok = 1; ++n_kink; err = fabs(dbw[r] - j); }
            }
            if ( err > floor_ && fabs(j) > 0.0 ) {
                const double rel = (err - floor_)/fabs(j);
                if ( secant ) { if ( rel > worst_secant ) worst_secant = rel; }
                else          { if ( rel > worst_exact )  worst_exact  = rel; }
            }
            CHECK(ok, "%s: d %s(level %d) / d %s(level %d): the Jacobian has %.10e, finite differences %.10e forward%s (round-off %.1e%s; %s = %.6e)",
                  what, spc_var_names[mr], kr, spc_var_names[m], kc, j, dfw[r], have_backward ? " and another value backward" : "", floor_,
                  secant ? ", a secant entry" : "", spc_var_names[m], y[cidx]);
        }
    }
    printf("test_column: 4. Jacobian against finite differences, %s: %ld entries of %d columns within %.1e (%ld of them, where the "
           "right-hand side has an edge at the point, by the backward difference); %ld secants of the droplet liquids within %.1e, "
           "%ld not compared (the model's step is not small beside the liquid); %ld cloud entries of an absent condensible "
           "species not compared; %ld pairs outside the pattern and %ld two levels apart without dependence\n",
           what, n_entries - n_secant, NTOT, worst_exact, n_kink, n_secant, worst_secant, n_secant_skipped, n_absent, n_outside, n_far);
    free(J); free(Js);
}

/* ========================================================================================
 * 5. The transport term alone
 * ======================================================================================== */
/* The diffusion and boundary term of a state from its definition: the flux through interface j
 * (between levels j-1 and j) is -Kzz M (x_j - x_{j-1})/(z_j - z_{j-1}) with M the mean of the two
 * levels and x the mixing ratio; through the bottom and the top it is the boundary flux; the
 * tendency of a level is the convergence of the flux over its thickness. gross is the size of
 * the two fluxes over the thickness, for the round-off. */
static void diffusion_term(const double *y, const double *alt, const double *alti, const double *top, const double *bot, double *ydot, double *gross)
{
    int k, i;
    for ( i=0;i<NVAR;++i ) {
        double flux[NINTERF];
        flux[0] = bot[i];
        flux[NINTERF-1] = top[i];
        for ( k=1;k<NLEVEL;++k )
            flux[k] = -Kzz[k]*0.5*(M_at(k) + M_at(k-1))*(y[k*NVAR+i]/M_at(k) - y[(k-1)*NVAR+i]/M_at(k-1))/(alt[k] - alt[k-1]);
        for ( k=0;k<NLEVEL;++k ) {
            const double dz = alti[k+1] - alti[k];
            ydot[k*NVAR+i]  = -(flux[k+1] - flux[k])/dz;
            gross[k*NVAR+i] = (fabs(flux[k+1]) + fabs(flux[k]))/dz
                            + fabs(Kzz[k]*M_at(k)*y[k*NVAR+i]/M_at(k)/(dz*dz)) + ( k < NLEVEL-1 ? fabs(Kzz[k+1]*y[k*NVAR+i]/(dz*dz)) : 0.0 );
        }
    }
}
static void test_transport(void)
{
    static double f[NTOT], want[NTOT], gross[NTOT];
    int k, i, nflux = 0;
    double worst = 0.0, worst_cons = 0.0;

    chem_f(0.0, yp, f, &col_t);
    diffusion_term(yp, p_alt, p_alti, p_top, p_bot, want, gross);
    for ( k=0;k<NLEVEL;++k ) for ( i=0;i<NVAR;++i ) {
        const int r = k*NVAR + i;
        if ( k == 0 && is_pinned(i) ) { CHECK(f[r] == 0.0, "transport: the pinned %s at the bottom has the tendency %g", spc_var_names[i], f[r]); continue; }
        if ( gross[r] > 0.0 && fabs(f[r] - want[r])/gross[r] > worst ) worst = fabs(f[r] - want[r])/gross[r];
        CHECK(fabs(f[r] - want[r]) <= 1e-11*gross[r], "transport of %s at level %d: %.12e, the flux form gives %.12e", spc_var_names[i], k, f[r], want[r]);
    }
    /* the column of a species that is not pinned changes by what enters at the bottom minus what leaves at the top */
    for ( i=0;i<NVAR;++i ) {
        double col_rate = 0.0, col_gross = 0.0;
        if ( is_pinned(i) ) continue;
        if ( p_top[i] != 0.0 || p_bot[i] != 0.0 ) ++nflux;
        for ( k=0;k<NLEVEL;++k ) { const double dz = p_alti[k+1] - p_alti[k]; col_rate += f[k*NVAR+i]*dz; col_gross += gross[k*NVAR+i]*dz; }
        col_gross += fabs(p_top[i]) + fabs(p_bot[i]);
        if ( col_gross > 0.0 && fabs(col_rate - (p_bot[i] - p_top[i]))/col_gross > worst_cons ) worst_cons = fabs(col_rate - (p_bot[i] - p_top[i]))/col_gross;
        CHECK(fabs(col_rate - (p_bot[i] - p_top[i])) <= 1e-11*col_gross,
              "transport: the column of %s changes at %.10e cm-2 s-1, the boundary fluxes give %.10e", spc_var_names[i], col_rate, p_bot[i] - p_top[i]);
    }
    CHECK(nflux > 0 || NVAR == NFIXBOTTOM, "no species has a planted boundary flux: the boundary terms are not exercised");
    printf("test_column: 5. the transport term alone (no chemistry, no cloud) on a planted state, a grid of unequal layers and planted "
           "boundary fluxes: the flux form written out, within %.1e of the fluxes' size; the column of every species that is not "
           "pinned changes by its boundary fluxes (%d species with a flux), within %.1e\n", worst, nflux, worst_cons);
}

/* ========================================================================================
 * 6. Chemistry off, cloud on: the condensible families keep their columns
 * ======================================================================================== */
static int conservation(ColumnSystem *c, const double *y, const char *what, double *worst)
{
    static double f[NTOT];
    const CloudScheme *cl = c->cloud;
    int p, q, k, nfam = 0, done[NVAR], members[NVAR], nm, j, skip;
    chem_f(0.0, (double*)y, f, c);
    for ( p=0;p<NVAR;++p ) done[p] = 0;
    for ( p=0;p<cl->npair;++p ) {
        double rate = 0.0, gross = 0.0, bc = 0.0;
        if ( done[cl->gas[p]] ) continue;
        done[cl->gas[p]] = 1;
        nm = 0; members[nm++] = cl->gas[p];
        for ( q=0;q<cl->npair;++q ) if ( cl->gas[q] == cl->gas[p] ) members[nm++] = cl->liq[q];
        skip = 0;
        for ( j=0;j<nm;++j ) if ( is_pinned(members[j]) ) skip = 1;
        if ( skip ) continue;
        ++nfam;
        for ( j=0;j<nm;++j ) {
            for ( k=0;k<NLEVEL;++k ) { const double dz = p_alti[k+1] - p_alti[k]; rate += f[k*NVAR+members[j]]*dz; gross += fabs(f[k*NVAR+members[j]])*dz; }
            bc += p_bot[members[j]] - p_top[members[j]];
        }
        gross += fabs(bc);
        if ( gross > 0.0 && fabs(rate - bc)/gross > *worst ) *worst = fabs(rate - bc)/gross;
        CHECK(fabs(rate - bc) <= 1e-9*gross, "%s: the column of %s and its condensed species changes at %.6e cm-2 s-1 (boundary fluxes %.6e, sum of the "
              "tendencies' sizes %.6e)", what, spc_var_names[cl->gas[p]], rate, bc, gross);
    }
    return nfam;
}
static void test_conservation(void)
{
    double worst = 0.0;
    int n = 0;
    n += conservation(&col_c1, ystart, "no chemistry, configured cloud scheme, start state", &worst);
    n += conservation(&col_c1, yp, "no chemistry, configured cloud scheme, planted state", &worst);
    n += conservation(&col_c0, ystart, "no chemistry, Scheme 0, start state", &worst);
    n += conservation(&col_c0, yp, "no chemistry, Scheme 0, planted state", &worst);
    /* (a network that pins every vapour it condenses, as the Zhang et al. 2012 one does, has no case here) */
    printf("test_column: 6. chemistry off, cloud on, on the grid of unequal layers: exchange, settling and diffusion together change the "
           "column of every condensible family that is not pinned by its boundary fluxes alone (%d cases), within %.1e of the "
           "tendencies' size\n", n, worst);
}

/* ========================================================================================
 * 7. The budget terms
 * ======================================================================================== */
static void test_budget(void)
{
    static double rates[NLEVEL*NREACT], chem[NTOT], cloudt[NTOT], transport[NTOT], f[NTOT], diff[NTOT], gross[NTOT], settle[NTOT], chem2[NTOT], rates2[NREACT];
    int k, i, npin = 0, ncloud = 0;
    double worst = 0.0;

    Budget_Terms(0.0, ystart, &col, rates, chem, cloudt, transport);
    chem_f(0.0, ystart, f, &col);
    diffusion_term(ystart, altitude, alt_interf, Phi_top, Phi_bottom, diff, gross);
    memset(settle, 0, sizeof(settle));
    Cloud_Settling_Rhs(&cloud, ystart, settle);
    for ( k=0;k<NLEVEL;++k ) gen_chem_rhs(col.k_coef + k*NREACT, ystart + k*NVAR, conc_fix + k*NFIX, chem2 + k*NVAR);
    for ( k=0;k<NLEVEL;++k ) for ( i=0;i<NVAR;++i ) {
        const int r = k*NVAR + i;
        const double size = fabs(chem[r]) + fabs(cloudt[r]) + fabs(transport[r]) + gross[r] + fabs(settle[r]);
        CHECK(fabs(chem[r] + cloudt[r] + transport[r] - f[r]) <= 1e-12*size, "budget of %s at level %d: chemistry + cloud + transport is %.12e, the right-hand side %.12e",
              spc_var_names[i], k, chem[r] + cloudt[r] + transport[r], f[r]);
        CHECK(chem[r] == chem2[r], "budget of %s at level %d: the chemistry term is not the chemistry kernel's", spc_var_names[i], k);
        if ( cloudt[r] != 0.0 ) ++ncloud;
        if ( k == 0 && is_pinned(i) ) {
            ++npin;
            CHECK(f[r] == 0.0 && fabs(chem[r] + cloudt[r] + transport[r]) <= 1e-12*size, "budget of the pinned %s: its terms sum to %g", spc_var_names[i], chem[r] + cloudt[r] + transport[r]);
            continue;
        }
        /* the transport term is diffusion and boundary fluxes plus settling, and nothing else */
        if ( size > 0.0 && fabs(transport[r] - (diff[r] + settle[r]))/size > worst ) worst = fabs(transport[r] - (diff[r] + settle[r]))/size;
        CHECK(fabs(transport[r] - (diff[r] + settle[r])) <= 1e-9*size, "budget of %s at level %d: the transport term is %.10e, diffusion %.10e plus settling %.10e",
              spc_var_names[i], k, transport[r], diff[r], settle[r]);
    }
    for ( k=0;k<NLEVEL;++k ) {
        gen_react_rates(col.k_coef + k*NREACT, ystart + k*NVAR, conc_fix + k*NFIX, rates2);
        for ( i=0;i<NREACT;++i ) CHECK(rates[k*NREACT+i] == rates2[i], "the rate of reaction %d at level %d is %.17g, the kernel on that level's state gives %.17g", i, k, rates[k*NREACT+i], rates2[i]);
    }
    for ( k=0;k<NLEVEL;++k ) for ( i=0;i<NREACT;++i ) {
        const double v = rates[k*NREACT+i];
        CHECK(v >= 0.0 && isfinite(v), "the rate of reaction %d at level %d is %g", i, k, v);
        if ( col.k_coef[k*NREACT+i] == 0.0 ) CHECK(v == 0.0, "reaction %d at level %d has a rate of %g with a coefficient of zero", i, k, v);
    }
    CHECK(cloud.scheme == CLOUD_SCHEME_NONE || ncloud > 0, "the cloud term of the budget is zero everywhere under a cloud scheme");
    printf("test_column: 7. the budget terms of the start state: chemistry + cloud + transport = the right-hand side; the transport term = "
           "diffusion + settling within %.1e of the terms' size; %d pinned species get the residual; %d cloud terms\n", worst, npin, ncloud);
}

int main(int argc, char **argv)
{
    static double nM[NLEVEL];
    int k, i;

    if ( argc != 2 ) { fprintf(stderr, "usage: %s config.ini\n", argv[0]); return 2; }
    make_tmpdir("test_column");

    /* the configuration's inputs by the model's readers, the schemes by their constructors, as main() does */
    quiet_begin();
    Read_Config(argv[1], &cfg);
    Check_Network_Hash(cfg.species_names, cfg.reactions, cfg.file);
    Read_Species_Names(cfg.species_names, spc_var_names, spc_fix_names);
    Read_Network(cfg.reactions, react_names, A0_2B, B0_2B, C0_2B, A0_3B, B0_3B, C0_3B, Ainf_3B, Binf_3B, Cinf_3B, branch_ind);
    Read_Atmosphere(cfg.altitude, cfg.profile, altitude, alt_interf, temperature, pressure, Kzz);
    Read_State(cfg.initial_state, cfg.reset_time_elapsed, spc_var_names, spc_fix_names, ystart, conc_fix, &tstart);
    Read_Boundary(cfg.top_flux, cfg.bottom_flux, cfg.bottom_vmr, spc_var_names, spc_fix_names, conc_fix, ystart, Phi_top, Phi_bottom, ind_fix_bottom);
    Read_Special_Reactions(cfg.special_reactions, spc_var_names, spc_fix_names, react_names, &special);
    for ( k=0;k<NLEVEL;++k ) nM[k] = conc_fix[k*NFIX+INDSPCM];
    Read_Cloud(cfg.cloud_scheme, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn, cfg.solution_dir, cfg.reactions,
               spc_var_names, temperature, nM, altitude, alt_interf, ind_fix_bottom, &cloud);
    Read_Cloud(0, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn, cfg.solution_dir, cfg.reactions,
               spc_var_names, temperature, nM, altitude, alt_interf, ind_fix_bottom, &cloud0);
    Read_Cloud(CLOUD_SCHEME_NONE, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn, cfg.solution_dir, cfg.reactions,
               spc_var_names, temperature, nM, altitude, alt_interf, ind_fix_bottom, &cloud_none);
    Read_Radiation(cfg.stellar_flux, cfg.cross_section_list, cfg.cross_section_dir, cfg.slant_angle, cfg.diurnal_factor,
                   cfg.bottom_albedo, spc_var_names, spc_fix_names, branch_ind, temperature, altitude, alt_interf, &rad);
    Read_Radiation(cfg.stellar_flux, cfg.cross_section_list, cfg.cross_section_dir, cfg.slant_angle, cfg.diurnal_factor,
                   cfg.bottom_albedo, spc_var_names, spc_fix_names, branch_ind, temperature, altitude, alt_interf, &rad2);
    quiet_end();

    /* the planted grid (layers of 1.7 to 2.3 times 1e5 cm where the shipped ones are 2e5), the
     * planted boundary fluxes, and the cloud schemes on that grid */
    for ( k=0;k<NLEVEL;++k ) p_alt[k] = altitude[k] + 3.0e4*(k % 3)*(altitude[NLEVEL-1] - altitude[0])/(2.0e5*(NLEVEL-1));
    for ( k=1;k<NLEVEL;++k ) p_alti[k] = 0.5*(p_alt[k] + p_alt[k-1]);
    p_alti[0] = p_alt[0] - (p_alti[1] - p_alt[0]);
    p_alti[NINTERF-1] = p_alt[NLEVEL-1] + (p_alt[NLEVEL-1] - p_alti[NINTERF-2]);
    for ( i=0;i<NVAR;++i ) {
        p_top[i] = ( i % 3 == 0 ) ? 1.0e8*(i + 1) : ( i % 3 == 1 ) ? -3.0e7*(i + 1) : 0.0;
        p_bot[i] = ( i % 4 == 0 ) ? 5.0e7*(i + 2) : ( i % 4 == 2 ) ? -2.0e7*(i + 2) : 0.0;
    }
    quiet_begin();
    Read_Cloud(cfg.cloud_scheme, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn, cfg.solution_dir, cfg.reactions,
               spc_var_names, temperature, nM, p_alt, p_alti, ind_fix_bottom, &cloudp);
    Read_Cloud(0, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn, cfg.solution_dir, cfg.reactions,
               spc_var_names, temperature, nM, p_alt, p_alti, ind_fix_bottom, &cloudp0);
    Read_Cloud(CLOUD_SCHEME_NONE, cfg.cloud_rate, cfg.relaxation_species, cfg.svp, cfg.ccn, cfg.solution_dir, cfg.reactions,
               spc_var_names, temperature, nM, p_alt, p_alti, ind_fix_bottom, &cloudp_none);
    quiet_end();

    setup(&col,    1, &cloud);        /* the model's column */
    setup(&col0,   1, &cloud0);       /* the same under Scheme 0 */
    setup(&coln,   1, &cloud_none);   /* the same without a cloud scheme */
    setup(&col_t,  0, &cloudp_none);  /* transport alone */
    setup(&col_c1, 0, &cloudp);       /* no chemistry, the configured cloud scheme */
    setup(&col_c0, 0, &cloudp0);      /* no chemistry, Scheme 0 */
    /* the model's rate parameters with a planted special-reactions table, no radiation */
    one_special.n = 1; one_special.form[0] = FORM_CO_OH_JW06; one_special.target[0] = 0; one_special.ref[0] = -1; one_special.tb[0] = 0;
    one_special.a[0] = 1.0; one_special.b[0] = 0.0; one_special.c[0] = 0.0; one_special.d[0] = 0.0;
    Column_Setup(&col_s, A0_2B, B0_2B, C0_2B, A0_3B, B0_3B, C0_3B, Ainf_3B, Binf_3B, Cinf_3B, &one_special,
                 temperature, altitude, alt_interf, Kzz, conc_fix, Phi_top, Phi_bottom, ind_fix_bottom, &cloud_none, NULL);

    /* a planted state: mixing ratios from 1e-12 to 1e-4, one value in ten exactly zero */
    for ( k=0;k<NLEVEL;++k ) for ( i=0;i<NVAR;++i )
        yp[k*NVAR+i] = ( rnd() < 0.1 ) ? 0.0 : M_at(k)*pow(10.0, -12.0 + 8.0*rnd());

    test_special_forms();
    test_setup();
    test_refresh();
    test_jacobian(&col,   ystart, "the model's column, start state");
    test_jacobian(&col,   yp, "the model's column, planted state");
    test_jacobian(&col0,  ystart, "Scheme 0, start state");
    test_jacobian(&col0,  yp, "Scheme 0, planted state");
    test_jacobian(&coln,  ystart, "no cloud scheme, start state");
    test_jacobian(&col_t,  yp, "transport alone on the grid of unequal layers, planted state");
    test_jacobian(&col_c1, yp, "no chemistry, the configured cloud scheme on the grid of unequal layers, planted state");
    test_transport();
    test_conservation();
    test_budget();

    Free_Column(&col); Free_Column(&col0); Free_Column(&coln); Free_Column(&col_t); Free_Column(&col_c1); Free_Column(&col_c0); Free_Column(&col_s);
    Free_Radiation(&rad); Free_Radiation(&rad2);
    remove(quiet_path);
    rmdir(tmpdir);
    printf("test_column: %d checks\n", ncheck);
    if ( nfail ) { printf("test_column: %d checks FAILED\n", nfail); return 1; }
    printf("test_column: all checks passed\n");
    return 0;
}
