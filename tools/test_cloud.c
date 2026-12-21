/* Standalone test of the cloud schemes' exchange terms and Jacobians (src/cloud.c), and of
 * Scheme 1's settling. Build and run with `make test` from snape_mkl_v2.3/ (no MKL). Usage:
 *     tools/test_cloud species_names.txt alt_Venus.txt atm_Venus_Bkzz.txt svp_dai2022.txt
 *                      cloud_number_density.txt Zeleznik_dir svp.txt
 * (the seventh argument, the Rimmer et al. 2021 curves, since 2026-11-13).
 * The pairs and Jacobian slots come from the generated header (as in the model).
 *
 * Since 2026-11-13 (the user's two requests of that day): SCHEME 0 ON BOTH SHIPPED SVP FILES
 * (test_scheme0_svp_file: each file read by the model's reader under scheme = 0, the acid's and
 * the water's saturation number densities against the test's own transcription of that file's
 * curves, the term on states planted around every pair's saturation, conservation, and the
 * relaxation species list changing nothing under scheme 0), SCHEME 0 ON EVERY SVP FORM FOR EVERY
 * PAIR (test_scheme0_svp_forms: one Clausius-Clapeyron curve per pair written as LOG10_POLY,
 * LN_POLY, LN_KL and LN_TPOLY in turn), and scheme = none (test_scheme_none: no pair gets a
 * term, the right-hand side and the Jacobian are left untouched whatever the relaxation species
 * list says).
 *
 * Since 2026-11-17 (docs/adr/0017) EVERY SCHEME OF THIS TEST IS BUILT BY THE MODEL'S CONSTRUCTOR,
 * Read_Cloud, which takes what it reads instead of the run configuration (read_cloud below);
 * the test reads the fields of a CloudScheme and writes none, and the set-up pieces it used to
 * call in Read_Cloud's order are private to src/cloud.c. Two checks came with it:
 * test_pair_terms, the decision records 0010 and 0011 as a table of (scheme, relaxation
 * species) -> the term of each condensation line, and test_fatal, the inputs that must stop a
 * run, each handed to Read_Cloud in a child process. The same day THE DROPLETS OF A LEVEL BECAME
 * ONE VALUE, Droplets, read by Cloud_Droplets (it replaced Cloud_Scheme1_Diag): test_scheme1
 * holds every field of it against the definitions and the transcriptions, and checks that what
 * the model does with the droplets is that value: the exchange term is max( C (g - n_eq), -C q )
 * on top of it, the ice term's equilibrium pressure its n_eq of the water (test_ice), the
 * settling its velocity (test_settling).
 *
 * Scheme 0 (test_scheme0): planted curves in a temporary svp file, read by the constructor. At
 * every level each line is put in one of five situations in turn (supersaturated;
 * undersaturated with enough liquid, with too little liquid, with no liquid; exactly
 * saturated), with the vapour of the first and then of the second line pinned at the bottom,
 * and the test checks the rate of every species against the definitions written out branch by
 * branch (the ice line, where the network has one, by the ice term, as in the model),
 * conservation, and the Jacobian against one-sided finite differences at every slot of the
 * per-level pattern, zero column sums, no slot outside the lines' own, the pinned vapour's row
 * untouched.
 *
 * Scheme 1 (the shipped inputs): the term is checked, at planted states covering every regime
 * (no liquid, pure acid, pure water by threshold and by ratio, mixed droplets of several
 * compositions, the exhaustion guard, the pinned bottom level, a negative liquid, a level
 * without nuclei), against an INDEPENDENT transcription of the OASIS kernel
 * (storm_vcld.h, storm_vcld_functions.h, genesis_vcld_input.h: the functions oasis_* below are
 * copied from the CUDA source with only the device indexing removed and the settling velocity
 * kept in cm s-1), with the Scheme 0 guard and reservoir rule applied on top of the OASIS rate;
 * the nuclei profile and the solution tables are read a second time by the transcription of
 * the OASIS reader and compared; the droplet diameter and velocity are compared; the Jacobian
 * block is compared with central differences of the term (one-sided where a liquid is zero),
 * its column sums checked for zero, the untouched slots for zero. Settling: on a random
 * column, the flux divergence is compared with a transcription of vcld_settling fed the
 * model's velocities, the column mass is checked for conservation, the Jacobian column of
 * SO2_l (which does not change the velocity) against central differences, and the liquid
 * columns against the frozen-velocity donor-cell pattern. Exit status 0 = all checks passed. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <math.h>
#include <unistd.h>
#include <sys/wait.h>

#include "headers/Parameters.h"
#include "headers/structs_integ.h"
#include "headers/config.h"
#include "headers/cloud.h"
#include "headers/initialize.h"
#include "headers/text_input.h"
#include "headers/deriv_jacob.h"
#include "headers/network_generated.h"

static int nfail = 0;
#define CHECK(cond, ...) do { if (!(cond)) { nfail++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static double rnd(unsigned *s) { *s = *s * 1103515245u + 12345u; return ((*s >> 8) & 0xffffff) / 16777216.0; }
static int close_rel(double a, double b, double rel, double abs) { return fabs(a - b) <= rel*fmax(fabs(a), fabs(b)) + abs; }

/* ========================================================================================
 * OASIS transcription (oasis_vchem_v4.2/src/physics/storm/storm_vcld_functions.h,
 * storm_vcld.h, src/genesis/genesis_vcld_input.h), verbatim apart from the device indexing.
 * ======================================================================================== */
static void oasis_lSpline(int n, double x[], double y[], int N, double X[], double Y[]){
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
static double oasis_lnP2_s(double T) {
    double tmp;
    tmp = 18.4524 - 3505.1579 / T - 330918.55 / (T * T) + 12725068.262 / (T * T * T) - log(1000.0);
    return tmp;
}
static double oasis_lnP1_s(double T) {
    double tmp;
    tmp = 16.259 - 10156.0 / 360 + 10156.0 * (-1.0 / T + 1.0 / 360 + 0.38 / (905.0 - 360) * (1.0 + log(360.0 / T) - 360.0 / T));
    return tmp;
}
static double oasis_negative_root(double x, double exponent) {
    if (x < 0) {
        return (-1.0) * pow((-1.0) * x, exponent);
    } else {
        return pow(x, exponent);
    }
}
/* OASIS's droplet constants (rho_drop = 1.8 g cm-3, sigma 72.4 and 72 erg cm-2 for the acid and the water).
 * Since 2026-11-04 the model's droplet density and surface tension follow the composition and T, so the
 * planted-state comparison runs the OASIS kernel with the model's values of each state (set below before
 * the call): with its own constants it would differ by up to 49 % in the water's rate coefficient on
 * water-rich droplets (rho 1.0) and by 36 % in the acid's equilibrium pressure on bare nuclei (pure acid's
 * sigma 46-52), which is the physics the change puts in, not a deviation of the kernel. */
static double oasis_rho_drop = 1.8, oasis_sigma_acid = 72.4, oasis_sigma_water = 72.0;
static void oasis_svmr_interp_vcld(  double k, double num_den_atm, double R_gas, double rho_drop, double Dp,
                        double T[], double x1[], double du_RT_H2SO4[], double du_RT_H2O[],
                        double T_new, double mr_H2SO4_liquid, double mr_H2O_liquid, double no_liquid,
                        double *svmr_H2SO4_new, double *svmr_H2O_new) {
    int i, j;
    double tmp1, tmp2;
    double tmp_4_H2SO4[4], tmp_4_H2O[4], tmp_51_H2SO4[51], tmp_51_H2O[51];
    double x1_new;
    if (mr_H2SO4_liquid <= no_liquid && mr_H2O_liquid <= no_liquid) {
        *svmr_H2SO4_new     = exp(oasis_lnP1_s(T_new)) / (T_new * k / 1E7 * 10.0 * num_den_atm) * exp(2.0 * oasis_sigma_acid * 98.0 / (R_gas * T_new * rho_drop * Dp / 2.0));
        *svmr_H2O_new       = exp(oasis_lnP2_s(T_new)) / (T_new * k / 1E7 * 10.0 * num_den_atm) * exp(2.0 * oasis_sigma_water * 18.0 / (R_gas * T_new * rho_drop * Dp / 2.0));
    } else {
        for (i=0; i<51; i++) {
            for (j=0; j<4; j++) {
                tmp_4_H2SO4[j]  = du_RT_H2SO4[ j*51 + i ];
                tmp_4_H2O[j]    = du_RT_H2O[ j*51 + i ];
            }
            oasis_lSpline(4, T, tmp_4_H2SO4, 1, &T_new, &tmp1);
            oasis_lSpline(4, T, tmp_4_H2O, 1, &T_new, &tmp2);
            tmp_51_H2SO4[i] = oasis_lnP1_s(T_new) - tmp1 - log(T_new * k * num_den_atm / 1E6);
            tmp_51_H2O[i]   = oasis_lnP2_s(T_new) - tmp2 - log(T_new * k * num_den_atm / 1E6);
        }
        if (mr_H2SO4_liquid >= no_liquid && mr_H2O_liquid <= no_liquid) {
            x1_new = 1.0;
        } else if ((mr_H2SO4_liquid <= no_liquid && mr_H2O_liquid >= no_liquid) || ( mr_H2O_liquid / mr_H2SO4_liquid >= 1E5)) {
            x1_new = 1E-8;
        } else {
            x1_new = mr_H2SO4_liquid / ( mr_H2SO4_liquid + mr_H2O_liquid );
        }
        oasis_lSpline(51, x1, tmp_51_H2SO4, 1, &x1_new, &tmp1);
        *svmr_H2SO4_new     = exp(tmp1) * exp(2.0 * oasis_sigma_acid * 98.0 / (R_gas * T_new * rho_drop * Dp / 2.0));
        oasis_lSpline(51, x1, tmp_51_H2O, 1, &x1_new, &tmp2);
        *svmr_H2O_new       = exp(tmp2) * exp(2.0 * oasis_sigma_water * 18.0 / (R_gas * T_new * rho_drop * Dp / 2.0));
    }
}
static void oasis_Rc_factor( int sp_index,
                double mr_gas, double mr_liquid, double mr_svp, double m_ratio,
                double M_sp, double f_Kn_a, double D_sp, double num_den_CCN,
                double num_den_atm, double pi, double Na, double k, double R_gas, double r_s, double rho_drop,
                double *factor) {
    double part1, part2;
    double tmp1, tmp2;
    double no_liquid = 1E-13;
    if (mr_liquid <= no_liquid && mr_gas <= mr_svp) {
        *factor = 0.0;
    } else {
        if ( sp_index == 1 ) {
            part1 = 98.0 + 18.0 * m_ratio;
            part2 = 1.0 / (98.0 + 19.0 * m_ratio);
        } else {
            part1 = 98.0 / m_ratio + 18.0;
            part2 = m_ratio / (98.0 + 19.0 * m_ratio);
        }
        if (mr_liquid <= 0.0 && mr_gas > mr_svp) {
            *factor = 2.0 * pi * num_den_CCN * Na * D_sp * M_sp * num_den_atm * k * f_Kn_a * 2.0 / (part1 * R_gas) * r_s;
        } else {
            tmp1 = 3.0 * num_den_atm * mr_liquid / (4.0 * pi * num_den_CCN * Na * rho_drop * part2) + r_s * r_s * r_s;
            tmp2 = oasis_negative_root(tmp1, 1.0 / 3.0);
            *factor = 2.0 * pi * num_den_CCN * Na * D_sp * M_sp * num_den_atm * k * f_Kn_a * 2.0 / (part1 * R_gas) * tmp2;
        }
    }
}
/* vcld_condensation_evaporation for one cell; v_stokes in cm s-1 (the /1E2 and the Courant
 * clamp of the explicit scheme are left out). */
typedef struct { double rate[2], factor[2], svp[2], Dp, v_stokes, rho_d, sigma_d; int active; } OasisOut;
static void oasis_kernel( double temp, double num_den_atm, double n_H2SO4_gas, double n_H2O_gas,
                          double n_H2SO4_liquid, double n_H2O_liquid, double num_den_CCN_lev,
                          double *T_eta_dyn_d, double *eta_dyn_d, double *T_SVMR_d, double *x1_SVMR_d,
                          double *du_RT_H2SO4_SVMR_d, double *du_RT_H2O_SVMR_d, OasisOut *o )
{
    double pi = 3.14159265358979323846;
    double M_CO2 = 44;
    double M_H2SO4 = 98.0, M_H2O = 18.0;
    double R_gas = 8.314E7;
    double Na = 6.02E23;
    double rho_drop = oasis_rho_drop;
    double alpha = 1;
    double k = 1.380649E-16;
    double g_venus = 8.7E2;
    double r_s = 4E-7;
    double m_H2O = 18*1.67E-24, m_H2SO4 = 98*1.67E-24;
    double d_CO2 = 3.3E-8, d_H2O = 2.6E-8, d_H2SO4 = 4.3E-8;
    double no_liquid = 1E-13;
    double mr_H2SO4_gas        = n_H2SO4_gas / num_den_atm;
    double mr_H2O_gas          = n_H2O_gas / num_den_atm;
    double mr_H2SO4_liquid     = n_H2SO4_liquid / num_den_atm;
    double mr_H2O_liquid       = n_H2O_liquid / num_den_atm;
    memset(o, 0, sizeof(*o));
    if ( num_den_CCN_lev > 0.0 ) {
    o->active = 1;
    double mass_total;
    mass_total = mr_H2SO4_liquid * num_den_atm / Na * 98.0 + mr_H2O_liquid * num_den_atm / Na * 18.0;
    if (mass_total <= 0.0) mass_total = 0.0;
    double dd_H2O, dd_H2SO4, miu_H2O, miu_H2SO4, lambda_H2SO4, lambda_H2O;
    dd_H2SO4        = (d_CO2 + d_H2SO4) / 2.0;
    miu_H2SO4       = M_CO2 / (M_CO2 + M_H2SO4);
    lambda_H2SO4    = 1.0 / (pi * num_den_atm * dd_H2SO4 * dd_H2SO4 * pow(miu_H2SO4, 0.5));
    dd_H2O          = (d_CO2 + d_H2O) / 2.0;
    miu_H2O         = M_CO2 / (M_CO2 + M_H2O);
    lambda_H2O      = 1.0 / (pi * num_den_atm * dd_H2O * dd_H2O * pow(miu_H2O, 0.5));
    double eta_dyn_new;
    oasis_lSpline(15, T_eta_dyn_d, eta_dyn_d, 1, &temp, &eta_dyn_new);
    double Dp, Cc, f_Kn_a_H2SO4, f_Kn_a_H2O;
    Dp  = 2.0 * pow((3.0 * ((mass_total) / num_den_CCN_lev) / rho_drop) / (4.0 * pi), 1.0 / 3.0) + r_s * 2.0;
    Cc  = 1.0 + 2.0 * lambda_H2O / Dp * (1.257 + 0.4 * exp(-1.1 * Dp / (2.0 * lambda_H2O)));
    double v_stokes = -2.0 / 9.0 * ((Dp / 2.0) * (Dp / 2.0)) * g_venus * rho_drop * Cc / eta_dyn_new;
    o->v_stokes = v_stokes;
    o->Dp = Dp;
    f_Kn_a_H2SO4    = 1.0 / (1.0 + 2.0 * lambda_H2SO4 / (Dp * alpha));
    f_Kn_a_H2O      = 1.0 / (1.0 + 2.0 * lambda_H2O / (Dp * alpha));
    double D_H2SO4, D_H2O;
    D_H2SO4 = lambda_H2SO4 * pow(8 * k * temp / (pi * m_H2SO4), 0.5) / 3;
    D_H2O   = lambda_H2O * pow(8 * k * temp / (pi * m_H2O), 0.5) / 3;
    double m_ratio  = mr_H2O_liquid / mr_H2SO4_liquid;
    if (mr_H2SO4_liquid <= no_liquid && mr_H2O_liquid <= no_liquid) {
        m_ratio = 0.118;
    } else if (mr_H2SO4_liquid >= no_liquid && mr_H2O_liquid <= no_liquid) {
        m_ratio = 0.03;
    } else if (mr_H2SO4_liquid <= no_liquid && mr_H2O_liquid >= no_liquid) {
        m_ratio = 99999;
    } else if (m_ratio >= 1E5) {
        m_ratio = 99999;
    }
    double mr_H2SO4_svp, mr_H2O_svp;
    oasis_svmr_interp_vcld(   k, num_den_atm, R_gas, rho_drop, Dp,
                        T_SVMR_d, x1_SVMR_d, du_RT_H2SO4_SVMR_d, du_RT_H2O_SVMR_d,
                        temp, mr_H2SO4_liquid, mr_H2O_liquid, no_liquid,
                        &mr_H2SO4_svp, &mr_H2O_svp);
    double factor_H2SO4, factor_H2O;
    oasis_Rc_factor(  1,
                mr_H2SO4_gas, mr_H2SO4_liquid, mr_H2SO4_svp, m_ratio,
                M_H2SO4, f_Kn_a_H2SO4, D_H2SO4, num_den_CCN_lev,
                num_den_atm, pi, Na, k, R_gas, r_s, rho_drop,
                &factor_H2SO4);
    oasis_Rc_factor(  2,
                mr_H2O_gas, mr_H2O_liquid, mr_H2O_svp, m_ratio,
                M_H2O, f_Kn_a_H2O, D_H2O, num_den_CCN_lev,
                num_den_atm, pi, Na, k, R_gas, r_s, rho_drop,
                &factor_H2O);
    o->rate[0]   = factor_H2SO4 * ( mr_H2SO4_gas - mr_H2SO4_svp );
    o->rate[1]   = factor_H2O * ( mr_H2O_gas - mr_H2O_svp );
    o->factor[0] = factor_H2SO4; o->factor[1] = factor_H2O;
    o->svp[0]    = mr_H2SO4_svp; o->svp[1]    = mr_H2O_svp;
    }
}
/* genesis_vcld_input.h, parts 2 and 4: the nuclei profile and the Zeleznik tables. */
static void oasis_read_inputs( const char *ccn_file, const char *zdir, const double *alt_cm,
                               double *num_den_CCN_h, double *T_SVMR_h, double *x1_SVMR_h,
                               double *du_RT_H2SO4_SVMR_h, double *du_RT_H2O_SVMR_h )
{
    enum { VCLD_CCN_MAXROWS = 4096 };
    static double alt_particle[VCLD_CCN_MAXROWS], particle_read[VCLD_CCN_MAXROWS], particle_read_log[VCLD_CCN_MAXROWS];
    static double Zelezik_data[4][51][4];
    const char *Zelezik_file[4] = {"200K", "250K", "298K", "350K"};
    char file_path[4200];
    int i, j, n_ccn = 0, nv = NLEVEL;
    FILE *fp = fopen(ccn_file, "r");
    if (fp == NULL) { printf("FAIL: cannot open %s\n", ccn_file); exit(1); }
    while (n_ccn < VCLD_CCN_MAXROWS && fscanf(fp, "%lf %lf", &alt_particle[n_ccn], &particle_read[n_ccn]) == 2) n_ccn++;
    fclose(fp);
    double alt_km[NLEVEL], n_p_log[NLEVEL];
    for (i=0; i<nv; i++) alt_km[i] = alt_cm[i] / 1.0E5;
    for (i=0; i<n_ccn; i++) particle_read_log[i] = log(particle_read[i]);
    oasis_lSpline(n_ccn, alt_particle, particle_read_log, nv, alt_km, n_p_log);
    for (i=0; i<nv; i++) {
        if (alt_km[i] < alt_particle[0])            num_den_CCN_h[i] = particle_read[0];
        else if (alt_km[i] > alt_particle[n_ccn-1]) num_den_CCN_h[i] = 0.0;
        else                                        num_den_CCN_h[i] = exp(n_p_log[i]);
    }
    for (j=0; j<4; j++) {
        snprintf(file_path, sizeof(file_path), "%s/%s.txt", zdir, Zelezik_file[j]);
        fp = fopen(file_path, "r");
        if (fp == NULL) { printf("FAIL: cannot open %s\n", file_path); exit(1); }
        for (i=0; i<51; i++) {
            if (fscanf(fp, "%lf %lf %lf %lf", &Zelezik_data[j][i][0], &Zelezik_data[j][i][1],
                       &Zelezik_data[j][i][2], &Zelezik_data[j][i][3]) != 4) { printf("FAIL: %s truncated\n", file_path); exit(1); }
        }
        fclose(fp);
    }
    for (i=0; i<51; i++) {
        x1_SVMR_h[i] = Zelezik_data[3][i][0];
        for (j=0; j<4; j++) {
            du_RT_H2SO4_SVMR_h[ j*51 + i ]  = Zelezik_data[j][i][2] - Zelezik_data[j][51-1][2];
            du_RT_H2O_SVMR_h[ j*51 + i ]    = Zelezik_data[j][i][3] - Zelezik_data[j][0][3];
        }
    }
    x1_SVMR_h[0] = 1E-8;
    T_SVMR_h[0] = 200.0; T_SVMR_h[1] = 250.0; T_SVMR_h[2] = 298.0; T_SVMR_h[3] = 350.0;
}
/* vcld_settling for one column and one species: rate_sed[k] from n_phase, v_stokes (cm s-1),
 * level-centre and interface altitudes (cm). */
static void oasis_settling( const double *Altitudeh_d, const double *Altitude_d, const double *n_in,
                            const double *v_stokes_d, double *rate_sed, double *fluxh_out )
{
    const int nv = NLEVEL;
    double fluxh[NLEVEL+1], n_phase[NLEVEL], xi, xip, xim, v_h;
    int lev;
    for (lev=0; lev<nv; lev++) { n_phase[lev] = n_in[lev]; if (n_phase[lev] < 0.0) n_phase[lev] = 0.0; }
    fluxh[0] = 0.0;
    fluxh[nv] = 0.0;
    for (lev=1; lev<nv; lev++) {
        xi  = Altitudeh_d[lev];
        xip = Altitude_d[lev];
        xim = Altitude_d[lev-1];
        v_h = v_stokes_d[lev-1] + (v_stokes_d[lev] - v_stokes_d[lev-1]) / (xip - xim) * (xi - xim);
        fluxh[lev] = v_h * ((v_h < 0.0) ? n_phase[lev] : n_phase[lev-1]);
    }
    for (lev=0; lev<nv; lev++) rate_sed[lev] = (fluxh[lev] - fluxh[lev+1]) / (Altitudeh_d[lev+1] - Altitudeh_d[lev]);
    for (lev=0; lev<=nv; lev++) fluxh_out[lev] = fluxh[lev];
}

/* ========================================================================================
 * Input readers for the test (the model's own formats, see initialize.c)
 * ======================================================================================== */
/* ========================================================================================
 * Transcription of Dai et al. (2022): equations 3-13 and 17-18 (A4-A5), Table 1, written
 * from the paper, not from cloud.c: the mean free paths and diffusion coefficients, the
 * droplet diameter, the rate coefficients through the molar ratio m = n2c/n1c, the
 * equilibrium pressures through the
 * chemical-potential tables (the same tables and 1-D interpolation as OASIS: they are data),
 * the Stokes velocity with OASIS's viscosity table (the paper cites Fenghour et al. 1998 for
 * it). The two conventions the paper does not fix follow OASIS: without any liquid the pure
 * SVPs and m = 0.118; a negative liquid counts as zero. The one deliberate departure from the
 * paper (docs/adr/0005) is applied here as well: m is floored at 0.03 and capped at 99999
 * (with the paper's unbounded m the pure cases would be the infinities of IEEE division).
 * ======================================================================================== */
/* The droplet density (g cm-3) and surface tension (J m-2) of the H2SO4-H2O solution as functions
 * of the acid mass fraction w and the temperature, transcribed from Vehkamaki et al. (2002, J.
 * Geophys. Res. 107, 4622) equations 10 and 9 and Vehkamaki et al. (2003, Environ. Sci. Technol.
 * 37, 3392) equation 9 (the fits Stolzenbach et al. 2023 print as Tables A.6 and A.7, where the
 * w^4 term of the 2002 surface tension's b, -7.37386e-3, and the w^6 term of the density's c,
 * 2.58739e-4, are misprints of -9.37386e-3 and 2.58139e-4): T capped at 400 K, the 2002 surface
 * tension below 305 K and the 2003 one (in the mole fraction, with the pseudo-critical
 * temperature) from 305 K, as Table A.6 prescribes. Written out term by term, independently
 * of cloud.c's Horner loops. */
static double tst_rho(double w, double T) {
    if ( T > 400.0 ) T = 400.0;
    const double w2 = w*w, w3 = w2*w, w4 = w3*w, w5 = w4*w, w6 = w5*w;
    const double a = 0.7681724 + 2.1847140*w + 7.163002*w2 - 44.31447*w3 + 88.75606*w4 - 75.73729*w5 + 23.43228*w6;
    const double b = 1.808225e-3 - 9.294656e-3*w - 0.03742148*w2 + 0.2565321*w3 - 0.5362872*w4 + 0.4857736*w5 - 0.1629592*w6;
    const double c = -3.478524e-6 + 1.335867e-5*w + 5.195706e-5*w2 - 3.717636e-4*w3 + 7.990811e-4*w4 - 7.458060e-4*w5 + 2.58139e-4*w6;
    return a + b*T + c*T*T;
}
static double tst_sigma(double w, double T) {
    if ( T > 400.0 ) T = 400.0;
    if ( T < 305.0 ) {
        const double w2 = w*w, w3 = w2*w, w4 = w3*w, w5 = w4*w;
        return 0.11864 - 0.11651*w + 0.76852*w2 - 2.40909*w3 + 2.95434*w4 - 1.25852*w5
             + T*(-0.00015709 + 0.00040102*w - 0.00239950*w2 + 0.007611235*w3 - 0.00937386*w4 + 0.00389722*w5);
    }
    const double x = (w/98.0)/(w/98.0 + (1.0 - w)/18.0);
    const double x2 = x*x, x3 = x2*x, x4 = x3*x, x5 = x4*x;
    const double Tc = 647.15*(1.0 - x)*(1.0 - x) + 900.0*x2 + 3156.186*x*(1.0 - x);
    const double T1 = 1.0 - T/Tc;
    const double a = 0.2358 - 0.529*x + 4.073*x2 - 12.6707*x3 + 15.3552*x4 - 6.3138*x5;
    const double b = -0.14738 + 0.6253*x - 5.4808*x2 + 17.2366*x3 - 21.0487*x4 + 8.719*x5;
    return (a + b*T1)*pow(T1, 1.256);
}

static double paper_lnP1_bar(double T) {   /* equation 12 (Kulmala & Laaksonen 1990, atm) in bar */
    const double T0 = 360.0, Tc = 905.0;
    return 16.259 - 10156.0/T0 + 10156.0*(-1.0/T + 1.0/T0 + 0.38/(Tc - T0)*(1.0 + log(T0/T) - T0/T)) + log(1.01325);
}
static double paper_lnP2_bar(double T) {   /* equation 13 (Tabazadeh et al. 1997, mbar; the paper prints the
                                              coefficients rounded to one decimal, the source's are used) in bar */
    return 18.452406985 - 3505.1578807/T - 330918.55082/(T*T) + 12725068.262/(T*T*T) - log(1000.0);
}
static void paper_kernel( double T, double n_atm, double n1g, double n2g, double n1c, double n2c, double n_p,
                          const double *T_tab, const double *x1_tab, const double *du1_tab, const double *du2_tab,
                          const double *T_eta, const double *eta_tab, OasisOut *o )
{
    const double pi = 3.14159265358979323846, M1 = 98.0, M2 = 18.0, Matm = 44.0;
    const double Rg = 8.314e7, kB = 1.380649e-16, Na = 6.02e23, alpha = 1.0, r_s = 4e-7;
    const double g = 870.0, d1 = 4.4e-8, d2 = 2.65e-8, datm = 3.3e-8;
    memset(o, 0, sizeof(*o));
    if ( !(n_p > 0.0) ) return;
    o->active = 1;
    if ( n1c < 0.0 ) n1c = 0.0;
    if ( n2c < 0.0 ) n2c = 0.0;
    /* equations 4 and 3 */
    const double lam1 = 1.0/(pi*n_atm*pow((d1 + datm)/2.0, 2)*sqrt(Matm/(M1 + Matm)));
    const double lam2 = 1.0/(pi*n_atm*pow((d2 + datm)/2.0, 2)*sqrt(Matm/(M2 + Matm)));
    const double D1 = lam1/3.0*sqrt(8.0*kB*T*Na/(pi*M1));
    const double D2 = lam2/3.0*sqrt(8.0*kB*T*Na/(pi*M2));
    /* the H2SO4 mole fraction (1 without liquid, else clamped to the tables' first point) and
     * the droplet density and surface tension at that composition and T, the test's own
     * transcription (tst_rho, tst_sigma; the latter in J m-2, the kernel wants erg cm-2) */
    const int no_liquid = (n1c <= 0.0 && n2c <= 0.0);
    double x1 = no_liquid ? 1.0 : n1c/(n1c + n2c);
    if ( x1 < x1_tab[0] ) x1 = x1_tab[0];
    const double w_d = M1*x1/(M1*x1 + M2*(1.0 - x1));
    const double rho_p = tst_rho(w_d, T), sigma = 1.0e3*tst_sigma(w_d, T);
    /* equation 6 */
    const double Dp = 2.0*pow(3.0*(n1c*M1 + n2c*M2)/(4.0*pi*Na*n_p*rho_p) + r_s*r_s*r_s, 1.0/3.0);
    /* equation 5 */
    const double f1 = 1.0/(1.0 + 2.0*lam1/(Dp*alpha)), f2 = 1.0/(1.0 + 2.0*lam2/(Dp*alpha));
    /* the molar ratio */
    double m = no_liquid ? 0.118 : n2c/n1c;           /* n1c = 0 gives +inf, then the cap */
    if ( !no_liquid && m < 0.03 )    m = 0.03;
    if ( !no_liquid && m > 99999.0 ) m = 99999.0;
    /* equations 9 and 10 (A4, A5): the condensation rate coefficients */
    const double C1 = 2.0*pi*n_p*D1*M1*f1*n_atm*Dp/(M1 + M2*m);
    const double C2 = 2.0*pi*n_p*D2*M2*f2*n_atm*Dp/(M1/m + M2);
    /* equation 11: ln P = ln P_pure + (mu - mu0)/(R T) + 4 sigma M/(R T rho_p Dp); the tables hold
     * -(mu - mu0)/(R T) at 4 temperatures x 51 mole fractions, the first point standing in for 0 */
    double lnP1 = paper_lnP1_bar(T), lnP2 = paper_lnP2_bar(T);
    if ( !no_liquid ) {
        double dmu1[51], dmu2[51], col[4], v1, v2;
        int i, j;
        for ( i=0;i<51;++i ) {
            for ( j=0;j<4;++j ) col[j] = du1_tab[j*51+i];
            oasis_lSpline(4, (double*)T_tab, col, 1, &T, &dmu1[i]);
            for ( j=0;j<4;++j ) col[j] = du2_tab[j*51+i];
            oasis_lSpline(4, (double*)T_tab, col, 1, &T, &dmu2[i]);
        }
        oasis_lSpline(51, (double*)x1_tab, dmu1, 1, &x1, &v1);
        oasis_lSpline(51, (double*)x1_tab, dmu2, 1, &x1, &v2);
        lnP1 -= v1;
        lnP2 -= v2;
    }
    lnP1 += 4.0*sigma*M1/(Rg*T*rho_p*Dp);
    lnP2 += 4.0*sigma*M2/(Rg*T*rho_p*Dp);
    const double q1s = exp(lnP1)*1.0e6/(kB*T*n_atm), q2s = exp(lnP2)*1.0e6/(kB*T*n_atm);   /* bar -> VMR */
    /* equations 17 and 18 */
    double eta;
    oasis_lSpline(15, (double*)T_eta, (double*)eta_tab, 1, &T, &eta);
    /* Since 2026-12-21 the slip correction takes the mean free path of the gas, from its viscosity,
     * and the coefficients measured in CO2 (Rader 1990: alpha = 1.150, alpha + beta = 1.647,
     * gamma = 0.92, for lambda = eta / (0.491 rho c)), not the water's of equation 4 (lam2) with the
     * coefficients of air, which the paper's equation 18 leaves open ("the mean free path") and OASIS
     * took. Written here with rho = n M / Na and c = (8 R T / (pi M))^(1/2), so that the test does not
     * repeat the model's expression (the two differ by k Na / R = 1.0003 with the constants of
     * Table 1: hence the tolerance of the check). */
    const double lam_gas = eta/(0.491*(n_atm*Matm/Na)*sqrt(8.0*Rg*T/(pi*Matm)));
    const double Kn_d = 2.0*lam_gas/Dp;
    const double Cc = 1.0 + Kn_d*(1.150 + (1.647 - 1.150)*exp(-0.92/Kn_d));
    o->v_stokes = -2.0/9.0*g*rho_p*Dp*Dp/(4.0*eta)*Cc;
    o->Dp = Dp;
    o->rho_d = rho_p;
    o->sigma_d = sigma;
    o->factor[0] = C1;  o->factor[1] = C2;
    o->svp[0] = q1s;    o->svp[1] = q2s;
    o->rate[0] = C1*(n1g/n_atm - q1s);
    o->rate[1] = C2*(n2g/n_atm - q2s);
}

static char spc_var_names[NVAR][MLSPCNM], spc_fix_names[NFIX][MLSPCNM];

static int var_index(const char *name) { int i; for (i=0;i<NVAR;++i) if (strcmp(spc_var_names[i], name)==0) return i; return -1; }

/* The species list and the atmosphere are read by the model's own readers (Read_Species_Names and
 * Read_Atmosphere of src/initialize.c; until 2026-11-18 this file had copies of both, docs/adr/0018).
 * M per level is p / (k T) from the profile's pressure column: the model takes M from its state
 * file, which this test does not read. The column is read once more by the shared table reader
 * because Read_Atmosphere hands the pressure back in Pa, and a number that has been multiplied
 * by 0.1 and by 10 is not always the number of the file. */
static void read_profiles(const char *alt_file, const char *atm_file, double *altitude, double *alt_interf, double *temperature, double *nM)
{
    static double pressure[NLEVEL], Kzz[NINTERF], rows[NLEVEL*3];
    int i;
    Read_Atmosphere(alt_file, atm_file, altitude, alt_interf, temperature, pressure, Kzz);
    printf("\n");
    if ( Read_Numeric_Rows_After(atm_file, 2, 3, NLEVEL, rows, "pressure, temperature, Kzz") != NLEVEL ) { printf("FAIL: %s short\n", atm_file); exit(1); }
    for (i=0;i<NLEVEL;++i) nM[i] = rows[3*i] / (1.380649e-16 * temperature[i]);     /* dyn cm-2 / (erg K-1 K) = cm-3 */
}

/* ========================================================================================
 * Building a scheme: the model's constructor and nothing else
 * ======================================================================================== */
/* Every CloudScheme of this test comes from Read_Cloud (src/cloud.c), the call main() makes, on
 * the test's own profiles; the test reads a scheme's fields to state what it expects and writes
 * none (2026-11-17, docs/adr/0017). pinned: the species pinned at the bottom level (every one of
 * the NFIXBOTTOM entries names it). ccn_file and zdir are read under scheme 1 only and may be
 * NULL otherwise. */
static double altitude[NLEVEL], alt_interf[NINTERF], temperature[NLEVEL], nM[NLEVEL];

static void read_cloud(CloudScheme *cl, int scheme, double kc, const char *relax_list, int pinned,
                       const char *svp_file, const char *ccn_file, const char *zdir)
{
    int ind_fix_bottom[NFIXBOTTOM + 1], i;
    for ( i=0;i<NFIXBOTTOM;++i ) ind_fix_bottom[i] = pinned;
    Read_Cloud(scheme, kc, relax_list, svp_file, ccn_file, zdir, "network", spc_var_names,
               temperature, nM, altitude, alt_interf, ind_fix_bottom, cl);
}

/* Is condensation line p of the network the ice line [ H2O -> H2O_s ], or a liquid line of the
 * water vapour? By the names, as the model finds them. */
static int line_is_ice(int p)   { return strcmp(spc_var_names[gen_cond_gas[p]], "H2O") == 0 && strcmp(spc_var_names[gen_cond_liq[p]], "H2O_s") == 0; }
static int line_is_water(int p) { return strcmp(spc_var_names[gen_cond_gas[p]], "H2O") == 0 && !line_is_ice(p); }
static int line_is_acid(int p)  { return strcmp(spc_var_names[gen_cond_gas[p]], "H2SO4") == 0; }

/* The [cloud] relaxation_species text that lists every condensation line of the network except
 * the acid's and the water's liquid lines, each named as that key names it: a line by its
 * vapour, the ice line by its condensed species, and only when with_ice is set. 'none' when
 * nothing is left. Returns the number of lines listed. */
static int relax_list_text(char *buf, size_t n, int with_ice, const char *sep)
{
    int p, nrel = 0;
    buf[0] = '\0';
    for ( p=0;p<NCLDRCT;++p ) {
        if ( line_is_acid(p) || line_is_water(p) ) continue;
        if ( line_is_ice(p) && !with_ice ) continue;
        if ( nrel ) strncat(buf, sep, n - strlen(buf) - 1);
        strncat(buf, spc_var_names[line_is_ice(p) ? gen_cond_liq[p] : gen_cond_gas[p]], n - strlen(buf) - 1);
        nrel++;
    }
    if ( nrel == 0 ) snprintf(buf, n, "none");
    return nrel;
}

/* A temporary text file under $TMPDIR (or /tmp) holding text; its path goes to path
 * (TMP_PATH_LEN bytes). Returns 0, and counts a failure, when it cannot be written. */
#define TMP_PATH_LEN 1200
static int tmp_file(char *path, const char *text)
{
    const char *tmpdir = getenv("TMPDIR");
    snprintf(path, TMP_PATH_LEN, "%s/test_cloud_XXXXXX", (tmpdir != NULL && *tmpdir) ? tmpdir : "/tmp");
    int fd = mkstemp(path);
    FILE *fp = fd >= 0 ? fdopen(fd, "w") : NULL;
    CHECK(fp != NULL, "cannot create a temporary file %s (set TMPDIR to a writable directory)", path);
    if ( fp == NULL ) return 0;
    fputs(text, fp);
    fclose(fp);
    return 1;
}

/* ========================================================================================
 * Scheme 0
 * ======================================================================================== */
static double F_spec(double g, double q, double ns, double kc)
{
    if ( g > ns ) return kc*(g - ns);
    if ( q > 0.0 ) return -kc*fmin(ns - g, q);
    return 0.0;
}

static void tst_ice_term(double g, double qs, double ql, double neq, double n_i, double kc, int pinned, double *Fd, double *Ff, double *th);
static double bar_to_numden(double p_bar, double T);

/* Scheme 0 on planted curves, built by Read_Cloud like every scheme of this test (until
 * 2026-11-17 the saturation values were written into the struct by hand and the ice line, never
 * identified, ran as a plain Scheme 0 pair, which the model cannot do). The curves are written
 * to a temporary svp file: constant pressures for the liquid lines (saturation number densities
 * of 1e10, 1e5, 1e3, 2e3 ... cm-3 at 300 K, going as 1/T), and for the ice line, where the
 * network has one, the water's liquid curve times exp(2 (1 - T0/T)) / 0.995 with T0 the
 * temperature of a level in mid-column, so that the ice saturation crosses the liquid's inside
 * the column: ice the stable phase above, the liquid below, the gate of the deposition open,
 * closed and, at that level, where the liquid's saturation is 0.995 of the ice's and the vapour
 * is supersaturated, HALF OPEN (the ramp runs from 0.99 to 1; neither the test before
 * 2026-11-17 nor test_ice pins its position: a ramp moved up by its own width passed both). The
 * column is built twice, with the vapour of the first and of the second line pinned at the bottom.
 * At every level each line is put in one of five situations in turn (supersaturated;
 * undersaturated with enough liquid, with too little, with none; exactly saturated) and the
 * test checks: the rate of EVERY species against the definitions written out here (Scheme 0's
 * term branch by branch, the ice term from the transcription tst_ice_term with the pure-water
 * saturation as the droplets' equilibrium pressure, the pinned bottom vapour a reservoir), so
 * that nothing outside the pairs moves; that the term accumulates and does not assign; the five
 * situations of a line that shares nothing by exact equality; the Jacobian against one-sided
 * finite differences at every slot of the per-level pattern; its exact entries for a line that
 * shares nothing; zero column sums above the pinned level; and no slot outside the lines'. */
static void test_scheme0(void)
{
    static CloudScheme cl;
    static double y[NLEVEL*NVAR];
    static double ydot[NVAR], base[NVAR], ydot_b[NVAR], want[NVAR], wabs[NVAR], href[NVAR], yp[NVAR], fp[NVAR], fm[NVAR], J[NNZ_LEV];
    static char text[1024 + 256*NCLDRCT_ALLOC];
    char path[TMP_PATH_LEN];
    double ca[NCLDRCT_ALLOC], cb[NCLDRCT_ALLOC];
    const double kc = 0.37, eps = 2.220446049250313e-16, kB = 1.380649e-23, c_ice = 2.0, ramp_point = 0.995;
    const double frac_g[5] = { 3.0, 0.5, 0.5, 0.5, 1.0 }, frac_q[5] = { 0.5, 2.0, 0.1, 0.0, 0.3 };
    int variant, l, p, p2, i, s, m, n = 0, pw = -1, pi = -1, l_ramp = -1, nstates = 0, nexact = 0, nopen = 0, nclosed = 0, nramp = 0;

    for ( p=0;p<NCLDRCT;++p ) { if ( line_is_ice(p) ) pi = p; else if ( line_is_water(p) ) pw = p; }
    /* the level whose gate is to be half open: in mid-column, above the pinned level, and one where
     * the water's liquid line is in its supersaturated situation (the deposition needs the vapour
     * above the ice saturation) */
    if ( pi >= 0 ) for ( l_ramp = NLEVEL/2; (l_ramp + pw) % 5 != 0; ) l_ramp++;

    /* the planted curves, ln p[bar] = a + b/T, each row named by the line's condensed species */
    for ( p=0;p<NCLDRCT;++p ) {
        const double nref = (p == 0) ? 1.0e10 : (p == 1) ? 1.0e5 : 1.0e3*(p - 1);   /* cm-3 at 300 K */
        ca[p] = log(nref*1.0e6*kB*300.0/1.0e5);
        cb[p] = 0.0;
    }
    if ( pi >= 0 ) { ca[pi] = ca[pw] + c_ice - log(ramp_point); cb[pi] = -temperature[l_ramp]*c_ice; }
    n += snprintf(text + n, sizeof(text) - n, "# written by tools/test_cloud.c (test_scheme0): planted curves, ln p[bar] = a + b/T\n");
    for ( p=0;p<NCLDRCT;++p )
        n += snprintf(text + n, sizeof(text) - n, "%s | LN_POLY | %.17g | %.17g | 0 | 0 | 0 | 0\n", spc_var_names[gen_cond_liq[p]], ca[p], cb[p]);
    if ( !tmp_file(path, text) ) return;

    for ( variant=0;variant<2;++variant ) {
        const int pinned_species = gen_cond_gas[variant];
        unsigned seed = 12345u + (unsigned)variant;
        read_cloud(&cl, 0, kc, "none", pinned_species, path, NULL, NULL);

        CHECK(cl.npair == NCLDRCT && cl.p_ice == pi && cl.p_h2o == pw, "S0: %d pairs, ice line %d, water line %d (expected %d, %d, %d)", cl.npair, cl.p_ice, cl.p_h2o, NCLDRCT, pi, pw);
        for ( p=0;p<cl.npair;++p ) {
            CHECK(cl.gas[p] == gen_cond_gas[p] && cl.liq[p] == gen_cond_liq[p], "S0: pair %d species (%d, %d)", p, cl.gas[p], cl.liq[p]);
            CHECK(cl.gas_pinned[p] == (gen_cond_gas[p] == pinned_species), "S0: pair %d pinned flag %d with species %d pinned", p, cl.gas_pinned[p], pinned_species);
            CHECK(Cloud_Pair_Scheme(&cl, p) == (p == pi ? CLOUD_SCHEME_ICE : 0), "S0: pair %d handled by %d under scheme = 0", p, Cloud_Pair_Scheme(&cl, p));
            for ( l=0;l<NLEVEL;++l ) {
                const double wantn = bar_to_numden(exp(ca[p] + cb[p]/temperature[l]), temperature[l]);
                CHECK(close_rel(cl.nsat[l][p], wantn, 1e-11, 0.0), "S0: planted curve of pair %d at level %d: %.17g vs %.17g", p, l, cl.nsat[l][p], wantn);
            }
        }

        /* the column: everything random, then every line in its situation of the level */
        for ( i=0;i<NLEVEL*NVAR;++i ) y[i] = 1.0e8*rnd(&seed);
        for ( l=0;l<NLEVEL;++l ) for ( p=0;p<cl.npair;++p ) {
            const int c = (l + p) % 5;
            if ( p != pi ) y[l*NVAR + cl.gas[p]] = frac_g[c]*cl.nsat[l][p];     /* the ice line shares the water vapour */
            y[l*NVAR + cl.liq[p]] = frac_q[c]*cl.nsat[l][p];
        }

        for ( l=0;l<NLEVEL;++l ) {
            const double *yl = y + l*NVAR;

            /* the rate of every species from the definitions, in the order the module adds them */
            for ( i=0;i<NVAR;++i ) { want[i] = wabs[i] = 0.0; href[i] = 1.0; }
            for ( p=0;p<cl.npair;++p ) {
                href[cl.gas[p]] = fmax(href[cl.gas[p]], cl.nsat[l][p]);
                href[cl.liq[p]] = fmax(href[cl.liq[p]], cl.nsat[l][p]);
                if ( p == pi ) continue;
                const double g = yl[cl.gas[p]], q = yl[cl.liq[p]], ns = cl.nsat[l][p];
                const int pinned = (l == 0 && cl.gas_pinned[p]);
                const double F = pinned ? -kc*q : F_spec(g, q, ns, kc);
                want[cl.liq[p]] += F;  wabs[cl.liq[p]] += fabs(F);
                if ( !pinned ) { want[cl.gas[p]] -= F; wabs[cl.gas[p]] += fabs(F); }
                nstates++;
            }
            if ( pi >= 0 ) {
                const int pinned = (l == 0 && cl.gas_pinned[pi]);
                double Fd, Ff, th;
                tst_ice_term(yl[cl.gas[pi]], yl[cl.liq[pi]], yl[cl.liq[pw]], cl.nsat[l][pw], cl.nsat[l][pi], kc, pinned, &Fd, &Ff, &th);
                want[cl.liq[pi]] += Fd + Ff;  wabs[cl.liq[pi]] += fabs(Fd) + fabs(Ff);
                want[cl.liq[pw]] -= Ff;       wabs[cl.liq[pw]] += fabs(Ff);
                if ( !pinned ) { want[cl.gas[pi]] -= Fd; wabs[cl.gas[pi]] += fabs(Fd); }
                if ( th == 1.0 ) nopen++; else if ( th == 0.0 ) nclosed++; else nramp++;
                if ( l == l_ramp ) CHECK(fabs(th - 0.5) < 1.0e-9 && Fd > 0.0, "S0: the planted level %d is not half way up the gate's ramp with a depositing vapour (gate %.12g, deposition %g)", l, th, Fd);
                nstates++;
            }
            for ( i=0;i<NVAR;++i ) ydot[i] = 0.0;
            Cloud_Rhs_Level(&cl, l, yl, ydot);
            for ( i=0;i<NVAR;++i )      /* a species outside the pairs has wabs = 0: its rate must be exactly zero */
                CHECK(fabs(ydot[i] - want[i]) <= 8.0*eps*wabs[i], "S0 level %d species %s: rate %.17g, expected %.17g", l, spc_var_names[i], ydot[i], want[i]);
            /* the term adds to what is there */
            for ( i=0;i<NVAR;++i ) base[i] = ydot_b[i] = 1.0e3*(i + 1);
            Cloud_Rhs_Level(&cl, l, yl, ydot_b);
            for ( i=0;i<NVAR;++i ) {
                if ( wabs[i] == 0.0 ) CHECK(ydot_b[i] == base[i], "S0 level %d species %s: a species outside the terms changed", l, spc_var_names[i]);
                else CHECK(fabs((ydot_b[i] - base[i]) - want[i]) <= 8.0*eps*(wabs[i] + base[i]), "S0 level %d species %s: the term does not add to the rate that was there", l, spc_var_names[i]);
            }

            /* the five situations, exactly, for a line that shares neither its vapour nor an exchange */
            for ( p=0;p<cl.npair;++p ) {
                int shares = (p == pi || (pi >= 0 && p == pw));
                for ( p2=0;p2<cl.npair;++p2 ) if ( p2 != p && cl.gas[p2] == cl.gas[p] ) shares = 1;
                if ( shares ) continue;
                const int c = (l + p) % 5;
                const double g = yl[cl.gas[p]], q = yl[cl.liq[p]], ns = cl.nsat[l][p];
                const double dq = ydot[cl.liq[p]], dg = ydot[cl.gas[p]];
                if ( l == 0 && cl.gas_pinned[p] ) CHECK(dq == -kc*q && dg == 0.0, "S0 pinned pair %d at the bottom: (%g, %g)", p, dg, dq);
                else if ( c == 0 ) CHECK(dq == kc*(g - ns) && dg == -dq, "S0 level %d pair %d: supersaturated", l, p);
                else if ( c == 1 ) CHECK(dq == -kc*(ns - g) && dg == -dq, "S0 level %d pair %d: undersaturated with enough liquid", l, p);
                else if ( c == 2 ) CHECK(dq == -kc*q && dg == -dq, "S0 level %d pair %d: undersaturated with too little liquid", l, p);
                else               CHECK(dq == 0.0 && dg == 0.0, "S0 level %d pair %d: %s (%g, %g)", l, p, c == 3 ? "no liquid" : "exactly saturated", dg, dq);
                nexact++;
            }

            /* the Jacobian block against finite differences at every slot of the pattern */
            for ( s=0;s<NNZ_LEV;++s ) J[s] = 0.0;
            Cloud_Jac_Level(&cl, l, yl, J);
            for ( m=0;m<NVAR;++m ) {
                for ( s=gen_xa_lev[m]; s<gen_xa_lev[m+1]; ++s ) {
                    const int nn = gen_asub_lev[s];
                    const double h = 1.0e-6*fmax(fabs(yl[nn]), href[nn]);
                    memcpy(yp, yl, sizeof(yp));
                    memset(fp, 0, sizeof(fp)); yp[nn] = yl[nn] + h; Cloud_Rhs_Level(&cl, l, yp, fp);
                    memset(fm, 0, sizeof(fm)); yp[nn] = yl[nn] - h; Cloud_Rhs_Level(&cl, l, yp, fm);
                    const double dfwd = (fp[m] - ydot[m])/h, dbwd = (ydot[m] - fm[m])/h;
                    const double tol = 1.0e-9*kc + 32.0*eps*(wabs[m] + kc*h)/h;     /* the rounding of the row's terms over the step */
                    CHECK(fabs(J[s] - dfwd) <= tol || fabs(J[s] - dbwd) <= tol,
                          "S0 level %d slot %d (row %s, column %s): J = %.17g, finite differences %.17g / %.17g", l, s, spc_var_names[m], spc_var_names[nn], J[s], dfwd, dbwd);
                }
            }
            /* its exact entries for a line that shares nothing */
            for ( p=0;p<cl.npair;++p ) {
                int shares = (p == pi || (pi >= 0 && p == pw));
                for ( p2=0;p2<cl.npair;++p2 ) if ( p2 != p && cl.gas[p2] == cl.gas[p] ) shares = 1;
                if ( shares ) continue;
                if ( l == 0 && cl.gas_pinned[p] ) {
                    for ( s=gen_xa_lev[cl.gas[p]]; s<gen_xa_lev[cl.gas[p]+1]; ++s )
                        CHECK(J[s] == 0.0, "S0 pinned level: vapour row slot %d = %g", s, J[s]);
                    CHECK(J[cl.slot_ll[p]] == -kc && J[cl.slot_gl[p]] == 0.0 && J[cl.slot_lg[p]] == 0.0, "S0 pinned level: pair %d liquid row and column (%g, %g, %g)", p, J[cl.slot_gl[p]], J[cl.slot_lg[p]], J[cl.slot_ll[p]]);
                    continue;
                }
                const int cond = ( yl[cl.gas[p]] - cl.nsat[l][p] >= -yl[cl.liq[p]] );      /* F = kc (g - n_sat), else F = -kc q */
                CHECK(J[cl.slot_gg[p]] == (cond ? -kc : 0.0) && J[cl.slot_lg[p]] == (cond ? kc : 0.0)
                      && J[cl.slot_gl[p]] == (cond ? 0.0 : kc) && J[cl.slot_ll[p]] == (cond ? 0.0 : -kc),
                      "S0 level %d pair %d: Jacobian entries (%g, %g, %g, %g) on the %s branch", l, p,
                      J[cl.slot_gg[p]], J[cl.slot_gl[p]], J[cl.slot_lg[p]], J[cl.slot_ll[p]], cond ? "F = kc (g - n_sat)" : "F = -kc q");
            }
            /* each vapour and its condensed species are conserved together above the pinned level */
            if ( l > 0 ) {
                double colsum[NVAR], colabs[NVAR];
                for ( i=0;i<NVAR;++i ) colsum[i] = colabs[i] = 0.0;
                for ( m=0;m<NVAR;++m ) for ( s=gen_xa_lev[m]; s<gen_xa_lev[m+1]; ++s ) { colsum[gen_asub_lev[s]] += J[s]; colabs[gen_asub_lev[s]] += fabs(J[s]); }
                for ( i=0;i<NVAR;++i ) CHECK(fabs(colsum[i]) <= 16.0*eps*colabs[i], "S0 level %d: Jacobian column %s sums to %g", l, spc_var_names[i], colsum[i]);
            }
            /* nothing outside the lines' own slots (and the two of the liquidus exchange) */
            for ( s=0;s<NNZ_LEV;++s ) {
                int touched = 0;
                for ( p=0;p<cl.npair;++p ) touched |= (s==cl.slot_gg[p] || s==cl.slot_gl[p] || s==cl.slot_lg[p] || s==cl.slot_ll[p]);
                if ( pi >= 0 ) touched |= (s==cl.slot_qq[pi][pw] || s==cl.slot_qq[pw][pi]);
                if ( !touched ) CHECK(J[s] == 0.0, "S0 level %d: slot %d outside the pairs = %g", l, s, J[s]);
            }
        }
    }
    remove(path);
    printf("test_cloud: Scheme 0 on planted curves read by the model's constructor: %d levels x %d pairs x 2 pinned vapours, %d states (%d exact), %d Jacobian slots per level",
           NLEVEL, NCLDRCT, nstates, nexact, NNZ_LEV);
    if ( pi >= 0 ) printf("; the ice line by the ice term, its gate open at %d levels, closed at %d and half open at %d", nopen/2, nclosed/2, nramp/2);
    printf("\n");
}

/* ========================================================================================
 * Scheme 1
 * ======================================================================================== */
static CloudScheme cl1;
static double o_ccn[NLEVEL], o_T_SVMR[4], o_x1[51], o_du_a[4*51], o_du_w[4*51];
static double o_T_eta[15] = {200, 220, 240, 260, 280, 300, 320, 340, 360, 380, 400, 420, 440, 460, 480};
static double o_eta[15] = {1.006E-4, 1.106E-4, 1.207E-4, 1.306E-4, 1.405E-4, 1.502E-4, 1.598E-4, 1.693E-4, 1.787E-4, 1.879E-4, 1.970E-4, 2.059E-4, 2.147E-4, 2.233E-4, 2.318E-4};

/* Expected term from a transcription's rate: the Scheme 0 guard and the reservoir rule on top. */
static double expected_F(const OasisOut *o, int i, double mr_gas, double mr_liq, int pinned)
{
    (void)mr_gas;
    double rate = o->rate[i], floor = -o->factor[i]*mr_liq;
    if ( pinned ) return floor;
    return rate < floor ? floor : rate;
}

static void test_scheme1(const char *svp_file, const char *ccn_file, const char *zdir)
{
    static double y[NVAR], ydot[NVAR], ydot0[NVAR], yp[NVAR], fp_[NVAR], fm_[NVAR], J[NNZ_LEV];
    int i, j, l, p, s, c, nstates = 0;
    /* SO2_l is an optional settling constituent: present in the JPL network, absent in the
     * Stolzenbach (2023) one. */
    const int ia_g = var_index("H2SO4"), iw_g = var_index("H2O"), ia_q = var_index("H2SO4_l"), iw_q = var_index("H2O_l"), iso2l = var_index("SO2_l");
    CHECK(ia_g >= 0 && iw_g >= 0 && ia_q >= 0 && iw_q >= 0, "species not found");

    /* The water vapour is pinned at the bottom (as in the shipped bottom-VMR file). Every pair
     * that is not the acid or the water is a relaxation pair (S2 in the shipped network since
     * 2026-11-01, docs/adr/0010): Scheme 0's term beside Scheme 1's. The ice line of the water,
     * where the network has one, is NOT listed here, so it is inert and Scheme 1 runs exactly
     * as on a network without it; test_ice lists it. */
    {
        char relax_list[1024];
        const int nrel = relax_list_text(relax_list, sizeof(relax_list), 0, ", ");
        read_cloud(&cl1, 1, 1.0, relax_list, iw_g, svp_file, ccn_file, zdir);
        CHECK(cl1.nrelax == nrel, "relaxation species: %d marked, %d expected from '%s'", cl1.nrelax, nrel, relax_list);
        printf("test_cloud: Scheme 1 with the relaxation species '%s' (%d pair(s) on Scheme 0's term)\n", relax_list, nrel);
    }
    CHECK(cl1.gas[cl1.p_acid] == ia_g && cl1.liq[cl1.p_acid] == ia_q && cl1.gas[cl1.p_water] == iw_g && cl1.liq[cl1.p_water] == iw_q, "S1 pair identification");
    CHECK(cl1.nsed == (iso2l >= 0 ? 3 : 2) && cl1.sed[0] == ia_q && cl1.sed[1] == iw_q && (iso2l < 0 || cl1.sed[2] == iso2l), "S1 settling constituents");
    const int pa = cl1.p_acid, pw = cl1.p_water;
    for ( p=0;p<cl1.npair;++p )     /* valid once Scheme 1 has identified its pairs */
        CHECK(Cloud_Pair_Scheme(&cl1, p) == (p == pa || p == pw ? 1 : (p == cl1.p_ice ? CLOUD_SCHEME_NONE : 0)), "pair %d: scheme %d", p, Cloud_Pair_Scheme(&cl1, p));
    CHECK((cl1.p_ice >= 0) == (var_index("H2O_s") >= 0) && (cl1.p_ice < 0 || (cl1.liq[cl1.p_ice] == var_index("H2O_s") && cl1.p_h2o == pw)),
          "ice line identification: p_ice %d, p_h2o %d, p_water %d", cl1.p_ice, cl1.p_h2o, pw);

    /* Inputs against the OASIS reader. */
    oasis_read_inputs(ccn_file, zdir, altitude, o_ccn, o_T_SVMR, o_x1, o_du_a, o_du_w);
    for ( l=0;l<NLEVEL;++l ) CHECK(cl1.ccn[l] == o_ccn[l], "S1 CCN level %d: %.17g vs OASIS %.17g", l, cl1.ccn[l], o_ccn[l]);
    for ( i=0;i<51;++i ) {
        CHECK(cl1.zx1[i] == o_x1[i], "S1 x1[%d]", i);
        for ( j=0;j<4;++j ) CHECK(cl1.zdu_acid[j][i] == o_du_a[j*51+i] && cl1.zdu_water[j][i] == o_du_w[j*51+i], "S1 du[%d][%d]", j, i);
    }
    /* The pure curves through the svp file against equations 12 and 13 (in bar; OASIS's lnP1_s
     * is the same expression in atm used as bar). */
    for ( l=0;l<NLEVEL;++l ) {
        CHECK(close_rel(cl1.lnp_acid[l],  paper_lnP1_bar(temperature[l]), 1e-13, 1e-12), "S1 lnP1 level %d: %.17g vs %.17g", l, cl1.lnp_acid[l], paper_lnP1_bar(temperature[l]));
        CHECK(close_rel(cl1.lnp_water[l], paper_lnP2_bar(temperature[l]), 1e-13, 1e-12), "S1 lnP2 level %d: %.17g vs %.17g", l, cl1.lnp_water[l], paper_lnP2_bar(temperature[l]));
        CHECK(close_rel(cl1.lnp_acid[l],  oasis_lnP1_s(temperature[l]) + log(1.01325), 1e-13, 1e-12), "S1 lnP1 level %d vs OASIS + ln(1.01325)", l);
        CHECK(close_rel(cl1.lnp_water[l], oasis_lnP2_s(temperature[l]), 0.0, 1e-5), "S1 lnP2 level %d vs OASIS (rounded coefficients)", l);
    }

    /* Planted states: level, VMRs of (g_a, g_w, q_a, q_w). 'sat' scales mean the vapour is
     * set to that multiple of the pure saturation value of the level. Every state is compared
     * with the transcription of the paper (with the floor and cap on the molar ratio) to
     * 1e-10. 'ocmp' says which pieces the OASIS kernel (its regimes at a liquid VMR of 1e-13,
     * its floor and cap applied only inside them, its radius from a species' own liquid and
     * the bare-nucleus radius for an absent species, its constants; run with the model's droplet
     * density and surface tension of the state, see oasis_rho_drop) computes the same way up
     * to its constants: 1 = the acid rate coefficient,
     * 2 = the water one (within 5 %), 4 = the equilibrium VMRs (5 %), 8 = the droplet
     * diameter and velocity (5 %: OASIS adds the nucleus radius to the droplet radius and has
     * a smaller water molecule in the slip correction). */
    const int levels[] = { 20, 25, 28, 30, 35, 41, 45, 50, 51, 0 };
    const int nlev = (int)(sizeof(levels)/sizeof(levels[0]));
    struct { const char *name; double ga, gw, qa, qw; int ga_sat, gw_sat, central, ocmp; } states[] = {
        { "no liquid, both supersaturated",         50.0, 1000.0, 0.0,      0.0,      1, 1, 0, 15 },
        { "no liquid, both undersaturated",         0.5,  0.5,    0.0,      0.0,      1, 1, 0, 12 },
        { "pure acid, acid super, water super",     3.0,  3.0e-5, 2.0e-6,   0.0,      1, 0, 0, 13 },
        { "pure acid, acid under, water under",     0.3,  1.0e-12,2.0e-6,   0.0,      1, 0, 0, 13 },
        { "pure acid, water trace",                 3.0,  3.0e-5, 2.0e-6,   1.0e-14,  1, 0, 0, 13 },
        { "mixed x1=0.51",                          2.0,  3.0e-5, 2.04e-6,  1.96e-6,  1, 0, 1, 15 },
        { "mixed x1=0.81, acid under",              0.2,  3.0e-5, 2.0e-6,   4.69e-7,  1, 0, 1, 15 },
        { "mixed x1=0.951, water under",            1.0,  1.0e-9, 2.0e-6,   1.03e-7,  1, 0, 1, 15 },
        { "pure water",                             3.0,  3.0e-5, 0.0,      1.0e-6,   1, 0, 0, 14 },
        { "nearly pure water, acid trace",          3.0,  3.0e-5, 2.0e-13,  1.0e-6,   1, 0, 0, 14 },
        { "guard: acid gone, tiny liquid",          0.0,  3.0e-5, 1.0e-12,  0.0,      1, 0, 0, 0 },   /* droplet of a few nucleus radii: OASIS's Dp differs by 30 % */
        { "guard: small mixed droplets, no water vapour", 1.0, 0.0, 1.0e-8, 1.0e-8,  1, 0, 0, 15 },
        { "negative water liquid",                  2.0,  3.0e-5, 2.0e-6,  -1.0e-9,   1, 0, 0, 13 },
        { "residual droplets, undersaturated",      0.5,  0.5,    1.0e-14,  1.0e-15,  1, 1, 0, 0 },
        { "acid residual, acid under, water super", 0.5,  3.0e-5, 1.0e-14,  0.0,      1, 0, 0, 0 },
        { "water on dry acid: trace water",         3.0,  3.0e-5, 2.0e-6,   1.0e-12,  1, 0, 1, 13 },
        { "water below the floor, m = 0.02",        3.0,  3.0e-5, 2.0e-6,   4.0e-8,   1, 0, 1, 13 },   /* OASIS applies no floor above its threshold */
        { "water just above the floor, m = 0.04",   3.0,  3.0e-5, 2.0e-6,   8.0e-8,   1, 0, 1, 15 },
        { "acid above the cap, m = 1e6",            3.0,  3.0e-5, 1.0e-12,  1.0e-6,   1, 0, 1, 14 },   /* OASIS's acid radius from its own liquid */
    };
    const int nstate = (int)(sizeof(states)/sizeof(states[0]));
    unsigned seed = 777u;

    for ( c=0;c<nlev;++c ) {
        l = levels[c];
        for ( s=0;s<nstate;++s ) {
            for ( i=0;i<NVAR;++i ) y[i] = 1.0e6*rnd(&seed);
            y[ia_g] = states[s].ga_sat ? states[s].ga*cl1.nsat[l][pa] : states[s].ga*nM[l];
            y[iw_g] = states[s].gw_sat ? states[s].gw*cl1.nsat[l][pw] : states[s].gw*nM[l];
            y[ia_q] = states[s].qa*nM[l];
            y[iw_q] = states[s].qw*nM[l];
            nstates++;
            OasisOut o, pk;
            paper_kernel(temperature[l], nM[l], y[ia_g], y[iw_g], y[ia_q], y[iw_q], cl1.ccn[l],
                         o_T_SVMR, o_x1, o_du_a, o_du_w, o_T_eta, o_eta, &pk);
            /* the OASIS kernel with this state's droplet density and surface tension (see oasis_rho_drop) */
            oasis_rho_drop = pk.active ? pk.rho_d : 1.8;
            oasis_sigma_acid = oasis_sigma_water = pk.active ? pk.sigma_d : 72.4;
            oasis_kernel(temperature[l], nM[l], y[ia_g], y[iw_g], y[ia_q], y[iw_q], cl1.ccn[l],
                         o_T_eta, o_eta, o_T_SVMR, o_x1, o_du_a, o_du_w, &o);
            CHECK(pk.active == o.active, "S1 level %d: transcriptions disagree on the cloud region", l);
            const int pin_a = (l == 0 && cl1.gas_pinned[pa]), pin_w = (l == 0 && cl1.gas_pinned[pw]);
            double Fexp[2] = { expected_F(&pk, 0, y[ia_g]/nM[l], y[ia_q]/nM[l], pin_a),
                               expected_F(&pk, 1, y[iw_g]/nM[l], y[iw_q]/nM[l], pin_w) };

            /* The term (from a zero ydot: the rates of the upper levels are far below the
             * rounding of any offset), then once more accumulated onto an offset. */
            for ( i=0;i<NVAR;++i ) ydot0[i] = ydot[i] = 0.0;
            Cloud_Rhs_Level(&cl1, l, y, ydot);
            double dga = ydot[ia_g], dqa = ydot[ia_q], dgw = ydot[iw_g], dqw = ydot[iw_q];
            {
                static double yacc[NVAR];
                for ( i=0;i<NVAR;++i ) yacc[i] = 1.0e3*(i+1);
                Cloud_Rhs_Level(&cl1, l, y, yacc);
                for ( i=0;i<NVAR;++i )
                    CHECK(close_rel(yacc[i] - 1.0e3*(i+1), ydot[i], 1e-12, 1e-9*(i+1)), "S1 level %d '%s': term not accumulated (species %d: %g vs %g)",
                          l, states[s].name, i, yacc[i] - 1.0e3*(i+1), ydot[i]);
            }
            /* The term against the paper, exactly. */
            CHECK(close_rel(dqa, Fexp[0], 1e-10, 1e-300), "S1 level %d '%s': F_acid %.17g vs paper %.17g", l, states[s].name, dqa, Fexp[0]);
            CHECK(close_rel(dqw, Fexp[1], 1e-10, 1e-300), "S1 level %d '%s': F_water %.17g vs paper %.17g", l, states[s].name, dqw, Fexp[1]);
            CHECK(pin_a ? dga == 0.0 : dga == -dqa, "S1 level %d '%s': acid not conserved (%g, %g)", l, states[s].name, dga, dqa);
            CHECK(pin_w ? dgw == 0.0 : dgw == -dqw, "S1 level %d '%s': water not conserved (%g, %g)", l, states[s].name, dgw, dqw);
            CHECK(isfinite(dqa) && isfinite(dqw), "S1 level %d '%s': not finite", l, states[s].name);
            if ( !pk.active ) CHECK(dqa == 0.0 && dqw == 0.0 && dga == 0.0 && dgw == 0.0, "S1 level %d (no nuclei) '%s': term not zero", l, states[s].name);
            for ( i=0;i<NVAR;++i ) {
                int in_relax = 0;
                if ( i==ia_g || i==iw_g || i==ia_q || i==iw_q ) continue;
                for ( p=0;p<cl1.npair;++p ) in_relax |= (cl1.relax[p] && (i==cl1.gas[p] || i==cl1.liq[p]));
                if ( in_relax ) continue;
                CHECK(ydot[i] == 0.0, "S1 level %d: species %d rate changed", l, i);
            }
            /* The relaxation pairs follow Scheme 0's term beside Scheme 1's, untouched by it. */
            for ( p=0;p<cl1.npair;++p ) {
                if ( !cl1.relax[p] ) continue;
                const double g = y[cl1.gas[p]], q = y[cl1.liq[p]], F = F_spec(g, q, cl1.nsat[l][p], cl1.rate);
                const double dg = ydot[cl1.gas[p]], dq = ydot[cl1.liq[p]];
                if ( l == 0 && cl1.gas_pinned[p] ) {
                    CHECK(dg == 0.0 && dq == -cl1.rate*q, "mixed level 0: pinned relaxation pair %d (%g, %g)", p, dg, dq);
                } else {
                    CHECK(fabs(dq - F) <= 4.0*2.220446049250313e-16*fabs(F) && dg == -dq,
                          "mixed level %d '%s': relaxation pair %d: (%.17g, %.17g) vs Scheme 0's %.17g", l, states[s].name, p, dg, dq, F);
                }
            }
            /* The droplets of the level, one value (Cloud_Droplets): against the paper exactly,
             * against OASIS up to its constants. */
            Droplets dv;
            const int has_droplets = Cloud_Droplets(&cl1, l, y, &dv);
            const double Dp = dv.diameter, v = dv.v_settle, rho_d = dv.density, sig_d = dv.surface_tension;
            const double C[2] = { dv.C[0], dv.C[1] }, neq[2] = { dv.n_eq[0], dv.n_eq[1] };
            CHECK(has_droplets == pk.active && dv.active == pk.active, "S1 level %d '%s': droplets %d / %d where the transcription has %d", l, states[s].name, has_droplets, dv.active, pk.active);
            {   /* the fields the transcriptions do not return, from their definitions (the positive
                 * liquids; the composition clamped to the solution tables' range, pure acid without
                 * any liquid; equation 6 for the diameter, from the value's own mass, number and density) */
                const double qa = y[ia_q] > 0.0 ? y[ia_q] : 0.0, qw = y[iw_q] > 0.0 ? y[iw_q] : 0.0;
                if ( pk.active ) {
                    double x1 = 1.0;
                    if ( qa > 0.0 || qw > 0.0 ) { x1 = qa/(qa + qw); if ( x1 < 1.0e-8 ) x1 = 1.0e-8; }
                    const double w = 98.0*x1/(98.0*x1 + 18.0*(1.0 - x1)), mass = (qa*98.0 + qw*18.0)/6.02E23;
                    CHECK(dv.number == cl1.ccn[l] && dv.has_liquid == (qa > 0.0 || qw > 0.0), "S1 level %d '%s': droplet number %g (nuclei %g), has_liquid %d", l, states[s].name, dv.number, cl1.ccn[l], dv.has_liquid);
                    CHECK(close_rel(dv.mass, mass, 1e-14, 0.0) && close_rel(dv.w_acid, w, 1e-13, 0.0), "S1 level %d '%s': mass loading %.17g vs %.17g, acid mass fraction %.17g vs %.17g", l, states[s].name, dv.mass, mass, dv.w_acid, w);
                    CHECK(dv.density == Cloud_Droplet_Density(dv.w_acid, temperature[l]) && dv.surface_tension == Cloud_Droplet_Surface_Tension(dv.w_acid, temperature[l]),
                          "S1 level %d '%s': the droplet properties are not those of the value's own composition", l, states[s].name);
                    CHECK(close_rel(dv.diameter, 2.0*cbrt(3.0*(dv.mass/dv.number)/(4.0*3.14159265358979323846*dv.density) + 4.0e-7*4.0e-7*4.0e-7), 1e-14, 0.0),
                          "S1 level %d '%s': the diameter %.17g is not the value's mass shared by its number at its density", l, states[s].name, dv.diameter);
                } else {
                    CHECK(dv.has_liquid == 0 && dv.number == 0.0 && dv.diameter == 0.0 && dv.w_acid == 0.0 && dv.density == 0.0 && dv.surface_tension == 0.0
                          && dv.mass == 0.0 && dv.v_settle == 0.0 && dv.n_eq[0] == 0.0 && dv.n_eq[1] == 0.0 && dv.C[0] == 0.0 && dv.C[1] == 0.0,
                          "S1 level %d (no nuclei) '%s': the droplets are not all zero", l, states[s].name);
                }
                /* what the model does with the droplets IS this value: the exchange term on top of it */
                const double gq[2][2] = { { y[ia_g], y[ia_q] }, { y[iw_g], y[iw_q] } }, got[2] = { dqa, dqw };
                const int pin[2] = { pin_a, pin_w };
                for ( i=0;i<2;++i ) {
                    const double Fv = pin[i] ? -dv.C[i]*gq[i][1] : fmax(dv.C[i]*(gq[i][0] - dv.n_eq[i]), -dv.C[i]*gq[i][1]);
                    CHECK(fabs(got[i] - Fv) <= 1.0e-12*dv.C[i]*(fabs(gq[i][0]) + dv.n_eq[i] + fabs(gq[i][1])),
                          "S1 level %d '%s': the term of the %s, %.17g, is not max( C (g - n_eq), -C q ) = %.17g of the droplets", l, states[s].name, i ? "water" : "acid", got[i], Fv);
                }
            }
            CHECK(close_rel(rho_d, pk.rho_d, 1e-12, 0.0) && close_rel(sig_d, pk.sigma_d, 1e-12, 0.0), "S1 level %d '%s': rho/sigma %.17g %.17g vs transcription %.17g %.17g", l, states[s].name, rho_d, sig_d, pk.rho_d, pk.sigma_d);
            if ( pk.active ) CHECK(rho_d > 0.9 && rho_d < 2.2 && sig_d > 40.0 && sig_d < 100.0, "S1 level %d '%s': droplet properties out of range (%g g cm-3, %g erg cm-2)", l, states[s].name, rho_d, sig_d);
            CHECK(close_rel(Dp, pk.Dp, 1e-13, 0.0) && close_rel(v, pk.v_stokes, 1e-3, 0.0), "S1 level %d '%s': Dp/v %.17g %.17g vs paper %.17g %.17g", l, states[s].name, Dp, v, pk.Dp, pk.v_stokes);
            CHECK(close_rel(C[0]*nM[l], pk.factor[0], 1e-10, 0.0) && close_rel(C[1]*nM[l], pk.factor[1], 1e-10, 0.0), "S1 level %d '%s': C %.17g %.17g vs paper %.17g %.17g", l, states[s].name, C[0]*nM[l], C[1]*nM[l], pk.factor[0], pk.factor[1]);
            CHECK(close_rel(neq[0], pk.svp[0]*nM[l], 1e-10, 0.0) && close_rel(neq[1], pk.svp[1]*nM[l], 1e-10, 0.0), "S1 level %d '%s': n_eq %.17g %.17g vs paper %.17g %.17g", l, states[s].name, neq[0], neq[1], pk.svp[0]*nM[l], pk.svp[1]*nM[l]);
            if ( o.active ) {
                if ( states[s].ocmp & 1 ) CHECK(close_rel(C[0]*nM[l], o.factor[0], 5e-2, 0.0), "S1 level %d '%s': acid C %.17g vs OASIS %.17g", l, states[s].name, C[0]*nM[l], o.factor[0]);
                if ( states[s].ocmp & 2 ) CHECK(close_rel(C[1]*nM[l], o.factor[1], 5e-2, 0.0), "S1 level %d '%s': water C %.17g vs OASIS %.17g", l, states[s].name, C[1]*nM[l], o.factor[1]);
                if ( states[s].ocmp & 4 ) CHECK(close_rel(neq[0], o.svp[0]*nM[l], 5e-2, 0.0) && close_rel(neq[1], o.svp[1]*nM[l], 5e-2, 0.0), "S1 level %d '%s': n_eq %.17g %.17g vs OASIS %.17g %.17g", l, states[s].name, neq[0], neq[1], o.svp[0]*nM[l], o.svp[1]*nM[l]);
                /* the velocity is no longer required to equal OASIS's (2026-12-21): OASIS's slip correction takes the
                 * water's mean free path, the model's the gas's, which is shorter, so the model's droplets are never
                 * faster (v <= 0: "not faster" is v >= OASIS's, within the 5 per cent of the comparisons above) */
                if ( states[s].ocmp & 8 ) CHECK(close_rel(Dp, o.Dp, 5e-2, 0.0) && v >= o.v_stokes*(1.0 + 5e-2), "S1 level %d '%s': Dp %.17g vs OASIS %.17g, or v %.17g faster than OASIS %.17g", l, states[s].name, Dp, o.Dp, v, o.v_stokes);
            }
            CHECK(C[0] >= 0.0 && C[1] >= 0.0, "S1 level %d '%s': negative rate coefficient %g %g", l, states[s].name, C[0], C[1]);
            if ( pk.active ) CHECK(v <= 0.0 && Dp >= 2.0*4e-7, "S1 level %d '%s': v=%g Dp=%g", l, states[s].name, v, Dp);

            /* The Jacobian block against finite differences of the term. */
            for ( i=0;i<NNZ_LEV;++i ) J[i] = 0.0;
            Cloud_Jac_Level(&cl1, l, y, J);
            const int rows[4] = { ia_g, ia_q, iw_g, iw_q }, cols[4] = { ia_g, iw_g, ia_q, iw_q };
            int r, k;
            double dFdq[2][2];
            int active = Cloud_Scheme1_Jac_Liquids(&cl1, l, y, dFdq);
            CHECK(active == pk.active, "S1 level %d '%s': Jac_Liquids active %d vs %d", l, states[s].name, active, pk.active);
            for ( k=0;k<4;++k ) {
                const int n = cols[k];
                const int is_liq = (n == ia_q || n == iw_q);
                double h, fd[4], reltol;
                memcpy(yp, y, sizeof(yp));
                if ( is_liq && !states[s].central ) {
                    /* The derivative is singular or next to a branch there: check the wiring,
                     * signs and conservation against the model's own liquid derivatives. */
                    const int jj = (n == ia_q) ? 0 : 1;
                    fd[0] = -dFdq[0][jj]; fd[1] = dFdq[0][jj]; fd[2] = -dFdq[1][jj]; fd[3] = dFdq[1][jj];
                    if ( pin_a ) fd[0] = 0.0;
                    if ( pin_w ) fd[2] = 0.0;
                    h = 0.0;
                    reltol = 0.0;
                } else if ( is_liq ) {
                    /* Independent central difference, step 1e-5 of the total liquid, at most
                     * half the perturbed liquid (a trace of one species next to the other).
                     * The model's entry is a one-sided secant with a step of 1e-6 of the total
                     * liquid, whose truncation error (h/2) F''/F' reaches a few 1e-4 where the
                     * water's equilibrium pressure changes fastest with the composition (a
                     * trace of water in acid: x1 near 1); with a step of 1e-7 every entry is
                     * within 1e-4, so the tolerance is what the secant delivers, not a bound
                     * on a formula error (those are factors). Since the droplet density and
                     * surface tension follow the composition (2026-11-04) the secant's error
                     * on d F_water / d q_water reaches 1.1e-3 at that state (level 28, m =
                     * 0.02): tolerance 2e-3. */
                    h = 1.0e-5*(fabs(y[ia_q]) + fabs(y[iw_q]));
                    if ( y[n] > 0.0 && h > 0.5*y[n] ) h = 0.5*y[n];
                    memset(fp_, 0, sizeof(fp_)); yp[n] = y[n] + h; Cloud_Rhs_Level(&cl1, l, yp, fp_);
                    memset(fm_, 0, sizeof(fm_)); yp[n] = y[n] - h; Cloud_Rhs_Level(&cl1, l, yp, fm_);
                    h *= 2.0;
                    reltol = 2.0e-3;
                } else if ( y[n] > 0.0 ) {
                    h = 1.0e-5*fabs(y[n]);
                    memset(fp_, 0, sizeof(fp_)); yp[n] = y[n] + h; Cloud_Rhs_Level(&cl1, l, yp, fp_);
                    memset(fm_, 0, sizeof(fm_)); yp[n] = y[n] - h; Cloud_Rhs_Level(&cl1, l, yp, fm_);
                    h *= 2.0;
                    reltol = 1.0e-8;
                } else {
                    h = 1.0e-6*cl1.nsat[l][n == ia_g ? pa : pw];
                    memset(fp_, 0, sizeof(fp_)); yp[n] = y[n] + h; Cloud_Rhs_Level(&cl1, l, yp, fp_);
                    memset(fm_, 0, sizeof(fm_)); Cloud_Rhs_Level(&cl1, l, y, fm_);
                    reltol = 1.0e-8;
                }
                if ( h > 0.0 ) for ( r=0;r<4;++r ) fd[r] = (fp_[rows[r]] - fm_[rows[r]])/h;
                for ( r=0;r<4;++r ) {
                    const int m = rows[r];
                    int slot = -1;
                    for ( i=gen_xa_lev[m]; i<gen_xa_lev[m+1]; ++i ) if ( gen_asub_lev[i] == n ) slot = i;
                    double jv = slot >= 0 ? J[slot] : 0.0;
                    double scale = fmax(fabs(jv), fabs(fd[r]));
                    double tol = (h > 0.0) ? reltol*scale + 1.0e-7*(pk.factor[r<2 ? 0 : 1]/nM[l]) + 1e-300 : 0.0;
                    CHECK(fabs(jv - fd[r]) <= tol, "S1 level %d '%s': J[row %s, col %s] = %.10g, finite difference %.10g (slot %d)",
                          l, states[s].name, spc_var_names[m], spc_var_names[n], jv, fd[r], slot);
                    if ( slot < 0 ) CHECK(fd[r] == 0.0, "S1 level %d '%s': no slot for (row %s, col %s) but the term depends on it (%g)",
                                          l, states[s].name, spc_var_names[m], spc_var_names[n], fd[r]);
                }
            }
            /* Column sums zero (conservation), pinned vapour row untouched, nothing else touched. */
            if ( !pin_a ) CHECK(J[cl1.slot_gg[pa]] + J[cl1.slot_lg[pa]] == 0.0, "S1 level %d '%s': acid vapour column sum", l, states[s].name);
            if ( !pin_w ) CHECK(J[cl1.slot_gg[pw]] + J[cl1.slot_lg[pw]] == 0.0, "S1 level %d '%s': water vapour column sum", l, states[s].name);
            for ( p=0;p<2;++p ) for ( j=0;j<2;++j ) {
                const int pp = p ? pw : pa, jj = j ? pw : pa;     /* the droplet pairs, wherever the network lists them */
                if ( l == 0 && cl1.gas_pinned[pp] ) continue;
                CHECK(J[cl1.slot_gq[pp][jj]] + J[cl1.slot_qq[pp][jj]] == 0.0, "S1 level %d '%s': liquid column sum pair %d col %d", l, states[s].name, pp, jj);
            }
            if ( pin_w ) for ( i=gen_xa_lev[iw_g]; i<gen_xa_lev[iw_g+1]; ++i ) CHECK(J[i] == 0.0, "S1 pinned level: water vapour row slot %d = %g", i, J[i]);
            for ( i=0;i<NNZ_LEV;++i ) {
                int touched = 0;
                const int pr2[2] = { pa, pw };
                for ( p=0;p<2;++p ) {
                    touched |= (i == cl1.slot_gg[pr2[p]] || i == cl1.slot_lg[pr2[p]]);
                    for ( j=0;j<2;++j ) touched |= (i == cl1.slot_gq[pr2[p]][pr2[j]] || i == cl1.slot_qq[pr2[p]][pr2[j]]);
                }
                for ( p=0;p<cl1.npair;++p ) if ( cl1.relax[p] )
                    touched |= (i == cl1.slot_gg[p] || i == cl1.slot_gl[p] || i == cl1.slot_lg[p] || i == cl1.slot_ll[p]);
                if ( !touched ) CHECK(J[i] == 0.0, "S1 level %d: slot %d outside the pairs = %g", l, i, J[i]);
            }
            /* The relaxation pairs' Jacobian entries: Scheme 0's pattern, column sums zero. */
            for ( p=0;p<cl1.npair;++p ) {
                if ( !cl1.relax[p] ) continue;
                const double kc = cl1.rate;
                if ( l == 0 && cl1.gas_pinned[p] ) {
                    CHECK(J[cl1.slot_ll[p]] == -kc && J[cl1.slot_gl[p]] == 0.0 && J[cl1.slot_gg[p]] == 0.0 && J[cl1.slot_lg[p]] == 0.0,
                          "mixed level 0: pinned relaxation pair %d Jacobian", p);
                    continue;
                }
                CHECK(J[cl1.slot_gg[p]] + J[cl1.slot_lg[p]] == 0.0 && J[cl1.slot_gl[p]] + J[cl1.slot_ll[p]] == 0.0,
                      "mixed level %d: relaxation pair %d column sums", l, p);
                CHECK((J[cl1.slot_gg[p]] == -kc && J[cl1.slot_gl[p]] == 0.0) || (J[cl1.slot_gg[p]] == 0.0 && J[cl1.slot_gl[p]] == kc),
                      "mixed level %d: relaxation pair %d vapour row (%g, %g)", l, p, J[cl1.slot_gg[p]], J[cl1.slot_gl[p]]);
            }
        }
    }
    printf("test_cloud: Scheme 1: %d planted states (%d levels x %d states) against the paper's equations (exact) and the OASIS kernel (up to its constants)\n", nstates, nlev, nstate);

    /* With relaxation_species = none the extra pairs are inert under Scheme 1: no scheme handles
     * them, the term leaves their species alone whatever their supersaturation. */
    if ( cl1.nrelax > 0 ) {
        static CloudScheme cl_none;
        read_cloud(&cl_none, 1, 1.0, "none", iw_g, svp_file, ccn_file, zdir);
        CHECK(cl_none.nrelax == 0 && cl_none.p_acid == pa && cl_none.p_water == pw, "none: pairs not re-identified");
        for ( p=0;p<cl1.npair;++p )
            CHECK(Cloud_Pair_Scheme(&cl_none, p) == (p == pa || p == pw ? 1 : CLOUD_SCHEME_NONE), "none: pair %d scheme %d", p, Cloud_Pair_Scheme(&cl_none, p));
        l = 30;
        for ( i=0;i<NVAR;++i ) y[i] = 1.0e6*rnd(&seed);
        y[ia_g] = 3.0*cl1.nsat[l][pa]; y[iw_g] = 3.0e-5*nM[l]; y[ia_q] = 2.0e-6*nM[l]; y[iw_q] = 4.0e-7*nM[l];
        for ( p=0;p<cl1.npair;++p ) if ( cl1.relax[p] ) { y[cl1.gas[p]] = 1.0e9*cl1.nsat[l][p] + 1.0e6; y[cl1.liq[p]] = 1.0e5; }
        memset(ydot, 0, sizeof(ydot)); Cloud_Rhs_Level(&cl_none, l, y, ydot);
        for ( i=0;i<NNZ_LEV;++i ) J[i] = 0.0; Cloud_Jac_Level(&cl_none, l, y, J);
        for ( p=0;p<cl1.npair;++p ) {
            if ( !cl1.relax[p] ) continue;
            CHECK(ydot[cl1.gas[p]] == 0.0 && ydot[cl1.liq[p]] == 0.0, "none: inert pair %d has a term (%g, %g)", p, ydot[cl1.gas[p]], ydot[cl1.liq[p]]);
            CHECK(J[cl1.slot_gg[p]] == 0.0 && J[cl1.slot_gl[p]] == 0.0 && J[cl1.slot_lg[p]] == 0.0 && J[cl1.slot_ll[p]] == 0.0, "none: inert pair %d has Jacobian entries", p);
        }
        CHECK(ydot[ia_q] != 0.0 && ydot[ia_q] == -ydot[ia_g], "none: the acid pair no longer condenses");
        printf("test_cloud: Scheme 1 with relaxation_species = none: the %d other pair(s) inert\n", cl1.nrelax);
    }
}

static void test_settling(void)
{
    static double y[NLEVEL*NVAR], ydot[NLEVEL*NVAR], ydot0[NLEVEL*NVAR], yp[NLEVEL*NVAR], fp_[NLEVEL*NVAR], fm_[NLEVEL*NVAR];
    static double v[NLEVEL], rate[NLEVEL], fluxh[NINTERF], n_in[NLEVEL], v_h[NINTERF];
    int nnz, *xa, *asub;      /* the pattern of the column-wide Jacobian */
    const int ia_q = cl1.liq[cl1.p_acid], iw_q = cl1.liq[cl1.p_water], iso2l = cl1.nsed > 2 ? cl1.sed[2] : -1;
    int k, s, i, r;
    unsigned seed = 4242u;

    for ( i=0;i<NLEVEL*NVAR;++i ) y[i] = 1.0e6*rnd(&seed);
    for ( k=0;k<NLEVEL;++k ) {
        const int in_cloud = (k >= 18 && k <= 50);
        y[k*NVAR+ia_q]  = in_cloud ? 3.0e-6*nM[k]*rnd(&seed) : 0.0;
        y[k*NVAR+iw_q]  = in_cloud ? 1.0e-6*nM[k]*rnd(&seed) : 0.0;
        if ( iso2l >= 0 ) y[k*NVAR+iso2l] = in_cloud ? 1.0e-7*nM[k]*rnd(&seed) : 0.0;
    }
    y[30*NVAR+iw_q] = -5.0e3;     /* a negative value is floored at zero */
    for ( k=0;k<NLEVEL;++k ) {      /* the settling velocity is the droplets' (0 where there are none) */
        Droplets dv;
        Cloud_Droplets(&cl1, k, y+k*NVAR, &dv);
        v[k] = dv.v_settle;
    }
    for ( i=0;i<NLEVEL*NVAR;++i ) ydot0[i] = ydot[i] = 1.0e-3*(i%7);
    Cloud_Settling_Rhs(&cl1, y, ydot);
    for ( s=0;s<cl1.nsed;++s ) {
        const int isp = cl1.sed[s];
        double colsum = 0.0, fluxscale = 0.0;
        for ( k=0;k<NLEVEL;++k ) n_in[k] = y[k*NVAR+isp];
        oasis_settling(alt_interf, altitude, n_in, v, rate, fluxh);
        for ( k=0;k<NLEVEL;++k ) {
            double d = ydot[k*NVAR+isp] - ydot0[k*NVAR+isp];
            CHECK(close_rel(d, rate[k], 1e-13, 1e-300), "settling %s level %d: %.17g vs OASIS %.17g", spc_var_names[isp], k, d, rate[k]);
            colsum += d*cl1.dz[k];
        }
        for ( k=0;k<=NLEVEL;++k ) fluxscale = fmax(fluxscale, fabs(fluxh[k]));
        CHECK(fabs(colsum) <= 1e-12*fluxscale, "settling %s: column mass not conserved (%g, flux scale %g)", spc_var_names[isp], colsum, fluxscale);
        CHECK(fluxscale > 0.0, "settling %s: no flux at all", spc_var_names[isp]);
    }
    for ( i=0;i<NLEVEL*NVAR;++i ) {
        const int sp = i % NVAR;
        if ( sp == ia_q || sp == iw_q || sp == iso2l ) continue;
        CHECK(ydot[i] == ydot0[i], "settling: entry %d (species %d) changed", i, sp);
    }

    /* Jacobian: the column layout of headers/jacobian_layout.h, its slots by the model's own functions */
    Column_Pattern(&nnz, &xa, &asub);
    double *J = (double*)calloc((size_t)nnz, sizeof(double));
    Cloud_Settling_Jac(&cl1, y, J, xa);
    /* interface velocities as the kernel interpolates them */
    v_h[0] = v_h[NLEVEL] = 0.0;
    for ( k=1;k<NLEVEL;++k ) v_h[k] = v[k-1] + (v[k]-v[k-1])/(altitude[k]-altitude[k-1])*(alt_interf[k]-altitude[k-1]);
    for ( s=0;s<cl1.nsed;++s ) {
        const int isp = cl1.sed[s];
        for ( k=0;k<NLEVEL;++k ) {
            r = k*NVAR + isp;
            const int diag = Jac_Slot_Diag(xa, k, isp);
            const double dz = cl1.dz[k];
            const int nonneg = y[r] >= 0.0;
            double e_diag = 0.0, e_up = 0.0, e_down = 0.0;
            if ( k > 0 )        { if ( v_h[k] < 0.0 )   { if ( nonneg ) e_diag += v_h[k]/dz; }     else if ( y[r-NVAR] >= 0.0 ) e_down += v_h[k]/dz; }
            if ( k < NLEVEL-1 ) { if ( v_h[k+1] < 0.0 ) { if ( y[r+NVAR] >= 0.0 ) e_up -= v_h[k+1]/dz; } else if ( nonneg ) e_diag -= v_h[k+1]/dz; }
            CHECK(close_rel(J[diag], e_diag, 1e-12, 1e-300), "settling Jac %s level %d diag %.17g vs %.17g", spc_var_names[isp], k, J[diag], e_diag);
            if ( k < NLEVEL-1 ) CHECK(close_rel(J[Jac_Slot_Above(xa, k, isp)], e_up, 1e-12, 1e-300), "settling Jac %s level %d (k+1) %.17g vs %.17g", spc_var_names[isp], k, J[Jac_Slot_Above(xa, k, isp)], e_up);
            if ( k > 0 )        CHECK(close_rel(J[Jac_Slot_Below(xa, k, isp)], e_down, 1e-12, 1e-300), "settling Jac %s level %d (k-1) %.17g vs %.17g", spc_var_names[isp], k, J[Jac_Slot_Below(xa, k, isp)], e_down);
            for ( i=Jac_Slot_Chem(xa, k, isp); i<xa[r+1]-(k<NLEVEL-1); ++i ) if ( i != diag ) CHECK(J[i] == 0.0, "settling Jac %s level %d: chemistry slot %d = %g", spc_var_names[isp], k, i, J[i]);
        }
    }
    /* SO2_l does not change the velocity, so its Jacobian column is exact: central differences
     * (only when the network has SO2_l). */
    for ( k=0; iso2l >= 0 && k<NLEVEL; ++k ) {
        const int n = k*NVAR + iso2l;
        const double h = 1.0e-4*fmax(fabs(y[n]), 1.0);
        memcpy(yp, y, sizeof(yp));
        memset(fp_, 0, sizeof(fp_)); yp[n] = y[n] + h; Cloud_Settling_Rhs(&cl1, yp, fp_);
        memset(fm_, 0, sizeof(fm_)); yp[n] = y[n] - h; Cloud_Settling_Rhs(&cl1, yp, fm_);
        for ( r=0;r<NLEVEL*NVAR;++r ) {
            double fd = (fp_[r] - fm_[r])/(2.0*h);
            double jv = 0.0;
            for ( i=xa[r]; i<xa[r+1]; ++i ) if ( asub[i] == n ) jv = J[i];
            if ( y[n] > h || (fp_[r] == 0.0 && fm_[r] == 0.0) )   /* away from the floor at zero */
                CHECK(close_rel(jv, fd, 1e-8, 1e-300), "settling Jac SO2_l column level %d, row %d: %.17g vs FD %.17g", k, r, jv, fd);
        }
    }
    free(J); free(xa); free(asub);
    printf("test_cloud: Scheme 1 settling: %d constituents over %d levels against vcld_settling, %d Jacobian entries\n", cl1.nsed, NLEVEL, nnz);
}

/* The droplet density and surface tension functions: against the test's own transcription on
 * a grid of compositions and temperatures (including the 305 K seam, the 400 K cap and the
 * surface at 733 K), against the measurements of Myhre et al. (1998, J. Chem. Eng. Data 43, 617:
 * Table 1 densities, Table 3 surface tensions, and the Morgan & Davis 1916 surface tensions as
 * corrected in their Table 4, which reach pure acid), against Dai's constant at its own point
 * (80 wt%, 273 K), the continuity of the seam, the cap, finiteness and the sign everywhere. */
static void test_droplet_properties(void)
{
    const double Ws[] = { 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.98, 1.0 };
    const double Ts[] = { 150.0, 170.0, 200.0, 233.0, 250.0, 273.0, 300.0, 304.999, 305.0, 305.001, 323.0, 350.0, 400.0, 400.001, 500.0, 733.0 };
    const int nw = (int)(sizeof(Ws)/sizeof(Ws[0])), nt = (int)(sizeof(Ts)/sizeof(Ts[0]));
    int i, j, n = 0;
    for ( i=0;i<nw;++i ) for ( j=0;j<nt;++j ) {
        const double r = Cloud_Droplet_Density(Ws[i], Ts[j]), s = Cloud_Droplet_Surface_Tension(Ws[i], Ts[j]);
        CHECK(close_rel(r, tst_rho(Ws[i], Ts[j]), 1e-12, 0.0), "rho(%g, %g) = %.17g vs transcription %.17g", Ws[i], Ts[j], r, tst_rho(Ws[i], Ts[j]));
        CHECK(close_rel(s, 1.0e3*tst_sigma(Ws[i], Ts[j]), 1e-12, 0.0), "sigma(%g, %g) = %.17g vs transcription %.17g", Ws[i], Ts[j], s, 1.0e3*tst_sigma(Ws[i], Ts[j]));
        CHECK(isfinite(r) && r > 0.9 && r < 2.2 && isfinite(s) && s > 40.0 && s < 100.0, "properties out of range at w = %g, T = %g: %g g cm-3, %g erg cm-2", Ws[i], Ts[j], r, s);
        n++;
    }
    /* the cap: nothing changes above 400 K */
    for ( i=0;i<nw;++i ) {
        CHECK(Cloud_Droplet_Density(Ws[i], 733.0) == Cloud_Droplet_Density(Ws[i], 400.0), "density not capped at 400 K (w = %g)", Ws[i]);
        CHECK(Cloud_Droplet_Surface_Tension(Ws[i], 733.0) == Cloud_Droplet_Surface_Tension(Ws[i], 400.0), "surface tension not capped at 400 K (w = %g)", Ws[i]);
        /* the seam: the 2002 and 2003 fits within 2 % of each other at 305 K */
        CHECK(close_rel(Cloud_Droplet_Surface_Tension(Ws[i], 304.999), Cloud_Droplet_Surface_Tension(Ws[i], 305.0), 2e-2, 0.0),
              "surface tension seam at 305 K, w = %g: %g vs %g", Ws[i], Cloud_Droplet_Surface_Tension(Ws[i], 304.999), Cloud_Droplet_Surface_Tension(Ws[i], 305.0));
    }
    /* Myhre et al. 1998 Table 1 (kg m-3): the fit within 0.5 % (0.22 % at these points) */
    const double dens[][3] = { {0.123,300,1079.47}, {0.123,262,1094.57}, {0.291,303,1204.67}, {0.291,241,1246.99}, {0.503,301,1391.84}, {0.503,221,1460.25},
                               {0.585,302,1473.08}, {0.585,235,1533.45}, {0.672,303,1569.25}, {0.672,221,1649.67}, {0.765,306,1675.52}, {0.765,233,1749.83}, {0.765,298,1682.20} };
    for ( i=0;i<(int)(sizeof(dens)/sizeof(dens[0]));++i )
        CHECK(close_rel(1.0e3*Cloud_Droplet_Density(dens[i][0], dens[i][1]), dens[i][2], 5e-3, 0.0), "density at w = %g, T = %g: %g vs Myhre %g kg m-3",
              dens[i][0], dens[i][1], 1.0e3*Cloud_Droplet_Density(dens[i][0], dens[i][1]), dens[i][2]);
    /* Myhre et al. 1998 Table 3 (J m-2; Vehkamaki excluded their w = 0.291 series): within 1.5 % (1.1 %) */
    const double st[][3] = { {0.123,295,0.07304}, {0.123,265,0.07736}, {0.503,297,0.07616}, {0.503,241,0.08090}, {0.585,297,0.07586}, {0.585,243,0.07879}, {0.672,297,0.07486}, {0.672,233,0.07741} };
    for ( i=0;i<(int)(sizeof(st)/sizeof(st[0]));++i )
        CHECK(close_rel(1.0e-3*Cloud_Droplet_Surface_Tension(st[i][0], st[i][1]), st[i][2], 1.5e-2, 0.0), "surface tension at w = %g, T = %g: %g vs Myhre %g J m-2",
              st[i][0], st[i][1], 1.0e-3*Cloud_Droplet_Surface_Tension(st[i][0], st[i][1]), st[i][2]);
    /* Morgan & Davis 1916 as corrected by Myhre's Table 4 (gamma + correction), 273, 303 and 323 K, up to pure acid: within 2.5 % (2.0 %) */
    const double md[][3] = { {0.7584,273,0.07262}, {0.7584,303,0.07198}, {0.7584,323,0.07080}, {0.8306,273,0.06930}, {0.8306,303,0.06876}, {0.8306,323,0.06748},
                             {0.8929,273,0.06411}, {0.8929,303,0.06326}, {0.8929,323,0.06208}, {0.9612,273,0.05630}, {0.9612,303,0.05550}, {0.9612,323,0.05489},
                             {1.0,303,0.05130}, {0.0,273,0.07564}, {0.0,303,0.07119}, {0.0,323,0.06791} };
    for ( i=0;i<(int)(sizeof(md)/sizeof(md[0]));++i )
        CHECK(close_rel(1.0e-3*Cloud_Droplet_Surface_Tension(md[i][0], md[i][1]), md[i][2], 2.5e-2, 0.0), "surface tension at w = %g, T = %g: %g vs Morgan & Davis (corrected) %g J m-2",
              md[i][0], md[i][1], 1.0e-3*Cloud_Droplet_Surface_Tension(md[i][0], md[i][1]), md[i][2]);
    /* Dai's constant at its own point (Myhre 1998, 80 wt%, 273 K): 71.11 erg cm-2 within 0.5 % */
    CHECK(close_rel(Cloud_Droplet_Surface_Tension(0.80, 273.0), 71.11, 5e-3, 0.0), "surface tension at 80 wt%%, 273 K: %g vs Dai's 71.11", Cloud_Droplet_Surface_Tension(0.80, 273.0));
    printf("test_cloud: droplet density and surface tension: %d (w, T) points against the transcription, %d measured densities, %d measured surface tensions, the seam and the cap\n",
           n, (int)(sizeof(dens)/sizeof(dens[0])), (int)(sizeof(st)/sizeof(st[0]) + sizeof(md)/sizeof(md[0])));
}

/* ========================================================================================
 * The ice curve (the LN_TPOLY form) and the ice pair's term (2026-11-05, docs/adr/0011)
 * ======================================================================================== */

/* Murphy & Koop (2005) eq. 7, p in Pa; the IAPWS 2011 sublimation equation (Wagner et al. 2011,
 * J. Phys. Chem. Ref. Data 40, 043103) and Goff-Gratch (1946, WMO form, hPa) as references. */
static double mk_ice_Pa(double T) { return exp(9.550426 - 5723.265/T + 3.53068*log(T) - 0.00728332*T); }
static double iapws_sub_Pa(double T)
{
    const double Tt = 273.16, pt = 611.657, th = T/Tt;
    const double a[3] = { -0.212144006e2, 0.273203819e2, -0.610598130e1 }, b[3] = { 0.333333333e-2, 0.120666667e1, 0.170333333e1 };
    return pt*exp((a[0]*pow(th, b[0]) + a[1]*pow(th, b[1]) + a[2]*pow(th, b[2]))/th);
}
static double goff_gratch_ice_Pa(double T)
{
    const double Tt = 273.16;
    return 100.0*pow(10.0, -9.09718*(Tt/T - 1.0) - 3.56654*log10(Tt/T) + 0.876793*(1.0 - T/Tt) + log10(6.1071));
}
static double marti_mauersberger_Pa(double T) { return pow(10.0, -2663.5/T + 12.537); }
static double tabazadeh_bar(double T) { return exp(11.54465170601786 - 3505.1578807/T - 330918.55082/T/T + 12725068.262/T/T/T); }

static void test_ice_curve(void)
{
    const double c[NSVP_COEF] = { 9.550426 - log(1.0e5), -5723.265, 3.53068, -0.00728332, 0.0, 0.0 };
    const double Ts[] = { 110.0, 130.0, 150.0, 156.0, 161.0, 170.0, 180.0, 200.0, 220.0, 240.0, 260.0, 273.16, 280.0 };
    int i, n = 0;
    for ( i=0;i<(int)(sizeof(Ts)/sizeof(Ts[0]));++i ) {
        const double T = Ts[i];
        const double p = SVP_bar(SVP_FORM_LN_TPOLY, c, T)*1.0e5, lnp = SVP_ln_bar(SVP_FORM_LN_TPOLY, c, T) + log(1.0e5);
        CHECK(close_rel(p, mk_ice_Pa(T), 1e-13, 0.0) && close_rel(lnp, log(mk_ice_Pa(T)), 1e-13, 0.0), "LN_TPOLY at %g K: %.17g vs Murphy & Koop %.17g", T, p, mk_ice_Pa(T));
        CHECK(close_rel(p, iapws_sub_Pa(T), 3.0e-3, 0.0), "ice curve at %g K: %.6g vs IAPWS 2011 %.6g", T, p, iapws_sub_Pa(T));
        if ( T >= 184.0 && T <= 273.16 ) CHECK(close_rel(p, goff_gratch_ice_Pa(T), 1.0e-2, 0.0), "ice curve at %g K: %.6g vs Goff-Gratch %.6g", T, p, goff_gratch_ice_Pa(T));
        if ( T >= 170.0 && T <= 250.0 ) CHECK(close_rel(p, marti_mauersberger_Pa(T), 2.5e-2, 0.0), "ice curve at %g K: %.6g vs Marti & Mauersberger %.6g", T, p, marti_mauersberger_Pa(T));
        /* the saturation number density route: p / (kB T) */
        CHECK(close_rel(SVP_numden(SVP_FORM_LN_TPOLY, c, T), p/(1.380649e-23*T)*1.0e-6, 1e-12, 0.0), "LN_TPOLY numden at %g K", T);
        n++;
    }
    /* The published check values: Murphy & Koop (2005) Table C1 ("values recommended for checking computer
     * codes", Pa, as printed) and the IAPWS R14-08(2011) Table 3 value of its sublimation equation at 230 K. */
    { const double Tc[6] = { 150.0, 180.0, 210.0, 240.0, 273.15, 273.16 }, pc[6] = { 6.106e-6, 0.0053975, 0.70202, 27.272, 611.154, 611.657 };
      for ( i=0;i<6;++i ) CHECK(close_rel(SVP_bar(SVP_FORM_LN_TPOLY, c, Tc[i])*1.0e5, pc[i], 1.5e-4, 0.0), "ice curve at %g K: %.6g vs Murphy & Koop Table C1 %.6g", Tc[i], SVP_bar(SVP_FORM_LN_TPOLY, c, Tc[i])*1.0e5, pc[i]);
      CHECK(close_rel(iapws_sub_Pa(230.0), 8.94735, 1.0e-5, 0.0), "IAPWS sublimation at 230 K: %.6g vs its Table 3 8.94735 Pa", iapws_sub_Pa(230.0)); }
    /* At the triple point the ice curve meets the liquid's (the svp file's Tabazadeh row) within 0.2 %;
     * below it the ice curve is the lower one (ice the stable phase), above it the higher. */
    CHECK(close_rel(SVP_bar(SVP_FORM_LN_TPOLY, c, 273.16), tabazadeh_bar(273.16), 2.0e-3, 0.0), "ice and liquid curves at the triple point: %.6g vs %.6g bar", SVP_bar(SVP_FORM_LN_TPOLY, c, 273.16), tabazadeh_bar(273.16));
    CHECK(SVP_bar(SVP_FORM_LN_TPOLY, c, 250.0) < tabazadeh_bar(250.0) && SVP_bar(SVP_FORM_LN_TPOLY, c, 290.0) > tabazadeh_bar(290.0), "ice below the liquid curve under 273.16 K and above it over");
    /* The other forms are unchanged: LN_POLY with the Tabazadeh row. */
    { const double cw[NSVP_COEF] = { 11.54465170601786, -3505.1578807, -330918.55082, 12725068.262, 0.0, 0.0 };
      CHECK(close_rel(SVP_bar(SVP_FORM_LN_POLY, cw, 250.0), tabazadeh_bar(250.0), 1e-14, 0.0), "LN_POLY unchanged"); }
    printf("test_cloud: the ice curve: the LN_TPOLY form with Murphy & Koop's coefficients at %d temperatures against the equation, IAPWS 2011, Goff-Gratch, Marti & Mauersberger, the liquid curve and the published check values\n", n);
}

/* The ice term transcribed (cloud.h): deposition gated by the droplets, exchange across the liquidus. */
static void tst_ice_term(double g, double qs, double ql, double neq, double n_i, double kc, int pinned, double *Fd, double *Ff, double *th)
{
    double t = (neq - (1.0 - CLOUD_ICE_GATE_WIDTH)*n_i)/(CLOUD_ICE_GATE_WIDTH*n_i), f;
    if ( t < 0.0 ) t = 0.0;
    if ( t > 1.0 ) t = 1.0;
    if ( pinned ) *Fd = -kc*qs;
    else if ( g >= n_i ) *Fd = kc*t*(g - n_i);
    else *Fd = kc*fmax(g - n_i, -qs);
    f = kc*(neq - n_i);
    if ( f > kc*ql ) f = kc*ql;
    if ( f < -kc*qs ) f = -kc*qs;
    *Ff = f; *th = t;
}

static void test_ice(const char *svp_file, const char *ccn_file, const char *zdir)
{
    static CloudScheme cli, cl0;
    static double y[NVAR], ydot[NVAR], ydot_off[NVAR], yp[NVAR], J[NNZ_LEV], Joff[NNZ_LEV];
    char list0[1024];
    const int ia_g = var_index("H2SO4"), iw_g = var_index("H2O"), ia_q = var_index("H2SO4_l"), iw_q = var_index("H2O_l"), is_q = var_index("H2O_s");
    int i, j, l, s, k, nstates = 0, nramp = 0;
    if ( is_q < 0 ) { printf("test_cloud: ice term: skipped (no H2O_s in this species list)\n"); return; }

    {   /* the relaxation list: every line but the acid's and the liquid water's, the ice line by its condensed species */
        char relax_list[1024];
        const int nrel = relax_list_text(relax_list, sizeof(relax_list), 1, " ");
        read_cloud(&cli, 1, 0.7, relax_list, iw_g, svp_file, ccn_file, zdir);
        CHECK(cli.p_ice >= 0 && cli.liq[cli.p_ice] == is_q && cli.gas[cli.p_ice] == iw_g && cli.p_h2o >= 0 && cli.liq[cli.p_h2o] == iw_q, "ice: line identification (%d, %d)", cli.p_ice, cli.p_h2o);
        CHECK(cli.nrelax == nrel && cli.relax[cli.p_ice], "ice: relaxation list '%s': %d marked", relax_list, cli.nrelax);
        printf("test_cloud: ice term with relaxation_species = '%s'\n", relax_list);
    }
    CHECK(cli.p_water == cli.p_h2o && cli.liq[cli.p_acid] == ia_q, "ice: Scheme 1 took the liquid line (%d vs %d)", cli.p_water, cli.p_h2o);
    CHECK(Cloud_Pair_Scheme(&cli, cli.p_ice) == CLOUD_SCHEME_ICE && Cloud_Pair_Scheme(&cli, cli.p_h2o) == 1, "ice: pair schemes %d %d", Cloud_Pair_Scheme(&cli, cli.p_ice), Cloud_Pair_Scheme(&cli, cli.p_h2o));
    CHECK(cli.nsed == 2 || (cli.nsed == 3 && var_index("SO2_l") >= 0), "ice: the ice does not settle (%d constituents)", cli.nsed);
    for ( i=0;i<cli.nsed;++i ) CHECK(cli.sed[i] != is_q, "ice: H2O_s among the settling constituents");
    /* The ice row (keyed by the condensed species) gives the Murphy & Koop curve at every level. */
    for ( l=0;l<NLEVEL;++l )
        CHECK(close_rel(cli.nsat[l][cli.p_ice], mk_ice_Pa(temperature[l])/(1.380649e-23*temperature[l])*1.0e-6, 1e-12, 0.0), "ice: n_sat,ice at level %d", l);
    /* The same set-up with the ice line unlisted: the control. */
    relax_list_text(list0, sizeof(list0), 0, " ");
    read_cloud(&cl0, 1, 0.7, list0, iw_g, svp_file, ccn_file, zdir);
    CHECK(Cloud_Pair_Scheme(&cl0, cl0.p_ice) == CLOUD_SCHEME_NONE, "ice: unlisted ice line not inert (%d)", Cloud_Pair_Scheme(&cl0, cl0.p_ice));
    /* Under scheme 0 the ice line gets the ice term with the pure-water SVP as the droplets' pressure. */
    {   static CloudScheme c0;
        read_cloud(&c0, 0, 0.7, list0, iw_g, svp_file, NULL, NULL);
        CHECK(Cloud_Pair_Scheme(&c0, c0.p_ice) == CLOUD_SCHEME_ICE, "ice: scheme 0 does not give the ice line its term");
        l = 40;
        for ( i=0;i<NVAR;++i ) y[i] = 0.0;
        y[iw_g] = 2.0*c0.nsat[l][c0.p_ice]; y[iw_q] = 1.0e-9*nM[l]; y[is_q] = 1.0e-10*nM[l]; y[ia_q] = 1.0e-9*nM[l];
        double Fd, Ff, neq, th; int b;
        Cloud_Ice_Term(&c0, l, y, &Fd, &Ff, &neq, &th, &b);
        CHECK(neq == c0.nsat[l][c0.p_h2o] && th == 1.0 && Fd == c0.rate*(y[iw_g] - c0.nsat[l][c0.p_ice])
              && Ff == fmin(c0.rate*(neq - c0.nsat[l][c0.p_ice]), c0.rate*y[iw_q]) && (b & 32),
              "ice: scheme 0 term at level %d (%g %g %g %g, branch %d)", l, neq, th, Fd, Ff, b);
    }

    /* Planted states at a pinned bottom level, cloud levels, the mesopause and a level without
     * nuclei; the terms against the transcription with the model's own n_eq, water conservation,
     * nothing else touched, and the Jacobian against central differences on smooth branches. */
    const int levels[] = { 0, 30, 35, 45, 48, 55 };
    for ( k=0;k<(int)(sizeof(levels)/sizeof(levels[0]));++k ) {
        l = levels[k];
        const double n_i = cli.nsat[l][cli.p_ice], M = nM[l];
        struct { const char *name; double ga, g, qa, qw, qs; } states[] = {
            { "dilute droplets, vapour above ice saturation, ice",     1e-12*M, 2.0*n_i,  1e-10*M, 1e-9*M,  1e-10*M },
            { "concentrated droplets, vapour below, ice",              1e-12*M, 0.5*n_i,  1e-9*M,  1e-9*M,  1e-9*M  },
            { "concentrated droplets, vapour below, no ice",           1e-12*M, 0.5*n_i,  1e-9*M,  1e-9*M,  0.0     },
            { "no liquid at all, vapour above, ice",                   1e-12*M, 3.0*n_i,  0.0,     0.0,     1e-10*M },
            { "pure acid droplets, ice, vapour below",                 1e-12*M, 0.3*n_i,  1e-9*M,  0.0,     1e-11*M },
            { "dilute droplets, vapour far below, a trace of ice",     1e-12*M, 1e-3*n_i, 1e-11*M, 1e-9*M,  1e-13*M },
            { "vapour just above ice saturation, dilute, ice",         1e-12*M, 1.001*n_i,1e-10*M, 1e-9*M,  1e-10*M },
        };
        const int ns = (int)(sizeof(states)/sizeof(states[0]));
        for ( s=0;s<ns;++s ) {
            for ( i=0;i<NVAR;++i ) y[i] = 0.0;
            y[ia_g] = states[s].ga; y[iw_g] = states[s].g; y[ia_q] = states[s].qa; y[iw_q] = states[s].qw; y[is_q] = states[s].qs;
            const int pinned = (l == 0);
            memset(ydot, 0, sizeof(ydot)); memset(ydot_off, 0, sizeof(ydot_off));
            Cloud_Rhs_Level(&cli, l, y, ydot);
            Cloud_Rhs_Level(&cl0, l, y, ydot_off);
            /* n_eq: Scheme 1's where it has nuclei, the pure-water SVP otherwise */
            Droplets dv;
            const int has_droplets = Cloud_Droplets(&cli, l, y, &dv);
            CHECK(has_droplets == (cli.ccn[l] > 0.0), "ice level %d '%s': droplets %d with %g nuclei", l, states[s].name, has_droplets, cli.ccn[l]);
            const double neq_exp = has_droplets ? dv.n_eq[1] : cli.nsat[l][cli.p_h2o];
            double Fd, Ff, th, Fd_e, Ff_e, th_e, neq; int b;
            Cloud_Ice_Term(&cli, l, y, &Fd, &Ff, &neq, &th, &b);
            tst_ice_term(states[s].g, states[s].qs, states[s].qw, neq_exp, n_i, cli.rate, pinned, &Fd_e, &Ff_e, &th_e);
            CHECK(close_rel(neq, neq_exp, 1e-14, 0.0), "ice level %d '%s': n_eq %.17g vs %.17g", l, states[s].name, neq, neq_exp);
            CHECK(close_rel(Fd, Fd_e, 1e-14, 0.0) && close_rel(Ff, Ff_e, 1e-14, 0.0) && th == th_e, "ice level %d '%s': terms (%.10g, %.10g, %g) vs (%.10g, %.10g, %g)", l, states[s].name, Fd, Ff, th, Fd_e, Ff_e, th_e);
            /* the term's wiring: the ice gets Fd + Ff, the vapour loses Fd (unless pinned), the droplet water loses Ff */
            /* (the differences carry the rounding of Scheme 1's term, which both evaluations include) */
            { const double eps = 64.0*2.220446049250313e-16;
              CHECK(fabs((ydot[is_q] - ydot_off[is_q]) - (Fd + Ff)) <= eps*(fabs(Fd) + fabs(Ff) + fabs(ydot_off[is_q])) + 1e-300, "ice level %d '%s': d H2O_s/dt %.10g vs %.10g", l, states[s].name, ydot[is_q] - ydot_off[is_q], Fd + Ff);
              CHECK(fabs((ydot[iw_q] - ydot_off[iw_q]) + Ff) <= eps*(fabs(Ff) + fabs(ydot_off[iw_q])) + 1e-300, "ice level %d '%s': d H2O_l/dt differs by %.10g, not -Ff %.10g", l, states[s].name, ydot[iw_q] - ydot_off[iw_q], -Ff);
              CHECK(fabs((ydot[iw_g] - ydot_off[iw_g]) + (pinned ? 0.0 : Fd)) <= eps*(fabs(Fd) + fabs(ydot_off[iw_g])) + 1e-300, "ice level %d '%s': d H2O/dt differs by %.10g, not -Fd %.10g", l, states[s].name, ydot[iw_g] - ydot_off[iw_g], -Fd); }
            CHECK(ydot_off[is_q] == 0.0, "ice level %d '%s': the unlisted ice line moves H2O_s (%g)", l, states[s].name, ydot_off[is_q]);
            for ( i=0;i<NVAR;++i ) if ( i != iw_g && i != iw_q && i != is_q ) CHECK(ydot[i] == ydot_off[i], "ice level %d '%s': species %s changed by the ice term", l, states[s].name, spc_var_names[i]);
            /* water conserved by the ice term: the sum over the three water species is the control's (plus the pinned reservoir's share) */
            { double sum = (ydot[iw_g] - ydot_off[iw_g]) + (ydot[iw_q] - ydot_off[iw_q]) + (ydot[is_q] - ydot_off[is_q]);
              double ref = pinned ? Fd : 0.0;
              CHECK(fabs(sum - ref) <= 1e-13*(fabs(Fd) + fabs(Ff) + fabs(ydot_off[iw_g]) + fabs(ydot_off[iw_q]) + fabs(ydot_off[is_q])) + 1e-300, "ice level %d '%s': water not conserved (%g)", l, states[s].name, sum - ref); }
            /* the physics: the droplet water freezes only where the droplets' pressure exceeds the ice saturation */
            CHECK((Ff > 0.0) == (neq > n_i && states[s].qw > 0.0) || (Ff == 0.0), "ice level %d '%s': freezing sign (%g, n_eq/n_i %g)", l, states[s].name, Ff, neq/n_i);
            CHECK(!(th == 0.0 && Fd > 0.0), "ice level %d '%s': deposition with the gate closed", l, states[s].name);
            if ( b & 4 ) nramp++;
            nstates++;

            /* The Jacobian of the ice term alone (the block with the ice line listed minus the control's,
             * which holds the same Scheme 0 and Scheme 1 entries) against central differences of
             * Cloud_Ice_Term, columns H2O, H2O_l, H2O_s, H2SO4_l, rows H2O, H2O_l, H2O_s, H2SO4_l, on the
             * branches the term is smooth on (the branch code must not change over the step; states with a
             * zero are one-sided there and only checked for their wiring above). */
            for ( i=0;i<NNZ_LEV;++i ) J[i] = 0.0;
            Cloud_Jac_Level(&cli, l, y, J);
            for ( i=0;i<NNZ_LEV;++i ) Joff[i] = 0.0;
            Cloud_Jac_Level(&cl0, l, y, Joff);
            for ( i=0;i<NNZ_LEV;++i ) J[i] -= Joff[i];
            const int cols[4] = { iw_g, iw_q, is_q, ia_q }, rows[4] = { iw_g, iw_q, is_q, ia_q };
            for ( j=0;j<4;++j ) {
                const int n = cols[j];
                double h, fd[4], reltol, Fdp, Ffp, Fdm, Ffm, neq1, th1;
                int b1, b2, r, skip = 0;
                if ( n == iw_g || n == is_q ) { h = 1e-5*y[n]; reltol = 1e-8; }
                else { h = 1.0e-5*(fabs(y[ia_q]) + fabs(y[iw_q])); if ( y[n] > 0.0 && h > 0.5*y[n] ) h = 0.5*y[n]; reltol = 2.0e-3; }
                if ( !(h > 0.0) || y[n] - h < 0.0 ) skip = 1;
                if ( !skip ) {
                    memcpy(yp, y, sizeof(yp));
                    yp[n] = y[n] + h; Cloud_Ice_Term(&cli, l, yp, &Fdp, &Ffp, &neq1, &th1, &b1);
                    yp[n] = y[n] - h; Cloud_Ice_Term(&cli, l, yp, &Fdm, &Ffm, &neq1, &th1, &b2);
                    if ( b1 != b || b2 != b ) skip = 1;   /* a kink of the ice term inside the step */
                }
                if ( skip ) continue;
                fd[0] = pinned ? 0.0 : -(Fdp - Fdm)/(2.0*h);       /* H2O row */
                fd[1] = -(Ffp - Ffm)/(2.0*h);                       /* H2O_l row */
                fd[2] = (Fdp - Fdm + Ffp - Ffm)/(2.0*h);            /* H2O_s row */
                fd[3] = 0.0;                                        /* H2SO4_l row: the ice term never writes it */
                for ( r=0;r<4;++r ) {
                    const int m = rows[r];
                    int slot = -1;
                    for ( i=gen_xa_lev[m]; i<gen_xa_lev[m+1]; ++i ) if ( gen_asub_lev[i] == n ) slot = i;
                    const double jv = slot >= 0 ? J[slot] : 0.0;
                    const double scale = fmax(fabs(jv), fabs(fd[r]));
                    const double tol = reltol*scale + 1e-9*cli.rate + 64.0*2.220446049250313e-16*(fabs(Joff[slot >= 0 ? slot : 0]) + (fabs(Fd) + fabs(Ff))/(2.0*h)) + 1e-300;
                    CHECK(fabs(jv - fd[r]) <= tol, "ice level %d '%s': J_ice[row %s, col %s] = %.10g, finite difference %.10g (slot %d, branch %d)",
                          l, states[s].name, spc_var_names[m], spc_var_names[n], jv, fd[r], slot, b);
                    if ( slot < 0 ) CHECK(fd[r] == 0.0, "ice level %d '%s': no slot for (row %s, col %s) but the term depends on it (%g)", l, states[s].name, spc_var_names[m], spc_var_names[n], fd[r]);
                }
            }
            /* Water conserved by the ice term's Jacobian: every column of J_ice sums to zero over the three
             * water species (the pinned level excepted: the vapour's row is not written there). */
            if ( !pinned ) for ( j=0;j<4;++j ) {
                double colsum = 0.0; int r;
                for ( r=0;r<3;++r ) { int slot = -1; for ( i=gen_xa_lev[rows[r]]; i<gen_xa_lev[rows[r]+1]; ++i ) if ( gen_asub_lev[i] == cols[j] ) slot = i; if ( slot >= 0 ) colsum += J[slot]; }
                CHECK(fabs(colsum) <= 1e-9*cli.rate + 1e-300, "ice level %d '%s': J_ice column %s sums to %g", l, states[s].name, spc_var_names[cols[j]], colsum);
            }
        }
    }
    /* The gate's ramp: scan the droplet water at the mesopause until the droplets' pressure crosses the
     * ice saturation; the deposition must be continuous through it (theta from 0 to 1 over 1 %). */
    {   l = 45;
        const double n_i = cli.nsat[l][cli.p_ice], M = nM[l];
        double prev_Fd = -1.0, prev_th = -1.0, qw;
        int inside = 0, mono = 1;
        for ( i=0;i<NVAR;++i ) y[i] = 0.0;
        y[ia_g] = 1e-12*M; y[iw_g] = 2.0*n_i; y[ia_q] = 1e-10*M; y[is_q] = 1e-10*M;
        for ( qw = 1e-13*M; qw < 1e-8*M; qw *= 1.0001 ) {
            double Fd, Ff, neq, th; int b;
            y[iw_q] = qw;
            Cloud_Ice_Term(&cli, l, y, &Fd, &Ff, &neq, &th, &b);
            if ( b & 4 ) inside++;
            if ( prev_th >= 0.0 && th < prev_th - 1e-12 ) mono = 0;
            if ( prev_Fd >= 0.0 ) CHECK(fabs(Fd - prev_Fd) <= 0.03*cli.rate*(y[iw_g] - n_i) + 1e-300, "ice ramp: deposition jumps from %g to %g at q_w = %g (step 1e-4 in q_w)", prev_Fd, Fd, qw);
            prev_Fd = Fd; prev_th = th;
        }
        CHECK(inside > 0 && mono, "ice ramp at level %d: %d points inside, monotonic %d", l, inside, mono);
        nramp += inside;
    }
    printf("test_cloud: ice term: %d planted states at 6 levels (terms, wiring, conservation, Jacobian), %d points inside the gate's ramp\n", nstates, nramp);
}

/* ========================================================================================
 * Scheme 0 on the shipped SVP files and on every SVP form; scheme = none (2026-11-13)
 * ======================================================================================== */

/* The test's own transcription of the acid's and the water's rows of input/svp.txt (Table 7 of
 * Rimmer et al. 2021): log10 of the pressure in bar. */
static double rimmer_log10P_h2so4_bar(double T)
{
    return 4.4753 - 3229.0/(T + 7.1192e5) - 3.1723e6/(T*T) + 4.0832e8/(T*T*T) - 2.0321e10/(T*T*T*T);
}
static double rimmer_log10P_h2o_bar(double T) { return 6.8543 - 1897.0/(T - 64.848); }
static double bar_to_numden(double p_bar, double T) { return p_bar*1.0e5/(1.380649e-23*T)*1.0e-6; }

/* A scheme without Scheme 1's inputs, built by the constructor: the water vapour pinned at the
 * bottom (as shipped), the relaxation species list and the curves of svp_file on the test's
 * temperature profile. */
static void build_cloud(CloudScheme *cl, int scheme, double kc, const char *relax_list, const char *svp_file)
{
    read_cloud(cl, scheme, kc, relax_list, var_index("H2O"), svp_file, NULL, NULL);
}

/* Every condensation line of the network, named by its condensed species. */
static void all_lines_list(char *buf, size_t n)
{
    int p;
    buf[0] = '\0';
    for ( p=0;p<NCLDRCT;++p ) {
        if ( p ) strncat(buf, " ", n - strlen(buf) - 1);
        strncat(buf, spc_var_names[gen_cond_liq[p]], n - strlen(buf) - 1);
    }
}

/* Scheme 0 on one of the shipped SVP files. which = 0: input/svp_dai2022.txt (Kulmala &
 * Laaksonen 1990 for the acid, Tabazadeh et al. 1997 for the water); 1: input/svp.txt (Rimmer
 * et al. 2021, Table 7). */
static void test_scheme0_svp_file(const char *svp_file, int which)
{
    static CloudScheme cl, cl_listed;
    static double y[NVAR], ydot[NVAR], ydot0[NVAR], ydot_listed[NVAR], J[NNZ_LEV];
    const double kc = 0.37, eps = 2.220446049250313e-16;
    char list[1024];
    int l, p, i, s, m, nstates = 0;
    unsigned seed = 2026u + (unsigned)which;

    all_lines_list(list, sizeof(list));
    build_cloud(&cl, 0, kc, "none", svp_file);
    build_cloud(&cl_listed, 0, kc, list, svp_file);
    const int ia_g = var_index("H2SO4"), pw = cl.p_h2o, pi = cl.p_ice;
    int pa = -1;
    for ( p=0;p<cl.npair;++p ) if ( cl.gas[p] == ia_g ) pa = p;
    CHECK(pa >= 0 && pw >= 0, "S0 on %s: the acid and the water pairs not found (%d, %d)", svp_file, pa, pw);
    if ( pa < 0 || pw < 0 ) return;
    CHECK(cl_listed.nrelax == cl.npair && cl.nrelax == 0, "S0 on %s: relaxation marks %d / %d", svp_file, cl.nrelax, cl_listed.nrelax);

    /* every pair is handled: Scheme 0's term, the ice term for the ice line; the list changes nothing */
    for ( p=0;p<cl.npair;++p ) {
        const int want = (p == pi) ? CLOUD_SCHEME_ICE : 0;
        CHECK(Cloud_Pair_Scheme(&cl, p) == want && Cloud_Pair_Scheme(&cl_listed, p) == want,
              "S0 on %s: pair %d handled by %d / %d, expected %d", svp_file, p, Cloud_Pair_Scheme(&cl, p), Cloud_Pair_Scheme(&cl_listed, p), want);
    }

    for ( l=0;l<NLEVEL;++l ) {
        const double T = temperature[l];
        /* the file's curves against the test's transcription; every pair finite and positive */
        const double na = bar_to_numden(which == 0 ? exp(paper_lnP1_bar(T)) : pow(10.0, rimmer_log10P_h2so4_bar(T)), T);
        const double nw = bar_to_numden(which == 0 ? exp(paper_lnP2_bar(T)) : pow(10.0, rimmer_log10P_h2o_bar(T)), T);
        CHECK(close_rel(cl.nsat[l][pa], na, 1e-12, 0.0), "S0 on %s level %d: acid saturation %.17g vs transcription %.17g", svp_file, l, cl.nsat[l][pa], na);
        CHECK(close_rel(cl.nsat[l][pw], nw, 1e-12, 0.0), "S0 on %s level %d: water saturation %.17g vs transcription %.17g", svp_file, l, cl.nsat[l][pw], nw);
        for ( p=0;p<cl.npair;++p )
            CHECK(isfinite(cl.nsat[l][p]) && cl.nsat[l][p] > 0.0, "S0 on %s level %d pair %d: saturation number density %g", svp_file, l, p, cl.nsat[l][p]);

        /* a state planted around every pair's saturation, the four situations in turn: supersaturated;
         * undersaturated with enough liquid, with too little, with none (the ice line shares the
         * water vapour, so only its condensed amount is planted) */
        for ( i=0;i<NVAR;++i ) y[i] = 1.0e8*rnd(&seed);
        for ( p=0;p<cl.npair;++p ) {
            const double ns = cl.nsat[l][p];
            const int c = (l + p) % 4;
            if ( p != pi ) y[cl.gas[p]] = (c == 0 ? 3.0 : 0.5)*ns;
            y[cl.liq[p]] = (c == 0 ? 0.5 : c == 1 ? 2.0 : c == 2 ? 0.1 : 0.0)*ns;
        }
        for ( i=0;i<NVAR;++i ) ydot0[i] = ydot[i] = ydot_listed[i] = 0.0;
        Cloud_Rhs_Level(&cl, l, y, ydot);
        Cloud_Rhs_Level(&cl_listed, l, y, ydot_listed);
        CHECK(memcmp(ydot, ydot_listed, sizeof(ydot)) == 0, "S0 on %s level %d: the relaxation species list changes the term under scheme 0", svp_file, l);

        /* the ice line's two terms (zero without one): the test's own transcription, with the
         * pure-water saturation as the droplets' equilibrium pressure (no Scheme 1 here) */
        double Fd = 0.0, Ff = 0.0, th = 0.0;
        if ( pi >= 0 )
            tst_ice_term(y[cl.gas[pi]], y[cl.liq[pi]], y[cl.liq[pw]], cl.nsat[l][pw], cl.nsat[l][pi], kc,
                         (l == 0 && cl.gas_pinned[pi]), &Fd, &Ff, &th);
        for ( p=0;p<cl.npair;++p ) {
            if ( p == pi ) continue;
            const double g = y[cl.gas[p]], q = y[cl.liq[p]], ns = cl.nsat[l][p];
            const int pinned = (l == 0 && cl.gas_pinned[p]);
            const double F = pinned ? -kc*q : F_spec(g, q, ns, kc);
            double want_q = F, want_g = pinned ? 0.0 : -F;
            if ( p == pw && pi >= 0 ) { want_q -= Ff; if ( !pinned ) want_g -= Fd; }
            const double scale = kc*(fabs(g) + fabs(q) + ns + (p == pw && pi >= 0 ? cl.nsat[l][pi] + fabs(y[cl.liq[pi]]) : 0.0));
            CHECK(fabs(ydot[cl.liq[p]] - want_q) <= 16.0*eps*scale, "S0 on %s level %d pair %d: condensed rate %.17g, expected %.17g", svp_file, l, p, ydot[cl.liq[p]], want_q);
            CHECK(fabs(ydot[cl.gas[p]] - want_g) <= 16.0*eps*scale, "S0 on %s level %d pair %d: vapour rate %.17g, expected %.17g", svp_file, l, p, ydot[cl.gas[p]], want_g);
            nstates++;
        }
        if ( pi >= 0 ) {
            const double scale = kc*(fabs(y[cl.gas[pi]]) + fabs(y[cl.liq[pi]]) + fabs(y[cl.liq[pw]]) + cl.nsat[l][pi] + cl.nsat[l][pw]);
            CHECK(fabs(ydot[cl.liq[pi]] - (Fd + Ff)) <= 16.0*eps*scale, "S0 on %s level %d: ice rate %.17g, expected %.17g", svp_file, l, ydot[cl.liq[pi]], Fd + Ff);
        }
        /* nothing outside the pairs moves */
        for ( i=0;i<NVAR;++i ) {
            int in_pair = 0;
            for ( p=0;p<cl.npair;++p ) in_pair |= (i == cl.gas[p] || i == cl.liq[p]);
            if ( !in_pair ) CHECK(ydot[i] == ydot0[i], "S0 on %s level %d: species %d outside the pairs has a rate", svp_file, l, i);
        }
        /* the Jacobian block: every column sums to zero above the pinned level (each vapour and its
         * condensed species are conserved together) */
        for ( s=0;s<NNZ_LEV;++s ) J[s] = 0.0;
        Cloud_Jac_Level(&cl, l, y, J);
        if ( l > 0 ) {
            double colsum[NVAR], colabs[NVAR];
            for ( i=0;i<NVAR;++i ) colsum[i] = colabs[i] = 0.0;
            for ( m=0;m<NVAR;++m ) for ( s=gen_xa_lev[m]; s<gen_xa_lev[m+1]; ++s ) { colsum[gen_asub_lev[s]] += J[s]; colabs[gen_asub_lev[s]] += fabs(J[s]); }
            for ( i=0;i<NVAR;++i ) CHECK(fabs(colsum[i]) <= 16.0*eps*colabs[i], "S0 on %s level %d: Jacobian column %d sums to %g", svp_file, l, i, colsum[i]);
        }
    }
    printf("test_cloud: Scheme 0 on %s: %d pairs x %d levels (saturation against the transcription of the %s curves, %d planted states, conservation, the relaxation species list inert under scheme 0)\n",
           svp_file, cl.npair, NLEVEL, which == 0 ? "Dai et al. 2022" : "Rimmer et al. 2021", nstates);
}

/* Scheme 0 with every SVP form for every pair: one Clausius-Clapeyron curve per pair,
 * ln p[bar] = A + B/T, which each of the four forms can write exactly (LOG10_POLY: a = A/ln 10,
 * b = B/ln 10; LN_POLY and LN_TPOLY: a = A, b = B; LN_KL: a = A, b = -B, c = 0), in a file per
 * form read by the model's reader under scheme = 0. */
static void test_scheme0_svp_forms(void)
{
    static CloudScheme cl;
    static const char *forms[4] = { "LOG10_POLY", "LN_POLY", "LN_KL", "LN_TPOLY" };
    const char *tmpdir = getenv("TMPDIR");
    char path[1200];
    int f, p, l, nform = 0;
    for ( f=0;f<4;++f ) {
        snprintf(path, sizeof(path), "%s/test_cloud_svp_XXXXXX", (tmpdir != NULL && *tmpdir) ? tmpdir : "/tmp");
        int fd = mkstemp(path);
        FILE *fp = fd >= 0 ? fdopen(fd, "w") : NULL;
        CHECK(fp != NULL, "SVP forms: cannot create a temporary file %s (set TMPDIR to a writable directory)", path);
        if ( fp == NULL ) return;
        fprintf(fp, "# written by tools/test_cloud.c: every condensation line as %s\n", forms[f]);
        for ( p=0;p<NCLDRCT;++p ) {
            const double A = 10.0 + p, B = -(4000.0 + 500.0*p);
            const char *name = spc_var_names[gen_cond_liq[p]];
            if      ( f == 0 ) fprintf(fp, "%s | LOG10_POLY | %.17g | %.17g | 0 | 0 | 0 | 0\n", name, A/log(10.0), B/log(10.0));
            else if ( f == 1 ) fprintf(fp, "%s | LN_POLY | %.17g | %.17g | 0 | 0 | 0 | 0\n", name, A, B);
            else if ( f == 2 ) fprintf(fp, "%s | LN_KL | %.17g | %.17g | 0 | 905 | 360 | 0\n", name, A, -B);
            else               fprintf(fp, "%s | LN_TPOLY | %.17g | %.17g | 0 | 0 | 0 | 0\n", name, A, B);
        }
        fclose(fp);
        build_cloud(&cl, 0, 1.0, "none", path);
        remove(path);
        for ( l=0;l<NLEVEL;++l ) for ( p=0;p<cl.npair;++p ) {
            const double A = 10.0 + p, B = -(4000.0 + 500.0*p), T = temperature[l];
            const double want = bar_to_numden(exp(A + B/T), T);
            CHECK(close_rel(cl.nsat[l][p], want, 1e-11, 0.0), "SVP form %s, pair %d, level %d: %.17g vs %.17g", forms[f], p, l, cl.nsat[l][p], want);
        }
        for ( p=0;p<cl.npair;++p )
            CHECK(Cloud_Pair_Scheme(&cl, p) == (p == cl.p_ice ? CLOUD_SCHEME_ICE : 0), "SVP form %s: pair %d not handled under scheme 0", forms[f], p);
        nform++;
    }
    printf("test_cloud: Scheme 0 with every SVP form: %d forms x %d pairs x %d levels, one Clausius-Clapeyron curve per pair read back through the model's reader\n", nform, NCLDRCT, NLEVEL);
}

/* scheme = none: no cloud exchange at all, whatever the relaxation species list says (the
 * user's decision of 2026-11-13, docs/adr/0010 amended). The list is still read and checked. */
static void test_scheme_none(const char *svp_file)
{
    static CloudScheme cl;
    static double y[NLEVEL*NVAR], ydot[NLEVEL*NVAR], ydot0[NLEVEL*NVAR], J[NNZ_LEV];
    char list[1024];
    const char *lists[2];
    int k, l, p, i, s;
    unsigned seed = 777u;
    all_lines_list(list, sizeof(list));
    lists[0] = "none"; lists[1] = list;
    for ( k=0;k<2;++k ) {
        build_cloud(&cl, CLOUD_SCHEME_NONE, 1.0, lists[k], svp_file);
        CHECK(cl.nrelax == (k ? cl.npair : 0), "scheme none: %d relaxation marks from '%s'", cl.nrelax, lists[k]);
        for ( p=0;p<cl.npair;++p )
            CHECK(Cloud_Pair_Scheme(&cl, p) == CLOUD_SCHEME_NONE, "scheme none, list '%s': pair %d handled by %d", lists[k], p, Cloud_Pair_Scheme(&cl, p));
        /* every vapour ten times its saturation beside condensed mass: any scheme would exchange */
        for ( i=0;i<NLEVEL*NVAR;++i ) y[i] = 1.0e8*rnd(&seed);
        for ( l=0;l<NLEVEL;++l ) for ( p=0;p<cl.npair;++p ) {
            y[l*NVAR + cl.gas[p]] = 10.0*cl.nsat[l][p] + 1.0e3;
            y[l*NVAR + cl.liq[p]] = 1.0e6*(1.0 + rnd(&seed));
        }
        for ( i=0;i<NLEVEL*NVAR;++i ) ydot0[i] = ydot[i] = 1.0e3*(i + 1);
        for ( l=0;l<NLEVEL;++l ) {
            Cloud_Rhs_Level(&cl, l, y + l*NVAR, ydot + l*NVAR);
            for ( s=0;s<NNZ_LEV;++s ) J[s] = 0.5*(s + 1);
            Cloud_Jac_Level(&cl, l, y + l*NVAR, J);
            for ( s=0;s<NNZ_LEV;++s ) CHECK(J[s] == 0.5*(s + 1), "scheme none, list '%s', level %d: Jacobian slot %d changed", lists[k], l, s);
        }
        Cloud_Settling_Rhs(&cl, y, ydot);
        CHECK(memcmp(ydot, ydot0, sizeof(ydot)) == 0, "scheme none, list '%s': the cloud terms changed the right-hand side", lists[k]);
    }
    printf("test_cloud: scheme = none: no pair handled and the right-hand side and Jacobian untouched at %d levels, with relaxation_species = none and = '%s'\n", NLEVEL, list);
}

/* ========================================================================================
 * Which term each condensation line gets, and which inputs stop a run
 * (docs/adr/0010 and 0011, on the path the model takes: Read_Cloud; since 2026-11-17)
 * ======================================================================================== */

/* The term a line gets, as one character: '-' none (its condensed species is inert), '0' Scheme
 * 0's saturation adjustment, '1' Scheme 1's droplet condensation, 'I' the ice term. */
static char term_code(int pair_scheme)
{
    return pair_scheme == CLOUD_SCHEME_NONE ? '-' : pair_scheme == 0 ? '0' : pair_scheme == 1 ? '1' : pair_scheme == CLOUD_SCHEME_ICE ? 'I' : '?';
}

/* The decision records as a table: for a scheme and a relaxation species list, the term of each
 * condensation line, written out line by line (not computed from a rule). A row runs when the
 * built network has every line the row's list names and the row says something about every
 * line of the network: the Stolzenbach network (five lines) runs the first block, the JPL
 * network with its eight sulfur lines and the ice line (eleven lines, the shipped network
 * since 2026-11-20) the second, a network with only the acid and the water lines those whose
 * list names nothing else. Each row is checked twice: by
 * the module's own answer (Cloud_Pair_Scheme), and by what the terms do at a cloud level to a
 * state in which every vapour is three times its pure saturation beside condensed mass (a line
 * without a term: its condensed species has no rate and no Jacobian entry; Scheme 0's term:
 * the rate kc (g - n_sat) and the entry kc; Scheme 1's: a rate that is not Scheme 0's; the ice
 * term: the sum of the deposition and the liquidus exchange), with every vapour conserved
 * together with its condensed species. */
static void test_pair_terms(const char *svp_file, const char *ccn_file, const char *zdir)
{
    static const struct { int scheme; const char *list; const char *terms; } rows[] = {
        /* scheme = none: no cloud exchange at all, whatever the list (ADR 0010 as amended on 2026-11-13) */
        { CLOUD_SCHEME_NONE, "none",        "H2SO4_l - H2O_l - H2O_s - S2_l - S_l -" },
        { CLOUD_SCHEME_NONE, "S2 S H2O_s",  "H2SO4_l - H2O_l - H2O_s - S2_l - S_l -" },
        { CLOUD_SCHEME_NONE, "H2SO4 H2O",   "H2SO4_l - H2O_l - H2O_s - S2_l - S_l -" },
        /* scheme = 0: every line by saturation adjustment, the ice line by the ice term (ADR 0011);
         * the list changes nothing, and it may name the acid and the water */
        { 0, "none",                        "H2SO4_l 0 H2O_l 0 H2O_s I S2_l 0 S_l 0" },
        { 0, "S2 S H2O_s",                  "H2SO4_l 0 H2O_l 0 H2O_s I S2_l 0 S_l 0" },
        { 0, "H2SO4 H2O",                   "H2SO4_l 0 H2O_l 0 H2O_s I S2_l 0 S_l 0" },
        /* scheme = 1: the acid and the water on the droplets; a listed line by saturation adjustment,
         * the ice line (listed by its condensed species) by the ice term; an unlisted line inert */
        { 1, "none",                        "H2SO4_l 1 H2O_l 1 H2O_s - S2_l - S_l -" },
        { 1, "S2",                          "H2SO4_l 1 H2O_l 1 H2O_s - S2_l 0 S_l -" },
        { 1, "S",                           "H2SO4_l 1 H2O_l 1 H2O_s - S2_l - S_l 0" },
        { 1, "S2 S",                        "H2SO4_l 1 H2O_l 1 H2O_s - S2_l 0 S_l 0" },
        { 1, "S2, S",                       "H2SO4_l 1 H2O_l 1 H2O_s - S2_l 0 S_l 0" },
        { 1, "S2_l S_l",                    "H2SO4_l 1 H2O_l 1 H2O_s - S2_l 0 S_l 0" },     /* lines named by their condensed species */
        { 1, "H2O_s",                       "H2SO4_l 1 H2O_l 1 H2O_s I S2_l - S_l -" },
        { 1, "S2 S H2O_s",                  "H2SO4_l 1 H2O_l 1 H2O_s I S2_l 0 S_l 0" },     /* the shipped configuration until 2026-11-20 */
        { 1, "H2O_s,S,S2",                  "H2SO4_l 1 H2O_l 1 H2O_s I S2_l 0 S_l 0" },
        /* the eleven lines of the JPL network: the acid, the water, the ice and one line per sulfur allotrope (the
         * shipped network since 2026-11-20, with all eight and the ice listed). The same rules, line by line. */
        { CLOUD_SCHEME_NONE, "none",                "H2SO4_l - H2O_l - H2O_s - S_l - S2_l - S3_l - S4_l - S5_l - S6_l - S7_l - S8_l -" },
        { CLOUD_SCHEME_NONE, "S S2 S3 S4 S5 S6 S7 S8 H2O_s", "H2SO4_l - H2O_l - H2O_s - S_l - S2_l - S3_l - S4_l - S5_l - S6_l - S7_l - S8_l -" },
        { 0, "none",                                "H2SO4_l 0 H2O_l 0 H2O_s I S_l 0 S2_l 0 S3_l 0 S4_l 0 S5_l 0 S6_l 0 S7_l 0 S8_l 0" },
        { 0, "S S2 S3 S4 S5 S6 S7 S8 H2O_s",        "H2SO4_l 0 H2O_l 0 H2O_s I S_l 0 S2_l 0 S3_l 0 S4_l 0 S5_l 0 S6_l 0 S7_l 0 S8_l 0" },
        { 0, "S8 H2SO4 H2O",                        "H2SO4_l 0 H2O_l 0 H2O_s I S_l 0 S2_l 0 S3_l 0 S4_l 0 S5_l 0 S6_l 0 S7_l 0 S8_l 0" },
        { 1, "none",                                "H2SO4_l 1 H2O_l 1 H2O_s - S_l - S2_l - S3_l - S4_l - S5_l - S6_l - S7_l - S8_l -" },
        { 1, "S8",                                  "H2SO4_l 1 H2O_l 1 H2O_s - S_l - S2_l - S3_l - S4_l - S5_l - S6_l - S7_l - S8_l 0" },
        { 1, "S S2",                                "H2SO4_l 1 H2O_l 1 H2O_s - S_l 0 S2_l 0 S3_l - S4_l - S5_l - S6_l - S7_l - S8_l -" },     /* the two the Stolzenbach network has */
        { 1, "S3, S4, S5",                          "H2SO4_l 1 H2O_l 1 H2O_s - S_l - S2_l - S3_l 0 S4_l 0 S5_l 0 S6_l - S7_l - S8_l -" },
        { 1, "S6_l S7_l",                           "H2SO4_l 1 H2O_l 1 H2O_s - S_l - S2_l - S3_l - S4_l - S5_l - S6_l 0 S7_l 0 S8_l -" },     /* lines named by their condensed species */
        { 1, "S S2 S3 S4 S5 S6 S7 S8",              "H2SO4_l 1 H2O_l 1 H2O_s - S_l 0 S2_l 0 S3_l 0 S4_l 0 S5_l 0 S6_l 0 S7_l 0 S8_l 0" },
        { 1, "H2O_s",                               "H2SO4_l 1 H2O_l 1 H2O_s I S_l - S2_l - S3_l - S4_l - S5_l - S6_l - S7_l - S8_l -" },
        { 1, "S S2 S3 S4 S5 S6 S7 S8 H2O_s",        "H2SO4_l 1 H2O_l 1 H2O_s I S_l 0 S2_l 0 S3_l 0 S4_l 0 S5_l 0 S6_l 0 S7_l 0 S8_l 0" },     /* the shipped configuration */
        { 1, "H2O_s,S8,S7,S6,S5,S4,S3,S2,S",        "H2SO4_l 1 H2O_l 1 H2O_s I S_l 0 S2_l 0 S3_l 0 S4_l 0 S5_l 0 S6_l 0 S7_l 0 S8_l 0" },
    };
    static CloudScheme cl;
    static double y[NVAR], ydot[NVAR], J[NNZ_LEV];
    const double kc = 0.9, eps = 2.220446049250313e-16;
    const int iw_g = var_index("H2O"), nrows = (int)(sizeof(rows)/sizeof(rows[0]));
    int r, p, p2, i, s, nrun = 0, nskip = 0;
    unsigned seed = 31337u;

    for ( r=0;r<nrows;++r ) {
        char want[NCLDRCT_ALLOC], buf[256], *tok;
        int applies = 1;
        /* every name of the list must be a line of this network (by its vapour or its condensed species) */
        snprintf(buf, sizeof(buf), "%s", rows[r].list);
        for ( tok = strtok(buf, ", "); tok != NULL; tok = strtok(NULL, ", ") ) {
            int known = (strcmp(tok, "none") == 0);
            for ( p=0;p<NCLDRCT;++p ) known |= (strcmp(spc_var_names[gen_cond_gas[p]], tok) == 0 || strcmp(spc_var_names[gen_cond_liq[p]], tok) == 0);
            if ( !known ) applies = 0;
        }
        /* and the row must give the term of every line of this network */
        for ( p=0;p<NCLDRCT;++p ) want[p] = '\0';
        snprintf(buf, sizeof(buf), "%s", rows[r].terms);
        for ( tok = strtok(buf, " "); tok != NULL; tok = strtok(NULL, " ") ) {
            const char *code = strtok(NULL, " ");
            if ( code == NULL ) break;
            for ( p=0;p<NCLDRCT;++p ) if ( strcmp(spc_var_names[gen_cond_liq[p]], tok) == 0 ) want[p] = code[0];
        }
        for ( p=0;p<NCLDRCT;++p ) if ( want[p] == '\0' ) applies = 0;
        if ( !applies ) { nskip++; continue; }
        nrun++;

        read_cloud(&cl, rows[r].scheme, kc, rows[r].list, iw_g, svp_file, ccn_file, zdir);
        for ( p=0;p<cl.npair;++p )
            CHECK(term_code(Cloud_Pair_Scheme(&cl, p)) == want[p], "terms: scheme %d, list '%s': line %s -> %s has term '%c', the table says '%c'",
                  rows[r].scheme, rows[r].list, spc_var_names[cl.gas[p]], spc_var_names[cl.liq[p]], term_code(Cloud_Pair_Scheme(&cl, p)), want[p]);

        /* a cloud level (with nuclei where Scheme 1 is the scheme), every vapour at three times its
         * pure saturation (the water's by its liquid line), a fifth of the saturation condensed */
        int l = NLEVEL/2;
        if ( rows[r].scheme == 1 ) { while ( l < NLEVEL-1 && !(cl.ccn[l] > 0.0) ) l++; CHECK(cl.ccn[l] > 0.0, "terms: no level with nuclei from level %d up", NLEVEL/2); }
        for ( i=0;i<NVAR;++i ) y[i] = 1.0e6*rnd(&seed);
        for ( p=0;p<cl.npair;++p ) {
            if ( p != cl.p_ice ) y[cl.gas[p]] = 3.0*cl.nsat[l][p];
            y[cl.liq[p]] = 0.2*cl.nsat[l][p];
        }
        for ( i=0;i<NVAR;++i ) ydot[i] = 0.0;
        Cloud_Rhs_Level(&cl, l, y, ydot);
        for ( s=0;s<NNZ_LEV;++s ) J[s] = 0.0;
        Cloud_Jac_Level(&cl, l, y, J);
        {   /* droplets are Scheme 1's: none under scheme 0 or none, whatever the state */
            Droplets dv;
            const int has = Cloud_Droplets(&cl, l, y, &dv);
            CHECK(has == (rows[r].scheme == 1) && dv.active == has && (has || (dv.number == 0.0 && dv.diameter == 0.0 && dv.mass == 0.0 && dv.n_eq[1] == 0.0)),
                  "terms: scheme %d, list '%s': droplets %d at level %d (number %g, diameter %g)", rows[r].scheme, rows[r].list, has, l, dv.number, dv.diameter);
        }

        for ( p=0;p<cl.npair;++p ) {
            const double g = y[cl.gas[p]], q = y[cl.liq[p]], ns = cl.nsat[l][p], dq = ydot[cl.liq[p]];
            const char *gn = spc_var_names[cl.gas[p]], *qn = spc_var_names[cl.liq[p]];
            /* the liquidus exchange also moves the liquid line of the ice's vapour */
            const int with_ice_exchange = (cl.p_ice >= 0 && p == cl.p_h2o && want[cl.p_ice] == 'I');
            if ( want[p] == '-' ) {
                CHECK(dq == 0.0, "terms: scheme %d, list '%s': %s has the rate %g without a term", rows[r].scheme, rows[r].list, qn, dq);
                CHECK(J[cl.slot_ll[p]] == 0.0 && J[cl.slot_lg[p]] == 0.0 && J[cl.slot_gl[p]] == 0.0,
                      "terms: scheme %d, list '%s': the line %s -> %s has Jacobian entries without a term", rows[r].scheme, rows[r].list, gn, qn);
            } else if ( want[p] == '0' ) {
                if ( !with_ice_exchange )
                    CHECK(fabs(dq - F_spec(g, q, ns, kc)) <= 4.0*eps*fabs(dq) && dq > 0.0, "terms: scheme %d, list '%s': %s rate %.17g, Scheme 0 gives %.17g",
                          rows[r].scheme, rows[r].list, qn, dq, F_spec(g, q, ns, kc));
                CHECK(J[cl.slot_lg[p]] == kc, "terms: scheme %d, list '%s': d(d%s/dt)/d%s = %g, Scheme 0 gives kc = %g", rows[r].scheme, rows[r].list, qn, gn, J[cl.slot_lg[p]], kc);
            } else if ( want[p] == '1' ) {
                CHECK(dq != 0.0 && !close_rel(dq, kc*(g - ns), 1e-6, 0.0), "terms: scheme %d, list '%s': %s rate %.17g is not a droplet-condensation rate (Scheme 0 would give %.17g)",
                      rows[r].scheme, rows[r].list, qn, dq, kc*(g - ns));
            } else {
                double Fd, Ff, neq, th; int b;
                Cloud_Ice_Term(&cl, l, y, &Fd, &Ff, &neq, &th, &b);
                CHECK(dq != 0.0 && close_rel(dq, Fd + Ff, 1e-14, 0.0), "terms: scheme %d, list '%s': %s rate %.17g, the ice term gives %.17g", rows[r].scheme, rows[r].list, qn, dq, Fd + Ff);
            }
        }
        /* every vapour is conserved with the condensed species of its lines; a vapour none of whose
         * lines has a term has no rate */
        for ( p=0;p<cl.npair;++p ) {
            double sum = ydot[cl.gas[p]], sumabs = fabs(ydot[cl.gas[p]]);
            int handled = 0;
            for ( p2=0;p2<cl.npair;++p2 ) if ( cl.gas[p2] == cl.gas[p] ) { sum += ydot[cl.liq[p2]]; sumabs += fabs(ydot[cl.liq[p2]]); handled |= (want[p2] != '-'); }
            CHECK(fabs(sum) <= 16.0*eps*sumabs, "terms: scheme %d, list '%s': %s and its condensed species are not conserved (%g of %g)", rows[r].scheme, rows[r].list, spc_var_names[cl.gas[p]], sum, sumabs);
            if ( !handled ) CHECK(ydot[cl.gas[p]] == 0.0, "terms: scheme %d, list '%s': the vapour %s has a rate without a term", rows[r].scheme, rows[r].list, spc_var_names[cl.gas[p]]);
        }
        /* nothing outside the condensation lines moves */
        for ( i=0;i<NVAR;++i ) {
            int in_pair = 0;
            for ( p=0;p<cl.npair;++p ) in_pair |= (i == cl.gas[p] || i == cl.liq[p]);
            if ( !in_pair ) CHECK(ydot[i] == 0.0, "terms: scheme %d, list '%s': species %s outside the lines has a rate", rows[r].scheme, rows[r].list, spc_var_names[i]);
        }
    }
    CHECK(nrun >= 3, "terms: only %d rows of the table apply to this network", nrun);
    printf("test_cloud: the term of each condensation line: %d rows of (scheme, relaxation species) x %d lines against the table of docs/adr/0010 and 0011, on schemes built by Read_Cloud",
           nrun, NCLDRCT);
    if ( nskip ) printf(" (%d rows skipped: they name lines this network lacks)", nskip);
    printf("\n");
}

/* One call of the constructor, for the rows below. */
typedef struct { int scheme; const char *list; const char *svp, *ccn, *zdir; } CloudCall;

/* Run the call in a child process with its output captured in out. Returns the child's exit
 * status: EXIT_FAILURE when the constructor stopped the program, 0 when it returned, -1 when
 * the child could not be run or ended abnormally. */
static int run_in_child(const CloudCall *c, char *out, size_t nout)
{
    static CloudScheme cl;
    int fd[2], status = 0;
    size_t len = 0;
    ssize_t k;
    char junk[1024];

    fflush(stdout); fflush(stderr);
    out[0] = '\0';
    if ( pipe(fd) != 0 ) return -1;
    const pid_t pid = fork();
    if ( pid < 0 ) { close(fd[0]); close(fd[1]); return -1; }
    if ( pid == 0 ) {
        close(fd[0]);
        dup2(fd[1], STDOUT_FILENO); dup2(fd[1], STDERR_FILENO);
        close(fd[1]);
        read_cloud(&cl, c->scheme, 1.0, c->list, var_index("H2O"), c->svp, c->ccn, c->zdir);
        fflush(stdout);
        _exit(0);                                   /* the constructor returned */
    }
    close(fd[1]);
    while ( len + 1 < nout && (k = read(fd[0], out + len, nout - 1 - len)) > 0 ) len += (size_t)k;
    out[len] = '\0';
    while ( read(fd[0], junk, sizeof(junk)) > 0 ) { }
    close(fd[0]);
    if ( waitpid(pid, &status, 0) != pid || !WIFEXITED(status) ) return -1;
    return WEXITSTATUS(status);
}

/* The inputs that must stop a run, each handed to Read_Cloud in a child process: the child must
 * end with EXIT_FAILURE and a message that says FATAL and names the defect. And the controls:
 * the same calls with sound inputs must return. The defective svp files, nuclei tables and
 * solution table are written to temporary files. */
static void test_fatal(const char *svp_file, const char *ccn_file, const char *zdir)
{
    static char out[8192], base[256*NCLDRCT_ALLOC + 64], text[256*NCLDRCT_ALLOC + 512];
    char list1[1024], twice[256], vapour_and_condensed[256], path[TMP_PATH_LEN], dir[TMP_PATH_LEN], file[TMP_PATH_LEN + 16];
    const char *first = spc_var_names[gen_cond_liq[0]];
    int p, n = 0, nfatal = 0, nreturn = 0, st;
    CloudCall c;

    relax_list_text(list1, sizeof(list1), 0, " ");                  /* a sound list for Scheme 1 */
    snprintf(twice, sizeof(twice), "%s %s", first, first);
    snprintf(vapour_and_condensed, sizeof(vapour_and_condensed), "H2SO4 H2SO4_l");

#define STOPS(WHAT, PHRASE) do { \
        st = run_in_child(&c, out, sizeof(out)); \
        CHECK(st == EXIT_FAILURE && strstr(out, "FATAL") != NULL && strstr(out, (PHRASE)) != NULL, \
              "fatal: %s: exit status %d, message %s the words '%s': %.300s", (WHAT), st, strstr(out, (PHRASE)) ? "has" : "lacks", (PHRASE), out); \
        nfatal++; } while (0)
#define RETURNS(WHAT) do { \
        st = run_in_child(&c, out, sizeof(out)); \
        CHECK(st == 0, "fatal: %s: the constructor did not return (exit status %d): %.300s", (WHAT), st, out); \
        nreturn++; } while (0)
#define CALL(SCHEME, LIST, SVP, CCN, ZDIR) do { c.scheme = (SCHEME); c.list = (LIST); c.svp = (SVP); c.ccn = (CCN); c.zdir = (ZDIR); } while (0)

    /* the controls */
    CALL(0, "none", svp_file, NULL, NULL);                          RETURNS("scheme 0 on the shipped svp file");
    CALL(1, list1, svp_file, ccn_file, zdir);                       RETURNS("scheme 1 on the shipped inputs");
    CALL(CLOUD_SCHEME_NONE, twice + strlen(first) + 1, svp_file, NULL, NULL);   RETURNS("scheme none with a line listed");
    CALL(0, "H2SO4 H2O", svp_file, NULL, NULL);                     RETURNS("scheme 0 with the acid and the water listed");

    /* the scheme itself */
    CALL(7, "none", svp_file, NULL, NULL);                          STOPS("a scheme that is not none, 0 or 1", "unknown cloud scheme");

    /* the relaxation species list, read and checked whatever the scheme */
    CALL(0, "not_a_species", svp_file, NULL, NULL);                 STOPS("an unknown name in the list", "is neither the vapour of a condensation line");
    CALL(CLOUD_SCHEME_NONE, "not_a_species", svp_file, NULL, NULL); STOPS("an unknown name in the list under scheme none", "is neither the vapour of a condensation line");
    CALL(0, twice, svp_file, NULL, NULL);                           STOPS("a line listed twice", "is listed twice");
    CALL(0, vapour_and_condensed, svp_file, NULL, NULL);            STOPS("a line listed by its vapour and by its condensed species", "is listed twice");
    CALL(0, "none H2SO4", svp_file, NULL, NULL);                    STOPS("'none' beside a name", "must be 'none' or a list");
    CALL(0, "", svp_file, NULL, NULL);                              STOPS("an empty list", "must be 'none' or a list");
    CALL(0, " , ", svp_file, NULL, NULL);                           STOPS("a list of separators", "must be 'none' or a list");

    /* Scheme 1 needs the acid's and the water's liquid lines for itself */
    CALL(1, "H2SO4", svp_file, ccn_file, zdir);                     STOPS("scheme 1 with the acid a relaxation species", "cloud scheme 1 is the H2SO4-H2O droplet scheme");
    CALL(1, "H2O", svp_file, ccn_file, zdir);                       STOPS("scheme 1 with the water a relaxation species", "cloud scheme 1 is the H2SO4-H2O droplet scheme");

    /* the svp file: a sound one first (one Clausius-Clapeyron row per line), then its defects */
    for ( p=0;p<NCLDRCT;++p )
        n += snprintf(base + n, sizeof(base) - n, "%s | LN_POLY | %d | %d | 0 | 0 | 0 | 0\n", spc_var_names[gen_cond_liq[p]], 10 + p, -(4000 + 500*p));
    if ( tmp_file(path, base) ) { CALL(0, "none", path, NULL, NULL); RETURNS("scheme 0 on a planted svp file"); remove(path); }
    CALL(0, "none", "/nonexistent/test_cloud/svp.txt", NULL, NULL); STOPS("an svp file that does not exist", "cannot open");
    {   /* the last line's row missing */
        char *cut;
        snprintf(text, sizeof(text), "%s", base);
        text[strlen(text) - 1] = '\0';
        cut = strrchr(text, '\n');
        if ( cut != NULL ) cut[1] = '\0';
        if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("an svp file without a row for a line", "no SVP row for the condensation line"); remove(path); }
    }
    snprintf(text, sizeof(text), "%s%s | LN_POLY | 1 | -1000 | 0 | 0 | 0 | 0\n", base, first);
    if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("a second svp row for a line", "second SVP row"); remove(path); }
    snprintf(text, sizeof(text), "%snot_a_species | LN_POLY | 1 | -1000 | 0 | 0 | 0 | 0\n", base);
    if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("an svp row for a species that is not a condensible", "is not a condensible species"); remove(path); }
    snprintf(text, sizeof(text), "%s", base);
    {   char *f = strstr(text, "LN_POLY"); if ( f != NULL ) memcpy(f, "ANTOINE", 7); }
    if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("an unknown svp form", "unknown SVP form"); remove(path); }
    snprintf(text, sizeof(text), "%s | LN_POLY | 10 | 1.5x | 0 | 0 | 0 | 0\n%s", first, strchr(base, '\n') + 1);
    if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("an svp coefficient that is not a number", "is not a number"); remove(path); }
    snprintf(text, sizeof(text), "%s | LN_POLY | 10 | -4000 | 0\n%s", first, strchr(base, '\n') + 1);
    if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("an svp row with too few columns", "expected 'species | form | a | b | c | d | e | f'"); remove(path); }
    snprintf(text, sizeof(text), "%s | LN_POLY | 10 | -4000 | 0 | 0 | 0 |\n%s", first, strchr(base, '\n') + 1);
    if ( tmp_file(path, text) ) { CALL(0, "none", path, NULL, NULL); STOPS("an svp row with an empty coefficient", "is not a number"); remove(path); }

    /* the nuclei profile (Scheme 1) */
    if ( tmp_file(path, "# one row\n40 63\n") )            { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei profile of one row", "the nuclei profile needs at least 2"); remove(path); }
    if ( tmp_file(path, "40 63\n38 60\n44 50\n") )         { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei profile whose altitudes go down", "altitudes not strictly increasing"); remove(path); }
    if ( tmp_file(path, "40 63\n40 60\n") )                { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei profile with an altitude twice", "altitudes not strictly increasing"); remove(path); }
    if ( tmp_file(path, "40 63\n42 0\n44 50\n") )          { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei profile with a zero density", "non-positive number density"); remove(path); }
    if ( tmp_file(path, "40 63\n42 -5\n") )                { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei profile with a negative density", "non-positive number density"); remove(path); }
    if ( tmp_file(path, "40 63 cm-3\n42 60\n") )           { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei row with text after its numbers", "found extra text"); remove(path); }
    if ( tmp_file(path, "40 many\n42 60\n") )              { CALL(1, list1, svp_file, path, zdir); STOPS("a nuclei row that is not two numbers", "is not a number"); remove(path); }
    if ( tmp_file(path, "40 63  # a comment after the numbers\n42 60\n") ) { CALL(1, list1, svp_file, path, zdir); RETURNS("a nuclei row with a comment after its numbers"); remove(path); }
    CALL(1, list1, svp_file, "/nonexistent/test_cloud/ccn.txt", zdir);      STOPS("a nuclei profile that does not exist", "cannot open");

    /* the solution tables (Scheme 1): a directory whose first table has three rows */
    {
        const char *tmpdir = getenv("TMPDIR");
        snprintf(dir, sizeof(dir), "%s/test_cloud_dir_XXXXXX", (tmpdir != NULL && *tmpdir) ? tmpdir : "/tmp");
        CHECK(mkdtemp(dir) != NULL, "fatal: cannot create a temporary directory %s", dir);
        snprintf(file, sizeof(file), "%s/200K.txt", dir);
        FILE *fp = fopen(file, "w");
        CHECK(fp != NULL, "fatal: cannot write %s", file);
        if ( fp != NULL ) {
            fprintf(fp, "0.00 1 2 3\n0.02 1 2 3\n0.04 1 2 3\n");
            fclose(fp);
            CALL(1, list1, svp_file, ccn_file, dir);                STOPS("a solution table of three rows", "the solution table needs exactly");
            remove(file);
        }
        CALL(1, list1, svp_file, ccn_file, dir);                    STOPS("a solution directory without its tables", "cannot open");
        rmdir(dir);
    }
#undef STOPS
#undef RETURNS
#undef CALL
    printf("test_cloud: what stops a run: %d defective inputs of Read_Cloud each ended a child process with its message, %d sound ones returned\n", nfatal, nreturn);
}

int main(int argc, char **argv)
{
    if ( NCLDRCT < 2 ) { printf("this test needs the acid and the water pairs (built for %d pair(s))\n", NCLDRCT); return 1; }
    if ( argc != 8 ) {
        printf("usage: %s species_names.txt alt_Venus.txt atm_Venus_Bkzz.txt svp_dai2022.txt cloud_number_density.txt Zeleznik_dir svp.txt\n", argv[0]);
        return 1;
    }
    test_droplet_properties();
    Read_Species_Names(argv[1], spc_var_names, spc_fix_names);
    read_profiles(argv[2], argv[3], altitude, alt_interf, temperature, nM);
    test_scheme0();
    test_pair_terms(argv[4], argv[5], argv[6]);
    test_fatal(argv[4], argv[5], argv[6]);
    test_scheme0_svp_file(argv[4], 0);
    test_scheme0_svp_file(argv[7], 1);
    test_scheme0_svp_forms();
    test_scheme_none(argv[4]);
    test_scheme1(argv[4], argv[5], argv[6]);
    test_settling();
    test_ice_curve();
    test_ice(argv[4], argv[5], argv[6]);
    printf("test_cloud: %s\n", nfail ? "FAILED" : "all checks passed");
    return nfail ? 1 : 0;
}
