#define NVAR                68      /* Number of Variable species */   
#define NFIX                6       /* Number of Fixed species, including the species "M" */
#define NSPEC               (NVAR+NFIX) /* Number of chemical species, NVAR+NFIX 
                                           Note: PARENTHESES are definetely needed! */
#define INDSPCM             5       /* Index of species M. Note that M must be a fixed species, otherwise
                                       the program will go wrong.
                                       TBD: This is not good because I need to know the species storage order, which
                                       might be different from provided input file. */

#define NTWOBODY            297
#define NTHREEBODY          66
#define NPHOTO              46
#define NREACT              409     /* Number of reactions, 
                                       sum of two-body, three-body and photochemical reactions */
#define NCLDRCT             11       /* Cloud "reactions", including condensation/evaporation */

/* Special reactions (input/special_reactions.txt): rate laws that post-process the base
 * (Arrhenius) coefficients, e.g. Lindemann fall-off or a reverse rate from an equilibrium
 * constant. The list and its parameters are read at run time (Read_Special_Reactions) and
 * applied in file order (Update_RCOEF_Special); NSPECIAL_MAX is only an allocation ceiling. */
#define NSPECIAL_MAX        128
/* Calculation forms (column 1 of special_reactions.txt):
 *   FORM_LINDEMANN   k = k0*kinf/(k0*[TB] + kinf), kinf = Ainf*T^Binf*exp(-Cinf/T),
 *                    [TB] = concentration of the named third body (M = total number density)
 *   FORM_REVERSE_EQ  k = k[ref] / k[target]   (k[target] initially = equilibrium constant)
 *   FORM_CUSTOM_CL2  k = a*(b/T + conc_M)*k[ref]
 *   FORM_PRESCALE_M  k = k[target] / (a + b*conc_M)
 *   FORM_TROE        k = k0*kinf/(k0*[TB] + kinf) * Fc^x,  x = 1/(1 + log10(k0*[TB]/kinf)^2),
 *                    Fc = a*exp(-T/b) + c*exp(-T/d) (columns 7 and 8 of the file); an empty or
 *                    zero b or d makes its term constant, so JPL's Fc = 0.6 is a = 0.6 alone
 *   FORM_CO_OH_JW06  CO + OH -> CO2 + H of Joshi & Wang (2006), eqs 21-30 as the Venus PCM coded
 *                    them (k1a + k1b in the fall-off regime, natural log in F(x)); [TB] times
 *                    a = the third body's efficiency relative to He (3.35 = 1.34 N2/He x 2.5 CO2/N2)
 *                    replaces [He] in k1a,0; the target's base coefficient is ignored
 *   FORM_HET_NUCLEATION  heterogeneous uptake 'vapour + particle -> particle' (the particle a
 *                    prescribed fixed species, e.g. the cloud modes V, V2, V3): the transition-regime
 *                    rate per particle of Zhang et al. (2012), Appendix B, eqs A1-A3 (Dahneke
 *                    1983), k = 4 pi Rp Ds (1 + Kn)/(1 + 2 Kn (1 + Kn)/alpha) cm3 s-1 with the
 *                    hard-sphere diffusivity Ds of the vapour in the third body [TB] (molecular
 *                    diameters HET_DIAM), Kn = 2 Ds/(v Rp); a = Rp (cm), b = alpha, c = vapour
 *                    mass (amu), d = third-body mass (amu); the base coefficient is ignored
 *                    (SNAPE-only, 2026-10-28, docs/adr/0001 amended)                           */
#define FORM_LINDEMANN      0
#define FORM_REVERSE_EQ     1
#define FORM_CUSTOM_CL2     2
#define FORM_PRESCALE_M     3
#define FORM_TROE           4
#define FORM_CO_OH_JW06     5
#define FORM_HET_NUCLEATION 6
#define HET_DIAM            3.0e-8  /* cm, the molecular diameter of the vapour and of the third body
                                       in the hard-sphere diffusivity of FORM_HET_NUCLEATION (Zhang et
                                       al. 2012, Appendix B: ds = dg = 3 Angstrom) */

#define MLSPCNM             12      /* Maximum length of species names is (MLSPCNM-1) due to
                                       null terminator */
#define MLRCTNM             47      /* Maximum length of reaction names is (MLRCTNM-1) due to
                                       null terminator */

/* Number of atoms to check mass balance */
//#define NMASS               1           

#define WAVE1               90.0    /* Minimum wavelength (nm) used in photochemistry
                                       TBD: change this to a smaller value, e.g., 1 nm, to see if results change */
#define WAVE2               240.0   /* Transition wavelength (nm) for resolution changes, used in photochemistry */
#define WAVE3               800.0   /* Maximum wavelength (nm) used in photochemistry */
#define BINRES12            0.1     /* Bin resolution (nm) for wavelength range WAVE1~WAVE2 */
#define BINRES23            2.0     /* Bin resolution (nm) for wavelength range WAVE2~WAVE3 */
#define NWAVE12             1501    /* Number of bins in WAVE1~WAVE2, =(WAVE2-WAVE1)/BINRES12+1 */
#define NWAVE23             280     /* Number of bins in WAVE2~WAVE3, =(WAVE3-WAVE2)/BINRES23 */
#define NWAVE13             (NWAVE12+NWAVE23)   /* Total number of bins in WAVE1~WAVE3 
                                                   Note: PARENTHESES are definetely needed! */
/* Number of photolyses that have PHOTO-DISSOCIATION cross sections */
//#define NCRSPH             NPHOTO 
#define NCRSAB              51      /* Number of entries of the absorber list ([radiation] cross_section_list):
                                       the absorbers (the unknown UV absorber Unknown_UV among them), then the
                                       "rayleigh/<SP>" and "mie/<SP>" scatterers (the cloud modes V, V2 and, since 2026-11-06, V3). Rewritten by tools/gen_snape_kernels.py
                                       from the configuration's list (do not hand-edit); Read_Radiation counts
                                       the file again and refuses other counts. */
#define IRAYLEIGH           44      /* Index of the first scatterer entry (= number of absorbers); rewritten by the
                                       generator like NCRSAB. */
/* Radius at which stellar flux is measured, unit must be the same as R_ORBIT */
#define R_STEL              0.72335 //0.0046524726 // AU, = 1 solar radius    
/* Orbital radius, unit must be the same as R_STEL */
#define R_ORBIT             0.72335 // AU, = 1 Venus orbit          
/* The beam geometry of the photolysis calculation is a RUN input since 2026-10-28 (docs/adr/0003
 * amended): [radiation] slant_angle, the zenith angle of the direct beam in degrees (the single
 * beam standing for the diurnally averaged calculation: 63 in the shipped configuration since
 * 2026-10-29, the equinox mean cosine at 45 N, with which the factor 0.5 reproduces the
 * diurnal-mean actinic flux at the cloud top within 2 %; 58, VULCAN-Venus's sl_angle, until then,
 * 1.2 times that mean; the former macro SLANGLE), and [radiation] diurnal_factor, the factor multiplying every photolysis rate
 * (the former macro F_DIURNAL). The stellar-flux file is the FULL solar flux at the orbit, normal
 * to the beam (input/Venus_topsflux_Xiz2012.txt since 2026-10-22: Zhang et al. 2012's diurnally
 * averaged flux at 112 km times 2), so 0.5 is the day-night average (the Sun is up half the
 * time): VULCAN's f_diurnal, 0.5 for Earth and Venus, 1 for a tidally-locked planet. Until
 * 2026-10-22 the file held the halved values and the factor was 1.0, the same product. The
 * actinic fluxes written to out_rad_*.csv do not carry the factor. Since 2026-10-29 the lower
 * boundary of the diffuse field is a run input too: [radiation] bottom_albedo, the Lambertian
 * albedo of the bottom interface in [0, 1] (0 = black, the shipped value and VULCAN's "zero
 * upcoming flux"; Zhang et al. 2012 use 0.6 at their 58 km boundary). */
/* Two-stream radiative transfer (the radiation scheme, src/radiation.c), VULCAN's conventions; moved here from
 * src/update_rcoef.c on 2026-10-22 so that they are changed where the other parameters are. */
#define EDDCOEF             0.5     /* Eddington coefficient (VULCAN-Venus edd = 0.5) */
#define CONST_ag0           0.0     /* Asymmetry factor of the scattering: VULCAN-Venus's
                                       phy_const.py ag0 = 0 (isotropic) */
/* The diffuse field of the two-stream scheme is solved by repeated pairs of sweeps (downward then
 * upward, VULCAN's two loops: one Gauss-Seidel iteration of the coupled layers) until it has
 * converged WITHIN the call (since 2026-10-29). VULCAN, and SNAPE until then, made one pair per
 * call, so that the field converged only over the repeated calls of a run and the one-call rates
 * diagnostic evaluated an unconverged field (on the Zhang2012 scattering cloud 20-30 % low at
 * 68 km and up to 4 times low at 58 km). Each call still starts from the previous call's field. */
#define PHOTO_ITER_TOL      1.0e-6  /* stop when no diffuse flux changed by more than this fraction
                                       of itself in the last pair of sweeps */
#define PHOTO_ITER_MAX      2000    /* at most this many pairs of sweeps per call (a warning on
                                       stderr when reached). 1000 until 2026-11-06: with the cloud
                                       modes of that day (a thicker cloud that scatters conservatively
                                       below 57 km) the first call of a run, from a zero field, needs
                                       1028 pairs on the shipped state (868 before), so the cap was
                                       raised on the user's decision; later calls need a few */
#define PHOTO_ITER_FLOOR    1.0e-12 /* a flux below this fraction of the stellar flux at its
                                       wavelength is compared against that floor, not itself */

#define NLEVEL              57          /* Number of vertical levels: the number of values in the
                                           altitude file ([atmosphere] altitude), a build input
                                           rewritten by tools/gen_snape_kernels.py since
                                           2026-10-28 (do not hand-edit; docs/adr/0008) */
#define NINTERF             (NLEVEL+1)  /* Number of interfaces of these vertical levels.
                                           Note: PARENTHESES are definetely needed! */
/* Vertical level resolution, unit: cm */
//#define RESLVL              2.0e5     
/* Bottom level, unit: cm */
//#define LVLBOTT             0.0e5     
#define NFIXBOTTOM          9           /* Number of species that is fixed at the bottom boundary */

#define PRINTLEVEL          (NLEVEL*5/8) /* Level whose first six species the integrator prints per
                                             accepted step: 35 on the shipped 57-level grid (the
                                             former literal), 17 on a 28-level one */
/* Output a csv file every PRINTFREQ steps. */
//#define PRINTFREQ           1000        

/* Steady-state check parameters */
#define SS_TSTART           1.0e4   /* Only check steady state after this time, unit: s */
#define SS_CONC_MIN         1.0     /* Ignore species with number density below this, unit: cm-3 */
#define SS_MIXRAT_MIN       1.0e-12 /* Ignore species with mixing ratio below this */
//#define SS_RELCHG_MAX       0.01    /* Max allowed relative change */
#define SS_RATE_MAX         1.0e-9  /* Max allowed relative change rate, unit: s-1 */
