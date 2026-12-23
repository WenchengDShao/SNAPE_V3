# Fixes

## 2026-12-21: the slip correction of the settling velocity

**What was wrong.** The cloud droplets settle at the Stokes velocity multiplied by the Cunningham slip correction
factor, which the code computed as

    Cc = 1 + (2 λ / Dp) [1.257 + 0.4 exp(-1.1 Dp / (2 λ))],

with Dp the droplet diameter. For λ the code took the mean free path of a water molecule in CO2 (equation 4 of
Dai et al. 2022), as the OASIS kernel the cloud scheme was ported from does. That quantity belongs to the diffusion
of water vapour to the droplets. The slip correction factor and its coefficients are defined with the mean free
path of the gas the particle falls through, obtained from the gas viscosity, and the coefficients depend on the gas
and on the constant in that mean free path. The three above were fitted for air.

**The fix.** `S1_Droplet` in `src/cloud.c` now computes

    Cc = 1 + Kn [1.150 + 0.497 exp(-0.92 / Kn)],     Kn = 2 λ_g / Dp,
    λ_g = η / (0.491 ρ c),     ρ c = p (8 M / (π R T))^(1/2),     p = n k T,

where η is the viscosity of CO2 (the table already in the code), M = 44 g mol-1, n the number density of the
atmosphere and T the temperature. The three coefficients and the constant 0.491 are those of Rader (1990) for oil
drops in carbon dioxide. Nothing else changes: the condensation rates keep the mean free paths of the H2SO4 and H2O
molecules, which is the right quantity there (D = λ c / 3). `tools/test_cloud.c` carries the same change in its own
transcription of the scheme, and no longer requires the settling velocity to equal that of the OASIS kernel.
`make test` passes.

The fix came in two commits. `8b196f2` replaced the mean free path and kept the coefficients of air, with
λ_g = 2 η / (ρ c). The commit that follows it takes the coefficients measured in CO2 and replaces the start state
(below). The two versions differ by less than two per cent in the settling velocity.

**Sources.**

- Rader D. J., 1990, J. Aerosol Sci., 21, 161, https://doi.org/10.1016/0021-8502(90)90001-E: the slip correction
  factor for oil drops in nine gases. For carbon dioxide α = 1.150 (the value the article recommends), α + β = 1.647
  and γ = 0.92, with the mean free path λ = η / (0.491 ρ c).
- Seinfeld J. H., Pandis S. N., 2006, Atmospheric Chemistry and Physics, 2nd edn., Wiley: equation (9.34) for the
  slip correction factor, with the mean free path of the suspending gas of equation (9.6). The mean free path of a
  vapour in a background gas (equations 9.9 to 9.15) is introduced separately, for the diffusion of the vapour to a
  particle.
- Davies C. N., 1945, Proc. Phys. Soc., 57, 259, https://doi.org/10.1088/0959-5309/57/4/301 (abstract): the
  coefficients 1.257, 0.400 and 1.10, for air, with the mean free path of the gas from its viscosity,
  l = η / (0.499 σ c).
- Kim J. H., Mulholland G. W., Kukuck S. R., Pui D. Y. H., 2005, J. Res. Natl. Inst. Stand. Technol., 110, 31,
  https://doi.org/10.6028/jres.110.005: the mean free path of the slip correction is determined from the viscosity
  of the gas, and the coefficients depend on the value used.

**Effect.** In the Venus clouds λ_g is 0.21 to 0.29 of the value used before. For the same droplets the settling
velocity becomes 0.86 to 0.83 of the earlier one at 52 to 56 km, 0.59 to 0.49 at 60 to 64 km, 0.38 to 0.27 at 68
to 72 km and 0.21 at 80 km. The earlier formula is in every commit up to `d2320bc`.

In the steady state of the shipped configuration the droplets settle more slowly and the cloud is heavier: its
column mass is 66 g m-2 instead of 57, and the haze above the cloud top is about ten times denser at 80 km. This
haze takes up water, and H2O vapour at 90 km falls from 1.1 to 0.16 ppm. SO2 at 70 km is 0.21 ppm instead of 0.22.

**Start state.** `input/JPLKineticsNeutralChem/restart.csv`, from which the default run starts, was the steady
state of the model before this fix up to commit `8b196f2`. It is now the steady state of the corrected model with
the same configuration: SO2 fixed at 19 ppm at the lower boundary, run for 1e10 s. The default run stops at
"Steady state reached" after 3e5 s of model time and returns that state to within 1e-4.

## 2026-12-21: SO2 at the lower boundary, 18 ppm instead of 19 ppm

Not a correction of the code: the shipped configuration changed, to that of the reference simulation of the paper.

- `input/JPLKineticsNeutralChem/BC_bottom_vmr.txt` fixes SO2 at 18 ppm at the lower boundary. It was 19 ppm up to
  commit `0798f6a`.
- `input/JPLKineticsNeutralChem/restart.csv` is the steady state of that configuration, run for 1e10 s on the
  corrected model.
- Two comments of `config.ini` that named the value follow. No key and no source file changes, so `make` builds
  the same binary as before.

With either value the cloud top is poor in SO2 (0.10 ppm at 70 km with 18 ppm, 0.21 ppm with 19 ppm), and 19 ppm
is the largest value for which it is. With 18 ppm the water vapour above the clouds is closer to the observations:
2.2 ppm at 70 km and 0.8 ppm at 90 km, instead of 1.1 and 0.16 ppm, where about 1 ppm is observed. The cloud is
nearly the same (66 g m-2).

The default run stops at "Steady state reached" after 6e5 s of model time and returns the start state to within
1e-4 for every species above a mixing ratio of 1e-10. The section above describes the configuration with 19 ppm.

## 2026-12-23: the references named for O + SO2 + M -> SO3 + M and O + COS -> SO + CO

Two wrong labels in an input file, found on 2026-12-11 when the coefficients were compared with the source the file
names, and corrected on 2026-12-23. No number changes.

**What was wrong.** In `input/JPLKineticsNeutralChem/Nominal-network.txt`, reaction 667 (line 346) read

    667  [ O + SO2 + M -> SO3 + M ]  6.56E-38  2.000  -0.0  4.83E-18  1.800  -0.0  Atkinson et al. (2004)

that is k0 = 6.56e-38 T^2 cm6 s-1 and kinf = 4.83e-18 T^1.8 cm3 s-1, joined by the LINDEMANN row of
`special_reactions.txt`. This is not the coefficient of Atkinson et al. (2004). Their evaluation prefers
k0 = 4.0e-32 exp(-1000/T) [N2] cm6 s-1 at 200 to 400 K (1.4e-33 at 298 K), from measurements at 299 to 400 K, and
gives no high-pressure limit. The network's low-pressure limit has another form (a power of T, no barrier) and is
4.2 times that value at 298 K and 5.9 to 6.5 times at 233 to 244 K, the temperatures of 64 to 70 km.

**What the coefficient agrees with.** Both exponents are those of the JPL recommendation (Burkholder et al. 2020,
Table 2-1): k0 = 1.8e-33 (T/298)^2 and kinf = 4.1e-14 (T/298)^1.8, a fit to the measurements of Naidoo et al.
(2005) in argon at 290 to 840 K. The network's values are 3.24 (k0) and 3.35 (kinf) times these, at every
temperature. Where the two factors come from is not recorded in the repository. They are particular to this
reaction: the three-body rows that name Burkholder et al. (2020) and were checked (O + NO + M, OH + NO + M,
OH + OH + M) carry the JPL values unchanged. Zhang et al. (2012, reaction R258) multiply the expression of Atkinson
et al. by 3.3 for CO2 as the third body. That a factor of this kind was applied here to the JPL values is inferred,
not documented. Two things support it. Both factors are 3.3 to within 2 per cent. And Atkinson et al. (2004) is the
reference that the table of Zhang et al. (2012) gives for this reaction (R258) and for O + OCS (R301), so both lines
appear to have kept the label of an entry whose numbers were replaced later. The JPL form also has the broadening
factor 0.6^x, which the LINDEMANN row does not apply.

**A second label of the same kind.** Reaction 223 (line 120), `O + COS -> SO + CO`, 2.10e-11 exp(-2200/T), named
Atkinson et al. (2004) as well. The evaluation prefers 1.6e-11 exp(-2150/T) at 230 to 500 K. The network's
coefficient is the JPL recommendation (Burkholder et al. 2020, Table 1I), which is 6 to 11 per cent larger at 233 to
298 K. The third reaction with this label, 553 `SO + O2 -> SO2 + O`, 1.60e-13 exp(-2280/T), agrees with the
evaluation (the JPL recommendation is the same).

**Effect.** None on any result. The model reads the numbers of a reaction line and not its reference, so every run
used the coefficients above. What was wrong is what the file told a reader about their origin. The labels were in
the file since it entered the repository (commit `cea0ffc`) and are in every commit up to `0657ed3`.

**The correction.** The network file now names

    223  O + COS -> SO + CO        Burkholder et al. (2020)
    667  O + SO2 + M -> SO3 + M    Burkholder et al. (2020) x 3.3 (see fix.md)

Reaction 553 keeps Atkinson et al. (2004). The label of reaction 667 states what the numbers are, the JPL values
times about 3.3, and not why. The start-up check compares a hash of the bytes of the species list and of the
network file with `SNAPE_NETWORK_HASH`, so `src/headers/network_generated.h` carries the new hash. It is the header
that `make` generates from the corrected file, and the kernels in it are unchanged. A binary built before this
change refuses the corrected file: run `make` again. The default run gives the same output files as before, byte
for byte, and `make test` passes.

**Sources.**

- Atkinson R., Baulch D. L., Cox R. A., Crowley J. N., Hampson R. F., Hynes R. G., Jenkin M. E., Rossi M. J.,
  Troe J., 2004, Atmos. Chem. Phys., 4, 1461, https://doi.org/10.5194/acp-4-1461-2004: the summary of preferred
  values, reactions 76 and 77 (p. 1465) and 116 (p. 1466), and the data sheet of O + SO2 + M (p. 1626), which rests
  on Atkinson and Pitts (1978), gives the relative efficiencies of N2, Ar and SO2 (1.0 : 0.77 : 6.9) and has no
  entry for CO2.
- Burkholder J. B. et al., 2020, Chemical Kinetics and Photochemical Data for Use in Atmospheric Studies,
  Evaluation No. 19, JPL Publication 19-5: Table 2-1 with note I3 for O + SO2 + M, Table 1I for O + OCS (note I4)
  and SO + O2 (note I75).
- Zhang X., Liang M. C., Mills F. P., Belyaev D. A., Yung Y. L., 2012, Icarus, 217, 714,
  https://doi.org/10.1016/j.icarus.2011.06.016: reaction R258, 1.32e-31 exp(-1000/T), and reaction R301,
  1.60e-11 exp(-2150/T), both with Atkinson et al. (2004) as their reference; the note of the table on the factor
  3.3 for CO2 as the third body (R247, R258, R259).
