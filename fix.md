# Fixes

## 2026-12-21: mean free path in the slip correction of the settling velocity

**What was wrong.** The cloud droplets settle at the Stokes velocity multiplied by the Cunningham slip correction
factor,

    Cc = 1 + (2 λ / Dp) [1.257 + 0.4 exp(-1.1 Dp / (2 λ))],

with Dp the droplet diameter. For λ the code took the mean free path of a water molecule in CO2 (equation 4 of
Dai et al. 2022), as the OASIS kernel the cloud scheme was ported from does. That quantity belongs to the diffusion
of water vapour to the droplets. The slip correction factor and its three coefficients are defined with the mean free
path of the gas the particle falls through, obtained from the gas viscosity.

**The fix.** `S1_Droplet` in `src/cloud.c` now uses, in the slip correction only,

    λ_g = 2 η / (p (8 M / (π R T))^(1/2)),     p = n k T,

where η is the viscosity of CO2 (the table already in the code), M = 44 g mol-1, n the number density of the
atmosphere and T the temperature. Nothing else changes: the condensation rates keep the mean free paths of the
H2SO4 and H2O molecules, which is the right quantity there (D = λ c / 3). `tools/test_cloud.c` carries the same
change in its own transcription of the scheme, and no longer requires the settling velocity to equal that of the
OASIS kernel. `make test` passes.

**Sources.**

- Seinfeld J. H., Pandis S. N., 2006, Atmospheric Chemistry and Physics, 2nd edn., Wiley: equation (9.34) for the
  slip correction factor, with the mean free path of the suspending gas of equation (9.6); their Table 9.3 is
  reproduced with that mean free path. The mean free path of a vapour in a background gas (equations 9.9 to 9.15)
  is introduced separately, for the diffusion of the vapour to a particle.
- Davies C. N., 1945, Proc. Phys. Soc., 57, 259, https://doi.org/10.1088/0959-5309/57/4/301 (abstract): the
  coefficients 1.257, 0.400 and 1.10, with the mean free path of the gas from its viscosity, l = η / (0.499 σ c).
- Kim J. H., Mulholland G. W., Kukuck S. R., Pui D. Y. H., 2005, J. Res. Natl. Inst. Stand. Technol., 110, 31,
  https://doi.org/10.6028/jres.110.005: the mean free path of the slip correction is determined from the viscosity
  of the gas, and the coefficients depend on the value used.

**Effect.** In the Venus clouds λ_g is 0.21 to 0.28 of the value used before. For the same droplets the settling
velocity becomes 0.87 to 0.83 of the earlier one at 52 to 56 km, 0.60 to 0.50 at 60 to 64 km, 0.38 to 0.28 at 68
to 72 km and 0.21 at 80 km. The earlier formula is in every commit up to `d2320bc`.

**Start state.** `input/JPLKineticsNeutralChem/restart.csv`, from which the default run starts, is still the steady
state of the model before this fix. It is no longer a steady state, so the default run takes longer than the half
minute given in `README.md`.
