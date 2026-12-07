# SNAPE

SNAPE (Speedy Non-equilibrium Atmospheric Photochemistry Emulator) is a one-dimensional photochemistry-cloud
model of the Venus atmosphere, from 0 to 112 km: gas-phase chemistry and photolysis, vertical mixing, and the
condensation and settling of the H2SO4-H2O cloud droplets, integrated in time until a steady state is reached.
This repository holds its source code and the configuration used in the paper named below: `config.ini` and,
in `input/`, the files it reads.

## Requirements

- `gcc` with OpenMP, GNU `make`, `bash`
- Intel MKL (the linear solver is MKL PARDISO); the `Makefile` looks for its headers in `/usr/include/mkl`
- Python 3 for the kernel generator (standard library only). `make` calls it through `uv`; without `uv`, use
  `make PYTHON=python3`

## Build and run

```bash
make                        # generates the chemistry kernels for config.ini and builds ./my_prog
./my_prog config.ini        # stops by itself at "Steady state reached"
```

`./run.sh` does both, on 8 threads. The results of the paper were computed on one thread, after
`export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_THREADING_LAYER=GNU` and `ulimit -s unlimited`; the run then takes
about half a minute on the authors' machine.

The run writes `output/`: `out_final.csv` (the steady state), `out_000NN.csv` (the state at 1eNN s),
`out_-0001.csv` (the start state) and `out_rad_*.csv` (the actinic flux by level and wavelength). A state file has
two time lines, a header row and one row per level: `Altitude` in cm, every other column a number density in cm-3
(mixing ratio = column / `M`). `./my_prog config.ini rates <state.csv> <rates.csv>` writes the rate of every
reaction for a state, in cm-3 s-1.

The comments of `config.ini` explain every key. They, and other comments, also mention development records, cases
and other chemical networks that are not part of this repository.

## Tests

`make test` builds and runs the standalone tests of `tools/`.

## Licence and references

MIT licence (`LICENSE`). The reference of the paper and the DOI of the archive that holds its model output will be
added here when they are available.

- Dai L., Zhang X., Shao W. D., Bierson C. J., Cui J., 2022, A simple condensation model for the H2SO4-H2O
  gas-cloud system on Venus, J. Geophys. Res. Planets, 127, e2021JE007060, https://doi.org/10.1029/2021JE007060
  (the cloud scheme)
- Dai L., Shao W., Sheng Z., 2024, An investigation into Venusian atmospheric chemistry based on an open-access
  photochemistry-transport model at 0-112 km, A&A, 689, A55, https://doi.org/10.1051/0004-6361/202450552
  (the temperature, pressure and eddy diffusion profiles)
