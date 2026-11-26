#!/bin/bash
#
# Build and run SNAPE.
#   ./run.sh                    uses config.ini next to this script
#   ./run.sh path/to/config.ini builds the kernels for that run configuration and runs it
# Layout: C sources in src/ (headers in src/headers/), the kernel generator in tools/, the
# shipped inputs in input/. The binary my_prog is built in this directory; every path it opens
# comes from the run configuration, so the configuration (and its case directory) can live
# anywhere.

# Resolve an explicit configuration against the caller's directory before changing directory
if [ $# -ge 1 ]; then
    CONFIG=$(realpath -e "$1") || { echo "run.sh: cannot find run configuration '$1'" >&2; exit 1; }
else
    CONFIG=config.ini
fi

# Always work from the directory containing this script
cd "$(dirname "$0")" || exit 1

# Compilation (sources listed in the Makefile, under src/)
make clean
make CONFIG="$CONFIG" || exit 1

# Use MKL with GNU OpenMP
export MKL_THREADING_LAYER=GNU

# Thread counts
export OMP_NUM_THREADS=8
export MKL_NUM_THREADS=8

# Stability
export MKL_DYNAMIC=false
export OMP_DYNAMIC=false

# Increase stack size 
ulimit -s unlimited

# Running program (the output directory named in the configuration is created by my_prog)
./my_prog "$CONFIG"
