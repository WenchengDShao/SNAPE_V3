# Compiler and flags
CC = gcc
CFLAGS = -fopenmp -I/usr/include/mkl -Wno-unused-result -lmkl_intel_lp64 -lmkl_gnu_thread -lmkl_core -lpthread -lm -ldl -O3
TARGET = my_prog

# Source layout: all C sources are in src/, headers in src/headers/.
# The binary is built here (project root). Every path it opens comes from a
# run configuration (config.ini by default, or `./my_prog path/to/config.ini`).
SRCDIR  = src
SOURCE  = $(addprefix $(SRCDIR)/, \
            main.c  ros2.c  solver_pardiso.c  deriv_jacob.c  initialize.c  \
            update_rcoef.c  radiation.c  config.c  cloud.c  \
            text_input.c  utils.c)
HEADERS = $(wildcard $(SRCDIR)/headers/*.h)

# Generated chemistry kernels. tools/gen_snape_kernels.py reads the five
# BUILD inputs named by the run configuration ([network] species_names and
# reactions, [boundary] bottom_vmr, [radiation] cross_section_list, [atmosphere]
# altitude), writes src/headers/network_generated.h and rewrites the derived
# counts (NVAR, NREACT, NFIXBOTTOM, NCRSAB, NLEVEL, ...) in
# src/headers/Parameters.h. The configuration is CONFIG (default config.ini;
# `make CONFIG=cases/x/config.ini` builds for another case).
#
# The generator runs on EVERY build (sub-second): a timestamp rule cannot tell
# which configuration the header was generated from, so after building for one
# case a plain `make` for another would have kept a stale header. The script
# rewrites the header (and Parameters.h) only when their content changes, so
# the binary is relinked only then. The script needs only the Python standard
# library; on a machine without uv use `make PYTHON=python3`.
#
# The generator does not read the configuration itself (since 2026-11-18, docs/adr/0003 amended):
# it asks tools/build_inputs, the model's own configuration reader (src/config.c) with a main of
# ten lines, which prints the five build inputs. So a configuration the build accepts is one the
# binary accepts, and a key is added in src/config.c alone.
CONFIG ?= config.ini
PYTHON ?= uv run --no-project
GEN_PY  = tools/gen_snape_kernels.py
GEN_H   = $(SRCDIR)/headers/network_generated.h
BUILD_INPUTS = tools/build_inputs

# Default target
all: $(TARGET)

$(BUILD_INPUTS): tools/build_inputs.c $(SRCDIR)/config.c $(SRCDIR)/headers/config.h
	$(CC) -I$(SRCDIR) -o $@ tools/build_inputs.c $(SRCDIR)/config.c -lm

$(GEN_H): FORCE $(BUILD_INPUTS)
	$(PYTHON) $(GEN_PY) --config $(CONFIG)

generate: $(GEN_H)

FORCE:

# Compile the program (rebuilds when any source or header changes)
$(TARGET): $(GEN_H) $(SOURCE) $(HEADERS)
	$(CC) -o $@ $(SOURCE) $(CFLAGS)

# Standalone test of the cloud schemes' exchange terms and Jacobians and of Scheme 1's settling
# (no MKL; Scheme 1 is checked against transcriptions of the paper's equations and of the OASIS kernel on the shipped inputs)
# The nuclei table of the test stays the OASIS/Dai file input/cloud_number_density.txt, not the profile shipped since
# 2026-11-11 (input/cloud_number_density_modes.txt): the test's transcription of the OASIS kernel reads that file's
# layout with OASIS's own interpolation, and its planted states and 5 % tolerances were set on those nuclei.
# The species list is the one CONFIG names (first line of --print-inputs), so the test matches the
# network the kernels were generated for; the atmosphere and cloud inputs are the shared ones.
# Since 2026-11-13 the test takes a seventh argument, input/svp.txt: Scheme 0 is checked on BOTH shipped
# SVP files and on every SVP form, and scheme = none for exchanging nothing (the user's requests of that day).
# Since 2026-11-17 `make test` also builds and runs tools/test_radiation.c, the standalone test of the radiation
# scheme (src/radiation.c, docs/adr/0016): the three steps of an update on planted inputs, no input file, no MKL.
# Since that day, too, the cloud test builds every scheme by the model's constructor Read_Cloud (docs/adr/0017) and
# runs the inputs that must stop a run in child processes, writing its defective files under $TMPDIR (or /tmp).
# Since 2026-11-18 the cloud test reads the species list and the atmosphere with the model's own readers, and
# `make test` also builds and runs tools/test_readers.c, the standalone test of the readers of the run inputs
# (src/text_input.c, src/initialize.c, the readers of src/radiation.c; docs/adr/0018): what each reader hands back
# for files the test plants under $TMPDIR, a state written, read and written again, and every refusal in a
# child process. It takes the run configuration, which tells it the network the binary was built for.
# The same day `make test` got tools/test_column.c, the standalone test of the column system (src/deriv_jacob.c,
# docs/adr/0019) and of the special-reaction forms (src/update_rcoef.c): the column is built from CONFIG's inputs
# as main() builds it, its Jacobian is compared with finite differences of its right-hand side at every column
# of the matrix, its transport term with the flux form, its refresh with the radiation scheme's own update.
# And tools/test_ros2.c, the standalone test of the integrator (src/ros2.c, docs/adr/0020): the ROS2 step and its
# step control on small stiff systems, with a dense linear solver of the test's own, so without MKL and without
# the model.
# And tools/test_config.c, the standalone test of the run-configuration reader (src/config.c, the one reader of
# a configuration since that day): sound configurations and every refusal on files it writes under $TMPDIR, and
# the helper tools/build_inputs that the build asks.
# tools/mutate_cloud.py, tools/mutate_radiation.py, tools/mutate_readers.py, tools/mutate_column.py,
# tools/mutate_ros2.py and tools/mutate_config.py (not run here) check that the tests notice deliberate errors.
# tools/test_support.h is what the tests of that day share.
TEST_CLOUD = tools/test_cloud
TEST_RADIATION = tools/test_radiation
TEST_READERS = tools/test_readers
TEST_COLUMN = tools/test_column
TEST_ROS2 = tools/test_ros2
TEST_CONFIG = tools/test_config
TEST_SPECIES = $(shell $(PYTHON) $(GEN_PY) --config $(CONFIG) --print-inputs | sed -n 1p)
# The two SVP files of the cloud test belong to the network too (since 2026-11-20): an SVP file has one row per
# condensation line of its network, so the test takes svp_dai2022.txt and svp.txt from the directory of the species
# list when they are there (the JPL network, the shipped configuration since that day) and the ones at input/
# otherwise (the Stolzenbach network's).
TEST_NETDIR  = $(dir $(TEST_SPECIES))
TEST_SVP_S1  = $(firstword $(wildcard $(TEST_NETDIR)svp_dai2022.txt) input/svp_dai2022.txt)
TEST_SVP_S0  = $(firstword $(wildcard $(TEST_NETDIR)svp.txt) input/svp.txt)
test: $(GEN_H)
	$(CC) -I$(SRCDIR) -o $(TEST_CLOUD) tools/test_cloud.c $(SRCDIR)/cloud.c $(SRCDIR)/utils.c $(SRCDIR)/deriv_jacob.c \
	    $(SRCDIR)/update_rcoef.c $(SRCDIR)/radiation.c $(SRCDIR)/initialize.c $(SRCDIR)/text_input.c -lm
	./$(TEST_CLOUD) $(TEST_SPECIES) input/alt_Venus.txt input/atm_Venus_Bkzz.txt \
	    $(TEST_SVP_S1) input/cloud_number_density.txt input/Zeleznik_1991 $(TEST_SVP_S0)
	$(CC) -O2 -Wno-unused-result -I$(SRCDIR) -o $(TEST_RADIATION) tools/test_radiation.c $(SRCDIR)/radiation.c \
	    $(SRCDIR)/text_input.c $(SRCDIR)/utils.c -lm
	./$(TEST_RADIATION)
	$(CC) -O1 -Wno-unused-result -I$(SRCDIR) -o $(TEST_READERS) tools/test_readers.c $(SRCDIR)/initialize.c $(SRCDIR)/text_input.c \
	    $(SRCDIR)/radiation.c $(SRCDIR)/config.c $(SRCDIR)/utils.c -lm
	./$(TEST_READERS) $(CONFIG)
	$(CC) -O2 -Wno-unused-result -I$(SRCDIR) -o $(TEST_COLUMN) tools/test_column.c $(SRCDIR)/deriv_jacob.c $(SRCDIR)/update_rcoef.c \
	    $(SRCDIR)/cloud.c $(SRCDIR)/radiation.c $(SRCDIR)/initialize.c $(SRCDIR)/text_input.c $(SRCDIR)/config.c $(SRCDIR)/utils.c -lm
	./$(TEST_COLUMN) $(CONFIG)
	$(CC) -O2 -I$(SRCDIR) -o $(TEST_ROS2) tools/test_ros2.c $(SRCDIR)/ros2.c -lm
	./$(TEST_ROS2)
	$(CC) -O1 -I$(SRCDIR) -o $(TEST_CONFIG) tools/test_config.c $(SRCDIR)/config.c -lm
	./$(TEST_CONFIG) $(BUILD_INPUTS)

# Run with 4 OpenMP threads and the same configuration
run: $(TARGET)
	@echo "Running with OMP_NUM_THREADS=4 and $(CONFIG)..."
	@OMP_NUM_THREADS=4 ./$(TARGET) $(CONFIG)

# Clean build artifacts (the generated header is kept; every `make` refreshes it; the helper
# tools/build_inputs goes and is built again by the next `make`)
clean:
	rm -f $(TARGET) $(BUILD_INPUTS) $(TEST_CLOUD) $(TEST_RADIATION) $(TEST_READERS) $(TEST_COLUMN) $(TEST_ROS2) $(TEST_CONFIG)

# Phony targets (not actual files)
.PHONY: all run clean generate test FORCE
