/* The build inputs of a run configuration, by the model's own configuration reader.
 *
 *     tools/build_inputs <config.ini>
 *
 * prints five lines, the resolved paths of [network] species_names, [network] reactions,
 * [boundary] bottom_vmr, [radiation] cross_section_list and [atmosphere] altitude, in that
 * order. tools/gen_snape_kernels.py runs it to learn which files to generate the kernels from;
 * the Makefile builds it from src/config.c before it runs the generator. That makes
 * src/config.c the one reader of a run configuration (docs/adr/0003 as amended on 2026-11-18):
 * a file this helper refuses is refused with the binary's own message, and a file it accepts is
 * one the binary accepts, up to the input files being there.
 *
 * It parses and validates the configuration and touches nothing else: it does not look whether
 * the files exist (the generator does that for the five it reads; the binary for all of them at
 * start-up) and it creates no output directory. On a configuration it refuses it prints the
 * reader's message and ends with a failure status.
 */
#include <stdio.h>
#include <stdlib.h>

#include "headers/config.h"

int main(int argc, char **argv)
{
    static RunConfig cfg;
    if ( argc != 2 ) {
        fprintf(stderr, "usage: %s config.ini\n", argv[0]);
        return EXIT_FAILURE;
    }
    Parse_Config(argv[1], &cfg);
    printf("%s\n%s\n%s\n%s\n%s\n", cfg.species_names, cfg.reactions, cfg.bottom_vmr, cfg.cross_section_list, cfg.altitude);
    return EXIT_SUCCESS;
}
