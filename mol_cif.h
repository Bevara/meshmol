/*
 *  Molecules of chemistry and biology files, written as mmCIF - called by
 *  dmx_mol.c. No dependency on GPAC or emscripten: it also builds natively.
 */

#ifndef _MOL_CIF_H_
#define _MOL_CIF_H_

#include <stddef.h>

#define MOL_OK             0
#define MOL_ERR_MEMORY    -1
#define MOL_ERR_BITSTREAM -2   /* none of the formats below, or a damaged file */
#define MOL_ERR_EMPTY     -3   /* no atoms */

/* data: a PDB, MOL, SDF, MOL2 or XYZ file, told by what it holds. *out is
 * malloc()'d, and has an _atom_site table and nothing else. */
int mol_to_cif(const char *data, size_t size, char **out, size_t *out_size);

#endif
