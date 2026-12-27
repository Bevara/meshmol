# meshmol
This filter reads the molecules and proteins of PDB, MOL, SDF, MOL2 and XYZ files and passes them on to meshcif as mmCIF, for mesh3d to draw them as a picture or as an interactive scene.

Name the three filters: `with="meshmol_1;meshcif_1;mesh3d_1"`. This one only turns the text
of the file into that of mmCIF; [meshcif](https://github.com/Bevara/meshcif) finds the bonds
and the chains, and [mesh3d](https://github.com/Bevara/mesh3d) draws.

| Read | Not read |
|---|---|
| PDB (`.pdb`, `.ent`): the first model, one tube per chain, ligands, modified residues in their chain; MOL and SDF, V2000 and V3000, MOL2, XYZ: the first molecule | the other models and molecules of a file, the bonds and their order, helices and sheets as ribbons, water of proteins, the unit cell of a PDB file |

A MOL file may be a flat drawing, in units of its own: it is brought to the length of real
bonds, and drawn flat.

## Requirements

[CMake](https://cmake.org/) is used as a build system. To install it, follow
[Debian build instructions](developing_in_debian.md).

[Emscripten SDK](https://emscripten.org/) is required for building
WebAssembly artifacts. To install it, follow the
[Download and Install](https://emscripten.org/docs/getting_started/downloads.html)
guide:

```bash
cd $OPT

# Get the emsdk repo.
git clone https://github.com/emscripten-core/emsdk.git

# Enter that directory.
cd emsdk

# Download and install the latest SDK tools.
./emsdk install latest

# Make the "latest" SDK "active" for the current user. (writes ~/.emscripten file)
./emsdk activate latest
```

## Building the accessor

```bash
# Setup EMSDK and other environment variables. In practice EMSDK is set to be
# $OPT/emsdk.
source $OPT/emsdk/emsdk_env.sh

# Assuming you are in the root level of the cloned repo :
emcmake cmake .
emmake make
```

Once built, you can use and distribute meshmol_1.wasm with your universal tags.

## Documentation

For more details, please visit our documentation at https://bevara.com/documentation/develop/.
