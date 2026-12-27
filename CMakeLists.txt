cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

# Hidden symbols: the mesh_*.c files are in several modules of the same page.
add_definitions(-fpic -fvisibility=hidden)

SET(MESHMOL_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dmx_mol.c
        ${CMAKE_CURRENT_SOURCE_DIR}/mol_cif.c
)

SET(MESHMOL_INC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_filter(meshmol
        "${MESHMOL_SRC}"
        ""
        []
        ""
        "${MESHMOL_INC}"
        ""
        "1")
